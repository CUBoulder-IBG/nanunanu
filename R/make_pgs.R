# make_pgs(): polygenic scores from a finished simulation ---------------------

#' Make polygenic scores for a simulated dataset
#'
#' Builds transmitted / non-transmitted haplotypic PGS and the full (diploid)
#' PGS for everyone in the sample, from the haplotypes, GWAS summary
#' statistics and true effects saved by \code{simulate()}. The result merges
#' with the main data file by \code{ID}.
#'
#' @param sim An \code{etfd_sim} object or the output directory of a run.
#' @param weights Which per-CV weights to use. All three use only the observed
#'   (PGS-tagged) CVs; the latent CVs never enter a PGS.
#'   \itemize{
#'     \item \code{"population"}: slopes from the held-out population GWAS,
#'       which include indirect (e.g. vertical-transmission), assortative-mating
#'       and stratification signal. Noise is added to these weights until the
#'       PGS R-squared in the target generation equals \code{r2}.
#'     \item \code{"direct"}: the true direct effects of the observed CVs, with
#'       noise added until the PGS R-squared equals \code{r2}.
#'     \item \code{"true"}: the true direct effects with no added noise, so the
#'       PGS equals (up to scaling) the additive genetic value of the observed
#'       CVs: it captures all of the observed-CV component (\code{Aobs}) and none
#'       of the latent one (\code{Alat}). \code{r2} is ignored.
#'   }
#' @param r2 Target R-squared of dPGS on the phenotype in the target generation
#'   (sampled offspring), one value per trait. Required for \code{"population"}
#'   and \code{"direct"}; it cannot exceed the R-squared the weights reach with
#'   no added noise (reported in the error message if it does).
#' @param noise_cor Correlation of the added weight noise across traits
#'   (like overlapping GWAS samples): a single number for 2 traits, three for 3.
#' @param gwas_adjust Use the ancestry-adjusted GWAS (stratification only).
#' @param scale \code{"base"} (var(dPGS) = 1 in generation 0; k = 1/2),
#'   \code{"current_full"} (var(dPGS) = 1 in the target generation) or
#'   \code{"current_haplotype"} (var of each haplotypic PGS = 1/2 in the target
#'   generation). The implied k is reported.
#' @param label Short label used in column and file names (default from
#'   \code{weights}).
#' @param replicate Which replicate to use when the run has several.
#' @param seed Optional seed for the weight noise.
#' @param write Write \code{pgs_<label>.csv} into the run directory.
#' @return An object of class \code{etfd_pgs} with the scores and a report.
#' @export
make_pgs <- function(sim, weights = c("population", "direct", "true"), r2 = NULL, noise_cor = 0,
                     gwas_adjust = FALSE, scale = c("base", "current_full", "current_haplotype"),
                     label = NULL, replicate = 1, seed = NULL, write = TRUE) {
  weights <- match.arg(weights); scale <- match.arg(scale)
  dir <- .rep_dir(sim, replicate)
  hb <- readRDS(file.path(dir, "haplotypes.rds"))
  tr <- hb$traits; k <- length(tr)
  label <- label %||% c(population = "pop", direct = "direct", true = "true")[[weights]]
  if (!grepl("^[A-Za-z0-9_]*$", label)) stop("'label' may contain only letters, digits and underscores.", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)

  # base weights --------------------------------------------------------------
  if (weights == "population") {
    gw <- data.table::fread(file.path(dir, "gwas_sumstats.csv"))
    col <- if (gwas_adjust) "beta_adj" else "beta"
    if (gwas_adjust && !"beta_adj" %in% names(gw))
      stop("gwas_adjust = TRUE needs population stratification in the simulation (there is no ancestry to adjust for).", call. = FALSE)
    Wb <- sapply(tr, function(t) { g <- gw[gw$trait == t, ]; g[[col]][order(g$cv)] })
    Wb <- matrix(Wb, ncol = k)
  } else {
    if (gwas_adjust) warning("gwas_adjust is ignored for weights = '", weights, "'.", call. = FALSE)
    Wb <- hb$alpha
  }
  Mo <- nrow(Wb)

  # target-generation calibration data ------------------------------------------
  Xt <- dosage_cpp(hb$target$Hp, hb$target$Hm, seq_len(nrow(hb$target$Hp)), seq_len(Mo))
  Yt <- hb$target_Y
  r2fun <- function(w, j) { s <- Xt %*% w; if (stats::sd(s) == 0) return(0); stats::cor(s, Yt[, j])^2 }

  W <- Wb; noise_scale <- rep(0, k); r2max <- vapply(seq_len(k), function(j) r2fun(Wb[, j], j), numeric(1))
  if (weights == "true") {
    if (!is.null(r2)) warning("r2 is ignored for weights = 'true' (no noise is added).", call. = FALSE)
  } else {
    if (is.null(r2)) stop("r2 (target R-squared in the target generation, one per trait) is required for weights = '", weights, "'.", call. = FALSE)
    if (length(r2) != k) stop("r2 must have one value per trait (", k, ").", call. = FALSE)
    too_high <- r2 > r2max
    if (any(too_high))
      stop(sprintf("r2 is higher than these weights can reach for %s (maximum %s with no added noise).",
                   paste(tr[too_high], collapse = ", "), paste(sprintf("%.4f", r2max[too_high]), collapse = ", ")), call. = FALSE)
    Rn <- .noise_cor_matrix(noise_cor, k)
    v <- .locus_var(hb$freq, hb$w)
    E0 <- .rmvn(Mo, Rn) / sqrt(Mo * v)
    for (j in seq_len(k)) {
      f <- function(s) r2fun(Wb[, j] + s * E0[, j], j) - r2[j]
      hi <- 1
      while (f(hi) > 0 && hi < 1e8) hi <- hi * 4
      s <- if (f(0) <= 0) 0 else stats::uniroot(f, c(0, hi), tol = 1e-10)$root
      W[, j] <- Wb[, j] + s * E0[, j]; noise_scale[j] <- s
    }
  }

  # haplotypic scores for everyone saved --------------------------------------
  sc <- function(H) score_haps_cpp(H, W)
  grp <- list(target = hb$target, parents = hb$parents, grandparents = hb$grandparents)
  for (nm in names(grp)) { if (is.null(grp[[nm]])) next; grp[[nm]]$Sp <- sc(grp[[nm]]$Hp); grp[[nm]]$Sm <- sc(grp[[nm]]$Hm) }
  nt <- function(person, pargrp) {
    fi <- match(person$father, pargrp$id); mi <- match(person$mother, pargrp$id)
    Gp <- pargrp$Sp + pargrp$Sm
    list(NTp = Gp[fi, , drop = FALSE] - person$Sp, NTm = Gp[mi, , drop = FALSE] - person$Sm)
  }
  ntt <- nt(grp$target, grp$parents)
  ntp <- if (!is.null(grp$grandparents)) nt(grp$parents, grp$grandparents) else
    list(NTp = matrix(NA, length(grp$parents$id), k), NTm = matrix(NA, length(grp$parents$id), k))

  # scaling -------------------------------------------------------------------
  Vb <- .score_cov_base(W, hb$freq, hb$w)
  dt <- grp$target$Sp + grp$target$Sm
  cfac <- switch(scale,
    base = sqrt(diag(Vb)),
    current_full = apply(dt, 2, stats::sd),
    current_haplotype = sqrt(2) * apply(rbind(grp$target$Sp, grp$target$Sm), 2, stats::sd))
  kmat <- 0.5 * Vb / tcrossprod(cfac); dimnames(kmat) <- list(tr, tr)
  scl <- function(M) sweep(M, 2, cfac, "/")

  lab <- if (nzchar(label)) paste0("_", label) else ""
  build <- function(g, ntl) {
    out <- data.frame(ID = g$id)
    pieces <- list(dPGS = scl(g$Sp + g$Sm), PGS_Tp = scl(g$Sp), PGS_Tm = scl(g$Sm),
                   PGS_NTp = scl(ntl$NTp), PGS_NTm = scl(ntl$NTm))
    for (pn in names(pieces)) {
      M <- pieces[[pn]]; colnames(M) <- paste0(pn, lab, "_", tr)
      out <- cbind(out, M)
    }
    out
  }
  scores <- data.table::as.data.table(rbind(build(grp$parents, ntp), build(grp$target, ntt)))

  # realized PGS-related quantities ----------------------------------------------
  rep_tab <- .pgs_realized(dir, scores, tr, lab)
  achieved <- vapply(seq_len(k), function(j) r2fun(W[, j], j), numeric(1))
  info <- list(weights = weights, label = label, scale = scale, gwas_adjust = gwas_adjust,
               r2_target = r2, r2_achieved = achieved, r2_max = r2max, noise_scale = noise_scale,
               k = kmat, realized = rep_tab, traits = tr, directory = dir)
  file <- NULL
  if (write) {
    file <- file.path(dir, paste0("pgs", lab, ".csv"))
    data.table::fwrite(scores, file)
  }
  structure(list(scores = scores, info = info, file = file), class = "etfd_pgs")
}

.noise_cor_matrix <- function(x, k) {
  if (k == 1) return(diag(1))
  if (length(x) == 1 && k == 2) return(matrix(c(1, x, x, 1), 2))
  if (length(x) == 1 && x == 0) return(diag(k))
  if (k == 3 && length(x) == 3) { R <- diag(3); R[1, 2] <- R[2, 1] <- x[1]; R[1, 3] <- R[3, 1] <- x[2]; R[2, 3] <- R[3, 2] <- x[3]; return(R) }
  if (is.matrix(x) && all(dim(x) == k)) return(x)
  stop("noise_cor must be one correlation (2 traits), three correlations (3 traits) or a matrix.", call. = FALSE)
}

.rep_dir <- function(sim, replicate = 1) {
  if (inherits(sim, "etfd_sim")) return(sim$replicates[[replicate]]$directory)
  if (is.character(sim) && dir.exists(sim)) {
    if (file.exists(file.path(sim, "haplotypes.rds"))) return(normalizePath(sim))
    d <- file.path(sim, sprintf("rep%03d", replicate))
    if (dir.exists(d)) return(normalizePath(d))
  }
  stop("Could not find a simulation run (with haplotypes.rds) in '", as.character(sim)[1], "'.", call. = FALSE)
}

.pgs_realized <- function(dir, scores, tr, lab) {
  df <- list.files(dir, pattern = "^data\\.(csv|rds)$", full.names = TRUE)
  if (!length(df)) return(NULL)
  d <- if (grepl("rds$", df[1])) readRDS(df[1]) else data.table::fread(df[1])
  d <- as.data.frame(d)
  sc <- as.data.frame(scores)
  kids <- d[d$role == "offspring", ]
  ix <- match(kids$ID, sc$ID); fx <- match(kids$Father.ID, d$ID); mx <- match(kids$Mother.ID, d$ID)
  cols <- function(pre) paste0(pre, lab, "_", tr)
  X <- cbind(as.matrix(kids[, paste0("Y_", tr), drop = FALSE]),
             as.matrix(d[fx, paste0("Y_", tr), drop = FALSE]), as.matrix(d[mx, paste0("Y_", tr), drop = FALSE]),
             as.matrix(sc[ix, cols("PGS_Tp"), drop = FALSE]), as.matrix(sc[ix, cols("PGS_Tm"), drop = FALSE]),
             as.matrix(sc[ix, cols("PGS_NTp"), drop = FALSE]), as.matrix(sc[ix, cols("PGS_NTm"), drop = FALSE]))
  nm <- c("Yo", "Yf", "Ym", "Tp", "Tm", "NTp", "NTm")
  colnames(X) <- unlist(lapply(nm, function(n) paste0(n, "_", tr)))
  ok <- stats::complete.cases(X)
  Q <- .pcov(X[ok, , drop = FALSE])
  g <- function(a, b) Q[paste0(a, "_", tr), paste0(b, "_", tr), drop = FALSE]
  P <- list(thetaT = g("Yo", "Tp") + g("Yo", "Tm"), thetaNT = g("Yo", "NTp") + g("Yo", "NTm"),
            Omega = (g("Yf", "Tp") + g("Yf", "NTp") + g("Ym", "Tm") + g("Ym", "NTm")) / 4,
            hapvar = (g("Tp", "Tp") + g("Tm", "Tm") + g("NTp", "NTp") + g("NTm", "NTm")) / 4,
            gc = (g("Tp", "NTp") + t(g("Tp", "NTp")) + g("Tm", "NTm") + t(g("Tm", "NTm"))) / 4,
            gt = (g("Tp", "Tm") + g("Tp", "NTm") + g("NTp", "Tm") + g("NTp", "NTm")) / 4)
  P <- lapply(P, function(M) { dimnames(M) <- list(tr, tr); M })
  .params_long(P, "realized")[, c("parameter", "row", "col", "value")]
}

#' @export
print.etfd_pgs <- function(x, ...) {
  i <- x$info
  cat("<etfd_pgs> weights = '", i$weights, "', scale = '", i$scale, "'", if (i$gwas_adjust) ", ancestry-adjusted GWAS", "\n", sep = "")
  tab <- data.frame(trait = i$traits, r2_target = if (is.null(i$r2_target)) NA else i$r2_target,
                    r2_achieved = round(i$r2_achieved, 4), r2_max_no_noise = round(i$r2_max, 4))
  print(tab, row.names = FALSE)
  cat("Implied k (base haplotypic (co)variance on this scale):\n"); print(round(i$k, 4))
  if (!is.null(x$file)) cat("Written to: ", x$file, "\n", sep = "")
  cat("Merge with the main data by 'ID'. Realized thetaT, thetaNT, Omega, gc, gt: x$info$realized\n")
  invisible(x)
}

#' Load a finished simulation from its output directory
#' @param dir Output directory of a run.
#' @export
load_sim <- function(dir) {
  if (!dir.exists(dir)) stop("Directory not found: ", dir, call. = FALSE)
  reps <- if (file.exists(file.path(dir, "haplotypes.rds")) || file.exists(file.path(dir, "data.csv")) ||
              file.exists(file.path(dir, "data.rds"))) dir else
    sort(list.files(dir, pattern = "^rep[0-9]+$", full.names = TRUE))
  structure(list(directory = normalizePath(dir),
                 replicates = lapply(reps, function(r) list(directory = normalizePath(r),
                                                            files = list.files(r, full.names = TRUE))),
                 spec = NULL), class = "etfd_sim")
}

#' @export
print.etfd_sim <- function(x, ...) {
  cat("<etfd_sim> ", length(x$replicates), " replicate(s) in ", x$directory, "\n", sep = "")
  r1 <- x$replicates[[1]]
  if (!is.null(r1$files)) cat("Files (replicate 1):\n", paste0("  ", basename(unlist(r1$files)), "\n"), sep = "")
  cat("Next: make_pgs(sim, weights = \"population\", r2 = ...) to add polygenic scores.\n")
  invisible(x)
}
