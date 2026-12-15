# simulate(): run a specification -------------------------------------------

#' Run a simulation
#'
#' @description
#' Runs the simulation described by a settings (YAML) file and writes the
#' results to disk. "Forward-time" means that the population is simulated one
#' generation after another, from a starting population (generation 0) to the
#' last ("target") generation, as in GeneEvolve (Tahmasbi & Keller, 2017).
#' The results are: the sampled families (\code{data.csv}); the true values
#' of the parameters of the SEM-PGS model (a model of parents, children and
#' their polygenic scores; Balbona et al., 2021; Lyu et al., 2026);
#' generation-by-generation summaries; the results of a genome-wide
#' association study (GWAS) run in a separate sample of unrelated people; and
#' the genomes needed by \code{\link{make_pgs}}. See
#' \code{\link{ETFD.PGS-package}} for a glossary of terms and a description
#' of each output file.
#'
#' The file is always checked first with \code{\link{read_spec}}; if there is
#' any problem, every problem is listed (with line numbers) and nothing is run.
#' It is usually worth running \code{\link{preview}} first: it shows, in under
#' a second, what your settings imply (variance components, how they will
#' change over generations, sample size, run time and memory).
#'
#' @details
#' \code{simulate()} is R's standard \code{\link[stats]{simulate}} generic.
#' ETFD.PGS adds methods for a file path and for a checked specification, so
#' \code{simulate()} keeps working as before for fitted models of other
#' packages.
#'
#' \strong{What happens during a run.} Generation 0 is created with the
#' variance components you entered. Then, for each generation, people are
#' paired so that spouses' mating phenotypes (what people sort on when
#' choosing a spouse; see \code{\link{ETFD.PGS-package}}) reach the target
#' correlations,
#' couples have children (who receive one allele from each parent at each
#' causal variant, a family environment shaped by the parents, and a new unique
#' environment), and the children become the next generation. Afterwards,
#' families are sampled from the last ("target") generation, and a separate
#' set of unrelated people (one per family, from families not sampled) is used
#' for a GWAS.
#'
#' \strong{Population size and enlargement.} The target generation must supply
#' both the sampled families and the held-out GWAS sample. If
#' \code{population: size} is too small for that, the last three generations
#' before the target are automatically enlarged. This does not change any
#' expected variance or covariance, and it keeps the sampled people and the
#' GWAS sample no more closely related than third cousins. The log file and
#' \code{preview()} explain when this happens.
#'
#' \strong{Reproducibility.} The seed actually used is printed and stored in
#' \code{resolved_spec.yml} (together with every setting, defaults included),
#' so \code{simulate("out/resolved_spec.yml")} reproduces a run exactly (with
#' a different output directory or \code{overwrite: true}).
#'
#' \strong{Replicates.} With \code{replicates: number} greater than 1 (or
#' \code{nsim}), each replicate is an independent population, written to
#' \code{rep001}, \code{rep002}, ... inside the output directory. On Mac and
#' Linux, replicates run in parallel when \code{replicates: cores} is greater
#' than 1.
#'
#' \strong{Safety.} If the output directory already exists and is not empty,
#' nothing is run unless you allow it, with \code{overwrite = TRUE} or
#' \code{output: overwrite: true} in the file.
#'
#' @param object The path of a YAML settings file, or a specification already
#'   checked by \code{\link{read_spec}}.
#' @param nsim Optional number of replicates; overrides \code{replicates:
#'   number} in the file.
#' @param seed Optional whole-number seed; overrides \code{seed} in the file.
#' @param override Optional named list replacing settings in the file, nested
#'   like the file, for example \code{list(mating = list(r = 0.3), n_families
#'   = 2000)}. Useful for running the same file with several values.
#' @param quiet \code{TRUE} to suppress progress messages.
#' @param directory Optional output directory; overrides \code{output:
#'   directory} in the file.
#' @param overwrite Optional \code{TRUE}/\code{FALSE}; overrides \code{output:
#'   overwrite} in the file. \code{TRUE} lets a run replace the contents of an
#'   existing, non-empty output directory.
#' @param ... Not used. Any other argument is an error, so that a misspelled
#'   argument is not silently ignored.
#' @return Invisibly, an object of class \code{etfd_sim}: the output
#'   directory, the seed used, the checked specification, run times, and for
#'   each replicate its directory, file paths and the SEM-PGS parameter table.
#'   Pass it to \code{\link{make_pgs}}. If you restart R, recreate it with
#'   \code{\link{load_sim}}.
#' @references
#' Balbona, J. V., Kim, Y., & Keller, M. C. (2021). Estimation of parental effects using polygenic scores. \emph{Behavior Genetics}, 51, 264-278. \doi{10.1007/s10519-020-10032-w}
#'
#' Lyu, X., Balbona, J., Chen, T., & Keller, M. C. (2026). The multivariate SEM-PGS model: using polygenic scores to investigate cross-trait genetic nurture and assortative mating. \emph{eLife}, 15, RP109470 (reviewed preprint). \doi{10.7554/eLife.109470.1}
#'
#' Tahmasbi, R., & Keller, M. C. (2017). GeneEvolve: a fast and memory efficient forward-time simulator of realistic whole-genome sequence and SNP data. \emph{Bioinformatics}, 33, 294-296. \doi{10.1093/bioinformatics/btw606}
#' @seealso \code{\link{preview}}, \code{\link{make_pgs}},
#'   \code{\link{write_template}}, \code{\link{ETFD.PGS-package}} (output files
#'   and glossary).
#' @examples
#' \dontrun{
#' write_template("my_sim.yml")
#' sim <- simulate("my_sim.yml")
#' d <- data.table::fread(file.path(sim$directory, "data.csv"))
#' # same settings, stronger assortative mating, 20 replicates on 4 cores:
#' sims <- simulate("my_sim.yml", nsim = 20,
#'                  override = list(mating = list(r = 0.4),
#'                                  replicates = list(cores = 4),
#'                                  output = list(directory = "out_r04")))
#' }
#' @name simulate
#' @export
simulate.character <- function(object, nsim = NULL, seed = NULL, override = NULL, quiet = FALSE,
                              directory = NULL, overwrite = NULL, ...) {
  .check_dots(...)
  .simulate_impl(object, nsim, seed, override, quiet, directory, overwrite)
}

#' @rdname simulate
#' @export
simulate.etfd_spec <- function(object, nsim = NULL, seed = NULL, override = NULL, quiet = FALSE,
                              directory = NULL, overwrite = NULL, ...) {
  .check_dots(...)
  .simulate_impl(object, nsim, seed, override, quiet, directory, overwrite)
}

# simulate() is a generic with '...', so a misspelled or unknown argument would
# otherwise be ignored without a word.
.check_dots <- function(...) {
  d <- list(...)
  if (length(d)) {
    nm <- names(d); nm[is.na(nm) | nm == ""] <- "(unnamed)"
    stop("Unknown argument(s) to simulate(): ", paste(nm, collapse = ", "),
         ". Its arguments are object, nsim, seed, override, quiet, directory and overwrite; ",
         "other settings go in the YAML file or in 'override'.", call. = FALSE)
  }
}

.simulate_impl <- function(object, nsim, seed, override, quiet, directory = NULL, overwrite = NULL) {
  ov <- override %||% list()
  if (!is.null(nsim)) ov$replicates$number <- as.integer(nsim)
  if (!is.null(seed)) ov$seed <- seed
  if (!is.null(directory)) ov$output$directory <- directory
  if (!is.null(overwrite)) ov$output$overwrite <- isTRUE(overwrite)
  if (length(ov) == 0) ov <- NULL
  spec <- read_spec(object, ov)
  model <- attr(spec, "model")
  pv <- preview(spec, print = FALSE)

  outdir <- spec$output$directory
  if (dir.exists(outdir) && length(list.files(outdir)) > 0 && !spec$output$overwrite)
    stop(sprintf("Output directory '%s' already exists and is not empty; nothing was run. Choose another directory, or allow overwriting: simulate(..., overwrite = TRUE) or 'output: overwrite: true' in the file.", outdir), call. = FALSE)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  seed_used <- if (identical(spec$seed, "random")) sample.int(.Machine$integer.max, 1) else spec$seed
  set.seed(seed_used)
  nrep <- spec$replicates$number
  rep_seeds <- sample.int(.Machine$integer.max, nrep)

  w <- attr(spec, "warnings")
  .cat("ETFD.PGS ", .pkg_version(), ": ", if (nzchar(spec$title)) spec$title else attr(spec, "file"), "\n", quiet = quiet)
  if (length(w)) .cat(paste0("  WARNING ", w, "\n"), quiet = quiet)
  .cat(sprintf("  %d replicate%s, seed %d, estimated %s per replicate\n", nrep, if (nrep > 1) "s" else "",
               seed_used, .fmt_time(pv$time$seconds_per_rep)), quiet = quiet)

  write_resolved_spec(spec, file.path(outdir, "resolved_spec.yml"),
                      extra = list(seed_used = seed_used, replicate_seeds = rep_seeds,
                                   package_version = .pkg_version()))
  dirs <- if (nrep == 1) outdir else file.path(outdir, sprintf("rep%03d", seq_len(nrep)))
  run <- function(r) .run_one(spec, model, pv$traj, dirs[r], rep_seeds[r], quiet = quiet || nrep > 1)
  cores <- min(spec$replicates$cores, nrep)
  t0 <- Sys.time()
  if (cores > 1 && .Platform$OS.type == "unix") {
    reps <- parallel::mclapply(seq_len(nrep), run, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    reps <- lapply(seq_len(nrep), function(r) {
      if (nrep > 1) .cat(sprintf("  replicate %d of %d\n", r, nrep), quiet = quiet)
      run(r)
    })
  }
  errs <- vapply(reps, function(z) inherits(z, "try-error") || inherits(z, "error"), logical(1))
  if (any(errs)) stop("Replicate(s) ", paste(which(errs), collapse = ", "), " failed: ",
                      as.character(reps[[which(errs)[1]]]), call. = FALSE)
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  .cat(sprintf("Done in %s. Output: %s\n", .fmt_time(el), normalizePath(outdir)), quiet = quiet)
  sim <- structure(list(directory = normalizePath(outdir), replicates = reps, seed = seed_used,
                        spec = spec, elapsed = el), class = "etfd_sim")
  invisible(sim)
}

# One replicate ---------------------------------------------------------------
.run_one <- function(spec, model, traj, dir, seed, quiet = FALSE) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  set.seed(seed)
  t0 <- Sys.time()
  plan <- model$plan; G <- model$G
  logf <- file.path(dir, "log.txt")
  logl <- c(sprintf("ETFD.PGS %s replicate run, seed %d, started %s", .pkg_version(), seed, format(t0)))
  logl <- c(logl, .enlarge_note(spec, plan))
  ctx <- new.env(); ctx$next_id <- 0
  eff <- .make_effects(spec, model)
  gen <- .make_gen0(spec, model, eff, ctx, plan$sizes[1])
  summ <- list(.gen_summary(gen, 0, model, eff))
  gp <- NULL; par <- NULL; last_counts <- NULL; last_couples <- NULL
  cm <- if (model$strat) spec$stratification$cross_mating else 0
  for (g in seq_len(G)) {
    Rt <- model$R * model$rscale[g]
    mt <- .mate(gen, model, Rt, cm)
    summ[[length(summ) + 1]] <- .mating_summary(gen, mt, g - 1, Rt)
    rp <- .reproduce(gen, mt$couples, model, eff, plan$sizes[g + 1], ctx)
    logl <- c(logl, sprintf("generation %d: N = %d, couples = %d, unmated = %d, max mating deviation = %.5f, related couples = %d",
                            g - 1, gen$n, mt$stats["n_couples"], mt$stats["n_unmated"],
                            mt$stats["max_dev"], mt$stats["related_remaining"]))
    if (!quiet) .cat(sprintf("\r  generation %d of %d", g, G))
    gp <- par; par <- gen; gen <- rp$child
    last_counts <- rp$counts; last_couples <- mt$couples
    summ[[length(summ) + 1]] <- .gen_summary(gen, g, model, eff)
  }
  if (!quiet) .cat("\n")
  tgt <- gen

  # sample families and the held-out GWAS sample ----------------------------
  smp <- .sample_nuclear(spec, par, tgt, last_couples, last_counts)
  if (smp$heldout_short > 0)
    logl <- c(logl, sprintf("WARNING: only %d held-out GWAS individuals were available (requested %d)",
                            length(smp$heldout_rows), spec$gwas$n_heldout))
  data <- .family_table(spec, model, par, tgt, smp)
  gw <- .gwas(tgt, smp$heldout_rows, model, eff)

  # realized and expected SEM-PGS parameters ---------------------------------
  Qr <- .realized_obs_cov(par, tgt, model, eff)
  Pr <- sempgs_params(Qr, model$traits)
  Qe <- .expected_obs_cov(traj)
  Pe <- sempgs_params(Qe, model$traits)
  pr <- .params_long(Pr, "realized"); pe <- .params_long(Pe, "expected")
  params <- merge(pe[, c("parameter", "row", "col", "value")], pr[, c("parameter", "row", "col", "value")],
                  by = c("parameter", "row", "col"), suffixes = c("_expected", "_realized"), sort = FALSE)
  inputs <- .input_params(model)
  params <- .describe_params(rbind(inputs, params))

  # write -------------------------------------------------------------------
  fmt <- spec$output$format
  files <- list()
  files$data <- .write_table(data, file.path(dir, "data"), fmt)
  gs <- do.call(rbind, summ)
  files$generation_summary <- .write_table(gs, file.path(dir, "generation_summary"), "csv")
  files$parameters <- .write_table(params, file.path(dir, "sempgs_parameters"), "csv")
  files$gwas <- .write_table(gw, file.path(dir, "gwas_sumstats"), "csv")
  files$effects <- .write_table(.effects_table(eff, model), file.path(dir, "cv_effects"), "csv")
  if (spec$output$save_haplotypes) {
    files$haplotypes <- file.path(dir, "haplotypes.rds")
    saveRDS(.hap_bundle(gp, par, tgt, smp, eff, model), files$haplotypes)
  }
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  logl <- c(logl, sprintf("finished in %.1f seconds", el))
  writeLines(logl, logf); files$log <- logf
  list(directory = normalizePath(dir), files = files, seed = seed, elapsed = el,
       n_people = nrow(data), parameters = params)
}

# Nuclear-family sample (stage 1 design) --------------------------------------
.sample_nuclear <- function(spec, par, tgt, couples, counts) {
  has <- which(counts > 0)
  nf <- spec$n_families; nh <- spec$gwas$n_heldout
  if (length(has) < nf)
    stop(sprintf("only %d couples had children in the last generation; %d families were requested", length(has), nf), call. = FALSE)
  fam <- if (length(has) == nf) has else sample(has, nf)
  rest <- setdiff(has, fam)
  ho <- if (length(rest) <= nh) rest else sample(rest, nh)
  first <- cumsum(c(1, counts))[-(length(counts) + 1)]
  child_rows <- lapply(fam, function(cpl) first[cpl] + seq_len(counts[cpl]) - 1)
  ho_rows <- vapply(ho, function(cpl) first[cpl] + sample.int(counts[cpl], 1) - 1, numeric(1))
  list(fam_couples = couples[fam, , drop = FALSE], child_rows = child_rows,
       heldout_rows = as.integer(ho_rows), heldout_short = max(0, nh - length(ho)))
}

.family_table <- function(spec, model, par, tgt, smp) {
  nf <- nrow(smp$fam_couples)
  G <- model$G
  pr <- c(rbind(smp$fam_couples$m, smp$fam_couples$f))
  cr <- unlist(smp$child_rows)
  nkid <- lengths(smp$child_rows)
  row_tab <- function(gen, rows, role, famid, generation, spouse) {
    d <- data.frame(Famid = famid, ID = gen$id[rows], Father.ID = gen$father[rows],
                    Mother.ID = gen$mother[rows], Spouse.ID = spouse, role = role,
                    generation = generation, male = gen$male[rows])
    if (model$strat) { d$pop <- gen$pop[rows]; d$ancestry_pop1 <- gen$anc[rows] }
    cbind(d, gen$Y[rows, , drop = FALSE], gen$comp[rows, , drop = FALSE],
          gen$MP[rows, , drop = FALSE], gen$PP[rows, , drop = FALSE])
  }
  spouse_p <- c(rbind(par$id[smp$fam_couples$f], par$id[smp$fam_couples$m]))
  dp <- row_tab(par, pr, rep(c("father", "mother"), nf), rep(seq_len(nf), each = 2), G - 1, spouse_p)
  dc <- row_tab(tgt, cr, "offspring", rep(seq_len(nf), nkid), G, 0)
  d <- rbind(dp, dc)
  d <- d[order(d$Famid, match(d$role, c("father", "mother", "offspring"))), ]
  rownames(d) <- NULL
  # note: parents' Father.ID/Mother.ID refer to grandparents, who are not rows
  # in this design but whose haplotypes are saved for make_pgs()
  data.table::as.data.table(d)
}

# Held-out GWAS -------------------------------------------------------------
.gwas <- function(tgt, rows, model, eff) {
  M <- eff$obs$M; n <- length(rows)
  Y <- tgt$Y[rows, , drop = FALSE]
  Z1 <- cbind(1, tgt$male[rows])
  Z2 <- if (model$strat) cbind(Z1, tgt$anc[rows]) else NULL
  resid <- function(A, Z) A - Z %*% solve(crossprod(Z), crossprod(Z, A))
  out <- list()
  chunks <- split(seq_len(M), ceiling(seq_len(M) / 200))
  for (adj in c(FALSE, TRUE)) {
    if (adj && is.null(Z2)) next
    Z <- if (adj) Z2 else Z1
    Yr <- resid(Y, Z)
    res <- lapply(chunks, function(cols) {
      X <- dosage_cpp(tgt$Hop, tgt$Hom, rows, as.integer(cols))
      fr <- colMeans(X) / 2
      Xr <- resid(X, Z)
      sxx <- colSums(Xr^2)
      do.call(rbind, lapply(seq_len(model$k), function(j) {
        b <- colSums(Xr * Yr[, j]) / sxx
        rv <- (sum(Yr[, j]^2) - b^2 * sxx) / (n - 1 - ncol(Z))
        data.frame(cv = cols, trait = model$traits[j], freq = fr, beta = b, se = sqrt(rv / sxx))
      }))
    })
    r <- do.call(rbind, res)
    if (adj) { names(r)[names(r) == "beta"] <- "beta_adj"; names(r)[names(r) == "se"] <- "se_adj"; r$freq <- NULL }
    out[[length(out) + 1]] <- r
  }
  g <- out[[1]]
  if (length(out) == 2) g <- merge(g, out[[2]], by = c("cv", "trait"), sort = FALSE)
  g$n <- n
  g[order(g$trait, g$cv), ]
}

# Realized trio observables in the full target generation ---------------------
.realized_obs_cov <- function(par, tgt, model, eff) {
  fr <- tgt$father_row; mr <- tgt$mother_row
  sc <- function(H, A) if (is.null(H) || nrow(A) == 0) matrix(0, length(fr), model$k) else score_haps_cpp(H, A)
  ao <- eff$obs$alpha; al <- eff$lat$alpha
  Tp <- sc(tgt$Hop, ao); Tm <- sc(tgt$Hom, ao)
  Gf <- sc(par$Hop, ao) + sc(par$Hom, ao)
  NTp <- Gf[fr, , drop = FALSE] - Tp; NTm <- Gf[mr, , drop = FALSE] - Tm
  if (eff$lat$M > 0) {
    LTp <- sc(tgt$Hlp, al); LTm <- sc(tgt$Hlm, al)
    Gl <- sc(par$Hlp, al) + sc(par$Hlm, al)
    LNTp <- Gl[fr, , drop = FALSE] - LTp; LNTm <- Gl[mr, , drop = FALSE] - LTm
  } else {
    LTp <- LTm <- LNTp <- LNTm <- matrix(0, tgt$n, model$k)
  }
  Fi <- (match("F", model$types) - 1) * model$k + seq_len(model$k)
  vars <- list(Yo = tgt$Y, Yf = par$Y[fr, , drop = FALSE], Ym = par$Y[mr, , drop = FALSE],
               Fo = tgt$comp[, Fi, drop = FALSE], Tp = Tp, Tm = Tm, NTp = NTp, NTm = NTm,
               LTp = LTp, LTm = LTm, LNTp = LNTp, LNTm = LNTm)
  X <- do.call(cbind, vars)
  colnames(X) <- unlist(lapply(names(vars), function(n) paste0(n, "_", model$traits)))
  Q <- .pcov(X)
  Q
}

.input_params <- function(model) {
  tr <- model$traits
  mk <- function(M, nm, rn = tr, cn = tr) {
    data.frame(parameter = nm, row = rep(rn, ncol(M)), col = rep(cn, each = nrow(M)),
               value_expected = as.vector(M), value_realized = NA_real_)
  }
  rbind(mk(.diagm(model$delta), "delta"), mk(.diagm(model$a), "a"),
        mk(model$Rg / 2, "k"), mk(model$Rg / 2, "j"),
        mk(model$fp, "f_paternal", tr, colnames(model$fp)),
        mk(model$fm, "f_maternal", tr, colnames(model$fm)),
        mk(model$R, "r_mate_target", rownames(model$R), colnames(model$R)))
}

.effects_table <- function(eff, model) {
  mk <- function(set, nm) {
    if (set$M == 0) return(NULL)
    d <- data.frame(cv = seq_len(set$M), set = nm, maf_base = set$maf)
    if (ncol(set$freq) == 2) { d$freq_pop1 <- set$freq[, 1]; d$freq_pop2 <- set$freq[, 2] }
    al <- set$alpha; colnames(al) <- paste0("alpha_", model$traits)
    cbind(d, al)
  }
  rbind(mk(eff$obs, "observed"), mk(eff$lat, "latent"))
}

# Everything make_pgs() needs: observed- and latent-CV haplotypes for the
# sample, their parents and the sampled parents' parents; base frequencies;
# true effects; the model (for expected values of PGS-specific parameters).
.hap_bundle <- function(gp, par, tgt, smp, eff, model) {
  pr <- sort(unique(c(smp$fam_couples$m, smp$fam_couples$f)))
  cr <- sort(unlist(smp$child_rows))
  gpr <- sort(unique(c(par$father_row[pr], par$mother_row[pr])))
  hasL <- eff$lat$M > 0
  take <- function(gen, rows) list(id = gen$id[rows], father = gen$father[rows], mother = gen$mother[rows],
                                   Hp = gen$Hop[rows, , drop = FALSE], Hm = gen$Hom[rows, , drop = FALSE],
                                   Lp = if (hasL) gen$Hlp[rows, , drop = FALSE],
                                   Lm = if (hasL) gen$Hlm[rows, , drop = FALSE])
  list(target = take(tgt, cr), parents = take(par, pr), grandparents = if (!is.null(gp)) take(gp, gpr),
       target_Y = tgt$Y[cr, , drop = FALSE],
       freq = eff$obs$freq, w = eff$w, alpha = eff$obs$alpha, traits = model$traits,
       freq_l = if (hasL) eff$lat$freq, alpha_l = if (hasL) eff$lat$alpha,
       delta = model$delta, a = model$a, model = model, strat = model$strat)
}

# Explains, in the log, why the last generations are larger than 'population: size'.
.enlarge_note <- function(spec, plan) {
  if (!isTRUE(plan$expanded)) return(character(0))
  G <- plan$G
  nominal <- round(plan$N * plan$growth^(0:G))
  big <- which(plan$sizes > nominal) - 1          # generation numbers
  big <- big[big < G]
  if (!length(big)) return(character(0))
  prev <- min(big) - 1
  kids <- 2 * plan$sizes[min(big) + 1] / plan$sizes[prev + 1]
  c(sprintf("NOTE: generation%s %s %s enlarged from %s to %s people so that the target generation (%d) can supply %s sampled families plus %s unrelated held-out GWAS individuals (one per sibship).",
            if (length(big) > 1) "s" else "",
            if (length(big) > 1) paste(paste(big[-length(big)], collapse = ", "), "and", big[length(big)]) else big, if (length(big) > 1) "were" else "was",
            format(nominal[min(big) + 1], big.mark = ","), format(plan$sizes[min(big) + 1], big.mark = ","), G,
            format(spec$n_families, big.mark = ","), format(spec$gwas$n_heldout, big.mark = ",")),
    sprintf("      Couples in generation %d therefore had about %.1f children each. Those sibships are not in the sample, and people related through them are third cousins. Enlarging does not change expected variances or covariances.",
            prev, kids),
    "      To avoid it, raise 'population: size' or lower 'n_families' or 'gwas: n_heldout'.")
}
