# preview(): what the inputs imply, without running a simulation ------------

#' Preview what a settings file implies, without simulating
#'
#' @description
#' Checks a settings file and, in well under a second, reports what it
#' implies. Use it every time you write or change a file, before
#' \code{\link{simulate}}: it catches mistakes early and shows whether the
#' simulation is the one you had in mind.
#'
#' The report has six parts:
#' \enumerate{
#'   \item \strong{Problems.} Every error (with the line number in the file)
#'     and every warning. If there are errors nothing else is computed.
#'   \item \strong{Settings.} First every setting whose value differs from
#'     its default (with the default for comparison), then the main settings
#'     that are at their default values, whether or not they are written in
#'     the file, so that nothing happens silently.
#'   \item \strong{Generation-0 variance decomposition.} How each trait's
#'     variance (1 in generation 0) divides into the additive genetic variance
#'     captured by the PGS (\code{A_pgs}) and the rest (\code{A_latent}),
#'     the family environment implied by the
#'     vertical-transmission paths, the population environment (with
#'     stratification) and the unique environment (the remainder). Also the
#'     phenotypic correlations between traits.
#'   \item \strong{Projected trajectory.} The expected variances over the
#'     generations, computed with exact algebra (see
#'     \code{\link{expected_trajectory}}). Columns: \code{VY}, the trait's
#'     total variance; \code{VA}, its additive genetic variance; \code{VF}, the
#'     variance of the family environment created by vertical transmission;
#'     \code{covAF}, the covariance between the additive genetic value and the
#'     family environment (gene-environment covariance, which arises because
#'     parents pass on both); and \code{h2} = VA / VY, the heritability.
#'     Assortative mating increases VA over the generations (Fisher, 1918) and
#'     vertical transmission adds VF and covAF; these keep changing until they
#'     settle at an equilibrium, and the report says whether that happens by
#'     the target generation (SEM-PGS assumes it has). It also shows the
#'     target spousal correlations and the "copath" matrix mu that produces
#'     them (the spousal covariance equals VY x mu x VY; Cloninger, 1980), and
#'     how the genetic correlation between traits changes (cross-trait
#'     assortative mating inflates it; Border et al., 2022).
#'   \item \strong{Dataset size.} Number of families and people, file sizes,
#'     and whether the last generations will be enlarged (see
#'     \code{\link{simulate}}).
#'   \item \strong{Run time and memory.} Rough estimates for this computer
#'     class.
#' }
#' Nothing is simulated, and nothing is written to disk.
#'
#' @param spec The path of a YAML settings file, or a specification already
#'   checked by \code{\link{read_spec}}.
#' @param override Optional named list replacing settings in the file, nested
#'   like the file, for example \code{list(mating = list(r = 0.3))}.
#' @param print Print the report (default \code{TRUE}).
#' @param plot Also plot the expected trajectory: the variance of each trait (VY), the
#'   additive genetic variance (VA), the family-environment variance (VF) and
#'   the covariance of A and F over the generations (see
#'   \code{\link{plot.nanunanu_sim}} for the realized values after a run).
#' @return Invisibly, an object of class \code{nanunanu_preview} holding the
#'   checked specification, the expected trajectory
#'   (see \code{\link{expected_trajectory}}), and the size and time estimates.
#' @references
#' Border, R., Athanasiadis, G., Buil, A., et al. (2022). Cross-trait assortative mating is widespread and inflates genetic correlation estimates. \emph{Science}, 378, 754-761. \doi{10.1126/science.abo2059}
#'
#' Cloninger, C. R. (1980). Interpretation of intrinsic and extrinsic structural relations by path analysis: theory and applications to assortative mating. \emph{Genetical Research}, 36, 133-145. \doi{10.1017/S0016672300019765}
#'
#' Fisher, R. A. (1918). The correlation between relatives on the supposition of Mendelian inheritance. \emph{Transactions of the Royal Society of Edinburgh}, 52, 399-433. \doi{10.1017/S0080456800012163}
#' @seealso \code{\link{read_spec}}, \code{\link{simulate}},
#'   \code{\link{expected_trajectory}}, \code{\link{nanunanu-package}}
#'   (glossary).
#' @examples
#' \dontrun{
#' write_template("my_sim.yml")
#' preview("my_sim.yml")
#' preview("my_sim.yml", override = list(mating = list(r = 0.5)))
#' }
#' @export
preview <- function(spec, override = NULL, print = TRUE, plot = FALSE) {
  spec <- read_spec(spec, override)
  model <- attr(spec, "model")
  traj <- attr(spec, "trajectory") %||% .expected_trajectory(model)
  out <- structure(list(spec = spec, model = model, traj = traj,
                        settings = .settings_report(spec),
                        size = .size_estimate(spec, model),
                        time = .time_estimate(spec, model)),
                   class = "nanunanu_preview")
  if (print) print(out)
  if (plot) .plot_trajectory(traj)
  invisible(out)
}

# Two lists for preview(): settings that differ from their defaults (with the
# default for comparison), and the main settings that are at their defaults
# (whether or not they were written in the file).
.settings_report <- function(spec) {
  important <- c("design", "n_families", "seed", "population$size", "population$generations", "population$growth",
                 "population$offspring$distribution", "genetics$n_cv_pgs", "genetics$n_cv_latent",
                 "genetics$maf_min", "genetics$maf_max", "correlation$A", "correlation$E",
                 "mating$phenotype", "mating$r", "vt$parenting", "vt$f", "gwas$n_heldout",
                 "stratification$enabled", "output$directory", "output$format", "output$overwrite")
  k <- length(spec$traits)
  skip <- c("title", "description", "traits")
  if (k == 1) skip <- c(skip, grep("^correlation", .schema_paths(), value = TRUE))
  fmt <- function(v, p) {
    if (is.null(v)) return(if (p %in% c("vt$f", "vt$f_paternal", "vt$f_maternal")) "0 (no vertical transmission)"
                           else if (grepl("^sex\\$variance_", p)) "same as variance"
                           else if (grepl("^vt\\$daughters", p)) "same as for sons"
                           else "(none)")
    if (is.matrix(v) && p %in% c("correlation$A", "correlation$E")) {
      off <- v[upper.tri(v)]
      return(if (all(off == 0)) "0 (uncorrelated)" else paste(round(off, 3), collapse = ", "))
    }
    if (is.matrix(v)) {
      if (all(v == 0)) return(if (p == "mating$r") "0 (random mating)" else "0 (none)")
      return(paste0("[", paste(apply(round(v, 3), 1, paste, collapse = ", "), collapse = "; "), "]"))
    }
    if (is.list(v)) return(paste(names(v), collapse = ", "))
    paste(v, collapse = ", ")
  }
  same <- function(a, b) {
    if (is.null(a) || is.null(b)) return(is.null(a) && is.null(b))
    if (is.matrix(a) && length(b) == 1 && b == 0) return(all(a == 0))
    if (is.matrix(b) && length(a) == 1 && a == 0) return(all(b == 0))
    isTRUE(all.equal(unname(a), unname(b), check.attributes = FALSE))
  }
  changed <- character(0); defaults <- character(0)
  for (p in setdiff(.schema_paths(), skip)) {
    v <- .get_path(unclass(spec), p)
    d <- .default_value(.schema_get(p), k)
    if (is.null(d)) d <- .design_defaults(spec$design)[[p]]
    if (same(v, d)) {
      if (p %in% important) defaults <- c(defaults, paste0(.path_label(p), " = ", fmt(v, p)))
    } else {
      if (p == "vt$f" && is.null(v)) next   # f_paternal / f_maternal given instead
      changed <- c(changed, paste0(.path_label(p), " = ", fmt(v, p), "   (default: ", fmt(d, p), ")"))
    }
  }
  list(changed = changed, defaults = defaults)
}

.size_estimate <- function(spec, model) {
  pl <- model$plan
  nf <- spec$n_families
  ext <- spec$design %in% .ext_designs
  # people and pairs of genetic relatives (pihat.csv) per family in the
  # extended designs, measured on test runs with the default offspring
  # distribution
  rel <- if (.rel_any_extended(spec$design_relatives)) "extended" else "core"
  per_family <- list(core = c(etfd = 15, efd = 13.4, adoption = 16.8),
                     extended = c(etfd = 46.5, efd = 43, adoption = 47))[[rel]]
  pairs_per_family <- list(core = c(etfd = 79, efd = 62, adoption = 58),
                           extended = c(etfd = 380, efd = 350, adoption = 350))[[rel]]
  persons <- if (ext) nf * per_family[[spec$design]] else nf * (2 + pl$kids_per_family)
  # IDs etc., Y and components, mating/parenting phenotypes, the specified PGS
  # (dPGS, PGS_Tp, PGS_Tm, PGS_NTp, PGS_NTm), population/ancestry
  ncol <- 9 + model$k * (1 + length(model$types)) + model$m + model$p + 5 * model$k +
    (if (model$strat) 2 else 0) + (if (ext) c(etfd = 3, efd = 1, adoption = 4)[[spec$design]] else 0)
  csv_mb <- persons * ncol * 11 / 1e6
  # pihat: about 93 bytes per pair
  pairs <- if (ext && isTRUE(spec$output$pihat)) nf * pairs_per_family[[spec$design]] else 0
  pihat_mb <- pairs * 93 / 1e6
  Mo <- spec$genetics$n_cv_pgs + spec$genetics$n_cv_latent
  # haplotypes saved (bit-packed, observed and latent CVs): the sample and the
  # parents of sampled parents
  hap_mb <- (persons * (if (ext) 1.75 else 1) + (if (ext) 0 else 2 * nf)) * 2 * ceiling(Mo / 8) / 1e6
  list(families = nf, persons = round(persons), columns = ncol, csv_mb = csv_mb, pihat_mb = pihat_mb,
       pihat_pairs = pairs, design = spec$design, relatives = rel,
       hap_mb = hap_mb, heldout = spec$gwas$n_heldout, sizes = pl$sizes,
       expanded = pl$expanded, need_N = pl$need_N)
}

# Rough timing model (seconds); constants calibrated on a 2-core cloud machine.
.time_estimate <- function(spec, model) {
  pl <- model$plan
  M <- spec$genetics$n_cv_pgs + spec$genetics$n_cv_latent
  per_person_gen <- 4.4e-8 * M + 1.2e-6 * (1 + (model$m - 1) * 0.6) * any(model$R != 0) + 6e-7
  tot_person_gens <- sum(pl$sizes)
  secs <- tot_person_gens * per_person_gen + 1 + 4e-9 * spec$gwas$n_heldout * spec$genetics$n_cv_pgs * model$k
  # extended designs: building pedigrees, meioses with crossovers, IBD and
  # the relatives' tables, per family (measured with 2 threads; faster with
  # more cores)
  ext <- spec$design %in% .ext_designs
  rel_ext <- .rel_any_extended(spec$design_relatives)
  if (ext) secs <- secs + 2 + spec$n_families * (if (rel_ext) 0.012 else 0.003) *
      (if (isTRUE(spec$output$pihat)) 1 else 0.6) * sqrt(2 / max(1, .threads()))
  # peak memory: about 2.8 KB per person in the largest generation (three
  # generations are held at once) and 3.5 KB per sampled person
  persons <- .size_estimate(spec, model)$persons
  mem_mb <- 250 + max(pl$sizes) * (2.0 + 0.8 * M / 1000) * 1e-3 + persons * 3.5e-3
  par_reps <- max(1, min(spec$replicates$cores, spec$replicates$number))
  list(seconds_per_rep = secs, total_seconds = secs * spec$replicates$number / par_reps,
       mem_mb = mem_mb, mem_total_mb = mem_mb * par_reps, ram_mb = .ram_mb())
}

.fmt_mb <- function(mb) if (mb < 1000) sprintf("%.0f MB", mb) else sprintf("%.1f GB", mb / 1000)

# Total memory of this computer in MB (NA when unknown).
.ram_mb <- function() {
  tryCatch({
    if (file.exists("/proc/meminfo")) {
      x <- grep("^MemTotal", readLines("/proc/meminfo"), value = TRUE)
      as.numeric(gsub("[^0-9]", "", x)) / 1000
    } else if (Sys.info()[["sysname"]] == "Darwin") {
      as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 1e6
    } else NA_real_
  }, error = function(e) NA_real_, warning = function(w) NA_real_)
}

.fmt_time <- function(s) {
  if (s < 60) return(sprintf("%.0f seconds", max(1, s)))
  if (s < 3600) return(sprintf("%.1f minutes", s / 60))
  sprintf("%.1f hours", s / 3600)
}

#' @export
print.nanunanu_preview <- function(x, ...) {
  spec <- x$spec; model <- x$model; tr <- model$traits; k <- model$k
  ttl <- if (nzchar(spec$title)) spec$title else "(untitled simulation)"
  cat("== nanunanu preview: ", ttl, " ==\n", sep = "")
  cat("Spec file: ", attr(spec, "file"), "   Traits: ", paste(tr, collapse = ", "),
      "   Design: ", spec$design, if (spec$design != "nuclear") paste0(" (", paste(spec$design_relatives, collapse = ", "), " relatives)"), "\n", sep = "")

  w <- attr(spec, "warnings")
  cat("\n1. Problems\n")
  if (length(w)) cat(paste0("   WARNING ", w, "\n"), sep = "") else cat("   None found.\n")

  cat("\n2. Settings\n   Changed from the default:\n")
  sr <- x$settings
  if (length(sr$changed)) cat(paste0("     ", sr$changed, "\n"), sep = "") else cat("     (none)\n")
  cat("   Main settings at their default values:\n")
  if (length(sr$defaults)) cat(paste0("     ", sr$defaults, "\n"), sep = "") else cat("     (none)\n")

  cat("\n3. Generation-0 (base population) variance decomposition; var(Y) = 1 for every trait",
      if (isTRUE(model$sexfx)) " in each sex" else "", "\n", sep = "")
  st <- x$traj$st
  dec <- function(L) {
    Sc0 <- L %*% x$traj$sigs[[1]] %*% t(L)
    sapply(seq_len(k), function(j) {
      v <- sapply(model$types, function(ty) Sc0[st$cidx(ty)[j], st$cidx(ty)[j]])
      c(v, total = sum(v))
    })
  }
  tab <- dec(st$L_m)
  cn <- tr
  if (isTRUE(model$sexfx)) { tab <- cbind(tab, dec(st$L_f)); cn <- c(paste0(tr, " (males)"), paste0(tr, " (females)")) }
  colnames(tab) <- cn
  rownames(tab) <- c(paste0(model$types, ifelse(model$types == "F", " (implied by vt f)",
                                                ifelse(model$types == "E", " (remainder)", ""))), "total")
  print(round(tab, 4))
  if (isTRUE(model$sexfx)) .print_sex_effects(model, tr)
  if (isTRUE(model$agefx)) .print_age_effects(model, tr, st, x$traj$sigs[[length(x$traj$sigs)]])
  if (k > 1) {
    VY0 <- .vy(st, x$traj$sigs[[1]])$avg
    R0 <- stats::cov2cor(VY0); dimnames(R0) <- list(tr, tr)
    cat("   Phenotypic correlations at generation 0:\n"); print(round(R0, 3))
  }

  cat("\n4. Projected trajectory (analytic expectations; no simulation)\n")
  sm <- x$traj$summary
  G <- model$G
  gens <- unique(c(0, 1, 2, 5, 10, G)); gens <- gens[gens <= G]
  sc <- c("generation", "trait", "VY", "VA", "VF", "covAF", "h2", if (isTRUE(model$sexfx)) c("VY_male", "VY_female"))
  show <- sm[sm$generation %in% gens, sc]
  show[, -(1:2)] <- round(show[, -(1:2)], 4)
  print(show, row.names = FALSE)
  cat("   VY = trait variance; VA = additive genetic variance; VF = family-environment variance\n",
      "   (vertical transmission); covAF = covariance of A and F; h2 = VA / VY (heritability).\n",
      if (isTRUE(model$sexfx)) "   With sex differences these are within-sex values averaged over the two sexes.\n", sep = "")
  last <- sm[sm$generation == G, ]; prev <- sm[sm$generation == G - 1, ]
  rel <- max(abs(last$VY - prev$VY) / last$VY)
  if (rel < 0.002) cat(sprintf("   Equilibrium: reached (VY changes by < 0.2%% in the last generation).\n"))
  else cat(sprintf("   NOTE: not yet at equilibrium after %d generations (VY still changing by %.1f%% per generation).\n", G, 100 * rel))
  if (any(model$R != 0)) {
    traj <- x$traj; last_step <- traj$steps[[G]]
    cat(sprintf("   Mating (rows male, columns female): target cross-mate correlations at the final mating%s\n",
                if (identical(model$hold, "mu")) " (mu held at its generation-0 value, so r changes with the variances)" else ""))
    Rl <- last_step$Rt %||% (model$R * model$rscale[G]); dimnames(Rl) <- dimnames(model$R)
    print(round(Rl, 3))
    Mu <- last_step$Mu; dimnames(Mu) <- dimnames(model$R)
    cat("   Copath mu at the final mating (the matrix linking spouses' traits: spousal covariance\n",
        "   = VY x mu x VY; Cloninger 1980; see ?nanunanu):\n", sep = ""); print(round(Mu, 4))
  } else cat("   Mating: random (no assortative mating).\n")
  if (k > 1) {
    S0 <- x$traj$sigs[[1]]; SG <- x$traj$sigs[[G + 1]]
    Aof <- function(S) {
      i1 <- st$cidx("Apgs"); i2 <- st$cidx("Alat")
      Reduce(`+`, lapply(st$L, function(L) { Sc <- L %*% S %*% t(L); Sc[i1, i1] + Sc[i2, i2] + Sc[i1, i2] + Sc[i2, i1] })) / 2
    }
    r0 <- stats::cov2cor(Aof(S0)); rG <- stats::cov2cor(Aof(SG))
    rP <- stats::cov2cor(.vy(st, SG)$avg)
    cat("   Genetic correlation (total A), generation 0 -> ", G, ":\n", sep = "")
    for (i in 1:(k - 1)) for (j in (i + 1):k)
      cat(sprintf("     %s-%s: %.3f -> %.3f   (phenotypic correlation at generation %d: %.3f)\n",
                  tr[i], tr[j], r0[i, j], rG[i, j], G, rP[i, j]))
  }
  if (model$strat) cat("   NOTE: with population stratification the projection treats the population as one\n",
                       "   randomly-mixing group, so it is approximate.\n", sep = "")

  cat("\n5. Dataset size\n")
  s <- x$size
  fam_word <- c(nuclear = "nuclear families", etfd = "extended twin families", efd = "extended families",
                adoption = "adoption families")[[s$design]]
  cat(sprintf("   Sampled %s: %s (expected people: about %s; %d columns; about %.1f MB as CSV)\n",
              fam_word, format(s$families, big.mark = ","), format(round(s$persons, -2), big.mark = ","), s$columns, s$csv_mb))
  ag <- spec$ages; gap <- (ag$mother_mean + ag$father_mean) / 2; m <- ag$index_generation$mean
  ext <- s$design != "nuclear"
  ages <- c(if (ext && "grandparents" %in% .rel_groups(spec$design_relatives)) sprintf("grandparents %.0f", m + 2 * gap),
            sprintf("parents %.0f", m + gap), sprintf("%s %.0f", if (ext) "index generation" else "children", m),
            if (ext) sprintf("index children %.0f", m - gap))
  cat(sprintf("   Approximate mean ages at measurement: %s\n", paste(ages, collapse = ", ")))
  if (s$pihat_mb > 0)
    cat(sprintf("   pihat.csv (IBD between genetic relatives): about %s pairs, %.0f MB\n",
                format(round(s$pihat_pairs, -3), big.mark = ","), s$pihat_mb))
  cat(sprintf("   Held-out GWAS sample: %s unrelated people from the target generation\n",
              format(s$heldout, big.mark = ",")))
  cat(sprintf("   Population size by generation: %s\n",
              paste(format(unique(range(s$sizes)), big.mark = ","), collapse = " to ")))
  if (s$expanded)
    cat(sprintf("   NOTE: the last generations are enlarged to %s so the target generation can supply\n   the families and the held-out sample (this does not change expectations).\n",
                format(s$need_N, big.mark = ",")))
  cat(sprintf("   Haplotype file (for make_pgs): about %.1f MB\n", s$hap_mb))

  cat("\n6. Run time and memory (rough)\n")
  tm <- x$time
  cat(sprintf("   About %s per replicate; %s for %d replicate%s; peak memory about %s%s\n",
              .fmt_time(tm$seconds_per_rep), .fmt_time(tm$total_seconds), spec$replicates$number,
              if (spec$replicates$number == 1) "" else "s", .fmt_mb(tm$mem_mb),
              if (tm$mem_total_mb > tm$mem_mb) sprintf(" per replicate, %s for the replicates running at once", .fmt_mb(tm$mem_total_mb)) else ""))
  if (!is.na(tm$ram_mb) && tm$mem_total_mb > 0.8 * tm$ram_mb)
    cat(sprintf("   WARNING: this is more than 80%% of this computer's memory (%s). Reduce n_families,\n   the number of CVs (genetics: n_cv_pgs, n_cv_latent), or replicates: cores; see\n   ?nanunanu, section 'Computational efficiency'.\n",
                .fmt_mb(tm$ram_mb)))
  invisible(x)
}

# Sex differences, in words, for preview().
.print_sex_effects <- function(model, tr) {
  cat("   Sex differences:\n")
  if (any(model$sexmean != 0))
    cat(sprintf("     mean (male minus female): %s\n", paste(sprintf("%s %.3f", tr, model$sexmean), collapse = ", ")))
  for (ty in model$qual)
    cat(sprintf("     %s: male-female correlation of effects %s\n", c(Alat = "A_latent", S = "S", TW = "TW")[[ty]],
                paste(sprintf("%s %.3f", tr, model$rmf[[ty]]), collapse = ", ")))
  if (isTRUE(model$fsex)) cat("     vertical transmission: separate f paths to daughters (vt: daughters)\n")
}

# Age moderation, for preview(): variance components at several ages in the
# final generation.
.print_age_effects <- function(model, tr, st, Sig) {
  a <- model$age
  ages <- sort(unique(round(c(a$young, a$typical, a$ref, a$marriage, a$parenting))))
  cat(sprintf("   Age moderation (reference age %g; half of the change from birth by age %.0f):\n",
              a$ref, a$tau * log(2)))
  rot <- unique(.age_rot_key[a$rot])
  if (length(rot)) for (g in rot)
    cat(sprintf("     %s: correlation of effects between age %g and age %g: %s\n", g, a$young, a$ref,
                paste(sprintf("%s %.3f", tr, a$rc[[g]]), collapse = ", ")))
  i1 <- st$cidx("Apgs"); i2 <- st$cidx("Alat")
  rows <- list()
  for (sex in if (isTRUE(model$sexfx)) c("m", "f") else "m") for (t in ages) {
    L <- st$Lat(sex, t); Sc <- L %*% Sig %*% t(L); VY <- st$Ly %*% Sc %*% t(st$Ly)
    A <- Sc[i1, i1, drop = FALSE] + Sc[i2, i2, drop = FALSE] + Sc[i1, i2, drop = FALSE] + Sc[i2, i1, drop = FALSE]
    for (j in seq_along(tr)) rows[[length(rows) + 1]] <- data.frame(
      sex = if (isTRUE(model$sexfx)) c(m = "male", f = "female")[[sex]] else "", age = t, trait = tr[j],
      VY = round(VY[j, j], 4), VA = round(A[j, j], 4), h2 = round(A[j, j] / VY[j, j], 4))
  }
  tab <- do.call(rbind, rows)
  if (!isTRUE(model$sexfx)) tab$sex <- NULL
  cat("     Variance and heritability by age, final generation:\n")
  print(tab, row.names = FALSE)
  cat(sprintf("     Mating phenotypes are taken at ages %g (men) and %g (women); parenting phenotypes at %g (fathers)\n     and %g (mothers); family data at each person's age; population files and the GWAS at the reference age.\n",
              a$marriage[["m"]], a$marriage[["f"]], a$parenting[["m"]], a$parenting[["f"]]))
}
