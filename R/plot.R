# Plots -------------------------------------------------------------------------

#' Plot a simulation: trajectories, relatives, SEM-PGS parameters, age, mating
#'
#' @description
#' Quick graphical checks of a simulation (base graphics, one call per kind
#' of plot):
#' \describe{
#'   \item{\code{"trajectory"}}{Expected variance of each trait (VY), additive
#'     genetic variance (VA), family-environment variance (VF) and the
#'     covariance of A and F (covAF) over the generations (lines), with the
#'     values realized in the simulated populations (points; the mean over
#'     replicates). Shows whether and when the population reaches equilibrium
#'     and whether the simulation follows the algebra.}
#'   \item{\code{"relatives"}}{Realized against expected correlations for
#'     every kind of relative pair in \code{relatives_cov.csv} (the mean over
#'     replicates, with bars of plus and minus 2 standard errors when there
#'     are 3 or more replicates), coloured by kind of relationship; points
#'     should lie on the line y = x. Cross-trait correlations are open
#'     symbols. With sex differences only the pooled ("any") rows are shown.}
#'   \item{\code{"pgs_truth"}}{The same for the SEM-PGS parameters in
#'     \code{pgs_truth.csv}; the most deviant ones are labelled.}
#'   \item{\code{"age"}}{With age moderation: the expected variance of each
#'     trait and its heritability by age, in the final generation.}
#'   \item{\code{"mating"}}{Achieved against target correlations between
#'     spouses' mating phenotypes in each generation.}
#' }
#'
#' @param x A simulation (\code{\link{simulate}}, \code{\link{load_sim}}).
#' @param type One of \code{"trajectory"}, \code{"relatives"},
#'   \code{"pgs_truth"}, \code{"age"}, \code{"mating"}.
#' @param ... Passed to \code{\link[graphics]{plot}} for the main panel(s).
#' @return \code{x}, invisibly.
#' @seealso \code{\link{check_sim}} for the numbers behind the
#'   \code{"relatives"} and \code{"pgs_truth"} plots; \code{\link{preview}}
#'   with \code{plot = TRUE} for the expected trajectory before simulating.
#' @examples
#' \dontrun{
#' sim <- simulate(use_preset("sempgs_univariate", tempfile(fileext = ".yml")), nsim = 5)
#' plot(sim)                       # trajectory
#' plot(sim, type = "relatives")
#' plot(sim, type = "pgs_truth")
#' }
#' @export
plot.nanunanu_sim <- function(x, type = c("trajectory", "relatives", "pgs_truth", "age", "mating"), ...) {
  type <- match.arg(type)
  switch(type,
         trajectory = .plot_trajectory(.sim_model(x)$traj, .sim_gensum(x), ...),
         relatives = .plot_check(check_sim(x, what = "relatives", stat = "cor"), "relatives", ...),
         pgs_truth = .plot_check(check_sim(x, what = "pgs_truth"), "pgs_truth", ...),
         age = .plot_age(.sim_model(x), ...),
         mating = .plot_mating(.sim_gensum(x), ...))
  invisible(x)
}

# Settings, model and expected trajectory of a simulation.
.sim_model <- function(x) {
  spec <- if (inherits(x, "nanunanu_sim") && !is.null(x$spec)) x$spec else {
    dir <- if (inherits(x, "nanunanu_sim")) x$directory else x
    f <- file.path(dir, "resolved_spec.yml")
    if (!file.exists(f)) f <- file.path(.rep_dir(x, 1), "resolved_spec.yml")
    read_spec(f)
  }
  model <- attr(spec, "model")
  list(spec = spec, model = model, traj = attr(spec, "trajectory") %||% .expected_trajectory(model))
}

# generation_summary.csv of all replicates, stacked.
.sim_gensum <- function(x) {
  dirs <- if (inherits(x, "nanunanu_sim")) vapply(x$replicates, `[[`, "", "directory") else vapply(load_sim(x)$replicates, `[[`, "", "directory")
  do.call(rbind, lapply(seq_along(dirs), function(i) {
    f <- .data_file(dirs[i], "generation_summary"); if (is.na(f)) return(NULL)
    g <- as.data.frame(.read_table(f)); g$rep <- i; g
  }))
}

# Realized VY, VA, VF, covAF per generation and trait from generation summaries.
.realized_traj <- function(gs, traits) {
  if (is.null(gs)) return(NULL)
  cv <- gs[gs$statistic == "cov", ]
  get <- function(a, b) {
    v <- cv[(cv$var1 == a & cv$var2 == b) | (cv$var1 == b & cv$var2 == a), c("generation", "rep", "value")]
    if (!nrow(v)) return(NULL)
    v
  }
  out <- list()
  for (tr in traits) {
    y <- get(paste0("Y_", tr), paste0("Y_", tr)); if (is.null(y)) next
    key <- paste(y$generation, y$rep)
    val <- function(a, b) { v <- get(a, b); if (is.null(v)) rep(0, nrow(y)) else v$value[match(key, paste(v$generation, v$rep))] }
    ap <- paste0("Apgs_", tr); al <- paste0("Alat_", tr); f <- paste0("F_", tr)
    VA <- val(ap, ap) + val(al, al) + 2 * val(ap, al)
    d <- data.frame(generation = y$generation, rep = y$rep, trait = tr, VY = y$value, VA = VA,
                    VF = val(f, f), covAF = val(f, ap) + val(f, al))
    out[[tr]] <- stats::aggregate(cbind(VY, VA, VF, covAF) ~ generation + trait, d, mean)
  }
  do.call(rbind, out)
}

.plot_cols <- c(VY = "black", VA = "#1b7837", VF = "#b2182b", covAF = "#2166ac")

# Expected (lines) and realized (points) trajectories, one panel per trait.
.plot_trajectory <- function(traj, gs = NULL, ...) {
  sm <- traj$summary; tr <- unique(sm$trait)
  real <- .realized_traj(gs, tr)
  op <- graphics::par(mfrow = c(1, length(tr)), mar = c(4.2, 4.2, 2.5, 1)); on.exit(graphics::par(op))
  for (t in tr) {
    s <- sm[sm$trait == t, ]; r <- if (!is.null(real)) real[real$trait == t, ] else NULL
    rng <- range(c(unlist(s[, names(.plot_cols)]), if (!is.null(r)) unlist(r[, names(.plot_cols)])), 0, na.rm = TRUE)
    graphics::plot(s$generation, s$VY, type = "n", ylim = rng, xlab = "Generation", ylab = "Variance / covariance",
                   main = t, ...)
    graphics::abline(h = 0, col = "grey80")
    for (v in names(.plot_cols)) {
      graphics::lines(s$generation, s[[v]], col = .plot_cols[[v]], lwd = 2)
      if (!is.null(r) && nrow(r)) graphics::points(r$generation, r[[v]], col = .plot_cols[[v]], pch = 16, cex = 0.8)
    }
    if (t == tr[1]) graphics::legend("topleft", c(names(.plot_cols), if (!is.null(r) && nrow(r)) "points: realized"),
                                     col = c(.plot_cols, if (!is.null(r) && nrow(r)) "grey40"), lwd = c(2, 2, 2, 2, NA)[seq_len(4 + (!is.null(r) && nrow(r) > 0))],
                                     pch = c(NA, NA, NA, NA, 16)[seq_len(4 + (!is.null(r) && nrow(r) > 0))], bty = "n", cex = 0.85)
  }
}

# Kind of relationship, for colours.
.rel_class <- function(rel) {
  out <- rep("other", length(rel))
  pat <- c(twins = "twins$", spouses = "^spouses|spouse of", adoption = "adopt|birth|reared apart",
           siblings = "sibling", parent_child = "father-child|mother-child", grandparents = "grand",
           avuncular = "uncle|aunt|niece", cousins = "cousin|children of", in_laws = "spouse's")
  for (k in rev(names(pat))) out[grepl(pat[[k]], rel)] <- k
  out
}
.rel_cols <- c(twins = "#e41a1c", siblings = "#377eb8", parent_child = "#4daf4a", spouses = "#984ea3",
               grandparents = "#ff7f00", avuncular = "#a65628", cousins = "#f781bf", in_laws = "#999999",
               adoption = "#66c2a5", other = "black")

.plot_check <- function(ck, what, ...) {
  df <- as.data.frame(unclass(ck))
  if (what == "relatives") {
    df <- df[!grepl("^variance", df$relationship) & df$sex1 == "any", ]
    cls <- .rel_class(df$relationship)
    col <- .rel_cols[cls]; pch <- ifelse(df$trait1 == df$trait2, 16, 1)
    lab <- "correlation"
  } else {
    df <- df[is.finite(df$expected) & is.finite(df$realized), ]
    col <- "black"; pch <- 16; lab <- "SEM-PGS parameter"
  }
  if (!nrow(df)) { message("Nothing to plot."); return(invisible(NULL)) }
  se <- ifelse(is.na(df$se) | df$n_reps < 3, 0, df$se)
  rng <- range(c(df$expected, df$realized - 2 * se, df$realized + 2 * se), na.rm = TRUE)
  graphics::plot(df$expected, df$realized, xlim = rng, ylim = rng, col = col, pch = pch,
                 xlab = paste("Expected", lab), ylab = paste("Realized", lab, "(mean over replicates)"),
                 main = sprintf("%s: realized vs expected (%d replicate%s)", if (what == "relatives") "Relatives" else "SEM-PGS truth",
                                attr(ck, "n_reps"), if (attr(ck, "n_reps") > 1) "s" else ""), ...)
  graphics::abline(0, 1, col = "grey50", lty = 2)
  ok <- se > 0
  if (any(ok)) graphics::segments(df$expected[ok], df$realized[ok] - 2 * se[ok], df$expected[ok], df$realized[ok] + 2 * se[ok], col = col[ok | TRUE][ok])
  if (what == "relatives") {
    u <- unique(.rel_class(df$relationship))
    graphics::legend("topleft", c(gsub("_", " ", u), "cross-trait"), col = c(.rel_cols[u], "black"),
                     pch = c(rep(16, length(u)), 1), bty = "n", cex = 0.8)
  } else if (any(!is.na(df$z))) {
    top <- utils::head(order(-abs(df$z)), 5)
    top <- top[abs(df$z[top]) > 2]
    if (length(top)) graphics::text(df$expected[top], df$realized[top], paste0(df$parameter[top], "[", df$row[top], ",", df$col[top], "]"),
                                     pos = 4, cex = 0.7)
  }
}

# Variance and heritability by age (final generation).
.plot_age <- function(m, ...) {
  model <- m$model
  if (!isTRUE(model$agefx)) { message("No age moderation in this simulation (section 'age')."); return(invisible(NULL)) }
  st <- m$traj$st; Sig <- m$traj$sigs[[length(m$traj$sigs)]]
  ages <- seq(0, 90, by = 1); tr <- model$traits
  i1 <- st$cidx("Apgs"); i2 <- st$cidx("Alat")
  sexes <- if (isTRUE(model$sexfx)) c("m", "f") else "m"
  res <- lapply(sexes, function(sx) t(vapply(ages, function(t) {
    L <- st$Lat(sx, t); Sc <- L %*% Sig %*% t(L); VY <- diag(st$Ly %*% Sc %*% t(st$Ly))
    VA <- diag(Sc[i1, i1, drop = FALSE] + Sc[i2, i2, drop = FALSE] + Sc[i1, i2, drop = FALSE] + Sc[i2, i1, drop = FALSE])
    c(VY, VA / VY)
  }, numeric(2 * length(tr)))))
  op <- graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1)); on.exit(graphics::par(op))
  cols <- c("black", "#1b7837", "#2166ac")
  for (w in 1:2) {
    idx <- (w - 1) * length(tr) + seq_along(tr)
    yl <- range(unlist(lapply(res, function(r) r[, idx])), if (w == 2) c(0, 1) else 0)
    graphics::plot(range(ages), yl, type = "n", xlab = "Age", ylab = if (w == 1) "Trait variance" else "Heritability (VA / VY)",
                   main = if (w == 1) "Variance by age" else "Heritability by age", ...)
    graphics::abline(v = model$age$ref, col = "grey80", lty = 3)
    for (s in seq_along(res)) for (j in seq_along(tr))
      graphics::lines(ages, res[[s]][, idx[j]], col = cols[(j - 1) %% 3 + 1], lty = s, lwd = 2)
    if (w == 1) graphics::legend("topright", c(tr, if (length(res) > 1) c("males", "females")),
                                 col = c(cols[(seq_along(tr) - 1) %% 3 + 1], if (length(res) > 1) c("grey40", "grey40")),
                                 lty = c(rep(1, length(tr)), if (length(res) > 1) 1:2), lwd = 2, bty = "n", cex = 0.85)
  }
}

# Spousal correlations of the mating phenotypes: target and achieved.
.plot_mating <- function(gs, ...) {
  if (is.null(gs)) { message("No generation_summary.csv found."); return(invisible(NULL)) }
  a <- gs[gs$statistic == "mate_cor_mating_phenotype", ]; t <- gs[gs$statistic == "mate_cor_target", ]
  if (!nrow(a)) { message("No mating statistics found."); return(invisible(NULL)) }
  a$pair <- paste(a$var1, a$var2); t$pair <- paste(t$var1, t$var2)
  am <- stats::aggregate(value ~ generation + pair, a, mean); tm <- stats::aggregate(value ~ generation + pair, t, mean)
  pairs <- unique(am$pair); cols <- grDevices::hcl.colors(max(length(pairs), 2), "Dark 3")[seq_along(pairs)]
  graphics::plot(range(am$generation), range(c(am$value, tm$value, 0)), type = "n", xlab = "Generation",
                 ylab = "Spouse correlation (mating phenotypes)", main = "Assortative mating: target (lines) and achieved (points)", ...)
  for (i in seq_along(pairs)) {
    x <- tm[tm$pair == pairs[i], ]; graphics::lines(x$generation, x$value, col = cols[i], lwd = 2)
    y <- am[am$pair == pairs[i], ]; graphics::points(y$generation, y$value, col = cols[i], pch = 16)
  }
  lab <- sub("^male_(.*) female_(.*)$", "husband's \\1 with wife's \\2", pairs)
  graphics::legend("bottomright", lab, col = cols, lwd = 2, pch = 16, bty = "n", cex = 0.8)
}
