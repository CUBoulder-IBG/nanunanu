# Monte Carlo check: realized SEM-PGS quantities across replicates vs. the
# analytic expectations. Usage: Rscript mc_check.R spec.yml nreps
library(ETFD.PGS)
args <- commandArgs(TRUE)
spec_file <- args[1]; nrep <- as.integer(args[2] %||% 30)
`%||%` <- function(a, b) if (is.null(a) || is.na(a)) b else a
out <- tempfile("mc_")
sim <- simulate(spec_file, nsim = nrep, seed = 2026,
                override = list(output = list(directory = out, overwrite = TRUE, save_haplotypes = FALSE),
                                replicates = list(cores = 2)), quiet = TRUE)
P <- do.call(rbind, lapply(seq_along(sim$replicates), function(r) {
  p <- sim$replicates[[r]]$parameters; p$rep <- r; p[!is.na(p$value_realized), ]
}))
key <- paste(P$parameter, P$row, P$col)
agg <- do.call(rbind, lapply(split(P, key), function(d) data.frame(
  parameter = d$parameter[1], row = d$row[1], col = d$col[1],
  expected = d$value_expected[1], realized_mean = mean(d$value_realized),
  se = sd(d$value_realized) / sqrt(nrow(d)))))
agg$z <- (agg$realized_mean - agg$expected) / agg$se
agg$rel_diff_pct <- 100 * (agg$realized_mean - agg$expected) / pmax(abs(agg$expected), 1e-3)
agg <- agg[order(agg$parameter, agg$row, agg$col), ]
rownames(agg) <- NULL
print(agg, digits = 3)
cat(sprintf("\n%d quantities; |z| > 3: %d; mean z = %.2f; mean |rel diff| = %.2f%%; elapsed %.0f s\n",
            nrow(agg), sum(abs(agg$z) > 3, na.rm = TRUE), mean(agg$z, na.rm = TRUE),
            mean(abs(agg$rel_diff_pct)), sim$elapsed))
