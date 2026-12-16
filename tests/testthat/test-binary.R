test_that("tetrachoric correlation recovers the liability correlation", {
  set.seed(1)
  n <- 20000; z1 <- rnorm(n); z2 <- 0.6 * z1 + sqrt(1 - 0.6^2) * rnorm(n)
  expect_equal(nanunanu:::.tetrachoric(as.integer(z1 > 1), as.integer(z2 > 0.5)), 0.6, tolerance = 0.05)
  expect_equal(nanunanu:::.pbvn_upper(0, 0, 0.5), 1 / 4 + asin(0.5) / (2 * pi), tolerance = 1e-8)
})

test_that("binary traits: threshold on the liability, requested prevalence, GWAS of the 0/1 outcome", {
  dir <- file.path(tempdir(), "etfd_test_binary")
  f <- write_spec(c("traits: [a, b]", "design: nuclear", "n_families: 3000", "seed: 8",
                    "variance: {A_pgs: [0.2, 0.2], A_latent: [0.3, 0.2]}", "binary: {prevalence: [0.2, 0]}",
                    "mating: {r: [[0.25, 0.0], [0.0, 0.25]]}", "population: {size: 20000, generations: 5}",
                    "genetics: {n_cv_pgs: 100, n_cv_latent: 100}", "gwas: {n_heldout: 3000}",
                    sprintf("output: {directory: '%s', overwrite: true}", dir)))
  sim <- simulate(f, quiet = TRUE)
  d <- data.table::fread(file.path(dir, "data.csv"))
  expect_true("B_a" %in% names(d)); expect_false("B_b" %in% names(d))
  expect_identical(match("B_a", names(d)), match("Y_a", names(d)) + 1L)
  th <- as.numeric(sub(".*threshold ([0-9.-]+) on.*", "\\1", grep("binary trait a", readLines(file.path(dir, "log.txt")), value = TRUE)))
  expect_equal(d$B_a, as.integer(d$Y_a > th))
  expect_equal(mean(d[role == "index"]$B_a), 0.2, tolerance = 0.03)
  # genetic values are centred at base allele frequencies
  expect_lt(abs(mean(d$Apgs_a)), 0.1)
  g <- data.table::fread(file.path(dir, "gwas_sumstats.csv"))
  # effects of the binary trait are on the 0/1 scale: much smaller than on the liability
  expect_lt(stats::sd(g[trait == "a"]$beta), 0.6 * stats::sd(g[trait == "b"]$beta))
  rc <- data.table::fread(file.path(dir, "relatives_cov.csv"))
  expect_true(all(c("expected_cor", "realized_cor", "realized_tetrachoric") %in% names(rc)))
  sib <- rc[relationship == "siblings" & trait1 == "a" & trait2 == "a"]
  expect_equal(sib$realized_tetrachoric, sib$expected_cor, tolerance = 0.08)
})
