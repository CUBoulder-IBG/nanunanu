pgs_spec <- function(dir) {
  write_spec(c("traits: [a, b]", "n_families: 1500", "seed: 5",
               "variance: {A_pgs: [0.2, 0.15], A_latent: [0.3, 0.3]}",
               "correlation: {A: 0.5}",
               "mating: {r: [[0.3, 0.1], [0.1, 0.25]]}",
               "vt: {f: [[0.1, 0.05], [0.05, 0.1]]}",
               "population: {size: 6000, generations: 5}",
               "genetics: {n_cv_pgs: 200, n_cv_latent: 200}",
               "gwas: {n_heldout: 3000}",
               sprintf("output: {directory: '%s', overwrite: true}", dir)))
}

test_that("simulate() adds the specified PGS and its true parameters, matching the recursion", {
  dir <- file.path(tempdir(), "etfd_test_truth")
  sim <- simulate(pgs_spec(dir), quiet = TRUE)
  d <- data.table::fread(file.path(dir, "data.csv"))
  expect_true(all(c("dPGS_a", "PGS_Tp_b", "PGS_NTm_a") %in% names(d)))
  expect_false(file.exists(file.path(dir, "sempgs_parameters.csv")))
  tr <- data.table::fread(file.path(dir, "pgs_truth.csv"))
  m <- attr(sim$spec, "model")
  expect_equal(tr[parameter == "delta" & row == col, expected], m$delta, tolerance = 1e-8)
  expect_equal(tr[parameter == "a" & row == col, expected], m$a, tolerance = 1e-8)
  # expected values equal those of the plain (non-augmented) recursion
  Pe <- sempgs_params(nanunanu:::.expected_obs_cov(expected_trajectory(sim$spec)), m$traits)
  pe <- nanunanu:::.params_long(Pe, "expected")
  mm <- merge(as.data.frame(tr), pe, by = c("parameter", "row", "col"))
  expect_gt(nrow(mm), 50)
  expect_lt(max(abs(mm$expected - mm$value)), 1e-8)
  # assumption checks hold for the specified PGS
  expect_lt(max(abs(tr[grepl("^check_", parameter) & row != col, expected])), 1e-8)
  # make_pgs() with the default weights rebuilds the same PGS
  p <- make_pgs(sim, write = FALSE)
  expect_identical(p$info$weights, "specified")
  expect_equal(p$truth$expected, tr$expected, tolerance = 1e-10)
  expect_equal(p$scores$dPGS_specified_a, d$dPGS_a[match(p$scores$ID, d$ID)], tolerance = 1e-6)
})

test_that("noisy PGS: truth is defined relative to the PGS and checks flag pleiotropy", {
  dir <- file.path(tempdir(), "etfd_test_truth")
  if (!file.exists(file.path(dir, "haplotypes.rds"))) simulate(pgs_spec(dir), quiet = TRUE)
  p <- make_pgs(dir, weights = "direct", r2 = c(0.06, 0.05), seed = 2, write = FALSE)
  m <- attr(read_spec(file.path(dir, "resolved_spec.yml")), "model")
  expect_true(all(p$info$delta < m$delta))                 # noisy PGS captures less
  expect_true(all(p$info$a > m$a))
  # total direct additive variance is preserved: delta^2 * 2k + a^2 * 2j = A_pgs + A_latent
  tot <- p$info$delta^2 * 2 * diag(p$info$k) + p$info$a^2 * 2 * diag(p$info$j)
  expect_equal(unname(tot), m$delta^2 + m$a^2, tolerance = 1e-8)
  # j = k convention
  expect_equal(unname(diag(p$info$j)), unname(diag(p$info$k)), tolerance = 1e-8)
  # with rg = 0.5 and independent noise, the cross-trait checks are not zero
  expect_gt(max(abs(p$info$diagnostics$value)), 0.02)
  # expected and realized-in-sample agree up to sampling error
  tt <- p$truth[p$truth$parameter %in% c("w", "thetaNT", "Omega", "hapvar_pgs", "gt"), ]
  expect_lt(max(abs(tt$expected - tt$realized_sample)), 0.07)   # small population: realized values drift
})

test_that("every parameter in the output tables is explained in words", {
  dir <- file.path(tempdir(), "etfd_test_truth")
  if (!file.exists(file.path(dir, "haplotypes.rds"))) simulate(pgs_spec(dir), quiet = TRUE)
  pr <- data.table::fread(file.path(dir, "pgs_truth.csv"))
  expect_true(all(nzchar(pr$description)))
  p <- make_pgs(dir, write = FALSE)
  expect_true(all(nzchar(p$truth$description)))
})
