test_that("every preset reads without problems and use_preset copies it", {
  pr <- list_presets()
  expect_gte(nrow(pr), 22)
  expect_true(all(c("trio_quad", "trio_quad_avuncular", "etfd_age", "sex_limitation", "age_moderation") %in% pr$name))
  for (n in pr$name) {
    sp <- read_spec(system.file("presets", paste0(n, ".yml"), package = "nanunanu"))
    expect_length(attr(sp, "warnings"), 0)
    expect_true(nzchar(sp$title) && nzchar(sp$description))
  }
  f <- file.path(tempdir(), "p_trio.yml")
  expect_message(use_preset("trio_quad", f, overwrite = TRUE), "Trios and quads")
  expect_true(file.exists(f))
  expect_error(use_preset("trio_quadd", f), "Did you mean 'trio_quad'")
  # what some presets promise, from the expected trajectory
  tr <- function(n) expected_trajectory(system.file("presets", paste0(n, ".yml"), package = "nanunanu"))
  x <- tr("cross_trait_am"); st <- x$st; S <- x$sigs[[length(x$sigs)]]
  A <- function(S) { L <- st$L_m; Sc <- L %*% S %*% t(L); i <- c(st$cidx("Apgs"), st$cidx("Alat")); Sc[i, i] }
  expect_equal(stats::cov2cor(A(x$sigs[[1]])[c(1, 3), c(1, 3)] + A(x$sigs[[1]])[c(2, 4), c(2, 4)])[1, 2], 0, tolerance = 1e-8)
  s <- x$summary; expect_gt(s$VA[s$generation == max(s$generation)][1], s$VA[s$generation == 0][1])
  b <- tr("classical_baseline")$summary
  expect_equal(range(b$VY), c(1, 1), tolerance = 1e-10)
})

test_that("plots draw without errors", {
  dir <- file.path(tempdir(), "etfd_test_plot")
  f <- write_spec(c("traits: [a]", "n_families: 500", "seed: 9", "variance: {A_pgs: [0.3], A_latent: [0.2]}",
                    "mating: {r: 0.3}", "vt: {f: 0.1}", "age: {correlation_young: {A: [0.7]}}",
                    "population: {size: 5000, generations: 3}", "genetics: {n_cv_pgs: 50, n_cv_latent: 50}",
                    "gwas: {n_heldout: 300}", sprintf("output: {directory: '%s', overwrite: true}", dir)))
  sim <- simulate(f, quiet = TRUE, nsim = 3)
  png(tf <- tempfile(fileext = ".png"))
  on.exit(grDevices::dev.off())
  for (ty in c("trajectory", "relatives", "pgs_truth", "age", "mating")) expect_silent(plot(sim, type = ty))
  expect_silent(plot(load_sim(dir), type = "trajectory"))
  expect_output(p <- preview(f, plot = TRUE), "Projected trajectory")
})
