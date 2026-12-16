age_theta <- function(t, ref = 40, young = 10, half = 15, r = 1) {
  tau <- half / log(2); u <- function(x) 1 - exp(-x / tau)
  acos(r) / (u(ref) - u(young)) * (u(t) - u(ref))
}
age_m <- function(t, ratio, ref = 40, young = 10, half = 15) {
  tau <- half / log(2); u <- function(x) 1 - exp(-x / tau)
  1 + (ratio - 1) * (u(ref) - u(t)) / (u(ref) - u(young))
}

test_that("age moderation: relatives' expected covariances match closed forms (random mating, no VT)", {
  f <- write_spec(c("traits: [t]", "design: etfd", "variance: {A_latent: [0.4], S: [0.1]}",
                    "age: {correlation_young: {A: [0.6], S: [0.8]}, variance_ratio_young: {A_latent: [0.5]}}",
                    "population: {generations: 3}"))
  ex <- expected_relatives(f, ages = c("-1" = 70, "0" = 12, "1" = 2))
  g <- function(rel) ex$expected_cov[ex$relationship == rel & ex$sex1 == "any"]
  th <- function(t, r) age_theta(t, r = r)
  sa <- function(t) sqrt(0.4 * age_m(t, 0.5))
  # parent at 70, child at 12: half the additive covariance at the two ages
  expect_equal(g("father-child"), 0.5 * sa(70) * sa(12) * cos(th(70, 0.6) - th(12, 0.6)), tolerance = 1e-10)
  # MZ twins (both 12): the whole additive and S variance at age 12
  expect_equal(g("MZ twins"), sa(12)^2 + 0.1 * 1, tolerance = 1e-10)
  # index children (both 2) with their grandparent-aged relatives: sibling of the index (12) and child (2)
  expect_equal(g("sibling-niece/nephew"), 0.25 * sa(12) * sa(2) * cos(th(12, 0.6) - th(2, 0.6)), tolerance = 1e-10)
  # the variance at the reference age is 1 in generation 0 (ages = 40 everywhere)
  ex40 <- expected_relatives(f, ages = 40)
  expect_equal(ex40$expected_cov[ex40$relationship == "father-child"], 0.5 * 0.4, tolerance = 1e-10)
  # no age moderation: ages do not matter
  f0 <- write_spec(c("traits: [t]", "design: etfd", "variance: {A_latent: [0.4]}", "population: {generations: 3}"))
  expect_equal(expected_relatives(f0, ages = 10)$expected_cov, expected_relatives(f0)$expected_cov)
})

test_that("age moderation: mating and parenting phenotypes at their own ages", {
  # only E rotates: spouses chosen at 28 and 26 resemble each other less at 40
  f <- write_spec(c("traits: [t]", "design: etfd", "mating: {r: 0.3}",
                    "age: {correlation_young: {E: [0.5]}}", "population: {generations: 2}"))
  m <- attr(read_spec(f), "model")
  expect_true(m$agefx)
  ex <- expected_relatives(f, ages = 40)
  cr <- ex$expected_cor[ex$relationship == "spouses (parents)"]
  # (the trait is all E): correlation of Y at 40 with the mating phenotype at the marriage age
  rr <- function(t) cos(age_theta(40, r = 0.5) - age_theta(t, r = 0.5))
  expect_equal(cr, 0.3 * rr(28) * rr(26), tolerance = 1e-8)
})

test_that("age moderation in a simulation: data at each person's age, population at the reference age", {
  dir <- file.path(tempdir(), "etfd_test_age")
  f <- write_spec(c("traits: [a]", "design: etfd", "n_families: 1500", "seed: 3",
                    "variance: {A_pgs: [0.3], A_latent: [0.2], S: [0.1]}",
                    "age: {correlation_young: {A: [0.7], E: [0.6]}, variance_ratio_young: {A_pgs: [0.5], F: [2]}}",
                    "vt: {f: 0.15}", "mating: {r: 0.2}",
                    "population: {size: 15000, generations: 4}",
                    "genetics: {n_cv_pgs: 200, n_cv_latent: 200}", "gwas: {n_heldout: 1000}",
                    sprintf("output: {directory: '%s', overwrite: true, pihat: false}", dir)))
  sim <- simulate(f, quiet = TRUE)
  d <- data.table::fread(file.path(dir, "data.csv"))
  expect_false(any(grepl("^\\.a2", names(d))))
  m <- attr(read_spec(f), "model")
  comp <- intersect(paste0(m$types, "_a"), names(d))
  expect_equal(d$Y_a, rowSums(d[, ..comp]), tolerance = 1e-8)
  # the PGS part of A is smaller in the young index children than at the reference age
  kids <- d[role == "index_child"]; idx <- d[role == "index"]
  expect_lt(stats::var(kids$Apgs_a), 0.8 * stats::var(idx$Apgs_a))
  rc <- data.table::fread(file.path(dir, "relatives_cov.csv"))
  for (rel in c("MZ twins", "father-child", "siblings (index children)")) {
    x <- rc[relationship == rel]
    expect_equal(x$realized_cov, x$expected_cov, tolerance = 0.12)
  }
})
