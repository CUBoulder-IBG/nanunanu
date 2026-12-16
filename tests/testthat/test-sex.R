test_that("sex differences: relatives' expected covariances match closed forms (random mating, no VT)", {
  f <- write_spec(c("traits: [t]", "design: etfd", "variance: {A_latent: [0.4], S: [0.1], TW: [0.05]}",
                    "sex: {variance_female: {A_latent: [0.2], S: [0.2]}, correlation_mf: {A_latent: [0.5], S: [0.6], TW: [0.7]}}",
                    "population: {generations: 3}"))
  ex <- expected_relatives(f)
  g <- function(rel, s1, s2) ex$expected_cov[ex$relationship == rel & ex$sex1 == s1 & ex$sex2 == s2]
  am <- sqrt(0.4); af <- sqrt(0.2); sm <- sqrt(0.1); sf <- sqrt(0.2); tw <- 0.05
  expect_equal(g("variance (generation 0)", "male", "male"), 1, tolerance = 1e-10)
  expect_equal(g("variance (generation 0)", "female", "female"), 1, tolerance = 1e-10)
  expect_equal(g("DZ twins", "male", "male"), 0.5 * 0.4 + 0.1 + tw, tolerance = 1e-10)
  expect_equal(g("DZ twins", "male", "female"), 0.5 * am * af * 0.5 + sm * sf * 0.6 + tw * 0.7, tolerance = 1e-10)
  expect_equal(g("DZ twins", "female", "female"), 0.5 * 0.2 + 0.2 + tw, tolerance = 1e-10)
  expect_equal(g("MZ twins", "female", "female"), 0.2 + 0.2 + tw, tolerance = 1e-10)
  expect_equal(g("siblings", "male", "female"), 0.5 * am * af * 0.5 + sm * sf * 0.6, tolerance = 1e-10)
  expect_equal(g("father-child", "male", "female"), 0.5 * am * af * 0.5, tolerance = 1e-10)
  expect_equal(g("mother-child", "female", "female"), 0.5 * 0.2, tolerance = 1e-10)
  expect_equal(g("adoptive siblings", "male", "female"), sm * sf * 0.6, tolerance = 1e-10)
  # the pooled row averages the four sex combinations
  expect_equal(g("DZ twins", "any", "any"),
               (g("DZ twins", "male", "male") + 2 * g("DZ twins", "male", "female") + g("DZ twins", "female", "female")) / 4,
               tolerance = 1e-10)
  # no sex differences: only pooled rows
  f0 <- write_spec(c("traits: [t]", "design: etfd", "variance: {A_latent: [0.4]}", "population: {generations: 3}"))
  ex0 <- expected_relatives(f0)
  expect_true(all(ex0$sex1 == "any"))
})

test_that("sex differences: vertical transmission to daughters and the copath with sex-specific variances", {
  f <- write_spec(c("traits: [t]", "variance: {A_pgs: [0.3]}", "sex: {variance_female: {A_pgs: [0.1]}}",
                    "mating: {r: 0.3}", "vt: {f_paternal: 0.2, f_maternal: 0.1, daughters: {f_paternal: 0.05, f_maternal: 0.3}}",
                    "population: {generations: 2}"))
  sp <- read_spec(f); m <- attr(sp, "model")
  expect_true(m$fsex && m$sexfx)
  # generation 0: F of sons and daughters from both parents' phenotypes
  # (variance 1 in each sex): VF_son = 0.2^2 + 0.1^2, VF_daughter = 0.05^2 + 0.3^2
  expect_equal(unname(diag(m$VF0)), c(0.2^2 + 0.1^2, 0.05^2 + 0.3^2), tolerance = 1e-10)
  expect_equal(m$VF0[1, 2], 0.2 * 0.05 + 0.1 * 0.3, tolerance = 1e-10)
  tr <- expected_trajectory(f)
  # first mating: spouses' phenotypic correlation 0.3; daughters' F covaries
  # with the father's trait through the daughters' paths
  ex <- expected_relatives(f)
  fd <- ex[ex$relationship == "father-child" & ex$sex2 == "female", ]
  expect_true(nrow(fd) == 1)
  sp2 <- ex[ex$relationship == "spouses (parents)" & ex$sex1 == "any", ]
  expect_equal(sp2$expected_cor, 0.3, tolerance = 1e-10)
})

test_that("sex differences in a simulation: means, variances by sex and prevalence", {
  dir <- file.path(tempdir(), "etfd_test_sex")
  f <- write_spec(c("traits: [a, b]", "design: nuclear", "n_families: 4000", "seed: 11",
                    "variance: {A_pgs: [0.3, 0.2], A_latent: [0.2, 0.2], S: [0.1, 0.1]}",
                    "sex: {mean_difference: [0.6, 0], variance_female: {A_pgs: [0.1, 0.2]}, correlation_mf: {A_latent: [0.3, 1], S: [0.5, 1]}}",
                    "binary: {prevalence: [0.2, 0]}", "vt: {f: [[0.1, 0], [0, 0.1]], daughters: {f: [[0.2, 0], [0, 0.2]]}}",
                    "population: {size: 20000, generations: 4}",
                    "genetics: {n_cv_pgs: 200, n_cv_latent: 200}", "gwas: {n_heldout: 2000}",
                    sprintf("output: {directory: '%s', overwrite: true}", dir)))
  sim <- simulate(f, quiet = TRUE)
  d <- data.table::fread(file.path(dir, "data.csv"))
  k <- d[role == "index"]
  expect_lt(abs(mean(k[male == 1]$Y_a) - mean(k[male == 0]$Y_a) - 0.6), 0.08)
  expect_lt(abs(mean(k$B_a) - 0.2), 0.03)
  expect_gt(mean(k[male == 1]$B_a), mean(k[male == 0]$B_a) + 0.1)
  # the PGS part differs by sex in size: var(Apgs) 0.3 vs 0.1 (before AM)
  expect_gt(stats::var(k[male == 1]$Apgs_a) / stats::var(k[male == 0]$Apgs_a), 2)
  # Y is the sum of the components plus the sex main effect
  comp <- grep("_a$", names(d), value = TRUE)
  comp <- comp[sub("_a$", "", comp) %in% attr(read_spec(f), "model")$types]
  expect_equal(d$Y_a, rowSums(d[, ..comp]) + ifelse(d$male == 1, 0.3, -0.3), tolerance = 1e-8)
  rc <- data.table::fread(file.path(dir, "relatives_cov.csv"))
  expect_true(all(c("sex1", "sex2") %in% names(rc)))
  s <- rc[relationship == "siblings" & sex1 == "male" & sex2 == "female" & trait1 == "a" & trait2 == "a"]
  expect_equal(s$realized_cov, s$expected_cov, tolerance = 0.06)
  pt <- data.table::fread(file.path(dir, "pgs_truth.csv"))
  vy <- pt[parameter == "VY" & row == "a" & col == "a"]
  expect_equal(vy$realized_sample, vy$expected, tolerance = 0.08)
})
