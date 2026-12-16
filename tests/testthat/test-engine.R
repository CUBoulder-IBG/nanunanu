small_spec <- function(dir, extra = character(0)) {
  write_spec(c("traits: [a, b]", "n_families: 300", "seed: 11",
               "variance: {A_pgs: [0.2, 0.1], A_latent: [0.3, 0.3]}",
               "correlation: {A: 0.2}",
               "mating: {r: [[0.3, 0.1], [0.05, 0.2]]}",
               "vt: {f: [[0.1, 0.0], [0.05, 0.1]]}",
               "population: {size: 2000, generations: 4}",
               "genetics: {n_cv_pgs: 50, n_cv_latent: 50}",
               "gwas: {n_heldout: 500}",
               sprintf("output: {directory: '%s', overwrite: true}", dir), extra))
}

test_that("meiosis transmits one parental allele at every locus", {
  set.seed(1)
  H1 <- matrix(as.raw(rbinom(200, 1, .5)), 10); H2 <- matrix(as.raw(rbinom(200, 1, .5)), 10)
  par <- sample.int(10, 50, replace = TRUE)
  P1 <- ETFD.PGS:::pack_haps_cpp(H1); P2 <- ETFD.PGS:::pack_haps_cpp(H2)
  expect_identical(ETFD.PGS:::unpack_haps_cpp(P1, 20L), H1)
  C <- ETFD.PGS:::unpack_haps_cpp(ETFD.PGS:::meiosis_free_cpp(P1, P2, par), 20L)
  ok <- (C == H1[par, ]) | (C == H2[par, ])
  expect_true(all(ok))
  # each locus comes from haplotype 1 about half the time
  differ <- H1[par, ] != H2[par, ]
  expect_equal(mean(C[differ] == H1[par, ][differ]), 0.5, tolerance = 0.1)
  # packed scores and dosages equal the unpacked ones
  W <- matrix(rnorm(40), 20)
  expect_equal(ETFD.PGS:::score_haps_cpp(P1, W), matrix(as.integer(H1), 10) %*% W)
  expect_equal(ETFD.PGS:::dosage_cpp(P1, P2, 1:10, 1:20), matrix(as.integer(H1) + as.integer(H2), 10))
})

test_that("a small simulation runs end to end and is internally consistent", {
  dir <- file.path(tempdir(), "etfd_test1")
  sim <- simulate(small_spec(dir), quiet = TRUE)
  r <- sim$replicates[[1]]
  d <- data.table::fread(r$files$data)
  expect_equal(length(unique(d$Famid)), 300)
  expect_true(all(c("Y_a", "Y_b", "Apgs_a", "Alat_b", "F_a", "E_b", "MP_a", "PP_b") %in% names(d)))
  # components add up to the phenotype
  expect_equal(d$Y_a, d$Apgs_a + d$Alat_a + d$F_a + d$E_a, tolerance = 1e-10)
  gs <- data.table::fread(r$files$generation_summary)
  # exact population size every generation (before the final enlargement)
  N <- gs[statistic == "N"]$value
  expect_equal(N[1], 2000)                       # generation 0 at the requested size
  expect_equal(length(unique(N[2:4])), 1)        # generations G-3..G-1 enlarged together
  # realized cross-mate correlations hit the target
  re <- gs[statistic == "mate_cor_mating_phenotype"]; tg <- gs[statistic == "mate_cor_target"]
  expect_lt(max(abs(re$value - tg$value)), 0.002)
  expect_equal(sum(gs[statistic == "related_remaining"]$value), 0)
  # spouses are never siblings
  par <- d[role != "index"]
  fa <- par[role == "father"]; mo <- par[role == "mother"][match(fa$Spouse_ID, par[role == "mother"]$ID)]
  expect_false(any(fa$Father_ID == mo$Father_ID))
})

test_that("make_pgs hits the target R2 and the haplotypic scores add up", {
  dir <- file.path(tempdir(), "etfd_test1")
  if (!file.exists(file.path(dir, "haplotypes.rds"))) simulate(small_spec(dir), quiet = TRUE)
  p <- make_pgs(dir, weights = "population", r2 = c(0.03, 0.02), seed = 3)
  d <- merge(data.table::fread(file.path(dir, "data.csv")), p$scores, by = "ID")
  kids <- d[role == "index"]
  expect_equal(cor(kids$dPGS_pop_a, kids$Y_a)^2, 0.03, tolerance = 1e-6)
  expect_equal(kids$dPGS_pop_b, kids$PGS_Tp_pop_b + kids$PGS_Tm_pop_b, tolerance = 1e-10)
  # father's genotype score = his transmitted + non-transmitted haplotypic scores
  fa <- d[match(kids$Father_ID, d$ID)]
  expect_equal(fa$dPGS_pop_a, kids$PGS_Tp_pop_a + kids$PGS_NTp_pop_a, tolerance = 1e-10)
  pt <- make_pgs(dir, weights = "specified", write = FALSE)
  expect_equal(unname(diag(pt$info$k)), c(0.5, 0.5), tolerance = 1e-10)
  expect_error(make_pgs(dir, weights = "direct", r2 = c(0.99, 0.5)), "higher than these weights can reach")
})

test_that("the output directory is protected unless overwrite is set", {
  dir <- file.path(tempdir(), "etfd_test2")
  dir.create(dir, showWarnings = FALSE); writeLines("x", file.path(dir, "keep.txt"))
  f <- write_spec(c("traits: [a]", "variance: {A_pgs: [0.2]}", "population: {size: 500, generations: 2}",
                    "n_families: 50", "gwas: {n_heldout: 100}", sprintf("output: {directory: '%s'}", dir)))
  expect_error(simulate(f, quiet = TRUE), "already exists and is not empty")
  expect_error(simulate(f, quiet = TRUE, overwirte = TRUE), "Unknown argument")
  sim <- simulate(f, quiet = TRUE, overwrite = TRUE)
  expect_true(file.exists(file.path(dir, "data.csv")))
})

test_that("stratification: unadjusted GWAS errors track allele-frequency differences", {
  dir <- file.path(tempdir(), "etfd_test3")
  f <- write_spec(c("traits: [a]", "n_families: 300", "seed: 5",
                    "variance: {A_pgs: [0.2], A_latent: [0.2]}",
                    "population: {size: 4000, generations: 3}",
                    "genetics: {n_cv_pgs: 200, n_cv_latent: 50}",
                    "stratification: {enabled: true, fst: 0.1, env_difference: [1.0]}",
                    "gwas: {n_heldout: 2000}", sprintf("output: {directory: '%s', overwrite: true}", dir)))
  sim <- simulate(f, quiet = TRUE)
  gw <- data.table::fread(file.path(dir, "gwas_sumstats.csv"))
  ef <- data.table::fread(file.path(dir, "cv_effects.csv"))[set == "pgs"]
  fd <- ef$freq_pop1 - ef$freq_pop2
  expect_gt(cor(gw$beta - ef$alpha_a * sqrt(0.2), fd), 0.3)
  expect_lt(abs(cor(gw$beta_adj - ef$alpha_a * sqrt(0.2), fd)), 0.2)
})
