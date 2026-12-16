test_that("dominance and AA epistasis: expected covariances follow the classical coefficients", {
  f <- write_spec(c("traits: [a]", "variance: {A_pgs: [0.2], A_latent: [0.2], D: [0.16], AA: [0.12]}"))
  e <- expected_relatives(f); e <- setNames(e$expected_cov, e$relationship)
  VA <- 0.4; VD <- 0.16; VAA <- 0.12
  expect_equal(unname(e["MZ twins"]), VA + VD + VAA, tolerance = 1e-10)
  expect_equal(unname(e["siblings"]), VA / 2 + VD / 4 + VAA / 4, tolerance = 1e-10)
  expect_equal(unname(e["father-child"]), VA / 2 + VAA / 4, tolerance = 1e-10)
  expect_equal(unname(e["paternal grandfather-grandchild"]), VA / 4 + VAA / 16, tolerance = 1e-10)
  expect_equal(unname(e["cousins via paternal uncle"]), VA / 8 + VAA / 64, tolerance = 1e-10)
  expect_equal(unname(e["children of MZ twins"]), VA / 4 + VAA / 16, tolerance = 1e-10)
  expect_equal(unname(e["spouses (parents)"]), 0, tolerance = 1e-12)
})

test_that("dominance and AA values come from the genotypes, with the requested variances", {
  dir <- file.path(tempdir(), "etfd_test_dom")
  f <- write_spec(c("traits: [a]", "design: etfd", "n_families: 400", "seed: 6",
                    "variance: {A_pgs: [0.2], A_latent: [0.2], D: [0.15], AA: [0.15]}",
                    "population: {size: 8000, generations: 3}", "genetics: {n_cv_pgs: 200, n_cv_latent: 200}",
                    "gwas: {n_heldout: 1000}", sprintf("output: {directory: '%s', overwrite: true}", dir)))
  simulate(f, quiet = TRUE)
  d <- data.table::fread(file.path(dir, "data.csv"))
  expect_equal(var(d[generation == 0]$D_a), 0.15, tolerance = 0.08)
  expect_equal(var(d[generation == 0]$AA_a), 0.15, tolerance = 0.08)
  mz <- d[zygosity == "MZ"]; a <- mz[ID < Cotwin_ID]; b <- mz[match(a$Cotwin_ID, mz$ID)]
  expect_equal(a$D_a, b$D_a); expect_equal(a$AA_a, b$AA_a)        # MZ twins share their genome
  p <- data.table::fread(file.path(dir, "pihat.csv"))
  expect_true("pihat_AA" %in% names(p))
  expect_equal(mean(p[relationship == "full siblings (incl. DZ twins)"]$pihat_AA), 0.25, tolerance = 0.02)
  expect_equal(mean(p[relationship == "parent-offspring"]$pihat_AA), 0.25, tolerance = 1e-8)
})
