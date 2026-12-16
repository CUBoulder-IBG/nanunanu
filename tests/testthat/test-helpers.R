test_that("index_sibship and design_relatives groups: trio/quad families and parents' sibships", {
  dir <- file.path(tempdir(), "etfd_test_groups")
  f <- write_spec(c("traits: [a]", "design: efd", "design_relatives: [aunts_uncles, cousins]",
                    "index_sibship: {min: 1, max: 2}", "ages: {index_generation: {mean: 16, sd: 3}}",
                    "n_families: 300", "seed: 21", "variance: {A_pgs: [0.3], A_latent: [0.2]}",
                    "population: {size: 12000, generations: 4}", "genetics: {n_cv_pgs: 100, n_cv_latent: 100}",
                    "gwas: {n_heldout: 500}", sprintf("output: {directory: '%s', overwrite: true, generations_back: 2}", dir)))
  sim <- simulate(f, quiet = TRUE)
  d <- data.table::fread(file.path(dir, "data.csv"))
  expect_setequal(unique(d$role), c("father", "mother", "index", "aunt_uncle", "aunt_uncle_spouse", "cousin"))
  ns <- table(d[role == "index"]$Famid)
  expect_true(all(ns %in% 1:2) && any(ns == 1) && any(ns == 2))
  # avuncular and cousin pairs are traced through the unsampled grandparents
  ph <- data.table::fread(file.path(dir, "pihat.csv"))
  expect_true(all(c("avuncular (aunt/uncle-niece/nephew)", "first cousins") %in% ph$relationship))
  expect_equal(mean(ph[relationship == "first cousins"]$pihat), 0.125, tolerance = 0.05)
  # build_pedigree: grandparents are added from the generation files
  ped <- suppressMessages(build_pedigree(sim, overlap = "drop"))
  expect_true(all(c("relative", "married_in") %in% ped$role))
  expect_true(any(ped$generation == -2))
  k <- paste(ped$Pedid, ped$ID)
  expect_false(any(duplicated(k)))
  expect_true(all(ped$Father_ID == 0 | paste(ped$Pedid, ped$Father_ID) %in% k))
  # add_pgs (long and wide) and add_pihat (wide)
  pg <- make_pgs(sim, weights = "direct", r2 = 0.05, label = "n5", write = FALSE)
  L <- add_pgs(sim, pg)
  expect_true("dPGS_n5_a" %in% names(L) && !anyNA(L$dPGS_n5_a))
  w <- suppressMessages(to_wide(sim))
  w2 <- add_pgs(w, pg)
  expect_equal(w2$index1_dPGS_n5_a, pg$scores$dPGS_n5_a[match(w$index1_ID, pg$scores$ID)])
  w3 <- add_pihat(w, sim, what = c("pihat", "expected"))
  expect_true(all(c("pihat__index1__father", "expected__index1__aunt_uncle_paternal1") %in% names(w3)))
  expect_true(all(w3$expected__index1__aunt_uncle_paternal1 %in% c(0.25, NA)))
  # nuclear: at most 2 children per family
  f2 <- write_spec(c("traits: [a]", "index_sibship: {max: 2}", "n_families: 400", "seed: 2",
                     "variance: {A_pgs: [0.3]}", "population: {size: 8000, generations: 3}",
                     "genetics: {n_cv_pgs: 50, n_cv_latent: 50}", "gwas: {n_heldout: 300}",
                     sprintf("output: {directory: '%s', overwrite: true}", file.path(tempdir(), "etfd_test_nuc2"))))
  d2 <- data.table::fread(file.path(simulate(f2, quiet = TRUE)$directory, "data.csv"))
  expect_true(max(table(d2[role == "index"]$Famid)) <= 2)
  expect_error(read_spec(write_spec(c("traits: [a]", "design: etfd", "index_sibship: {max: 2}"))), "nuclear and efd")
  expect_error(read_spec(write_spec(c("traits: [a]", "design: efd", "design_relatives: [cousins]"))), "aunts_uncles")
})

test_that("check_sim pools replicates", {
  dir <- file.path(tempdir(), "etfd_test_check")
  f <- write_spec(c("traits: [a]", "n_families: 600", "seed: 5", "variance: {A_pgs: [0.3], A_latent: [0.2]}",
                    "mating: {r: 0.2}", "population: {size: 6000, generations: 3}",
                    "genetics: {n_cv_pgs: 100, n_cv_latent: 100}", "gwas: {n_heldout: 300}",
                    sprintf("output: {directory: '%s', overwrite: true}", dir)))
  sim <- simulate(f, quiet = TRUE, nsim = 4)
  ck <- check_sim(sim)
  expect_s3_class(ck, "nanunanu_check")
  expect_true(all(c("relatives_cov", "pgs_truth") %in% ck$source))
  expect_true(all(ck$n_reps == 4))
  expect_lt(stats::median(abs(ck$z), na.rm = TRUE), 2)
  expect_output(print(ck), "Largest deviations")
})
