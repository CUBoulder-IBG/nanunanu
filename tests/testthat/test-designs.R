test_that("expected relatives' covariances equal the Cascade model's algebra (Keller et al. 2009)", {
  h2 <- 0.5; S <- 0.1; TW <- 0.05; m <- 0.15; r <- 0.3
  f <- write_spec(c("traits: [z]", sprintf("variance: {A_pgs: [%f], A_latent: [%f], S: [%f], TW: [%f]}", h2 * .4, h2 * .6, S, TW),
                    sprintf("mating: {r: %f}", r), sprintf("vt: {f: %f}", m), "population: {generations: 80}"))
  mod <- attr(read_spec(f), "model")
  ex <- nanunanu:::.expected_relatives(mod)
  E <- setNames(ex$expected_cov, ex$relationship)
  a <- sqrt(h2); s2 <- S; t2 <- TW
  e2 <- 1 - h2 - s2 - t2 - mod$VF0[1, 1]
  q <- 1; w <- 0; x <- mod$VF0[1, 1]
  for (i in 1:5000) {
    sig2 <- a^2 * q + x + 2 * a * w + e2 + s2 + t2; tau2 <- sig2; mu <- r / sig2
    delta <- q * a + w; q <- 1 + delta^2 * mu
    w <- delta * m + delta * mu * tau2 * m; x <- 2 * m^2 * sig2 + 2 * m^2 * tau2 * mu * tau2
  }
  sig2 <- a^2 * q + x + 2 * a * w + e2 + s2 + t2; tau2 <- sig2; mu <- r / sig2; delta <- q * a + w
  Phi <- a^2 * q + x + 2 * a * w + t2 + s2; Om <- a^2 * (q - .5) + x + 2 * w * a + s2 + t2; Xi <- Om - t2
  theta <- a * (q - .5) + w
  xi <- .5 * a * (q + delta^2 * mu) + m * (delta + delta * tau2 * mu)
  lam <- .5 * a * (q - .5 + delta * mu * theta) + m * (theta + theta * mu * tau2)
  Del <- .5 * a * (delta + delta * mu * tau2) + m * (sig2 + tau2 * mu * tau2)
  Gam <- m * (Phi + tau2 * mu * Phi) + .5 * a * (delta + delta * mu * Phi)
  The <- m * (Om + tau2 * mu * Om) + .5 * a * (theta + delta * mu * Om)
  cas <- c("MZ twins" = Phi, "DZ twins" = Om, "siblings" = Xi, "spouses (index generation)" = tau2 * mu * tau2,
           "father-child (index generation)" = Del, "MZ co-twin-niece/nephew" = Gam, "DZ twin-niece/nephew" = The,
           "sibling-niece/nephew" = .5 * a * (theta + delta * mu * Xi) + m * (Xi + tau2 * mu * Xi),
           "children of MZ twins" = .5 * a * (xi + delta * mu * Gam) + m * (Gam + tau2 * mu * Gam),
           "children of DZ twins" = .5 * a * (lam + delta * mu * The) + m * (The + tau2 * mu * The),
           "grandparent-grandchild (index children)" = .25 * a * (delta + delta * mu * tau2 + 2 * delta * mu * Del) + m * (Del + tau2 * mu * Del),
           "spouse's sibling-index" = Xi * mu * tau2, "MZ co-twin-spouse of MZ twin" = Phi * mu * tau2,
           "spouse's father-index" = tau2 * mu * Del, "MZ twin's spouse-niece/nephew" = tau2 * mu * Gam,
           "variance (generation 0)" = sig2)
  expect_equal(unname(E[names(cas)]), unname(cas), tolerance = 1e-10)
})

ext_spec <- function(design, dir, relatives = "extended") {
  write_spec(c("traits: [a]", sprintf("design: %s", design), sprintf("design_relatives: %s", relatives), "n_families: 150", "seed: 4",
               "variance: {A_pgs: [0.2], A_latent: [0.3], S: [0.1], TW: [0.05], MZ: [0.05]}",
               "mating: {r: 0.3}", "vt: {f: 0.15}", "population: {size: 3000, generations: 4}",
               "genetics: {n_cv_pgs: 100, n_cv_latent: 100}", "gwas: {n_heldout: 1000}",
               sprintf("output: {directory: '%s', overwrite: true}", dir)))
}

test_that("ETFD: twins, roles, disjoint families, pihat and PGS behave as they should", {
  dir <- file.path(tempdir(), "etfd_test_etfd")
  sim <- simulate(ext_spec("etfd", dir), quiet = TRUE)
  d <- data.table::fread(file.path(dir, "data.csv"))
  expect_false(any(duplicated(d$ID)))                                   # each person in one family
  expect_true(all(c("index", "father", "mother", "grandfather", "aunt_uncle", "cousin", "index_spouse",
                    "index_child", "spouse_father", "spouse_sibling") %in% d$role))
  tw <- d[Cotwin_ID > 0]
  expect_equal(nrow(tw), 2 * 150)
  a <- tw[ID < Cotwin_ID]; b <- tw[match(a$Cotwin_ID, tw$ID)]
  mz <- a$zygosity == "MZ"
  expect_equal(a$dPGS_a[mz], b$dPGS_a[mz])                               # MZ twins share their genome
  expect_equal(a$TW_a, b$TW_a); expect_equal(a$MZ_a[mz], b$MZ_a[mz])
  expect_true(all(a$male[mz] == b$male[mz]))
  p <- data.table::fread(file.path(dir, "pihat.csv"))
  expect_true(all(abs(p[relationship == "MZ twins"]$pihat - 1) < 1e-12))
  expect_true(all(abs(p[relationship == "parent-offspring"]$pihat - 0.5) < 1e-12))
  expect_equal(mean(p[relationship == "full siblings (incl. DZ twins)"]$pihat), 0.5, tolerance = 0.02)
  expect_equal(mean(p[relationship == "first cousins"]$pihat), 0.125, tolerance = 0.02)
  # the specified PGS: father's dPGS = child's transmitted + non-transmitted paternal scores
  k <- d[role == "index"]; fa <- d[match(k$Father_ID, d$ID)]
  expect_equal(fa$dPGS_a, k$PGS_Tp_a + k$PGS_NTp_a, tolerance = 1e-10)
  rc <- data.table::fread(file.path(dir, "relatives_cov.csv"))
  expect_true(all(c("expected_cov", "realized_cov") %in% names(rc)))
  w <- suppressMessages(to_wide(sim))
  expect_equal(nrow(w), 150)
  expect_true(all(c("index1_Y_a", "index2_Y_a", "father_Y_a") %in% names(w)))
})

test_that("adoption: the adoptee is reared by the adoptive parents", {
  dir <- file.path(tempdir(), "etfd_test_adopt")
  sim <- simulate(ext_spec("adoption", dir), quiet = TRUE)
  d <- data.table::fread(file.path(dir, "data.csv"))
  ad <- d[adopted == 1]
  expect_equal(nrow(ad), 150)
  expect_true(all(ad$Rearing_Father_ID != ad$Father_ID))
  rf <- d[match(ad$Rearing_Father_ID, d$ID)]; rm <- d[match(ad$Rearing_Mother_ID, d$ID)]
  expect_equal(ad$F_a, 0.15 * (rf$PP_a + rm$PP_a), tolerance = 1e-10)   # F from the rearing parents
  expect_true(all(c("birth_father", "birth_mother") %in% d$role))
  m <- merge_designs(adoption = sim, etfd = file.path(tempdir(), "etfd_test_etfd"))
  expect_equal(length(unique(m$Famid)), 300)
})

test_that("EFD: index sibships have at least two siblings", {
  dir <- file.path(tempdir(), "etfd_test_efd")
  simulate(ext_spec("efd", dir), quiet = TRUE)
  d <- data.table::fread(file.path(dir, "data.csv"))
  expect_true(all(d[role == "index", .N, by = Famid]$N >= 2))
})

test_that("design_relatives: core samples the index sibship, parents, spouses and children only", {
  dir <- file.path(tempdir(), "etfd_test_core")
  f <- ext_spec("etfd", dir, relatives = "core")
  x <- readLines(f); x <- sub("output: \\{", "output: {generations_back: 2, format: csv.gz, ", x); writeLines(x, f)
  sim <- simulate(f, quiet = TRUE)
  d <- nanunanu:::.read_table(file.path(dir, "data.csv.gz"))
  expect_setequal(unique(d$role), c("index", "father", "mother", "index_spouse", "index_child"))
  expect_false(any(duplicated(d$ID)))
  # index spouses are never index people of another family
  expect_false(any(d[role == "index_spouse"]$ID %in% d[role == "index"]$ID))
  # whole-generation files link to the family data through IDs
  g0 <- nanunanu:::.read_table(file.path(dir, "generation_0.csv.gz"))
  g1 <- nanunanu:::.read_table(file.path(dir, "generation_minus1.csv.gz"))
  g2 <- nanunanu:::.read_table(file.path(dir, "generation_minus2.csv.gz"))
  expect_true(all(d[role == "index"]$ID %in% g0$ID))
  expect_true(all(d[role == "father"]$ID %in% g1$ID))
  fa <- g1[match(d[role == "father"]$ID, g1$ID)]
  expect_true(all(fa$Father_ID %in% g2$ID))
  expect_equal(fa$Y_a, d[role == "father"]$Y_a)
  # the specified PGS in the generation files equals that in the data
  k <- d[role == "index" & Cotwin_ID == 0]
  expect_equal(g0$dPGS_a[match(k$ID, g0$ID)], k$dPGS_a, tolerance = 1e-10)
  # relatives_cov.csv has the same rows whatever the design and relatives
  rc_core <- data.table::fread(file.path(dir, "relatives_cov.csv"))
  rc_ext <- data.table::fread(file.path(tempdir(), "etfd_test_etfd", "relatives_cov.csv"))
  expect_identical(rc_core$relationship, rc_ext$relationship)
  expect_true(all(rc_core[relationship == "first cousins" | grepl("cousins", relationship)]$n_pairs == 0))
  # to_wide gives the same columns for every design
  w_core <- suppressMessages(to_wide(sim))
  w_ext <- suppressMessages(to_wide(file.path(tempdir(), "etfd_test_etfd")))
  w_ad <- suppressMessages(to_wide(file.path(tempdir(), "etfd_test_adopt")))
  expect_identical(names(w_core), names(w_ext))
  expect_identical(names(w_core), names(w_ad))
  expect_true(all(is.na(w_core$grandfather_paternal_Y_a)))
  expect_true(all(w_core$zygosity %in% c("MZ", "DZ")))
  # parents are placed in core designs too, where 'side' is empty for
  # everyone and is read from the CSV as an all-NA column
  expect_true(all(!is.na(w_core$father_ID)) && all(!is.na(w_core$mother_ID)))
})

test_that("crossover interference narrows the spread of sibling pihat without changing its mean", {
  nf <- 4000
  ped <- data.frame(family = rep(seq_len(nf), each = 4), id = seq_len(4 * nf), clone_row = 0)
  base <- 4 * (ped$family - 1)
  ped$father_row <- ifelse(rep(c(0, 0, 1, 1), nf) > 0, base + 1, 0)
  ped$mother_row <- ifelse(rep(c(0, 0, 1, 1), nf) > 0, base + 2, 0)
  pr <- cbind(seq(3, 4 * nf, 4), seq(4, 4 * nf, 4))
  op <- options(nanunanu.crossover_interference = FALSE); h <- nanunanu:::.ibd_pairs(ped, pr, 5); options(op)
  op <- options(nanunanu.crossover_interference = TRUE); i <- nanunanu:::.ibd_pairs(ped, pr, 5); options(op)
  expect_equal(mean(i[, "pihat"]), 0.5, tolerance = 0.01)
  expect_equal(mean(i[, "pihat_D"]), 0.25, tolerance = 0.01)
  expect_lt(sd(i[, "pihat"]), 0.96 * sd(h[, "pihat"]))
  expect_gt(sd(i[, "pihat"]), 0.034); expect_lt(sd(i[, "pihat"]), 0.046)
})

test_that("adoption: birth-parent F and selective placement", {
  base <- c("traits: [a]", "design: adoption", "variance: {A_pgs: [0.2], A_latent: [0.3]}",
            "mating: {r: 0.2}", "vt: {f: 0.2}")
  ex <- function(extra) { e <- expected_relatives(write_spec(c(base, extra))); e <- setNames(e$expected_cov, e$relationship); e }
  e0 <- ex("adoption: {birth_parent_F: 0, selective_placement: 0}")
  e1 <- ex("adoption: {birth_parent_F: 1, selective_placement: 0}")
  e2 <- ex("adoption: {birth_parent_F: 0, selective_placement: 0.5}")
  # all F from the birth parents and no placement: adoptive parents and adoptee are unrelated
  expect_equal(unname(e1["adoptive father-adoptee"]), 0, tolerance = 1e-12)
  expect_gt(e1["birth father-adoptee"], e0["birth father-adoptee"])
  # placement adds resemblance between adoptive parents and adoptee
  expect_gt(e2["adoptive father-adoptee"], e0["adoptive father-adoptee"])
  # the simulation hits the placement correlation
  dir <- file.path(tempdir(), "etfd_test_place")
  f <- write_spec(c(base, "n_families: 800", "seed: 2", "adoption: {selective_placement: 0.5}",
                    "population: {size: 6000, generations: 4}", "genetics: {n_cv_pgs: 100, n_cv_latent: 100}",
                    "gwas: {n_heldout: 1000}", sprintf("output: {directory: '%s', overwrite: true, pihat: false}", dir)))
  simulate(f, quiet = TRUE)
  d <- data.table::fread(file.path(dir, "data.csv")); ad <- d[adopted == 1]
  s <- function(a, b) d$Y_a[match(a, d$ID)] + d$Y_a[match(b, d$ID)]
  expect_equal(cor(s(ad$Rearing_Father_ID, ad$Rearing_Mother_ID), s(ad$Father_ID, ad$Mother_ID)), 0.5, tolerance = 0.08)
})
