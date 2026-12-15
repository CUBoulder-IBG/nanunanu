test_that("the template is valid", {
  f <- system.file("templates", "template.yml", package = "ETFD.PGS")
  s <- read_spec(f)
  expect_s3_class(s, "etfd_spec")
  expect_equal(s$traits, c("trait1", "trait2"))
  expect_length(attr(s, "warnings"), 0)
})

test_that("all problems are reported together with line numbers and suggestions", {
  f <- write_spec(c("traits: [a, b]", "variance:", "  A_latnt: [0.3, 0.3]",
                    "correlation:", "  A: 1.5", "population:", "  generation: 10"))
  e <- tryCatch(read_spec(f), error = conditionMessage)
  expect_match(e, "3 problems found; nothing was run")
  expect_match(e, "Line 3 \\(variance: A_latnt\\): unknown key 'A_latnt'. Did you mean 'A_latent'\\?")
  expect_match(e, "Line 5 \\(correlation: A\\)")
  expect_match(e, "Did you mean 'generations'")
})

test_that("negative implied E is an error that names the parts", {
  f <- write_spec(c("traits: [a]", "variance: {A_observed: [0.5], A_latent: [0.45]}", "vt: {f: 0.3}"))
  e <- tryCatch(read_spec(f), error = conditionMessage)
  expect_match(e, "implied var\\(E\\) for trait 'a' is -0")
  expect_match(e, "F_implied_by_vt")
})

test_that("YAML keys read as booleans get a clear message", {
  f <- write_spec(c("traits: [a]", "replicates:", "  n: 2"))
  e <- tryCatch(read_spec(f), error = conditionMessage)
  expect_match(e, "YAML treats keys such as y, n")
})

test_that("traits are required and validated", {
  expect_error(read_spec(write_spec("n_families: 10")), "traits.*required")
  expect_error(read_spec(write_spec("traits: [a, a]")), "unique")
  expect_error(read_spec(write_spec("traits: [a, b, c, d]")), "1 to 3 names")
})

test_that("overrides are applied and validated", {
  f <- write_spec(c("traits: [a]", "variance: {A_observed: [0.2]}"))
  s <- read_spec(f, override = list(population = list(size = 500)))
  expect_equal(s$population$size, 500L)
  expect_error(read_spec(f, override = list(mating = list(rr = 1))), "override \\(mating: rr\\)")
})

test_that("cross-trait correlations accept 1 or 3 values", {
  s2 <- read_spec(write_spec(c("traits: [a, b]", "correlation: {A: 0.3}")))
  expect_equal(s2$correlation$A[1, 2], 0.3)
  s3 <- read_spec(write_spec(c("traits: [a, b, c]", "correlation: {E: [0.1, 0.2, 0.3]}")))
  expect_equal(s3$correlation$E[2, 3], 0.3)
  expect_error(read_spec(write_spec(c("traits: [a, b, c]", "correlation: {A: [0.9, 0.9, -0.9]}"))),
               "not jointly possible")
})

test_that("an infeasible mating target is caught before running", {
  f <- write_spec(c("traits: [a, b]", "variance: {A_observed: [0.3, 0.3]}",
                    "mating: {r: [[0.9, 0.9], [0.9, 0.9]]}"))
  expect_error(read_spec(f), "impossible")
})

test_that("YAML yes/no words as trait names give a clear message; mixed numeric lists parse", {
  f <- write_spec(c("traits: [x, y]"))
  expect_error(read_spec(f), "read as TRUE/FALSE")
  f2 <- write_spec(c("traits: [x, z]", "variance: {A_observed: [0, 0.2], A_latent: [0.3, 0.3]}"))
  s <- read_spec(f2)
  expect_equal(s$variance$A_observed, c(0, 0.2))
})

test_that("resolved_spec.yml can be read back (run_info is ignored, seed is the one used)", {
  f <- write_spec(c("traits: [x]", "seed: random"))
  s <- read_spec(f)
  out <- tempfile(fileext = ".yml")
  write_resolved_spec(s, out, extra = list(seed_used = 123L, package_version = "x"))
  s2 <- read_spec(out)
  expect_equal(s2$seed, 123)
})
