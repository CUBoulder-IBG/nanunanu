test_that("univariate AM equilibrium matches the classical fixed point", {
  d2 <- 0.4; r <- 0.25; E <- 1 - d2
  k <- 0.5; g <- 0; mu <- r
  for (i in 1:500) { Om <- sqrt(d2) * (k + 2 * g); g <- Om^2 * mu; VY <- 2 * sqrt(d2) * Om + E; mu <- r / VY }
  f <- write_spec(c("traits: [t]", sprintf("variance: {A_pgs: [%f]}", d2),
                    sprintf("mating: {r: %f}", r), "genetics: {n_cv_latent: 0}",
                    "population: {generations: 150}"))
  tr <- expected_trajectory(f)
  st <- tr$st; S <- tr$sigs[[151]]
  expect_equal(as.numeric(st$LyS_m %*% S %*% t(st$LyS_m)), VY, tolerance = 1e-10)
  expect_equal(S[st$sidx("HOp"), st$sidx("HOm")], g, tolerance = 1e-10)
})

test_that("VT without AM gives VF = 2 f^2 VY in the univariate model", {
  f <- write_spec(c("traits: [t]", "variance: {A_pgs: [0.2], A_latent: [0.3]}",
                    "vt: {f: 0.2}", "population: {generations: 80}"))
  tr <- expected_trajectory(f)
  sm <- tr$summary
  last <- sm[sm$generation == 80, ]
  expect_equal(last$VF, 2 * 0.2^2 * last$VY, tolerance = 1e-10)
})

test_that("the general recursion equals the multivariate SEM-PGS recursion", {
  # Reference: expectation recursion of Simulate.Multivariate.NOLD.AM (2024),
  # with the latent-observed covariance (ic) oriented consistently.
  vg <- c(.6, .4); rg <- .1; plat <- c(.2, .6); re <- .1
  k2 <- matrix(c(1, rg, rg, 1), 2)
  dl <- diag(sqrt(vg * (1 - plat))); al <- diag(sqrt(vg * plat))
  cove <- matrix(c(1 - vg[1], re * sqrt(prod(1 - vg)), re * sqrt(prod(1 - vg)), 1 - vg[2]), 2)
  COVY <- dl %*% k2 %*% dl + al %*% k2 %*% al + cove
  R <- matrix(c(.25, .15, .05, .30), 2, byrow = TRUE)
  fm <- matrix(c(.1, .05, .15, .2), 2, byrow = TRUE)
  kk <- k2 / 2; gens <- 60
  gc <- hc <- ic <- w <- v <- matrix(0, 2, 2); VY <- COVY; mu <- solve(COVY) %*% R %*% solve(COVY)
  for (it in 2:gens) {
    Om <- 2 * dl %*% gc + dl %*% kk + .5 * w + 2 * al %*% t(ic)
    Ga <- 2 * al %*% hc + 2 * dl %*% ic + al %*% kk + .5 * v
    gt <- t(Om) %*% mu %*% Om; gc <- .5 * (gt + t(gt))
    ht <- t(Ga) %*% mu %*% Ga; hc <- .5 * (ht + t(ht))
    ic <- .5 * (t(Om) %*% mu %*% Ga + t(t(Ga) %*% mu %*% Om))
    VF <- 2 * fm %*% VY %*% t(fm) + fm %*% VY %*% mu %*% VY %*% t(fm) + fm %*% VY %*% t(mu) %*% VY %*% t(fm)
    w <- 2 * fm %*% Om + fm %*% VY %*% mu %*% Om + fm %*% VY %*% t(mu) %*% Om
    v <- 2 * fm %*% Ga + fm %*% VY %*% mu %*% Ga + fm %*% VY %*% t(mu) %*% Ga
    VY <- 2 * dl %*% t(Om) + 2 * al %*% t(Ga) + VF + w %*% t(dl) + v %*% t(al) + cove
    sdv <- sqrt(diag(VY)); mu <- solve(VY) %*% (diag(sdv) %*% R %*% diag(sdv)) %*% solve(VY)
  }
  f <- write_spec(c("traits: [t1, t2]",
    sprintf("variance: {A_pgs: [%f, %f], A_latent: [%f, %f]}", vg[1] * (1 - plat[1]), vg[2] * (1 - plat[2]), vg[1] * plat[1], vg[2] * plat[2]),
    sprintf("correlation: {A: %f, E: %f}", rg, re),
    "mating: {r: [[0.25, 0.15], [0.05, 0.30]]}", "vt: {f: [[0.1, 0.05], [0.15, 0.2]]}",
    sprintf("population: {generations: %d}", gens)))
  model <- attr(read_spec(f), "model")
  # the reference adds F on top of var(Y) = 1
  model$sx$m$E <- model$sx$f$E <- sqrt(diag(cove)); model$Rb$E <- stats::cov2cor(cove)
  st <- ETFD.PGS:::.state_setup(model)
  S0 <- st$Sig0; S0[st$sidx("F"), st$sidx("F")] <- 0
  traj <- ETFD.PGS:::.expected_trajectory(model, generations = gens - 1, Sig_init = S0)
  P <- sempgs_params(ETFD.PGS:::.expected_obs_cov(traj), c("t1", "t2"))
  expect_equal(unname(P$VY), unname(VY), tolerance = 1e-9)
  expect_equal(unname(P$VF), unname(VF), tolerance = 1e-9)
  expect_equal(unname(P$w), unname(w), tolerance = 1e-9)
  expect_equal(unname(P$Omega), unname(Om), tolerance = 1e-9)
  expect_equal(unname(P$gc), unname(gc), tolerance = 1e-9)
  expect_equal(unname(P$mu), unname(mu), tolerance = 1e-9)
  expect_equal(unname(P$thetaT - P$thetaNT), unname(2 * dl %*% kk), tolerance = 1e-9)
})

test_that("mating: hold: mu keeps the copath at its generation-0 value", {
  f <- write_spec(c("traits: [a]", "variance: {A_pgs: [0.3], A_latent: [0.3]}", "mating: {r: 0.3, hold: mu}",
                    "vt: {f: 0.15}", "population: {generations: 8}"))
  tr <- expected_trajectory(f)
  mus <- vapply(tr$steps, function(s) s$Mu[1, 1], numeric(1))
  expect_equal(mus, rep(mus[1], length(mus)), tolerance = 1e-10)
  rts <- vapply(tr$steps, function(s) s$Rt[1, 1], numeric(1))
  expect_equal(rts[1], 0.3)
  expect_true(all(diff(rts) > 0))
  f2 <- write_spec(c("traits: [a]", "variance: {A_pgs: [0.3], A_latent: [0.3]}", "mating: {r: 0.3}",
                     "vt: {f: 0.15}", "population: {generations: 8}"))
  rts2 <- vapply(expected_trajectory(f2)$steps, function(s) s$Rt[1, 1], numeric(1))
  expect_equal(rts2, rep(0.3, 8))
})
