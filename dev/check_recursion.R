# Compare the package's general state recursion with the multivariate SEM-PGS
# expectation recursion from Simulate.Multivariate.NOLD.AM_Aug20.2024_SIMPLIFIED.R
#
# Finding (Dec 2026): the two recursions agree to ~1e-13 once the ic term is
# transposed in the Omega and Gamma lines of the 2024 script
# (2*a %*% t(ic) in Omega; 2*delta %*% ic in Gamma). As written, the script's
# equilibrium values differ by up to ~1e-3 (e.g. VY) whenever ic is asymmetric
# (traits with different observed/latent splits). The package's recursion is
# derived from the full state covariance and involves no orientation choices;
# replicate simulations agree with it (see mc_check.R).
library(ETFD.PGS)
cor2cov <- function(X, var1, var2) { sd_mat <- matrix(c(sqrt(var1), 0, 0, sqrt(var2)), nrow = 2, byrow = TRUE); sd_mat %*% X %*% sd_mat }

# ---- parameters (as in the Aug 2024 script) ----
vg1 <- .60; vg2 <- .40; rg <- .1
prop.h2.latent1 <- .2; prop.h2.latent2 <- .6
am11 <- .25; am12 <- .15; am21 <- .05; am22 <- .30
f11 <- .1; f12 <- .05; f21 <- .15; f22 <- .2
re <- .1
k2.matrix <- matrix(c(1, rg, rg, 1), 2)
delta.mat <- diag(c(sqrt(vg1 * (1 - prop.h2.latent1)), sqrt(vg2 * (1 - prop.h2.latent2))))
a.mat <- diag(c(sqrt(vg1 * prop.h2.latent1), sqrt(vg2 * prop.h2.latent2)))
covg.mat <- delta.mat %*% k2.matrix %*% delta.mat + a.mat %*% k2.matrix %*% a.mat
ve1 <- 1 - vg1; ve2 <- 1 - vg2
cove.mat <- matrix(c(ve1, re * sqrt(ve1 * ve2), re * sqrt(ve1 * ve2), ve2), 2)
COVY <- covg.mat + cove.mat
mate.cor.mat <- matrix(c(am11, am12, am21, am22), 2, byrow = TRUE)
f.mat <- matrix(c(f11, f12, f21, f22), 2, byrow = TRUE)

gens <- 60
a.t0 <- a.mat; delta.t0 <- delta.mat; j.t0 <- k2.matrix * .5; k.t0 <- k2.matrix * .5
f.t0 <- f.mat; rmate.t0 <- mate.cor.mat; covE.t0 <- cove.mat
L <- function() vector("list", gens)
exp.gc <- exp.hc <- exp.ic <- exp.gt <- exp.ht <- exp.itlo <- exp.itol <- exp.w <- exp.v <- exp.VY <- exp.mu <- exp.VF <- exp.Omega <- exp.Gamma <- mate.cov <- exp.VGO <- exp.VGL <- exp.COVLO <- L()
exp.VGO[[1]] <- exp.VGL[[1]] <- exp.COVLO[[1]] <- exp.gc[[1]] <- exp.hc[[1]] <- exp.ic[[1]] <- exp.w[[1]] <- exp.v[[1]] <- matrix(0, 2, 2)
exp.VY[[1]] <- COVY
exp.mu[[1]] <- solve(COVY) %*% rmate.t0 %*% solve(t(COVY))
for (it in 2:gens) {
  exp.Omega[[it]] <- 2 * delta.t0 %*% exp.gc[[it - 1]] + delta.t0 %*% k.t0 + .5 * exp.w[[it - 1]] + 2 * a.t0 %*% exp.ic[[it - 1]]
  exp.Gamma[[it]] <- 2 * a.t0 %*% exp.hc[[it - 1]] + 2 * delta.t0 %*% t(exp.ic[[it - 1]]) + a.t0 %*% j.t0 + .5 * exp.v[[it - 1]]
  exp.gt[[it]] <- t(exp.Omega[[it]]) %*% exp.mu[[it - 1]] %*% exp.Omega[[it]]
  exp.gc[[it]] <- .5 * (exp.gt[[it]] + t(exp.gt[[it]]))
  exp.ht[[it]] <- t(exp.Gamma[[it]]) %*% exp.mu[[it - 1]] %*% exp.Gamma[[it]]
  exp.hc[[it]] <- .5 * (exp.ht[[it]] + t(exp.ht[[it]]))
  exp.itlo[[it]] <- t(exp.Gamma[[it]]) %*% exp.mu[[it - 1]] %*% exp.Omega[[it]]
  exp.itol[[it]] <- t(exp.Omega[[it]]) %*% exp.mu[[it - 1]] %*% exp.Gamma[[it]]
  exp.ic[[it]] <- .5 * (exp.itol[[it]] + t(exp.itlo[[it]]))
  exp.VF[[it]] <- 2 * f.t0 %*% exp.VY[[it - 1]] %*% t(f.t0) + f.t0 %*% exp.VY[[it - 1]] %*% exp.mu[[it - 1]] %*% exp.VY[[it - 1]] %*% t(f.t0) + f.t0 %*% exp.VY[[it - 1]] %*% t(exp.mu[[it - 1]]) %*% exp.VY[[it - 1]] %*% t(f.t0)
  exp.w[[it]] <- 2 * f.t0 %*% exp.Omega[[it]] + f.t0 %*% exp.VY[[it - 1]] %*% exp.mu[[it - 1]] %*% exp.Omega[[it]] + f.t0 %*% exp.VY[[it - 1]] %*% t(exp.mu[[it - 1]]) %*% exp.Omega[[it]]
  exp.v[[it]] <- 2 * f.t0 %*% exp.Gamma[[it]] + f.t0 %*% exp.VY[[it - 1]] %*% exp.mu[[it - 1]] %*% exp.Gamma[[it]] + f.t0 %*% exp.VY[[it - 1]] %*% t(exp.mu[[it - 1]]) %*% exp.Gamma[[it]]
  exp.VY[[it]] <- 2 * delta.t0 %*% t(exp.Omega[[it]]) + 2 * a.t0 %*% t(exp.Gamma[[it]]) + exp.VF[[it]] + exp.w[[it]] %*% t(delta.t0) + exp.v[[it]] %*% t(a.t0) + covE.t0
  mate.cov[[it]] <- cor2cov(rmate.t0, exp.VY[[it]][1, 1], exp.VY[[it]][2, 2])
  exp.mu[[it]] <- solve(exp.VY[[it]]) %*% mate.cov[[it]] %*% solve(t(exp.VY[[it]]))
  exp.VGO[[it]] <- 2 * delta.t0 %*% k.t0 %*% t(delta.t0) + 4 * delta.t0 %*% exp.gc[[it]] %*% t(delta.t0)
  exp.VGL[[it]] <- 2 * a.t0 %*% j.t0 %*% t(a.t0) + 4 * a.t0 %*% exp.hc[[it]] %*% t(a.t0)
}

# ---- the same model through the package ----
yml <- tempfile(fileext = ".yml")
writeLines(c("traits: [t1, t2]",
  "variance:", sprintf("  A_pgs: [%f, %f]", vg1 * (1 - prop.h2.latent1), vg2 * (1 - prop.h2.latent2)),
  sprintf("  A_latent: [%f, %f]", vg1 * prop.h2.latent1, vg2 * prop.h2.latent2),
  "correlation:", sprintf("  A: %f", rg), sprintf("  E: %f", re),
  "mating:", sprintf("  r: [[%f, %f], [%f, %f]]", am11, am12, am21, am22),
  "vt:", sprintf("  f: [[%f, %f], [%f, %f]]", f11, f12, f21, f22),
  sprintf("population: {generations: %d}", gens)), yml)
spec <- read_spec(yml)
model <- attr(spec, "model")
model$Ecov <- cove.mat; model$Env$E <- cove.mat   # the old recursion has E = 1 - VG (F is added on top)
st <- ETFD.PGS:::.state_setup(model)
Sig_init <- st$Sig0
Sig_init[st$sidx("F"), st$sidx("F")] <- 0   # the old recursion starts with no F in the base population
traj <- ETFD.PGS:::.expected_trajectory(model, generations = gens - 1, Sig_init = Sig_init)
Q <- ETFD.PGS:::.expected_obs_cov(traj)
P <- sempgs_params(Q, c("t1", "t2"))
G <- gens
VY_pkg <- st$LyS %*% traj$sigs[[gens]] %*% t(st$LyS)
cmp <- function(nm, a, b) cat(sprintf("%-10s max |difference| = %.2e   (old: %s)\n", nm, max(abs(a - b)),
                                     paste(round(as.vector(a), 5), collapse = " ")))
cat("Old recursion (generation index", G, ") vs package recursion (equilibrium):\n")
cmp("VY", exp.VY[[G]], VY_pkg)
cmp("VY(trio)", exp.VY[[G]], P$VY)
cmp("VF", exp.VF[[G]], P$VF)
cmp("w", exp.w[[G]], P$w)
cmp("v", exp.v[[G]], P$v)
cmp("Omega", exp.Omega[[G]], P$Omega)
cmp("Gamma", exp.Gamma[[G]], P$Gamma)
cmp("gc", exp.gc[[G]], P$gc)
cmp("hc", exp.hc[[G]], P$hc)
cmp("ic", exp.ic[[G]], P$ic)
cmp("ic (t)", exp.ic[[G]], t(P$ic))
cmp("mu", exp.mu[[G]], P$mu)
Sc <- st$L %*% traj$sigs[[gens]] %*% t(st$L)
cmp("VGO", exp.VGO[[G]], Sc[st$cidx("Apgs"), st$cidx("Apgs")])
cmp("VGL", exp.VGL[[G]], Sc[st$cidx("Alat"), st$cidx("Alat")])
# thetaNT with Lyu et al. 2026 corrected coefficient: thetaNT = 2*delta*gc*2 ... computed via path tracing in the package
cat("\npackage thetaT - thetaNT =\n"); print(round(P$thetaT - P$thetaNT, 5))
cat("2 * delta * k =\n"); print(round(2 * delta.mat %*% k.t0, 5))
