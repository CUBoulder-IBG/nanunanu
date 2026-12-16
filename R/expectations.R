# Expected values: a general multivariate state-covariance recursion ----------
#
# Each person's state is s = (HOp, HOm, HLp, HLm, F, E[, P]); HO/HL are the
# haplotypic scores of the observed/latent CVs (base variance 1/2 per haplotype
# and trait, cross-trait covariance rg/2), F, E and P are component
# contributions to Y. Assortative mating follows the copath (Pearson-Aitken)
# rule, cov(s_f, s_m) = Sigma L'W' M W L Sigma with M = Smm^-1 C Smm^-1;
# offspring haplotypes are the mean of the parent's two haplotypes plus
# segregation noise (variance rg/4); F_o = f_p V L s_f + f_m V L s_m.

# State blocks: haplotypic genetic scores (HO = PGS CVs, HL = latent CVs,
# HL2 = second latent score for qualitative sex differences, HP = a PGS added
# by make_pgs), F (family environment as a son; Fd as a daughter when the
# paths differ), unit-variance basis values of the non-transmitted components
# (D, AA, S, TW, MZ, E; S2 and TW2 for qualitative sex differences) and P.
.state_blocks <- function(strat, gsets = c("O", "L"), env = "E", fsex = FALSE, env2 = character(0), enva = character(0))
  c(as.vector(rbind(paste0("H", gsets, "p"), paste0("H", gsets, "m"))), "F", if (fsex) "Fd", env,
    if (length(env2)) paste0(env2, "2"), if (length(enva)) paste0(enva, "a"), if (strat) "P")

# Base genetic-score sets of the state, in order: O (PGS CVs) and L (latent
# CVs); L2: second latent score for qualitative sex differences; Oa, La, L2a:
# the second (age) basis of each, for qualitative change with age.
.gset_base <- function(model) {
  qs <- "Alat" %in% model$qual
  qa <- .age_rot(model, "Apgs")
  c("O", "L", if (qs) "L2", if (qa) c("Oa", "La", if (qs) "L2a"))
}

# G0: optional base-population genotype-score covariance matrix of the genetic
# scores (the sets of .gset_base()[, a PGS]), each block k x k. By default
# each score has covariance rg across traits and the scores are uncorrelated.
# When a PGS is added (by make_pgs), its haplotypic scores are carried as
# extra state blocks HPp/HPm so that its expected covariances with everything
# else can be projected exactly.
#
# Sex and age: the state of a person does not depend on their sex or age
# (sex is random and transmission does not depend on it; the state holds
# the basis values a person carries for life); what differs is how the state
# is read out into the trait components: Lat(sex, age). L_m and L_f are the
# read-outs at the reference age; WL_m/WL_f (mating phenotypes) are taken at
# the marriage ages and VL_m/VL_f (parenting phenotypes) at the parents' ages
# at their children's births.
.state_setup <- function(model, G0 = NULL) {
  k <- model$k
  qualA <- "Alat" %in% model$qual
  base_sets <- .gset_base(model)
  if (is.null(G0)) G0 <- .blockdiag(rep(list(model$Rg), length(base_sets)))
  pgs <- nrow(G0) == (length(base_sets) + 1) * k
  gsets <- c(base_sets, if (pgs) "P")
  envt <- intersect(c(.nonadd_types, .env_types), model$types)   # new draws each generation
  env2 <- intersect(c("S", "TW"), intersect(model$qual, envt))
  enva <- Filter(function(ty) .age_rot(model, ty), intersect(c("S", "E"), envt))
  enva2 <- intersect(enva, env2)                                   # S with sex and age bases: S2a
  fsex <- isTRUE(model$fsex)
  blocks <- .state_blocks(model$strat, gsets, envt, fsex, env2, c(enva, if (length(enva2)) paste0(enva2, "2")))
  S <- length(blocks) * k
  sidx <- function(b) (match(b, blocks) - 1) * k + seq_len(k)
  cidx <- function(ty) (match(ty, model$types) - 1) * k + seq_len(k)
  gidx <- function(gs) (match(gs, gsets) - 1) * k + seq_len(k)
  # unit read-outs (sex mixing only) of the first (j = 1) and second (j = 2,
  # age) basis, and the SD of each component row by sex
  mkLu <- function(sex, j) {
    fem <- sex == "f"; L <- matrix(0, model$C, S)
    sfx <- if (j == 1) "" else "a"
    put <- function(ty, blk, w) L[cidx(ty), sidx(blk)] <<- L[cidx(ty), sidx(blk)] + .diagm(w)
    one <- rep(1, k)
    if (j == 1 || .age_rot(model, "Apgs")) for (h in c("p", "m")) {
      put("Apgs", paste0("HO", sfx, h), one)
      if (fem && qualA) {
        r <- model$rmf$Alat
        put("Alat", paste0("HL", sfx, h), r); put("Alat", paste0("HL2", sfx, h), sqrt(1 - r^2))
      } else put("Alat", paste0("HL", sfx, h), one)
    }
    if (j == 1) L[cidx("F"), sidx(if (fem && fsex) "Fd" else "F")] <- diag(k)
    for (ty in envt) {
      if (j == 2 && !(ty %in% enva)) next
      if (fem && ty %in% env2) {
        r <- model$rmf[[ty]]
        put(ty, paste0(ty, sfx), r); put(ty, paste0(ty, "2", sfx), sqrt(1 - r^2))
      } else put(ty, paste0(ty, sfx), one)
    }
    if (j == 1 && model$strat) L[cidx("P"), sidx("P")] <- diag(k)
    L
  }
  sdrow <- function(sex) {
    out <- rep(1, model$C)
    for (ty in setdiff(model$types, c("F", "P"))) out[cidx(ty)] <- model$sx[[sex]][[ty]]
    out
  }
  Lu <- list(m = list(mkLu("m", 1), mkLu("m", 2)), f = list(mkLu("f", 1), mkLu("f", 2)))
  sdr <- list(m = sdrow("m"), f = sdrow("f"))
  grow <- function(t) {   # age multipliers of each component row
    g1 <- rep(1, model$C); g2 <- rep(0, model$C)
    if (isTRUE(model$agefx)) for (ty in intersect(names(.age_ratio_key), model$types)) {
      g <- .age_g(model, ty, t); g1[cidx(ty)] <- g$g1; g2[cidx(ty)] <- g$g2
    }
    list(g1 = g1, g2 = g2)
  }
  Lat <- function(sex, t = model$age$ref) {
    g <- grow(t)
    (sdr[[sex]] * g$g1) * Lu[[sex]][[1]] + (sdr[[sex]] * g$g2) * Lu[[sex]][[2]]
  }
  aref <- model$age$ref %||% 40
  L_m <- Lat("m", aref); L_f <- Lat("f", aref)
  Ly <- matrix(0, k, model$C)
  for (ty in model$types) Ly[, cidx(ty)] <- Ly[, cidx(ty)] + diag(k)
  Sig0 <- matrix(0, S, S); Nz <- matrix(0, S, S)
  for (a in gsets) for (b in gsets) for (h in c("p", "m")) {
    Sig0[sidx(paste0("H", a, h)), sidx(paste0("H", b, h))] <- 0.5 * G0[gidx(a), gidx(b)]
    Nz[sidx(paste0("H", a, h)), sidx(paste0("H", b, h))] <- 0.25 * G0[gidx(a), gidx(b)]
  }
  fi <- c(sidx("F"), if (fsex) sidx("Fd"))
  Sig0[fi, fi] <- model$VF0
  sfx <- function(x, suf) if (length(x)) paste0(x, suf) else character(0)
  for (b in c(envt, sfx(env2, "2"), sfx(enva, "a"), sfx(enva2, "2a"))) {
    ty <- sub("2?a?$", "", b)
    Sig0[sidx(b), sidx(b)] <- model$Rb[[ty]]; Nz[sidx(b), sidx(b)] <- model$Rb[[ty]]
  }
  if (model$strat) Sig0[sidx("P"), sidx("P")] <- model$VP
  ages <- function(what) if (isTRUE(model$agefx)) model$age[[what]] else c(m = aref, f = aref)
  VL_m <- model$V %*% Lat("m", ages("parenting")[["m"]]); VL_f <- model$V %*% Lat("f", ages("parenting")[["f"]])
  Af <- matrix(0, S, S); Am <- matrix(0, S, S)
  for (a in gsets) {
    hp <- paste0("H", a, "p"); hm <- paste0("H", a, "m")
    Af[sidx(hp), sidx(hp)] <- diag(k) / 2; Af[sidx(hp), sidx(hm)] <- diag(k) / 2
    Am[sidx(hm), sidx(hp)] <- diag(k) / 2; Am[sidx(hm), sidx(hm)] <- diag(k) / 2
  }
  # F of a child from the father's (male) and the mother's (female) parenting
  # phenotypes
  Af[sidx("F"), ] <- model$fp %*% VL_m
  Am[sidx("F"), ] <- model$fm %*% VL_f
  if (fsex) {
    Af[sidx("Fd"), ] <- model$fpd %*% VL_m
    Am[sidx("Fd"), ] <- model$fmd %*% VL_f
  }
  # AA epistasis: a child's AA covaries 1/4 VAA with each parent's ((2 theta)^2
  # for parent and child), which matters because the parents' AA feeds the
  # child's F through vertical transmission; represented as a regression of
  # 1/4 on each parent's AA plus new variance 7/8 VAA. (Dominance deviations
  # do not covary between parent and child.) Siblings' and other relatives'
  # AA and D covariances are added in the relatives' template.
  if ("AA" %in% envt) {
    Af[sidx("AA"), sidx("AA")] <- diag(k) / 4; Am[sidx("AA"), sidx("AA")] <- diag(k) / 4
    Nz[sidx("AA"), sidx("AA")] <- model$Rb$AA * 7 / 8
  }
  if (model$strat) Nz[sidx("P"), sidx("P")] <- model$VP
  LyS_m <- Ly %*% L_m; LyS_f <- Ly %*% L_f
  growv <- function(t) {   # the same for a vector of ages: two length(t) x C matrices
    n <- length(t); g1 <- matrix(1, n, model$C); g2 <- matrix(0, n, model$C)
    if (isTRUE(model$agefx)) for (ty in intersect(names(.age_ratio_key), model$types)) {
      g <- .age_g(model, ty, t); g1[, cidx(ty)] <- g$g1; g2[, cidx(ty)] <- g$g2
    }
    list(g1 = g1, g2 = g2)
  }
  list(k = k, S = S, blocks = blocks, sidx = sidx, cidx = cidx, Ly = Ly, growv = growv,
       L_m = L_m, L_f = L_f, LyS_m = LyS_m, LyS_f = LyS_f,
       L = list(m = L_m, f = L_f), LyS = list(m = LyS_m, f = LyS_f),
       Lat = Lat, LySat = function(sex, t) Ly %*% Lat(sex, t), Lu = Lu, sdr = sdr, grow = grow,
       WL_m = model$W %*% Lat("m", ages("marriage")[["m"]]), WL_f = model$W %*% Lat("f", ages("marriage")[["f"]]),
       VL_m = VL_m, VL_f = VL_f,
       Sig0 = Sig0, Af = Af, Am = Am, Nz = Nz, fsex = fsex, gsets = gsets)
}

.blockdiag <- function(ms) {
  n <- vapply(ms, nrow, integer(1)); M <- matrix(0, sum(n), sum(n)); o <- 0
  for (i in seq_along(ms)) { j <- o + seq_len(n[i]); M[j, j] <- ms[[i]]; o <- o + n[i] }
  M
}

# Expected trait covariance matrix for males, females and their average
# (the within-sex covariance pooled over the sexes).
.vy <- function(st, Sig) {
  m <- st$LyS_m %*% Sig %*% t(st$LyS_m); f <- st$LyS_f %*% Sig %*% t(st$LyS_f)
  list(m = m, f = f, avg = (m + f) / 2)
}

# Target correlation between spouses' mating phenotypes for the matings of
# generation t (0 = founders), given that generation's state covariance Sig.
# With mating: hold: correlation (the default) it is r, times the
# generation's r_scale_by_generation. With hold: mu, the copath
# mu = Smm_m^-1 C Smm_f^-1 (C = spousal cross-covariance; Smm_m and Smm_f the
# men's and women's mating-phenotype covariances) is held at its generation-0
# value (times the scale), so the correlation changes as the variances change
# over generations.
.R_gen <- function(model, t, Sig, st = NULL) {
  rs <- model$rscale
  s <- rs[min(t + 1, length(rs))]
  if (!identical(model$hold, "mu") || all(model$R == 0)) return(model$R * s)
  st <- st %||% .state_setup(model)
  if (is.null(model$Mu0)) {
    S0m <- st$WL_m %*% st$Sig0 %*% t(st$WL_m); S0f <- st$WL_f %*% st$Sig0 %*% t(st$WL_f)
    model$Mu0 <- .inv(S0m) %*% (.diagm(sqrt(diag(S0m))) %*% model$R %*% .diagm(sqrt(diag(S0f)))) %*% .inv(S0f)
  }
  Sm <- st$WL_m %*% Sig %*% t(st$WL_m); Sf <- st$WL_f %*% Sig %*% t(st$WL_f)
  Rt <- .diagm(1 / sqrt(diag(Sm))) %*% Sm %*% (model$Mu0 * s) %*% Sf %*% .diagm(1 / sqrt(diag(Sf)))
  dimnames(Rt) <- dimnames(model$R)
  Rt
}

# One generation of mating and transmission.
.state_step <- function(st, Sig, Rt) {
  Sm <- st$WL_m %*% Sig %*% t(st$WL_m); Sf <- st$WL_f %*% Sig %*% t(st$WL_f)
  feasible <- TRUE
  if (any(Rt != 0)) {
    Cc <- .diagm(sqrt(diag(Sm))) %*% Rt %*% .diagm(sqrt(diag(Sf)))
    Mu <- .inv(Sm) %*% Cc %*% .inv(Sf)
    X <- Sig %*% t(st$WL_m) %*% Mu %*% st$WL_f %*% Sig     # cov(husband's state, wife's state)
    feasible <- .mating_feasible(Sm, Rt, Sf)
  } else {
    X <- matrix(0, st$S, st$S); Mu <- matrix(0, nrow(Rt), ncol(Rt))
  }
  Af <- st$Af; Am <- st$Am
  SigN <- Af %*% Sig %*% t(Af) + Am %*% Sig %*% t(Am) + Af %*% X %*% t(Am) +
    Am %*% t(X) %*% t(Af) + st$Nz
  SigN <- (SigN + t(SigN)) / 2
  list(Sig = SigN, X = X, Smm = Sm, Smm_f = Sf, Mu = Mu, feasible = feasible,
       Cof = Af %*% Sig + Am %*% t(X), Com = Af %*% X + Am %*% Sig)
}

#' Expected variances and covariances, generation by generation, without
#' simulating
#'
#' @description
#' Computes, with exact algebra, how the variances and covariances of every
#' component change over the generations under the settings in a file. These
#' are expectations: the average over infinitely many replicate populations of
#' infinite size. \code{\link{preview}} prints a summary of the same
#' calculation; use \code{expected_trajectory()} when you want the numbers.
#'
#' @details
#' The calculation follows each person's "state": the genetic value carried
#' on each of their two haplotypes (genome copies), separately for the
#' PGS and latent causal variants; the family environment; the unique
#' environment; and, with stratification, the population environment. The
#' expected covariance matrix of the state is updated one generation at a
#' time with two steps:
#' \enumerate{
#'   \item \strong{Assortative mating.} Pairing spouses on their mating
#'     phenotypes creates covariances between everything in the husband's state
#'     and everything in the wife's. These follow from the target spousal
#'     correlations by the multivariate selection formula of Aitken (1934),
#'     which is what the copath of Cloninger (1980) expresses in path-model
#'     form.
#'   \item \strong{Transmission.} A child's haplotype from each parent is,
#'     at each causal variant, a random one of that parent's two alleles, so
#'     its genetic value is the average of the parent's two haplotype values
#'     plus random segregation noise; the child's family environment is a
#'     weighted sum of the parents' parenting phenotypes (the \code{f} paths).
#' } This is the same model that the
#' simulation implements, so the realized values in a simulation should scatter
#' around these expectations. With population stratification the calculation
#' treats the population as one group, so it is approximate.
#'
#' The expected SEM-PGS parameters in \code{pgs_truth.csv} come from this
#' calculation. It generalizes the expectations derived by path tracing
#' in Lyu et al. (2026), and does not assume that equilibrium has been
#' reached.
#'
#' @param spec The path of a YAML settings file, or a specification returned
#'   by \code{\link{read_spec}}.
#' @param generations Number of generations to project (default: the
#'   \code{population: generations} setting).
#' @return A list with
#' \describe{
#'   \item{\code{summary}}{A data frame with one row per generation and trait:
#'     expected total variance of the trait (\code{VY}); additive genetic
#'     variance (\code{VA}) and the part of it captured by the specified PGS
#'     (\code{VApgs}); variance of the family environment created by vertical
#'     transmission (\code{VF}); the covariance between additive genetic value
#'     and family environment (\code{covAF}); heritability (\code{h2} = VA /
#'     VY); and further columns.}
#'   \item{\code{sigs}}{The full expected covariance matrix of the state in
#'     each generation (generation 0 first).}
#'   \item{\code{feasible}}{For each generation, whether the mating targets
#'     can be reached.}
#'   \item{\code{trio_joint}}{The expected joint covariance of father, mother
#'     and child states at the final mating, from which SEM-PGS parameters are
#'     computed (see \code{\link{sempgs_params}}).}
#'   \item{\code{model}, \code{st}, \code{steps}}{Internal details.}
#' }
#' @references
#' Aitken, A. C. (1934). Note on selection from a multivariate normal population. \emph{Proceedings of the Edinburgh Mathematical Society}, 4, 106-110. \doi{10.1017/S0013091500008063}
#'
#' Cloninger, C. R. (1980). Interpretation of intrinsic and extrinsic structural relations by path analysis: theory and applications to assortative mating. \emph{Genetical Research}, 36, 133-145. \doi{10.1017/S0016672300019765}
#'
#' Lyu, X., Balbona, J., Chen, T., & Keller, M. C. (2026). The multivariate SEM-PGS model: using polygenic scores to investigate cross-trait genetic nurture and assortative mating. \emph{eLife}, 15, RP109470 (reviewed preprint). \doi{10.7554/eLife.109470.1}
#' @examples
#' \dontrun{
#' tr <- expected_trajectory("my_sim.yml", generations = 50)
#' subset(tr$summary, trait == tr$model$traits[1])
#' }
#' @export
expected_trajectory <- function(spec, generations = NULL) {
  spec <- read_spec(spec)
  .expected_trajectory(attr(spec, "model"), generations)
}

.expected_trajectory <- function(model, generations = NULL, Sig_init = NULL, G0 = NULL) {
  st <- .state_setup(model, G0)
  G <- generations %||% model$G
  rscale <- model$rscale
  if (length(rscale) < G) rscale <- c(rscale, rep(utils::tail(rscale, 1), G - length(rscale)))
  Sig <- Sig_init %||% st$Sig0
  sigs <- vector("list", G + 1); sigs[[1]] <- Sig
  steps <- vector("list", G)
  feas <- logical(G)
  model$rscale <- rscale
  for (g in seq_len(G)) {
    Rt <- .R_gen(model, g - 1, Sig, st)
    stp <- .state_step(st, Sig, Rt)
    stp$Rt <- Rt
    steps[[g]] <- stp; feas[g] <- stp$feasible
    Sig <- stp$Sig; sigs[[g + 1]] <- Sig
  }
  last <- steps[[G]]
  Sp <- sigs[[G]]
  J <- rbind(cbind(sigs[[G + 1]], last$Cof, last$Com),
             cbind(t(last$Cof), Sp, last$X),
             cbind(t(last$Com), t(last$X), Sp))
  list(model = model, st = st, sigs = sigs, steps = steps, feasible = feas,
       summary = .traj_summary(model, st, sigs, steps), trio_joint = J)
}

# Per-generation summary of expected quantities (within-sex values averaged
# over the sexes; with sex differences, VY_male and VY_female too).
.traj_summary <- function(model, st, sigs, steps) {
  k <- model$k; tr <- model$traits
  rows <- list()
  i1 <- st$cidx("Apgs"); i2 <- st$cidx("Alat"); iF <- st$cidx("F")
  for (g in seq_along(sigs)) {
    Sig <- sigs[[g]]
    one <- function(sex) {
      L <- st$L[[sex]]; Sc <- L %*% Sig %*% t(L)
      list(VY = st$LyS[[sex]] %*% Sig %*% t(st$LyS[[sex]]),
           A = Sc[i1, i1, drop = FALSE] + Sc[i2, i2, drop = FALSE] + Sc[i1, i2, drop = FALSE] + Sc[i2, i1, drop = FALSE],
           VF = Sc[iF, iF, drop = FALSE], Fa = Sc[iF, i1, drop = FALSE] + Sc[iF, i2, drop = FALSE],
           Apgs = Sc[i1, i1, drop = FALSE])
    }
    m <- one("m"); f <- one("f")
    av <- function(x) (m[[x]] + f[[x]]) / 2
    VY <- av("VY"); A <- av("A"); VF <- av("VF"); Fa <- av("Fa"); Ap <- av("Apgs")
    for (j in seq_len(k)) {
      r <- data.frame(generation = g - 1, trait = tr[j],
        VY = VY[j, j], VA = A[j, j], VF = VF[j, j], covAF = Fa[j, j],
        h2 = A[j, j] / VY[j, j], VApgs = Ap[j, j])
      if (isTRUE(model$sexfx)) { r$VY_male <- m$VY[j, j]; r$VY_female <- f$VY[j, j]; r$h2_male <- m$A[j, j] / m$VY[j, j]; r$h2_female <- f$A[j, j] / f$VY[j, j] }
      rows[[length(rows) + 1]] <- r
    }
  }
  do.call(rbind, rows)
}

# Observable vectors (rows of B) in terms of the trio joint state [s_o, s_f, s_m]
# for a son (sex "m") or a daughter ("f").
.obs_map <- function(st, sex = "m") {
  k <- st$k; S <- st$S
  Z <- matrix(0, k, S)
  E <- function(b) { M <- Z; M[, st$sidx(b)] <- diag(k); M }
  blk <- function(o, f, m) cbind(o, f, m)
  list(
    Yo = blk(st$LyS[[sex]], Z, Z), Yf = blk(Z, st$LyS_m, Z), Ym = blk(Z, Z, st$LyS_f),
    Fo = blk(E(if (sex == "f" && st$fsex) "Fd" else "F"), Z, Z),
    Tp = blk(E("HOp"), Z, Z), Tm = blk(E("HOm"), Z, Z),
    NTp = blk(-E("HOp"), E("HOp") + E("HOm"), Z), NTm = blk(-E("HOm"), Z, E("HOp") + E("HOm")),
    LTp = blk(E("HLp"), Z, Z), LTm = blk(E("HLm"), Z, Z),
    LNTp = blk(-E("HLp"), E("HLp") + E("HLm"), Z), LNTm = blk(-E("HLm"), Z, E("HLp") + E("HLm")))
}

# Expected covariance of the trio measures, averaged over sons and daughters
# (within-sex covariances).
.expected_obs_cov <- function(traj) {
  one <- function(sex) {
    B <- .obs_map(traj$st, sex)
    Bm <- do.call(rbind, B)
    list(Q = Bm %*% traj$trio_joint %*% t(Bm), nm = names(B))
  }
  a <- one("m"); b <- one("f")
  Q <- (a$Q + b$Q) / 2
  nm <- unlist(lapply(a$nm, function(n) paste0(n, "_", traj$model$traits)))
  dimnames(Q) <- list(nm, nm)
  Q
}

#' Compute SEM-PGS parameters from a covariance matrix of family measures
#'
#' @description
#' Turns a covariance matrix of father-mother-child measures into the
#' quantities of the SEM-PGS model (Balbona et al., 2021), in its multivariate
#' form and notation (Lyu et al., 2026). SEM-PGS is a structural equation model
#' for trios with haplotypic polygenic scores (PGS computed separately on the
#' genome copy each parent passed on, "transmitted", and the copy they did not,
#' "non-transmitted"). Examples of its quantities: \code{w}, how strongly the
#' child's family environment covaries with the PGS (gene-environment
#' covariance); \code{thetaNT}, how strongly the child's trait covaries with
#' the parents' non-transmitted PGS (the signature of genetic nurture, Kong et
#' al., 2018, and of assortative mating); and \code{gt}, the covariance between
#' the father's and mother's haplotypic PGS created by assortative mating. nanunanu uses it to report expected and realized parameters; you
#' can use it on covariance matrices of your own (for example from a
#' simulation you have modified).
#'
#' @details
#' Rows and columns of \code{Q} must be named \code{<measure>_<trait>}, with
#' these measures for each trait:
#' \describe{
#'   \item{Yo, Yf, Ym}{Trait of the offspring, father and mother.}
#'   \item{Fo}{Offspring family-environment component: the part of the
#'     offspring's trait caused by the parents' traits (vertical transmission).}
#'   \item{Tp, Tm, NTp, NTm}{Offspring's transmitted and non-transmitted
#'     haplotypic PGS from the father (p) and mother (m).}
#'   \item{LTp, LTm, LNTp, LNTm}{The same for the latent genetic score: the
#'     part of the additive genetic value that the PGS does not capture. It
#'     cannot be measured in real data, but a simulation knows it.}
#' }
#' Paternal and maternal quantities are averaged (for example Omega averages
#' the father's and the mother's trait-haplotype covariance). Matrix
#' orientation follows Lyu et al. (2026): rows are the downstream variable
#' (offspring trait, family environment, latent score, or the male spouse) and
#' columns the upstream one (PGS, or the female spouse). See
#' \code{\link{nanunanu-package}} for what each parameter means.
#'
#' @references
#' Balbona, J. V., Kim, Y., & Keller, M. C. (2021). Estimation of parental effects using polygenic scores. \emph{Behavior Genetics}, 51, 264-278. \doi{10.1007/s10519-020-10032-w}
#'
#' Cloninger, C. R. (1980). Interpretation of intrinsic and extrinsic structural relations by path analysis: theory and applications to assortative mating. \emph{Genetical Research}, 36, 133-145. \doi{10.1017/S0016672300019765}
#'
#' Kong, A., Thorleifsson, G., Frigge, M. L., et al. (2018). The nature of nurture: effects of parental genotypes. \emph{Science}, 359, 424-428. \doi{10.1126/science.aan6877}
#'
#' Lyu, X., Balbona, J., Chen, T., & Keller, M. C. (2026). The multivariate SEM-PGS model: using polygenic scores to investigate cross-trait genetic nurture and assortative mating. \emph{eLife}, 15, RP109470 (reviewed preprint). \doi{10.7554/eLife.109470.1}
#' @param Q A covariance matrix with named rows and columns as described in
#'   Details.
#' @param traits The trait names used in the row and column names.
#' @return A named list of k x k matrices (k = number of traits): \code{VY},
#'   \code{VY_parents}, \code{VF}, \code{w}, \code{v}, \code{Omega},
#'   \code{Gamma}, \code{thetaT}, \code{thetaNT}, \code{thetaLT},
#'   \code{thetaLNT}, \code{hapvar_pgs}, \code{gc}, \code{gt},
#'   \code{hapvar_lat}, \code{hc}, \code{ht}, \code{ic}, \code{mate_cov},
#'   \code{mate_cor} and \code{mu}. Each is explained in words in
#'   \code{\link{nanunanu-package}} (section "SEM-PGS parameters").
#' @seealso \code{\link{nanunanu-package}}.
#' @export
sempgs_params <- function(Q, traits) {
  g <- function(a, b) Q[paste0(a, "_", traits), paste0(b, "_", traits), drop = FALSE]
  sym <- function(M) (M + t(M)) / 2
  VYp <- (g("Yf", "Yf") + g("Ym", "Ym")) / 2
  Si <- .inv(VYp)
  out <- list(
    VY = g("Yo", "Yo"), VY_parents = VYp, VF = g("Fo", "Fo"),
    w = g("Fo", "Tp") + g("Fo", "Tm"),
    v = g("Fo", "LTp") + g("Fo", "LTm"),
    Omega = (g("Yf", "Tp") + g("Yf", "NTp") + g("Ym", "Tm") + g("Ym", "NTm")) / 4,
    Gamma = (g("Yf", "LTp") + g("Yf", "LNTp") + g("Ym", "LTm") + g("Ym", "LNTm")) / 4,
    thetaT = g("Yo", "Tp") + g("Yo", "Tm"),
    thetaNT = g("Yo", "NTp") + g("Yo", "NTm"),
    thetaLT = g("Yo", "LTp") + g("Yo", "LTm"),
    thetaLNT = g("Yo", "LNTp") + g("Yo", "LNTm"),
    hapvar_pgs = (g("Tp", "Tp") + g("Tm", "Tm") + g("NTp", "NTp") + g("NTm", "NTm")) / 4,
    gc = sym((g("Tp", "NTp") + g("Tm", "NTm"))) / 2,
    gt = (g("Tp", "Tm") + g("Tp", "NTm") + g("NTp", "Tm") + g("NTp", "NTm")) / 4,
    hapvar_lat = (g("LTp", "LTp") + g("LTm", "LTm") + g("LNTp", "LNTp") + g("LNTm", "LNTm")) / 4,
    hc = sym((g("LTp", "LNTp") + g("LTm", "LNTm"))) / 2,
    ht = (g("LTp", "LTm") + g("LTp", "LNTm") + g("LNTp", "LTm") + g("LNTp", "LNTm")) / 4,
    ic = (g("LTp", "Tp") + g("LTp", "NTp") + g("LNTp", "Tp") + g("LNTp", "NTp") +
          g("LTm", "Tm") + g("LTm", "NTm") + g("LNTm", "Tm") + g("LNTm", "NTm")) / 8,
    mate_cov = g("Yf", "Ym"),
    mate_cor = g("Yf", "Ym") / sqrt(tcrossprod(diag(VYp))),
    mu = Si %*% g("Yf", "Ym") %*% Si)
  lapply(out, function(M) { dimnames(M) <- list(traits, traits); M })
}

# Long-format table of parameter matrices.
.params_long <- function(P, label) {
  do.call(rbind, lapply(names(P), function(nm) {
    M <- P[[nm]]
    data.frame(parameter = nm, row = rep(rownames(M), ncol(M)), col = rep(colnames(M), each = nrow(M)),
               value = as.vector(M), source = label, stringsAsFactors = FALSE)
  }))
}
