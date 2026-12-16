# Expected values: a general multivariate state-covariance recursion ----------
#
# Each person's state is s = (HOp, HOm, HLp, HLm, F, E[, P]); HO/HL are the
# haplotypic scores of the observed/latent CVs (base variance 1/2 per haplotype
# and trait, cross-trait covariance rg/2), F, E and P are component
# contributions to Y. Assortative mating follows the copath (Pearson-Aitken)
# rule, cov(s_f, s_m) = Sigma L'W' M W L Sigma with M = Smm^-1 C Smm^-1;
# offspring haplotypes are the mean of the parent's two haplotypes plus
# segregation noise (variance rg/4); F_o = f_p V L s_f + f_m V L s_m.

.state_blocks <- function(strat, pgs = FALSE, env = "E")
  c("HOp", "HOm", "HLp", "HLm", if (pgs) c("HPp", "HPm"), "F", env, if (strat) "P")

# G0: optional base-population genotype-score covariance matrix of the genetic
# scores (observed-CV score, latent-CV score[, a PGS]), each block k x k. By
# default the observed and latent scores have covariance rg within each set and
# 0 between sets. When a PGS is added (by make_pgs), its haplotypic scores are
# carried as extra state blocks HPp/HPm so that its expected covariances with
# everything else can be projected exactly.
.state_setup <- function(model, G0 = NULL) {
  k <- model$k
  if (is.null(G0)) G0 <- rbind(cbind(model$Rg, 0 * model$Rg), cbind(0 * model$Rg, model$Rg))
  pgs <- nrow(G0) == 3 * k
  gsets <- c("O", "L", if (pgs) "P")
  envt <- intersect(.env_types, model$types)   # new draws each generation
  blocks <- .state_blocks(model$strat, pgs, envt); S <- length(blocks) * k
  sidx <- function(b) (match(b, blocks) - 1) * k + seq_len(k)
  cidx <- function(ty) (match(ty, model$types) - 1) * k + seq_len(k)
  gidx <- function(gs) (match(gs, gsets) - 1) * k + seq_len(k)
  L <- matrix(0, model$C, S)
  L[cidx("Apgs"), sidx("HOp")] <- .diagm(model$delta)
  L[cidx("Apgs"), sidx("HOm")] <- .diagm(model$delta)
  L[cidx("Alat"), sidx("HLp")] <- .diagm(model$a)
  L[cidx("Alat"), sidx("HLm")] <- .diagm(model$a)
  L[cidx("F"), sidx("F")] <- diag(k)
  for (ty in envt) L[cidx(ty), sidx(ty)] <- diag(k)
  if (model$strat) L[cidx("P"), sidx("P")] <- diag(k)
  Ly <- matrix(0, k, model$C)
  for (ty in model$types) Ly[, cidx(ty)] <- Ly[, cidx(ty)] + diag(k)
  LyS <- Ly %*% L
  Sig0 <- matrix(0, S, S); Nz <- matrix(0, S, S)
  for (a in gsets) for (b in gsets) for (h in c("p", "m")) {
    Sig0[sidx(paste0("H", a, h)), sidx(paste0("H", b, h))] <- 0.5 * G0[gidx(a), gidx(b)]
    Nz[sidx(paste0("H", a, h)), sidx(paste0("H", b, h))] <- 0.25 * G0[gidx(a), gidx(b)]
  }
  Sig0[sidx("F"), sidx("F")] <- model$VF0
  for (ty in envt) Sig0[sidx(ty), sidx(ty)] <- model$Env[[ty]]
  if (model$strat) Sig0[sidx("P"), sidx("P")] <- model$VP
  WL <- model$W %*% L; VL <- model$V %*% L
  Af <- matrix(0, S, S); Am <- matrix(0, S, S)
  for (a in gsets) {
    hp <- paste0("H", a, "p"); hm <- paste0("H", a, "m")
    Af[sidx(hp), sidx(hp)] <- diag(k) / 2; Af[sidx(hp), sidx(hm)] <- diag(k) / 2
    Am[sidx(hm), sidx(hp)] <- diag(k) / 2; Am[sidx(hm), sidx(hm)] <- diag(k) / 2
  }
  Af[sidx("F"), ] <- model$fp %*% VL
  Am[sidx("F"), ] <- model$fm %*% VL
  for (ty in envt) Nz[sidx(ty), sidx(ty)] <- model$Env[[ty]]
  if (model$strat) Nz[sidx("P"), sidx("P")] <- model$VP
  list(k = k, S = S, blocks = blocks, sidx = sidx, cidx = cidx, L = L, Ly = Ly, LyS = LyS,
       Sig0 = Sig0, WL = WL, VL = VL, Af = Af, Am = Am, Nz = Nz)
}

# One generation of mating and transmission.
.state_step <- function(st, Sig, Rt) {
  Smm <- st$WL %*% Sig %*% t(st$WL)
  feasible <- TRUE
  if (any(Rt != 0)) {
    sd <- sqrt(diag(Smm))
    Cc <- .diagm(sd) %*% Rt %*% .diagm(sd)
    Si <- .inv(Smm)
    Mu <- Si %*% Cc %*% Si
    X <- Sig %*% t(st$WL) %*% Mu %*% st$WL %*% Sig
    feasible <- .mating_feasible(Smm, Rt)
  } else {
    X <- matrix(0, st$S, st$S); Mu <- matrix(0, nrow(Rt), ncol(Rt))
  }
  Af <- st$Af; Am <- st$Am
  SigN <- Af %*% Sig %*% t(Af) + Am %*% Sig %*% t(Am) + Af %*% X %*% t(Am) +
    Am %*% t(X) %*% t(Af) + st$Nz
  SigN <- (SigN + t(SigN)) / 2
  list(Sig = SigN, X = X, Smm = Smm, Mu = Mu, feasible = feasible,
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
  for (g in seq_len(G)) {
    stp <- .state_step(st, Sig, model$R * rscale[g])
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

# Per-generation summary of expected quantities.
.traj_summary <- function(model, st, sigs, steps) {
  k <- model$k; tr <- model$traits
  rows <- list()
  for (g in seq_along(sigs)) {
    Sig <- sigs[[g]]
    Sc <- st$L %*% Sig %*% t(st$L)
    VY <- st$LyS %*% Sig %*% t(st$LyS)
    ia <- c(st$cidx("Apgs"), st$cidx("Alat"))
    A <- Sc[st$cidx("Apgs"), st$cidx("Apgs"), drop = FALSE] + Sc[st$cidx("Alat"), st$cidx("Alat"), drop = FALSE] +
      Sc[st$cidx("Apgs"), st$cidx("Alat"), drop = FALSE] + Sc[st$cidx("Alat"), st$cidx("Apgs"), drop = FALSE]
    VF <- Sc[st$cidx("F"), st$cidx("F"), drop = FALSE]
    Fa <- Sc[st$cidx("F"), st$cidx("Apgs"), drop = FALSE] + Sc[st$cidx("F"), st$cidx("Alat"), drop = FALSE]
    for (j in seq_len(k)) {
      rows[[length(rows) + 1]] <- data.frame(generation = g - 1, trait = tr[j],
        VY = VY[j, j], VA = A[j, j], VF = VF[j, j], covAF = Fa[j, j],
        h2 = A[j, j] / VY[j, j], VApgs = Sc[st$cidx("Apgs")[j], st$cidx("Apgs")[j]])
    }
  }
  out <- do.call(rbind, rows)
  out
}

# Observable vectors (rows of B) in terms of the trio joint state [s_o, s_f, s_m].
.obs_map <- function(st) {
  k <- st$k; S <- st$S
  Z <- matrix(0, k, S)
  E <- function(b) { M <- Z; M[, st$sidx(b)] <- diag(k); M }
  blk <- function(o, f, m) cbind(o, f, m)
  hasF <- "F" %in% st$blocks
  list(
    Yo = blk(st$LyS, Z, Z), Yf = blk(Z, st$LyS, Z), Ym = blk(Z, Z, st$LyS),
    Fo = blk(E("F"), Z, Z),
    Tp = blk(E("HOp"), Z, Z), Tm = blk(E("HOm"), Z, Z),
    NTp = blk(-E("HOp"), E("HOp") + E("HOm"), Z), NTm = blk(-E("HOm"), Z, E("HOp") + E("HOm")),
    LTp = blk(E("HLp"), Z, Z), LTm = blk(E("HLm"), Z, Z),
    LNTp = blk(-E("HLp"), E("HLp") + E("HLm"), Z), LNTm = blk(-E("HLm"), Z, E("HLp") + E("HLm")))
}

.expected_obs_cov <- function(traj) {
  B <- .obs_map(traj$st)
  Bm <- do.call(rbind, B)
  Q <- Bm %*% traj$trio_joint %*% t(Bm)
  k <- traj$st$k
  nm <- unlist(lapply(names(B), function(n) paste0(n, "_", traj$model$traits)))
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
#' the father's and mother's haplotypic PGS created by assortative mating. ETFD.PGS uses it to report expected and realized parameters; you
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
#' \code{\link{ETFD.PGS-package}} for what each parameter means.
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
#'   \code{\link{ETFD.PGS-package}} (section "SEM-PGS parameters").
#' @seealso \code{\link{ETFD.PGS-package}}.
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
