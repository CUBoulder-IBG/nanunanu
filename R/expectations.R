# Expected values: a general multivariate state-covariance recursion ----------
#
# Each person's state is s = (HOp, HOm, HLp, HLm, F, E[, P]); HO/HL are the
# haplotypic scores of the observed/latent CVs (base variance 1/2 per haplotype
# and trait, cross-trait covariance rg/2), F, E and P are component
# contributions to Y. Assortative mating follows the copath (Pearson-Aitken)
# rule, cov(s_f, s_m) = Sigma L'W' M W L Sigma with M = Smm^-1 C Smm^-1;
# offspring haplotypes are the mean of the parent's two haplotypes plus
# segregation noise (variance rg/4); F_o = f_p V L s_f + f_m V L s_m.

.state_blocks <- function(strat) c("HOp", "HOm", "HLp", "HLm", "F", "E", if (strat) "P")

.state_setup <- function(model) {
  k <- model$k; blocks <- .state_blocks(model$strat); S <- length(blocks) * k
  sidx <- function(b) (match(b, blocks) - 1) * k + seq_len(k)
  cidx <- function(ty) (match(ty, model$types) - 1) * k + seq_len(k)
  L <- matrix(0, model$C, S)
  L[cidx("Aobs"), sidx("HOp")] <- .diagm(model$delta)
  L[cidx("Aobs"), sidx("HOm")] <- .diagm(model$delta)
  L[cidx("Alat"), sidx("HLp")] <- .diagm(model$a)
  L[cidx("Alat"), sidx("HLm")] <- .diagm(model$a)
  L[cidx("F"), sidx("F")] <- diag(k)
  L[cidx("E"), sidx("E")] <- diag(k)
  if (model$strat) L[cidx("P"), sidx("P")] <- diag(k)
  Ly <- matrix(0, k, model$C)
  for (ty in model$types) Ly[, cidx(ty)] <- Ly[, cidx(ty)] + diag(k)
  LyS <- Ly %*% L
  half <- 0.5 * model$Rg
  Sig0 <- matrix(0, S, S)
  for (b in c("HOp", "HOm", "HLp", "HLm")) Sig0[sidx(b), sidx(b)] <- half
  Sig0[sidx("F"), sidx("F")] <- model$VF0
  Sig0[sidx("E"), sidx("E")] <- model$Ecov
  if (model$strat) Sig0[sidx("P"), sidx("P")] <- model$VP
  WL <- model$W %*% L; VL <- model$V %*% L
  Af <- matrix(0, S, S); Am <- matrix(0, S, S)
  Af[sidx("HOp"), sidx("HOp")] <- diag(k) / 2; Af[sidx("HOp"), sidx("HOm")] <- diag(k) / 2
  Af[sidx("HLp"), sidx("HLp")] <- diag(k) / 2; Af[sidx("HLp"), sidx("HLm")] <- diag(k) / 2
  Am[sidx("HOm"), sidx("HOp")] <- diag(k) / 2; Am[sidx("HOm"), sidx("HOm")] <- diag(k) / 2
  Am[sidx("HLm"), sidx("HLp")] <- diag(k) / 2; Am[sidx("HLm"), sidx("HLm")] <- diag(k) / 2
  Af[sidx("F"), ] <- model$fp %*% VL
  Am[sidx("F"), ] <- model$fm %*% VL
  Nz <- matrix(0, S, S)
  for (b in c("HOp", "HOm", "HLp", "HLm")) Nz[sidx(b), sidx(b)] <- model$Rg / 4
  Nz[sidx("E"), sidx("E")] <- model$Ecov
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

#' Expected trajectory of variances and covariances across generations
#'
#' Runs the analytic recursion (no simulation) for a specification.
#' @param spec A spec file path or \code{etfd_spec}.
#' @param generations Number of generations to project (default: the spec's).
#' @return A list with per-generation state covariances, a summary table and
#'   the expected trio covariance at the final mating.
#' @export
expected_trajectory <- function(spec, generations = NULL) {
  spec <- read_spec(spec)
  .expected_trajectory(attr(spec, "model"), generations)
}

.expected_trajectory <- function(model, generations = NULL, Sig_init = NULL) {
  st <- .state_setup(model)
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
    ia <- c(st$cidx("Aobs"), st$cidx("Alat"))
    A <- Sc[st$cidx("Aobs"), st$cidx("Aobs"), drop = FALSE] + Sc[st$cidx("Alat"), st$cidx("Alat"), drop = FALSE] +
      Sc[st$cidx("Aobs"), st$cidx("Alat"), drop = FALSE] + Sc[st$cidx("Alat"), st$cidx("Aobs"), drop = FALSE]
    VF <- Sc[st$cidx("F"), st$cidx("F"), drop = FALSE]
    Fa <- Sc[st$cidx("F"), st$cidx("Aobs"), drop = FALSE] + Sc[st$cidx("F"), st$cidx("Alat"), drop = FALSE]
    for (j in seq_len(k)) {
      rows[[length(rows) + 1]] <- data.frame(generation = g - 1, trait = tr[j],
        VY = VY[j, j], VA = A[j, j], VF = VF[j, j], covAF = Fa[j, j],
        h2 = A[j, j] / VY[j, j], VAobs = Sc[st$cidx("Aobs")[j], st$cidx("Aobs")[j]])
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

#' SEM-PGS parameters from a covariance matrix of trio observables
#'
#' Computes the realized (or expected) SEM-PGS quantities from the covariance
#' matrix of offspring and parental phenotypes, F, and the transmitted /
#' non-transmitted haplotypic scores of observed (PGS) and latent CVs. Matrix
#' orientation follows Lyu et al. (2026): rows = downstream (offspring / F /
#' paternal), columns = upstream (PGS / maternal).
#' @param Q Covariance matrix with rows/columns named like \code{Yo_trait},
#'   \code{Tp_trait}, \code{NTm_trait}, ...
#' @param traits Trait names.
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
    hapvar_obs = (g("Tp", "Tp") + g("Tm", "Tm") + g("NTp", "NTp") + g("NTm", "NTm")) / 4,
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
