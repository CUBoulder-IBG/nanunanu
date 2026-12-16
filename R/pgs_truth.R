# True SEM-PGS values relative to a particular PGS ---------------------------
#
# In SEM-PGS the "observed" genetic factor is, by definition, whatever the PGS
# in hand captures, and the "latent" factor is the rest of the additive genetic
# value. With the default (true, noise-free) weights the PGS is exactly the
# observed-CV genetic value. For any other weights we define the truth the same
# way the model does:
#   * delta_PGS: regression (in the base population) of each trait's direct
#     additive genetic value on that trait's PGS;
#   * the latent genetic score (LGS): the remainder of the direct additive
#     genetic value, which is uncorrelated with the same trait's PGS in the base
#     population by construction, scaled so that j = k (as Lyu et al. recommend);
#   * a_PGS: the path from that latent score.
# The expected values of all SEM-PGS quantities are then projected with the
# state recursion, carrying the PGS haplotypes as extra state; realized values
# are computed in the sampled families.

# Base-population covariance between genotype scores X %*% W1 and X %*% W2,
# where rows of W index all CVs (observed then latent), pooled over populations.
.base_cross <- function(W1, W2, freq, w) {
  V <- matrix(0, ncol(W1), ncol(W2))
  mu1 <- matrix(0, length(w), ncol(W1)); mu2 <- matrix(0, length(w), ncol(W2))
  for (pp in seq_along(w)) {
    het <- 2 * freq[, pp] * (1 - freq[, pp])
    V <- V + w[pp] * crossprod(W1, W2 * het)
    mu1[pp, ] <- colSums(W1 * 2 * freq[, pp]); mu2[pp, ] <- colSums(W2 * 2 * freq[, pp])
  }
  m1 <- colSums(mu1 * w); m2 <- colSums(mu2 * w)
  for (pp in seq_along(w)) V <- V + w[pp] * tcrossprod(mu1[pp, ] - m1, mu2[pp, ] - m2)
  V
}

# Base-population quantities for PGS weights Wsc (observed CVs x traits, already
# scaled to the requested PGS scale).
.pgs_base <- function(hb, Wsc) {
  k <- length(hb$traits); Mo <- nrow(hb$alpha)
  Ml <- if (is.null(hb$alpha_l)) 0 else nrow(hb$alpha_l)
  freq <- if (Ml) rbind(hb$freq, hb$freq_l) else hb$freq
  po <- function(W) if (Ml) rbind(W, matrix(0, Ml, ncol(W))) else W
  AO <- po(hb$alpha)
  AL <- if (Ml) rbind(matrix(0, Mo, k), hb$alpha_l) else matrix(0, Mo, k)
  AL2 <- if (!is.null(hb$alpha_l2)) rbind(matrix(0, Mo, k), hb$alpha_l2) else NULL
  PG <- po(Wsc)
  # direct additive genetic value (averaged over the sexes when it differs by sex)
  Wd <- AO %*% .diagm(hb$delta) + AL %*% .diagm(hb$a)
  if (!is.null(AL2)) Wd <- Wd + AL2 %*% .diagm(hb$a2)
  B <- function(A, C) .base_cross(A, C, freq, hb$w)
  VP <- B(PG, PG); CDP <- B(Wd, PG)
  dpgs <- ifelse(diag(VP) > 1e-14, diag(CDP) / diag(VP), 0)
  kmat <- VP / 2
  Wr <- Wd - PG %*% .diagm(dpgs)
  VR <- B(Wr, Wr)
  apgs <- ifelse(diag(VR) > 1e-12 & diag(kmat) > 0, sqrt(pmax(diag(VR), 0) / (2 * diag(kmat))), 0)
  WLg <- Wr %*% .diagm(ifelse(apgs > 0, 1 / apgs, 0))
  jmat <- B(WLg, WLg) / 2
  i0 <- B(WLg, PG) / 2                                    # rows = latent score, cols = PGS
  sdL <- sqrt(pmax(diag(jmat), 1e-300)); sdP <- sqrt(pmax(diag(kmat), 1e-300))
  i0cor <- i0 / tcrossprod(sdL, sdP)
  # effect sets in the order of the expectations' genetic state (.gset_base):
  # with qualitative change with age, also the second (age) basis of each
  z <- matrix(0, nrow(AO), k)
  lo <- function(A) if (is.null(A)) z else rbind(matrix(0, Mo, k), A)
  sets <- list(O = AO, L = AL, L2 = lo(hb$alpha_l2), Oa = if (is.null(hb$alpha_a)) z else po(hb$alpha_a),
               La = lo(hb$alpha_la), L2a = lo(hb$alpha_l2a))
  nm <- if (!is.null(hb$model)) .gset_base(hb$model) else c("O", "L")
  Gs <- do.call(cbind, c(sets[nm], list(PG)))
  G0 <- B(Gs, Gs)
  tr <- hb$traits
  nm <- function(M) { dimnames(M) <- list(tr, tr); M }
  list(delta = stats::setNames(dpgs, tr), a = stats::setNames(apgs, tr), k = nm(kmat), j = nm(jmat),
       i0 = nm(i0), i0cor = nm(i0cor), G0 = G0,
       r_k = nm(stats::cov2cor(kmat + diag(1e-300, k))), r_j = nm(stats::cov2cor(jmat + diag(1e-300, k))),
       VA_direct = nm(B(Wd, Wd)), PG = PG, Wd = Wd)
}

# Expected SEM-PGS quantities for this PGS (state recursion with PGS blocks).
.pgs_expected <- function(hb, base) {
  model <- hb$model
  if (is.null(model)) return(NULL)
  traj <- .expected_trajectory(model, G0 = base$G0)
  st <- traj$st; k <- st$k; S <- st$S
  Z <- matrix(0, k, S)
  E <- function(b) { M <- Z; M[, st$sidx(b)] <- diag(k); M }
  ga <- model$gavg %||% list(delta = model$delta, a = model$a, a2 = 0 * model$a)
  lg <- function(h) {   # latent genetic score of one haplotype (h = "p" or "m")
    D <- .diagm(ga$delta) %*% E(paste0("HO", h)) + .diagm(ga$a) %*% E(paste0("HL", h))
    if (paste0("HL2", h) %in% st$blocks) D <- D + .diagm(ga$a2) %*% E(paste0("HL2", h))
    .diagm(ifelse(base$a > 0, 1 / base$a, 0)) %*% (D - .diagm(base$delta) %*% E(paste0("HP", h)))
  }
  blk <- function(o, f, m) cbind(o, f, m)
  # within-sex covariances averaged over sons and daughters
  Q <- 0
  # with age moderation, traits at the mean ages of the sampled offspring,
  # fathers and mothers (an approximation to averaging over their ages)
  ta <- hb$trio_ages %||% c(o = model$age$ref, f = model$age$ref, m = model$age$ref)
  ly <- function(sex, t) if (isTRUE(model$agefx)) st$LySat(sex, t) else st$LyS[[sex]]
  for (sex in c("m", "f")) {
  Bl <- list(
    Yo = blk(ly(sex, ta[["o"]]), Z, Z), Yf = blk(Z, ly("m", ta[["f"]]), Z), Ym = blk(Z, Z, ly("f", ta[["m"]])),
    Fo = blk(E(if (sex == "f" && st$fsex) "Fd" else "F"), Z, Z),
    Tp = blk(E("HPp"), Z, Z), Tm = blk(E("HPm"), Z, Z),
    NTp = blk(-E("HPp"), E("HPp") + E("HPm"), Z), NTm = blk(-E("HPm"), Z, E("HPp") + E("HPm")),
    LTp = blk(lg("p"), Z, Z), LTm = blk(lg("m"), Z, Z),
    LNTp = blk(-lg("p"), lg("p") + lg("m"), Z), LNTm = blk(-lg("m"), Z, lg("p") + lg("m")))
  Bm <- do.call(rbind, Bl)
  Q <- Q + Bm %*% traj$trio_joint %*% t(Bm) / 2
  }
  nm <- unlist(lapply(names(Bl), function(n) paste0(n, "_", model$traits)))
  dimnames(Q) <- list(nm, nm)
  sempgs_params(Q, model$traits)
}

# Realized SEM-PGS quantities for this PGS in the sampled families.
.pgs_realized_full <- function(d, hb, Wsc, base) {
  if (is.null(d)) return(NULL)
  d <- as.data.frame(d)
  tr <- hb$traits; k <- length(tr)
  pe <- hb$people
  # trios: offspring (nuclear design) or non-adopted index children, with both
  # parents in the data
  adopted <- if (is.null(d$adopted)) rep(0, nrow(d)) else d$adopted
  kid <- d$role == "index" & adopted == 0
  kids <- d[kid, ]
  ti <- match(kids$ID, pe$id)
  pf <- match(kids$Father_ID, pe$id); pm <- match(kids$Mother_ID, pe$id)
  ok <- !is.na(ti) & !is.na(pf) & !is.na(pm) & kids$Father_ID %in% d$ID & kids$Mother_ID %in% d$ID
  kids <- kids[ok, ]; ti <- ti[ok]; pf <- pf[ok]; pm <- pm[ok]
  sc <- function(H, W) score_haps_cpp(H, W)
  hasL <- !is.null(hb$alpha_l) && nrow(hb$alpha_l) > 0
  hap <- function(H, L) {
    P <- sc(pe[[H]], Wsc)
    D <- sc(pe[[H]], hb$alpha) %*% .diagm(hb$delta)
    if (hasL) D <- D + sc(pe[[L]], hb$alpha_l) %*% .diagm(hb$a)
    if (hasL && !is.null(hb$alpha_l2)) D <- D + sc(pe[[L]], hb$alpha_l2) %*% .diagm(hb$a2)
    Lg <- (D - P %*% .diagm(base$delta)) %*% .diagm(ifelse(base$a > 0, 1 / base$a, 0))
    list(P = P, L = Lg)
  }
  hp <- hap("Hp", "Lp"); hm <- hap("Hm", "Lm")
  GP <- hp$P + hm$P; GL <- hp$L + hm$L
  Y <- function(ids) as.matrix(d[match(ids, d$ID), paste0("Y_", tr), drop = FALSE])
  # offspring traits centred within sex (sex differences in means removed)
  Yo <- as.matrix(kids[, paste0("Y_", tr), drop = FALSE])
  for (s in unique(kids$male)) { i <- kids$male == s; Yo[i, ] <- sweep(Yo[i, , drop = FALSE], 2, colMeans(Yo[i, , drop = FALSE])) }
  vars <- list(
    Yo = Yo,
    Yf = Y(kids$Father_ID), Ym = Y(kids$Mother_ID),
    Fo = as.matrix(kids[, paste0("F_", tr), drop = FALSE]),
    Tp = hp$P[ti, , drop = FALSE], Tm = hm$P[ti, , drop = FALSE],
    NTp = GP[pf, , drop = FALSE] - hp$P[ti, , drop = FALSE],
    NTm = GP[pm, , drop = FALSE] - hm$P[ti, , drop = FALSE],
    LTp = hp$L[ti, , drop = FALSE], LTm = hm$L[ti, , drop = FALSE],
    LNTp = GL[pf, , drop = FALSE] - hp$L[ti, , drop = FALSE],
    LNTm = GL[pm, , drop = FALSE] - hm$L[ti, , drop = FALSE])
  X <- do.call(cbind, vars)
  colnames(X) <- unlist(lapply(names(vars), function(n) paste0(n, "_", tr)))
  list(params = sempgs_params(.pcov(X), tr), n_offspring = nrow(X))
}

# Long table combining base, expected and realized values.
.pgs_truth_table <- function(base, expected, realized, model = NULL) {
  tr <- names(base$delta)
  dg <- function(x, nm) data.frame(parameter = nm, row = tr, col = tr, expected = unname(x))
  mk <- function(M, nm) data.frame(parameter = nm, row = rep(rownames(M), ncol(M)),
                                   col = rep(colnames(M), each = nrow(M)), expected = as.vector(M))
  basetab <- rbind(dg(base$delta, "delta"), dg(base$a, "a"), mk(base$k, "k"), mk(base$j, "j"),
                   mk(base$i0cor, "check_cor_latent_pgs"),
                   mk(base$r_k - base$r_j, "check_rg_pgs_minus_latent"))
  if (!is.null(model)) {   # inputs that do not depend on the PGS
    mk2 <- function(M, nm) data.frame(parameter = nm, row = rep(rownames(M), ncol(M)),
                                      col = rep(colnames(M), each = nrow(M)), expected = as.vector(M))
    fp <- model$fp; fm <- model$fm; dimnames(fp) <- list(tr, colnames(model$fp)); dimnames(fm) <- list(tr, colnames(model$fm))
    basetab <- rbind(basetab, mk2(fp, "f_paternal"), mk2(fm, "f_maternal"), mk2(model$R, "r_mate_target"))
  }
  basetab$realized_sample <- NA_real_
  out <- basetab
  if (!is.null(expected)) {
    e <- .params_long(expected, "expected")
    names(e)[names(e) == "value"] <- "expected"; e$source <- NULL
    if (!is.null(realized)) {
      r <- .params_long(realized$params, "realized")
      e$realized_sample <- r$value[match(paste(e$parameter, e$row, e$col), paste(r$parameter, r$row, r$col))]
    } else e$realized_sample <- NA_real_
    out <- rbind(out, e)
  }
  rownames(out) <- NULL
  .describe_params(out)
}

# The two assumptions of multivariate SEM-PGS that a real (imperfect) PGS can
# break when traits share genetic effects: (1) in the base population a trait's
# PGS is uncorrelated with every trait's latent score (it is uncorrelated with
# its own by construction), and (2) the cross-trait genetic correlation is the
# same for the PGS part and the latent part (k12 and j12 in correlation units).
.pgs_diagnostics <- function(base) {
  tr <- names(base$delta); k <- length(tr)
  rows <- list()
  for (s in seq_len(k)) for (t in seq_len(k)) if (s != t)
    rows[[length(rows) + 1]] <- data.frame(
      check = "base cor(latent score, PGS) across traits (model assumes 0)",
      traits = paste0("latent ", tr[s], " x PGS ", tr[t]),
      value = if (base$a[s] > 0 && diag(base$k)[t] > 0) base$i0cor[s, t] else NA_real_)
  if (k > 1) for (s in 1:(k - 1)) for (t in (s + 1):k)
    rows[[length(rows) + 1]] <- data.frame(
      check = "genetic correlation: PGS part vs latent part (model assumes equal)",
      traits = paste0(tr[s], " x ", tr[t]),
      value = if (all(base$a[c(s, t)] > 0) && all(diag(base$k)[c(s, t)] > 0))
        base$r_k[s, t] - base$r_j[s, t] else NA_real_)
  if (!length(rows)) return(data.frame(check = character(), traits = character(), value = numeric()))
  out <- do.call(rbind, rows)
  attr(out, "r_k") <- base$r_k; attr(out, "r_j") <- base$r_j
  out
}

# Mean ages of the sampled offspring (non-adopted index people with both
# parents in the data) and of their fathers and mothers.
.trio_ages <- function(d) {
  d <- as.data.frame(d)
  if (is.null(d$age)) return(NULL)
  ad <- if (is.null(d$adopted)) rep(0, nrow(d)) else d$adopted
  k <- which(d$role == "index" & ad == 0)
  fa <- match(d$Father_ID[k], d$ID); mo <- match(d$Mother_ID[k], d$ID)
  c(o = mean(d$age[k]), f = mean(d$age[fa], na.rm = TRUE), m = mean(d$age[mo], na.rm = TRUE))
}
