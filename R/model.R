# Turning a resolved spec into the model quantities used everywhere --------

# Component types present in this version (stage 1). The order defines the
# column order of the component matrix: all traits of the first type, then
# all traits of the second type, and so on.
# Environmental components that are new draws for every person (not passed
# from parents): S is shared by children raised together, TW by twins, MZ by
# MZ twins; for everyone else they act like E. They are included only when
# their variance is non-zero.
.env_types <- c("S", "TW", "MZ", "E")

.component_types <- function(strat, extra = character(0))
  c("Apgs", "Alat", "F", intersect(c("S", "TW", "MZ"), extra), "E", if (strat) "P")

.component_desc <- c(
  Apgs = "additive genetic, CVs the PGS is built from",
  Alat = "additive genetic, latent (untagged) CVs",
  F = "familial environment from vertical transmission",
  S = "sibling environment (shared by children raised together)",
  TW = "twin environment (shared by twins)",
  MZ = "extra environment shared by MZ twins",
  E = "unique environment (remainder)",
  P = "population-level environment (stratification)")

# What each keyword for a mating or parenting phenotype is made of. 'social'
# (family environment only) is allowed for mating only: as a parenting
# phenotype it would pass F on with no new input, so VF could never settle.
.keyword_types <- list(
  phenotypic = c("Apgs", "Alat", "F", "S", "TW", "MZ", "E", "P"),
  genetic = c("Apgs", "Alat"),
  social = c("F", "S"),
  environmental = c("F", "S", "TW", "MZ", "E", "P"))

.build_model <- function(spec, log) {
  tr <- spec$traits; k <- length(tr)
  strat <- isTRUE(spec$stratification$enabled)
  extra <- c("S", "TW", "MZ")[vapply(c("S", "TW", "MZ"), function(v) any(spec$variance[[v]] > 0), logical(1))]
  types <- .component_types(strat, extra)
  cols <- as.vector(outer(tr, types, function(t, ty) paste0(ty, "_", t)))
  C <- length(cols)
  ci <- function(type) (match(type, types) - 1) * k + seq_len(k)

  delta <- sqrt(spec$variance$A_pgs)
  avec <- sqrt(spec$variance$A_latent)
  Rg <- spec$correlation$A
  Re <- spec$correlation$E
  # S, TW, MZ: given variances and cross-trait correlations
  Envx <- list()
  for (v in extra) {
    sv <- sqrt(spec$variance[[v]])
    Envx[[v]] <- .diagm(sv) %*% spec$correlation[[v]] %*% .diagm(sv)
  }
  envsum <- if (length(Envx)) Reduce(`+`, lapply(Envx, diag)) else rep(0, k)
  VApgs <- .diagm(delta) %*% Rg %*% .diagm(delta)
  VAlat <- .diagm(avec) %*% Rg %*% .diagm(avec)
  st <- spec$stratification
  dvec <- if (strat) st$env_difference else rep(0, k)
  wpop <- st$proportion_pop1
  VP <- if (strat) tcrossprod(dvec) * wpop * (1 - wpop) else matrix(0, k, k)

  # mating and parenting phenotypes ----------------------------------------
  Wm <- .phen_weights(spec$mating$phenotype, spec$mating$weights, tr, types, cols, "mating", log)
  Vp <- .phen_weights(spec$vt$parenting, spec$vt$weights, tr, types, cols, "vt", log)
  if (is.null(Wm) || is.null(Vp)) return(NULL)
  m <- nrow(Wm); p <- nrow(Vp)

  # mating target
  R <- spec$mating$r
  if (length(R) == 1 && R[1] == 0) R <- matrix(0, m, m)
  if (!all(dim(R) == c(m, m))) {
    .err(log, "mating$r", paste0("must be a ", m, " x ", m, " matrix (rows = male, columns = female ",
                                 "mating phenotype: ", paste(rownames(Wm), collapse = ", "), "); got ",
                                 nrow(R), " x ", ncol(R)))
    return(NULL)
  }
  if (any(abs(R) >= 1)) { .err(log, "mating$r", "cross-mate correlations must be between -1 and 1"); return(NULL) }
  dimnames(R) <- list(paste0("male_", rownames(Wm)), paste0("female_", rownames(Wm)))
  G <- spec$population$generations
  rscale <- spec$mating$r_scale_by_generation %||% rep(1, G)

  # vertical transmission paths
  vt <- spec$vt
  getf <- function(M, key) {
    if (is.null(M)) return(matrix(0, k, p))
    if (length(M) == 1 && M[1] == 0) return(matrix(0, k, p))
    if (!all(dim(M) == c(k, p))) {
      .err(log, paste0("vt$", key), paste0("must be a ", k, " x ", p, " matrix (rows = offspring trait: ",
                                          paste(tr, collapse = ", "), "; columns = parenting phenotype: ",
                                          paste(rownames(Vp), collapse = ", "), "); got ", nrow(M), " x ", ncol(M)))
      return(NULL)
    }
    M
  }
  if (!is.null(vt$f)) { fp <- getf(vt$f, "f"); fm <- fp }
  else { fp <- getf(vt$f_paternal, "f_paternal"); fm <- getf(vt$f_maternal, "f_maternal") }
  if (is.null(fp) || is.null(fm)) return(NULL)

  # a parenting phenotype made only of F gives F no new input each generation:
  # its variance shrinks to zero (or, with implausibly strong paths, grows
  # without limit)
  if (any(fp != 0) || any(fm != 0)) {
    nonF <- setdiff(cols, cols[ci("F")])
    onlyF <- rowSums(abs(Vp[, nonF, drop = FALSE])) == 0
    used <- colSums(abs(rbind(fp, fm))) > 0
    if (any(onlyF & used)) {
      what <- if (spec$vt$parenting == "social") "vt: parenting: social" else
        paste0("the custom parenting phenotype ", paste(rownames(Vp)[onlyF & used], collapse = ", "))
      .err(log, if (spec$vt$parenting == "custom") "vt$weights" else "vt$parenting",
           paste0(what, " is made only of the family environment F. A child's F would then be built only ",
                  "from the parents' F, with no new input, so its variance would shrink to zero over the ",
                  "generations (or, only with implausibly strong paths, grow without limit). Use 'environmental' ",
                  "(F + E) to model transmission of the environmentally caused part of the parents' traits, or 'phenotypic'."))
      return(NULL)
    }
  }
  dimnames(fp) <- dimnames(fm) <- list(tr, rownames(Vp))

  # generation-0 variances: VF0 (fixed point) and E (remainder) --------------
  VF <- matrix(0, k, k); conv <- FALSE
  for (it in seq_len(5000)) {
    Ed <- 1 - (delta^2 + avec^2 + diag(VF) + diag(VP) + envsum)
    Es <- sqrt(pmax(Ed, 0))
    Ecov <- .diagm(Es) %*% Re %*% .diagm(Es)
    Sig <- .comp_cov(c(list(Apgs = VApgs, Alat = VAlat, F = VF, E = Ecov, P = VP), Envx), types, k)
    PP <- Vp %*% Sig %*% t(Vp)
    VFn <- fp %*% PP %*% t(fp) + fm %*% PP %*% t(fm)
    if (any(!is.finite(VFn)) || max(abs(VFn)) > 1e3) break
    if (max(abs(VFn - VF)) < 1e-13) { VF <- VFn; conv <- TRUE; break }
    VF <- VFn
  }
  if (!conv) {
    .err(log, "vt", "vertical transmission is too strong: the generation-0 variance of F does not settle (reduce the f paths)")
    return(NULL)
  }
  Ed <- 1 - (delta^2 + avec^2 + diag(VF) + diag(VP) + envsum)
  for (j in seq_len(k)) {
    parts <- c(A_pgs = delta[j]^2, A_latent = avec[j]^2, F_implied_by_vt = VF[j, j],
               S = spec$variance$S[j], TW = spec$variance$TW[j], MZ = spec$variance$MZ[j],
               population_env = VP[j, j])
    parts <- parts[parts != 0]
    desc <- paste(sprintf("%s %.3f", names(parts), parts), collapse = ", ")
    if (Ed[j] < 0)
      .err(log, "variance", sprintf("implied var(E) for trait '%s' is %.3f (the other components sum to %.3f: %s). Reduce one or more of them.",
                                    tr[j], Ed[j], 1 - Ed[j], desc))
    else if (Ed[j] < 0.01)
      .warn(log, "variance", sprintf("implied var(E) for trait '%s' is only %.4f; relatives (e.g. MZ twins) will be almost identical", tr[j], Ed[j]))
  }
  if (.log_has_errors(log)) return(NULL)
  Ecov <- .diagm(sqrt(Ed)) %*% Re %*% .diagm(sqrt(Ed))
  Env <- c(Envx, list(E = Ecov))
  Sig0 <- .comp_cov(c(list(Apgs = VApgs, Alat = VAlat, F = VF, E = Ecov, P = VP), Envx), types, k)
  dimnames(Sig0) <- list(cols, cols)

  # mating feasibility at generation 0
  Smm <- Wm %*% Sig0 %*% t(Wm)
  zero <- diag(Smm) < 1e-12
  if (any(zero & (apply(R != 0, 1, any) | apply(R != 0, 2, any)))) {
    .err(log, "mating", paste0("mating phenotype(s) ", paste(rownames(Wm)[zero], collapse = ", "),
                               " have zero variance (their components are all zero), so they cannot be assorted on"))
    return(NULL)
  }
  if (any(R != 0) && !.mating_feasible(Smm, R)) {
    .err(log, "mating$r", "this cross-mate correlation matrix is impossible given the within-person correlations among the mating phenotypes at generation 0 (the joint male-female correlation matrix is not positive definite)")
    return(NULL)
  }

  plan <- .pop_plan(spec, log)
  if (is.null(plan)) return(NULL)

  structure(list(
    traits = tr, k = k, types = types, cols = cols, C = C, strat = strat,
    delta = delta, a = avec, Rg = Rg, Re = Re, Ecov = Ecov, Env = Env, VF0 = VF, VP = VP,
    dvec = dvec, wpop = wpop, Sig0 = Sig0,
    W = Wm, V = Vp, m = m, p = p, R = R, rscale = rscale, fp = fp, fm = fm,
    plan = plan, G = G), class = "etfd_model")
}

# Block-diagonal covariance of components (types in order, k traits each).
.comp_cov <- function(blocks, types, k) {
  C <- length(types) * k
  S <- matrix(0, C, C)
  for (i in seq_along(types)) {
    idx <- (i - 1) * k + seq_len(k)
    S[idx, idx] <- blocks[[types[i]]]
  }
  S
}

.mating_feasible <- function(Smm, R) {
  sd <- sqrt(pmax(diag(Smm), 1e-300))
  Rw <- Smm / tcrossprod(sd)
  J <- rbind(cbind(Rw, R), cbind(t(R), Rw))
  .is_pd(J, tol = 1e-8)
}

# Weight matrix (rows = phenotypes, columns = component columns).
.phen_weights <- function(keyword, custom, tr, types, cols, sec, log) {
  k <- length(tr)
  if (keyword != "custom") {
    W <- matrix(0, k, length(cols), dimnames = list(tr, cols))
    use <- intersect(.keyword_types[[keyword]], types)
    for (j in seq_len(k)) W[j, paste0(use, "_", tr[j])] <- 1
    return(W)
  }
  nms <- names(custom)
  okn <- grepl("^[A-Za-z][A-Za-z0-9_]{0,19}$", nms)
  if (!all(okn)) {
    .err(log, paste0(sec, "$weights"), paste0("invalid phenotype name(s): ", paste(nms[!okn], collapse = ", ")))
    return(NULL)
  }
  W <- matrix(0, length(nms), length(cols), dimnames = list(nms, cols))
  ok <- TRUE
  for (nm in nms) {
    w <- custom[[nm]]
    bad <- setdiff(names(w), cols)
    for (b in bad) {
      d <- utils::adist(b, cols)[1, ]
      sug <- if (min(d) <= 3) paste0(" Did you mean '", cols[which.min(d)], "'?") else ""
      .err(log, paste0(sec, "$weights$", nm),
           paste0("unknown component '", b, "'. Components are named type_trait, e.g. ",
                  paste(utils::head(cols, 3), collapse = ", "), ".", sug))
      ok <- FALSE
    }
    good <- intersect(names(w), cols)
    W[nm, good] <- w[good]
  }
  if (!ok) return(NULL)
  W
}

# Population sizes by generation, offspring settings and automatic enlargement
# of the last generations so the target generation can supply the sample.
.pop_plan <- function(spec, log) {
  pop <- spec$population; off <- pop$offspring
  given <- attr(spec, "given")
  N <- pop$size; G <- pop$generations
  if (off$distribution == "poisson") {
    growth <- if (!is.null(off$mean)) off$mean / 2 else pop$growth
    nfix <- NA_integer_
  } else {
    nfix <- as.integer(off$mean %||% round(2 * pop$growth))
    if (nfix < 1) { .err(log, "population$offspring$mean", "must be at least 1 for a fixed number of children"); return(NULL) }
    growth <- if ("population$growth" %in% given) pop$growth else nfix / 2
    if ("population$growth" %in% given && !is.null(off$mean) && abs(nfix / 2 - growth) > 0.05 * growth)
      .err(log, "population$growth", sprintf("is inconsistent with a fixed %d children per couple (which implies growth = %.2f)", nfix, nfix / 2))
  }
  sizes <- round(N * growth^(0:G))
  if (any(sizes < 100)) {
    .err(log, "population", sprintf("the population shrinks to %d by generation %d; it must stay at or above 100", min(sizes), which.min(sizes) - 1))
    return(NULL)
  }
  lambda <- 2 * growth
  frac <- if (off$distribution == "poisson") 1 - exp(-lambda) else 1
  need_couples <- ceiling((spec$n_families + spec$gwas$n_heldout) / frac * 1.05)
  need_N <- ceiling(2 * need_couples * 1.03)
  if (!is.null(spec$design) && spec$design != "nuclear") {
    # an extended family draws on about 25 people of each of the last two
    # generations (blood relatives, spouses and in-laws). With at least 60
    # people per family, fewer than about 2% of spouses and in-laws already
    # belong to another sampled family.
    # With design_relatives: core, a family needs only the index couple and
    # sibship, but families must not share grandparents (so they are not
    # related), which uses up the couples of the parents' brothers and sisters.
    per_family <- if (identical(spec$design_relatives, "extended")) 60 else .core_per_family()
    need_N <- max(need_N, ceiling(per_family * spec$n_families + 2.5 * spec$gwas$n_heldout))
  }
  expanded <- FALSE
  if (need_N > sizes[G]) {   # sizes[G] is generation G-1 (parents of the target generation)
    expanded <- TRUE
    # enlarge generations G-3 .. G-1: the extra children come from couples in
    # generation G-4, so people who share those couples are third cousins
    gpar <- G - 1; ggp <- max(G - 3, 0)
    sizes[(ggp:gpar) + 1] <- pmax(sizes[(ggp:gpar) + 1], need_N)
    sizes[G + 1] <- round(sizes[G] * growth)
  }
  kids_per_family <- if (off$distribution == "poisson") lambda / (1 - exp(-lambda)) else nfix
  list(N = N, G = G, growth = growth, lambda = lambda, distribution = off$distribution,
       nfix = nfix, sizes = sizes, expanded = expanded, need_N = need_N, per_family = if (exists("per_family", inherits = FALSE)) per_family else NA,
       frac_with_children = frac, kids_per_family = kids_per_family)
}

# people per family per generation needed for design_relatives: core (see .pop_plan)
.core_per_family <- function() getOption("ETFD.PGS.core_per_family", 8)
