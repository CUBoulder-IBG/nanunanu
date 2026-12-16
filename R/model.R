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
  c("Apgs", "Alat", intersect(c("D", "AA"), extra), "F", intersect(c("S", "TW", "MZ"), extra), "E", if (strat) "P")

# Components that are new in every person and shared only through relatives'
# identity by descent (genetic, non-additive) or common rearing (S, TW, MZ):
# not transmitted from parents. In the expectations they are fresh draws each
# generation; their covariances between relatives are added from the
# pedigree (D, AA) or from shared rearing (S, TW, MZ).
.nonadd_types <- c("D", "AA")

.component_desc <- c(
  Apgs = "additive genetic, CVs the PGS is built from",
  Alat = "additive genetic, latent (untagged) CVs",
  D = "dominance deviations",
  AA = "additive-by-additive epistasis",
  F = "familial environment from vertical transmission",
  S = "sibling environment (shared by children raised together)",
  TW = "twin environment (shared by twins)",
  MZ = "extra environment shared by MZ twins",
  E = "unique environment (remainder)",
  P = "population-level environment (stratification)")

# What each keyword for a mating or parenting phenotype is made of. 'social'
# (F and S) is an error as a parenting phenotype when S is 0: it would then
# pass F on with no new input, so VF could never settle (checked below).
.keyword_types <- list(
  phenotypic = c("Apgs", "Alat", "D", "AA", "F", "S", "TW", "MZ", "E", "P"),
  genetic = c("Apgs", "Alat"),
  social = c("F", "S"),
  environmental = c("F", "S", "TW", "MZ", "E", "P"))

.build_model <- function(spec, log) {
  tr <- spec$traits; k <- length(tr)
  strat <- isTRUE(spec$stratification$enabled)
  # variances for each sex: 'variance', overridden by sex$variance_male /
  # sex$variance_female
  vkeys <- c("A_pgs", "A_latent", "S", "TW", "MZ", "D", "AA")
  vsex <- function(key) stats::setNames(lapply(vkeys, function(v) spec$sex[[key]][[v]] %||% spec$variance[[v]]), vkeys)
  Vm <- vsex("variance_male"); Vf <- vsex("variance_female")
  envkeys <- c("S", "TW", "MZ", "D", "AA")
  extra <- envkeys[vapply(envkeys, function(v) any(Vm[[v]] > 0) || any(Vf[[v]] > 0), logical(1))]
  types <- .component_types(strat, extra)
  cols <- as.vector(outer(tr, types, function(t, ty) paste0(ty, "_", t)))
  C <- length(cols)
  ci <- function(type) (match(type, types) - 1) * k + seq_len(k)

  Rg <- spec$correlation$A
  Re <- spec$correlation$E
  # standard deviations of each component's contribution, by sex (E is added
  # below, as the remainder)
  sdl <- function(V) c(list(Apgs = sqrt(V$A_pgs), Alat = sqrt(V$A_latent)),
                       stats::setNames(lapply(envkeys, function(v) sqrt(V[[v]])), envkeys))
  sx <- list(m = sdl(Vm), f = sdl(Vf))
  # correlation across traits of each component's basis (unit-variance) values
  Rb <- c(list(Apgs = Rg, Alat = Rg, E = Re), stats::setNames(lapply(envkeys, function(v) spec$correlation[[v]]), envkeys))
  # qualitative sex differences: correlation between the male and female
  # versions of a component (latent genetic effects, sibling and twin
  # environments)
  rmf <- list(Alat = spec$sex$correlation_mf$A_latent %||% rep(1, k),
              S = spec$sex$correlation_mf$S %||% rep(1, k), TW = spec$sex$correlation_mf$TW %||% rep(1, k))
  qual <- names(rmf)[vapply(names(rmf), function(ty) ty %in% types && any(rmf[[ty]] < 1), logical(1))]
  if ("Alat" %in% qual && spec$genetics$n_cv_latent == 0) {
    .err(log, "sex$correlation_mf$A_latent", "needs latent causal variants (genetics: n_cv_latent > 0)"); return(NULL)
  }
  sexmean <- spec$sex$mean_difference %||% rep(0, k)
  agem <- .build_age(spec, k, log)
  if (is.null(agem)) return(NULL)
  agem$typical <- .typical_ages(spec$ages)
  gat <- function(ty, t) { g <- .age_g(list(age = agem, k = k), ty, t); list(g1 = as.vector(g$g1), g2 = as.vector(g$g2)) }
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
  fpair <- function(v, pre) {
    if (!is.null(v$f)) { a <- getf(v$f, paste0(pre, "f")); list(a, a) }
    else list(getf(v$f_paternal, paste0(pre, "f_paternal")), getf(v$f_maternal, paste0(pre, "f_maternal")))
  }
  fs <- fpair(vt, ""); fp <- fs[[1]]; fm <- fs[[2]]
  if (is.null(fp) || is.null(fm)) return(NULL)
  dau <- vt$daughters
  if (!is.null(dau) && (!is.null(dau$f) || !is.null(dau$f_paternal) || !is.null(dau$f_maternal))) {
    fd <- fpair(dau, "daughters$"); fpd <- fd[[1]]; fmd <- fd[[2]]
    if (is.null(fpd) || is.null(fmd)) return(NULL)
  } else { fpd <- fp; fmd <- fm }
  fsex <- !identical(fp, fpd) || !identical(fm, fmd)

  # a parenting phenotype made only of F gives F no new input each generation:
  # its variance shrinks to zero (or, with implausibly strong paths, grows
  # without limit)
  if (any(c(fp, fm, fpd, fmd) != 0)) {
    nonF <- setdiff(cols, cols[ci("F")])
    onlyF <- rowSums(abs(Vp[, nonF, drop = FALSE])) == 0
    used <- colSums(abs(rbind(fp, fm, fpd, fmd))) > 0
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
  dimnames(fp) <- dimnames(fm) <- dimnames(fpd) <- dimnames(fmd) <- list(tr, rownames(Vp))

  # generation-0 variances: VF0 (fixed point) and E (remainder), by sex ------
  # F is carried as the value a person would have as a son and, when the paths
  # to daughters differ, as a daughter (kF = k or 2k)
  kF <- if (fsex) 2 * k else k
  fown <- function(sex) if (sex == "m" || !fsex) seq_len(k) else k + seq_len(k)
  sumv <- function(sex, VF) {
    s <- sx[[sex]]
    s$Apgs^2 + s$Alat^2 + diag(VF)[fown(sex)] + diag(VP) +
      Reduce(`+`, lapply(envkeys, function(v) s[[v]]^2))
  }
  qmix <- function(ty, sex) {    # cross-trait correlation of the female mixture of two bases
    if (sex == "m" || !(ty %in% qual)) return(Rb[[ty]])
    r <- rmf[[ty]]; q <- sqrt(1 - r^2)
    Rb[[ty]] * (tcrossprod(r) + tcrossprod(q))
  }
  # component covariance at generation 0 for one sex at age t (default: the
  # reference age, at which the variances are given)
  compcov <- function(sex, VF, t = agem$ref) {
    s <- sx[[sex]]
    Ed <- 1 - sumv(sex, VF)
    s$E <- sqrt(pmax(Ed, 0))
    gF <- gat("F", t)$g1
    bl <- list(F = VF[fown(sex), fown(sex), drop = FALSE] * tcrossprod(gF), P = VP)
    for (ty in c("Apgs", "Alat", "E", extra)) {
      g <- gat(ty, t)
      bl[[ty]] <- .diagm(s[[ty]]) %*% (qmix(ty, sex) * (tcrossprod(g$g1) + tcrossprod(g$g2))) %*% .diagm(s[[ty]])
    }
    .comp_cov(bl, types, k)
  }
  tpar <- if (isTRUE(agem$fx)) agem$parenting else c(m = agem$ref, f = agem$ref)
  tmar <- if (isTRUE(agem$fx)) agem$marriage else c(m = agem$ref, f = agem$ref)
  VF <- matrix(0, kF, kF); conv <- FALSE
  for (it in seq_len(5000)) {
    # parents' parenting phenotypes at their ages at the children's births
    PPm <- Vp %*% compcov("m", VF, tpar[["m"]]) %*% t(Vp); PPf <- Vp %*% compcov("f", VF, tpar[["f"]]) %*% t(Vp)
    VFn <- fp %*% PPm %*% t(fp) + fm %*% PPf %*% t(fm)
    if (fsex) {
      Vd <- fpd %*% PPm %*% t(fpd) + fmd %*% PPf %*% t(fmd)
      Csd <- fp %*% PPm %*% t(fpd) + fm %*% PPf %*% t(fmd)
      VFn <- rbind(cbind(VFn, Csd), cbind(t(Csd), Vd))
    }
    if (any(!is.finite(VFn)) || max(abs(VFn)) > 1e3) break
    if (max(abs(VFn - VF)) < 1e-13) { VF <- VFn; conv <- TRUE; break }
    VF <- VFn
  }
  if (!conv) {
    .err(log, "vt", "vertical transmission is too strong: the generation-0 variance of F does not settle (reduce the f paths)")
    return(NULL)
  }
  for (sex in c("m", "f")) {
    Ed <- 1 - sumv(sex, VF)
    V <- if (sex == "m") Vm else Vf
    who <- if (sex == "m") "males" else "females"
    sexlab <- if (.sex_differs(Vm, Vf, fsex)) paste0(" (", who, ")") else ""
    for (j in seq_len(k)) {
      parts <- c(A_pgs = V$A_pgs[j], A_latent = V$A_latent[j], F_implied_by_vt = VF[fown(sex)[j], fown(sex)[j]],
                 S = V$S[j], TW = V$TW[j], MZ = V$MZ[j], D = V$D[j], AA = V$AA[j], population_env = VP[j, j])
      parts <- parts[parts != 0]
      desc <- paste(sprintf("%s %.3f", names(parts), parts), collapse = ", ")
      if (Ed[j] < 0)
        .err(log, "variance", sprintf("implied var(E) for trait '%s'%s is %.3f (the other components sum to %.3f: %s). Reduce one or more of them.",
                                      tr[j], sexlab, Ed[j], 1 - Ed[j], desc))
      else if (Ed[j] < 0.01)
        .warn(log, "variance", sprintf("implied var(E) for trait '%s'%s is only %.4f; relatives (e.g. MZ twins) will be almost identical", tr[j], sexlab, Ed[j]))
    }
    sx[[sex]]$E <- sqrt(pmax(Ed, 0))
  }
  if (.log_has_errors(log)) return(NULL)
  Sig0m <- compcov("m", VF); Sig0f <- compcov("f", VF)
  dimnames(Sig0m) <- dimnames(Sig0f) <- list(cols, cols)

  # mating feasibility at generation 0
  Smm_m <- Wm %*% compcov("m", VF, tmar[["m"]]) %*% t(Wm); Smm_f <- Wm %*% compcov("f", VF, tmar[["f"]]) %*% t(Wm)
  zero <- diag(Smm_m) < 1e-12 | diag(Smm_f) < 1e-12
  if (any(zero & (apply(R != 0, 1, any) | apply(R != 0, 2, any)))) {
    .err(log, "mating", paste0("mating phenotype(s) ", paste(rownames(Wm)[zero], collapse = ", "),
                               " have zero variance (their components are all zero), so they cannot be assorted on"))
    return(NULL)
  }
  if (any(R != 0) && !.mating_feasible(Smm_m, R, Smm_f)) {
    .err(log, "mating$r", "this cross-mate correlation matrix is impossible given the within-person correlations among the mating phenotypes at generation 0 (the joint male-female correlation matrix is not positive definite)")
    return(NULL)
  }

  plan <- .pop_plan(spec, log)
  if (is.null(plan)) return(NULL)

  # sex-averaged additive genetic value, used to define the SEM-PGS truth
  # (whose model has the same paths in both sexes): delta, a and a2 are the
  # paths from the PGS-CV score, the latent-CV score and the second
  # (female-only) latent-CV score
  r <- rmf$Alat
  gavg <- list(delta = (sx$m$Apgs + sx$f$Apgs) / 2,
               a = (sx$m$Alat + sx$f$Alat * (if ("Alat" %in% qual) r else 1)) / 2,
               a2 = if ("Alat" %in% qual) sx$f$Alat * sqrt(1 - r^2) / 2 else rep(0, k))
  sexfx <- .sex_differs(Vm, Vf, fsex) || length(qual) > 0 || any(sexmean != 0)

  structure(list(
    traits = tr, k = k, types = types, cols = cols, C = C, strat = strat,
    delta = sx$m$Apgs, a = sx$m$Alat, Rg = Rg, Re = Re, sx = sx, Rb = Rb, rmf = rmf, qual = qual,
    sexmean = sexmean, sexfx = sexfx, gavg = gavg, age = agem, agefx = isTRUE(agem$fx),
    VF0 = VF, VP = VP, dvec = dvec, wpop = wpop, Sig0 = list(m = Sig0m, f = Sig0f),
    W = Wm, V = Vp, m = m, p = p, R = R, rscale = rscale, hold = spec$mating$hold %||% "correlation",
    fp = fp, fm = fm, fpd = fpd, fmd = fmd, fsex = fsex,
    plan = plan, G = G), class = "nanunanu_model")
}

# Whether any variance (or the vertical-transmission paths) differ by sex.
.sex_differs <- function(Vm, Vf, fsex) fsex || !identical(lapply(Vm, unname), lapply(Vf, unname))

# Standard deviation of a component's contribution for each person (n x k),
# by sex.
.sexsd <- function(model, male, ty) {
  n <- length(male); k <- model$k
  out <- matrix(model$sx$f[[ty]], n, k, byrow = TRUE)
  if (any(male)) out[male, ] <- matrix(model$sx$m[[ty]], sum(male), k, byrow = TRUE)
  out
}

# A component's contribution from its basis value(s): males b1; females, for
# components with qualitative sex differences, r b1 + sqrt(1 - r^2) b2; both
# times the sex's standard deviation.
.readout <- function(model, male, ty, b1, b2 = NULL) {
  out <- b1
  if (ty %in% model$qual && !is.null(b2) && any(!male)) {
    r <- model$rmf[[ty]]; f <- !male
    out[f, ] <- sweep(b1[f, , drop = FALSE], 2, r, "*") + sweep(b2[f, , drop = FALSE], 2, sqrt(1 - r^2), "*")
  }
  out * .sexsd(model, male, ty)
}

# A person's own family environment from the F values as a son and as a
# daughter (columns 1..k and k+1..2k when the paths differ by sex).
.f_own <- function(model, Fb, male) {
  k <- model$k
  if (ncol(Fb) == k) return(Fb)
  out <- Fb[, seq_len(k), drop = FALSE]
  if (any(!male)) out[!male, ] <- Fb[!male, k + seq_len(k), drop = FALSE]
  out
}

# Sex main effect added to Y: +d/2 for males and -d/2 for females.
.sex_shift <- function(model, male) {
  if (!any(model$sexmean != 0)) return(0)
  outer(ifelse(male, 0.5, -0.5), model$sexmean)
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

.mating_feasible <- function(Smm, R, Smm_f = Smm) {
  cr <- function(S) { sd <- sqrt(pmax(diag(S), 1e-300)); S / tcrossprod(sd) }
  J <- rbind(cbind(cr(Smm), R), cbind(t(R), cr(Smm_f)))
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
    per_family <- if (.rel_any_extended(spec$design_relatives)) 60 else
      .core_per_family() * (if (identical(spec$design, "adoption")) 1.6 else 1)   # adoption: birth couples too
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
.core_per_family <- function() getOption("nanunanu.core_per_family", 8)

# Models saved by versions before 0.3 (no sex differences): add the fields
# that the expectations now use.
.upgrade_model <- function(model) {
  if (!is.null(model$sx)) return(model)
  k <- model$k
  sdv <- function(V) if (is.null(V)) rep(0, k) else sqrt(diag(V))
  s <- list(Apgs = model$delta, Alat = model$a, E = sdv(model$Ecov))
  for (v in c("S", "TW", "MZ", "D", "AA")) s[[v]] <- sdv(model$Env[[v]])
  cr <- function(V) if (is.null(V)) diag(k) else { d <- sqrt(diag(V)); d[d == 0] <- 1; V / tcrossprod(d) }
  model$sx <- list(m = s, f = s)
  model$Rb <- c(list(Apgs = model$Rg, Alat = model$Rg, E = model$Re %||% cr(model$Ecov)),
                stats::setNames(lapply(c("S", "TW", "MZ", "D", "AA"), function(v) cr(model$Env[[v]])), c("S", "TW", "MZ", "D", "AA")))
  model$rmf <- list(Alat = rep(1, k), S = rep(1, k), TW = rep(1, k)); model$qual <- character(0)
  model$sexmean <- rep(0, k); model$sexfx <- FALSE; model$fsex <- FALSE
  model$fpd <- model$fp; model$fmd <- model$fm
  model$gavg <- list(delta = model$delta, a = model$a, a2 = rep(0, k))
  model$age <- list(fx = FALSE, ref = 40); model$agefx <- FALSE
  model
}
