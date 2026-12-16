# Forward-time simulation engine --------------------------------------------

# Allele frequencies and CV effects -----------------------------------------
.make_effects <- function(spec, model) {
  g <- spec$genetics; k <- model$k
  st <- spec$stratification
  npop <- if (model$strat) 2 else 1
  w <- if (model$strat) c(model$wpop, 1 - model$wpop) else 1
  one_set <- function(M) {
    if (M == 0) return(list(M = 0, maf = numeric(0), freq = matrix(0, 0, npop), alpha = matrix(0, 0, k)))
    maf <- stats::runif(M, g$maf_min, g$maf_max)
    freq <- matrix(maf, M, npop)
    if (model$strat && st$fst > 0) {
      Fs <- st$fst
      for (pp in 1:npop) freq[, pp] <- stats::rbeta(M, maf * (1 - Fs) / Fs, (1 - maf) * (1 - Fs) / Fs)
      freq <- pmin(pmax(freq, 1e-4), 1 - 1e-4)
    }
    B <- matrix(stats::rnorm(M * k), M, k)
    if (M >= k) {
      # exact cross-trait correlation rg among the standardized effects
      B <- B %*% .msqrt_inv(crossprod(B) / M) %*% .msqrt(model$Rg)
    }
    v <- .locus_var(freq, w)
    alpha <- B / sqrt(M * v)
    # rescale so the pooled base-population variance of each score is exactly 1
    V <- .score_cov_base(alpha, freq, w)
    alpha <- alpha %*% .diagm(1 / sqrt(pmax(diag(V), 1e-300)))
    # mean genetic value at base allele frequencies (pooled over populations):
    # subtracted so that genetic values have mean 0 in the base population
    pbar <- as.vector(freq %*% w)
    list(M = M, maf = maf, freq = freq, alpha = alpha, pos = .place_cvs(M),
         center = colSums(alpha * 2 * pbar))
  }
  # dominance and additive-by-additive epistasis (only when they have
  # variance; drawn after the additive effects so as not to change them).
  # Their total variance is shared between the two sets of CVs in proportion
  # to the number of CVs; D at every CV, AA at as many random pairs of CVs
  # (within a set) as the set has CVs.
  nonadd <- function(set, share) {
    if (set$M == 0) return(set)
    pbar <- as.vector(set$freq %*% w)
    draw <- function(M, R) {
      B <- matrix(stats::rnorm(M * k), M, k)
      if (M >= k) B <- B %*% .msqrt_inv(crossprod(B) / M) %*% .msqrt(R)
      B
    }
    scale_to <- function(Wt, v) {   # per-trait variance sum(W^2 v) set to share (a unit-variance
      cur <- colSums(Wt^2 * v)       # basis in total; the contribution is it times the sex's SD)
      Wt %*% .diagm(ifelse(cur > 0, sqrt(share / cur), 0))
    }
    if ("D" %in% model$types) {
      vD <- 4 * pbar^2 * (1 - pbar)^2
      set$dom <- scale_to(draw(set$M, model$Rb$D), vD)
      set$pbar <- pbar
    }
    if ("AA" %in% model$types && set$M >= 2) {
      pr <- t(replicate(set$M, sort(sample.int(set$M, 2))))
      vAA <- (2 * pbar[pr[, 1]] * (1 - pbar[pr[, 1]])) * (2 * pbar[pr[, 2]] * (1 - pbar[pr[, 2]]))
      set$aa_pairs <- matrix(as.integer(pr), ncol = 2)
      set$aa <- scale_to(draw(set$M, model$Rb$AA), vAA)
      set$pbar <- pbar
    }
    set
  }
  obs <- one_set(g$n_cv_pgs)
  lat <- one_set(g$n_cv_latent)
  if (any(c("D", "AA") %in% model$types)) {
    Mt <- obs$M + lat$M
    obs <- nonadd(obs, obs$M / Mt); lat <- nonadd(lat, lat$M / Mt)
  }
  # qualitative sex differences in latent genetic effects: a second,
  # independent set of effects at the latent CVs (females' latent genetic
  # value mixes the two; see .readout)
  extra_effects <- function(set) {   # another independent set of effects at the same CVs
    B <- matrix(stats::rnorm(set$M * k), set$M, k)
    if (set$M >= k) B <- B %*% .msqrt_inv(crossprod(B) / set$M) %*% .msqrt(model$Rg)
    a2 <- B / sqrt(set$M * .locus_var(set$freq, w))
    a2 <- a2 %*% .diagm(1 / sqrt(pmax(diag(.score_cov_base(a2, set$freq, w)), 1e-300)))
    list(alpha = a2, center = colSums(a2 * 2 * as.vector(set$freq %*% w)))
  }
  if ("Alat" %in% model$qual && lat$M > 0) {
    x <- extra_effects(lat); lat$alpha2 <- x$alpha; lat$center2 <- x$center
  }
  # qualitative change with age: a second (age) basis of effects for every
  # set (sets of the age basis: obs$alpha_a, lat$alpha_a, lat$alpha2_a)
  if (.age_rot(model, "Apgs")) {
    if (obs$M > 0) { x <- extra_effects(obs); obs$alpha_a <- x$alpha; obs$center_a <- x$center }
    if (lat$M > 0) { x <- extra_effects(lat); lat$alpha_a <- x$alpha; lat$center_a <- x$center }
    if (!is.null(lat$alpha2)) { x <- extra_effects(lat); lat$alpha2_a <- x$alpha; lat$center2_a <- x$center }
  }
  list(obs = obs, lat = lat, w = w, npop = npop)
}

.cov2cor0 <- function(V) { d <- sqrt(diag(V)); d[d == 0] <- 1; V / tcrossprod(d) }

# Pooled (mixture) genotype variance per locus at base frequencies.
.locus_var <- function(freq, w) {
  m1 <- freq %*% (2 * w)                       # E[x]
  m2 <- (2 * freq * (1 - freq) + 4 * freq^2) %*% w   # E[x^2]
  as.vector(m2 - m1^2)
}

# Exact base-population (linkage equilibrium within populations) covariance of
# genotype scores X %*% W, pooled over populations.
.score_cov_base <- function(W, freq, w) {
  k <- ncol(W); V <- matrix(0, k, k); mu <- matrix(0, length(w), k)
  for (pp in seq_along(w)) {
    het <- 2 * freq[, pp] * (1 - freq[, pp])
    V <- V + w[pp] * crossprod(W, W * het)
    mu[pp, ] <- colSums(W * 2 * freq[, pp])
  }
  mbar <- colSums(mu * w)
  for (pp in seq_along(w)) V <- V + w[pp] * tcrossprod(mu[pp, ] - mbar)
  V
}

# Generations ---------------------------------------------------------------
.new_ids <- function(ctx, n) { ids <- ctx$next_id + seq_len(n); ctx$next_id <- ctx$next_id + n; ids }

# Fb: family environment (n x k, or n x 2k: as a son and as a daughter when
# the paths differ by sex). Envb: named list of unit-variance basis draws of the
# environmental types present (E, and S, TW, MZ when used; S2 and TW2 for
# qualitative sex differences; Sa, S2a and Ea for qualitative change with
# age), each n x k. The bases of F, S, TW and MZ are kept (bF, bS, ...)
# because co-twins and adoptive siblings share them.
#
# gen$comp holds the components at the reference age; for components that
# change qualitatively with age, gen$a2_<type> holds the part of the second
# (age) basis (see R/age.R), from which the components at any age follow.
.assemble <- function(gen, model, eff, Fb, Envb, P) {
  n <- gen$n; k <- model$k
  male <- gen$male == 1
  comp <- matrix(0, n, model$C, dimnames = list(NULL, model$cols))
  ci <- function(ty) (match(ty, model$types) - 1) * k + seq_len(k)
  score <- function(alpha, center, Hp, Hm) sweep(score_haps_cpp(Hp, alpha) + score_haps_cpp(Hm, alpha), 2, center)
  a2 <- list()
  if (eff$obs$M > 0) {
    comp[, ci("Apgs")] <- .readout(model, male, "Apgs", score(eff$obs$alpha, eff$obs$center, gen$Hop, gen$Hom))
    if (!is.null(eff$obs$alpha_a))
      a2$Apgs <- .readout(model, male, "Apgs", score(eff$obs$alpha_a, eff$obs$center_a, gen$Hop, gen$Hom))
  }
  if (eff$lat$M > 0) {
    sc <- function(a, c) if (is.null(a)) NULL else score(a, c, gen$Hlp, gen$Hlm)
    comp[, ci("Alat")] <- .readout(model, male, "Alat", sc(eff$lat$alpha, eff$lat$center), sc(eff$lat$alpha2, eff$lat$center2))
    if (!is.null(eff$lat$alpha_a))
      a2$Alat <- .readout(model, male, "Alat", sc(eff$lat$alpha_a, eff$lat$center_a), sc(eff$lat$alpha2_a, eff$lat$center2_a))
  }
  # dominance and AA epistasis, from the genotypes
  nonadd <- function(set, Hp, Hm) {
    out <- matrix(0, n, k); outaa <- matrix(0, n, k)
    if (!is.null(set$dom)) out <- dom_score_cpp(Hp, Hm, set$dom, set$pbar)
    if (!is.null(set$aa)) outaa <- aa_score_cpp(Hp, Hm, set$aa_pairs, set$aa, set$pbar)
    list(D = out, AA = outaa)
  }
  if (any(c("D", "AA") %in% model$types)) {
    na <- nonadd(eff$obs, gen$Hop, gen$Hom)
    if (eff$lat$M > 0) { nl <- nonadd(eff$lat, gen$Hlp, gen$Hlm); na$D <- na$D + nl$D; na$AA <- na$AA + nl$AA }
    if ("D" %in% model$types) comp[, ci("D")] <- .readout(model, male, "D", na$D)
    if ("AA" %in% model$types) comp[, ci("AA")] <- .readout(model, male, "AA", na$AA)
  }
  comp[, ci("F")] <- .f_own(model, Fb, male)
  gen$bF <- Fb
  for (ty in intersect(.env_types, model$types)) {
    b2 <- Envb[[paste0(ty, "2")]]
    comp[, ci(ty)] <- .readout(model, male, ty, Envb[[ty]], b2)
    if (!is.null(Envb[[paste0(ty, "a")]])) a2[[ty]] <- .readout(model, male, ty, Envb[[paste0(ty, "a")]], Envb[[paste0(ty, "2a")]])
    if (ty != "E") for (b in c("", "2", "a", "2a")) if (!is.null(Envb[[paste0(ty, b)]])) gen[[paste0("b", ty, b)]] <- Envb[[paste0(ty, b)]]
  }
  if (model$strat) comp[, ci("P")] <- P
  gen$comp <- comp
  for (ty in names(a2)) gen[[paste0("a2_", ty)]] <- a2[[ty]]
  .finish_person(gen, model)
}

# Y (sum of the components at the reference age plus the sex main effect),
# and the mating and parenting phenotypes (at the marriage ages and the
# parents' ages at their children's births) from gen$comp (for all rows, or
# the given rows).
.finish_person <- function(gen, model, rows = NULL) {
  k <- model$k
  ci <- function(ty) (match(ty, model$types) - 1) * k + seq_len(k)
  sel <- function(x) if (is.null(rows)) x else x[rows, , drop = FALSE]
  comp <- sel(gen$comp)
  male <- (if (is.null(rows)) gen$male else gen$male[rows]) == 1
  Y <- matrix(0, nrow(comp), k)
  for (ty in model$types) Y <- Y + comp[, ci(ty), drop = FALSE]
  Y <- Y + .sex_shift(model, male)
  colnames(Y) <- paste0("Y_", model$traits)
  if (isTRUE(model$agefx)) {
    A2 <- list(); for (ty in model$age$rot) if (!is.null(gen[[paste0("a2_", ty)]])) A2[[ty]] <- sel(gen[[paste0("a2_", ty)]])
    MP <- .comp_at(model, comp, A2, .age_by_sex(model, male, "marriage")) %*% t(model$W)
    PP <- .comp_at(model, comp, A2, .age_by_sex(model, male, "parenting")) %*% t(model$V)
  } else { MP <- comp %*% t(model$W); PP <- comp %*% t(model$V) }
  colnames(MP) <- paste0("MP_", rownames(model$W)); colnames(PP) <- paste0("PP_", rownames(model$V))
  if (is.null(rows)) { gen$Y <- Y; gen$MP <- MP; gen$PP <- PP }
  else { gen$Y[rows, ] <- Y; gen$MP[rows, ] <- MP; gen$PP[rows, ] <- PP }
  gen
}

# Unit-variance basis draws of the environmental components for n new
# people. With 'counts' (children per couple, in birth order), S (and S2) are
# drawn once per couple and shared by its children.
.draw_env <- function(model, n, counts = NULL) {
  out <- list()
  tys <- intersect(.env_types, model$types)
  q <- intersect(c("S", "TW"), intersect(model$qual, tys))
  ag <- Filter(function(ty) .age_rot(model, ty), intersect(c("S", "E"), tys))
  tys <- c(tys, paste0(q, rep("2", length(q))), paste0(ag, rep("a", length(ag))), paste0(intersect(ag, q), rep("2a", length(intersect(ag, q)))))
  for (ty in tys) {
    R <- model$Rb[[sub("2?a?$", "", ty)]]
    if (ty %in% c("S", "S2", "Sa", "S2a") && !is.null(counts)) {
      s <- .rmvn(sum(counts > 0), R)
      out[[ty]] <- s[rep(seq_len(nrow(s)), counts[counts > 0]), , drop = FALSE]
    } else out[[ty]] <- .rmvn(n, R)
  }
  out
}

.pop_env <- function(model, anc) {
  if (!model$strat) return(NULL)
  outer(anc - model$wpop, model$dvec)
}

.make_gen0 <- function(spec, model, eff, ctx, n) {
  male <- stats::rbinom(n, 1, 0.5)
  if (model$strat) {
    n1 <- round(model$wpop * n)
    pop <- sample(c(rep(1L, n1), rep(2L, n - n1)))
  } else pop <- rep(1L, n)
  anc <- as.numeric(pop == 1L)
  gen <- list(n = n, id = .new_ids(ctx, n), father = integer(n), mother = integer(n),
              gp = matrix(0L, n, 4), male = male, pop = pop, anc = anc,
              father_row = integer(n), mother_row = integer(n))
  gen$Hop <- draw_haps_cpp(n, eff$obs$freq, pop)
  gen$Hom <- draw_haps_cpp(n, eff$obs$freq, pop)
  if (eff$lat$M > 0) {
    gen$Hlp <- draw_haps_cpp(n, eff$lat$freq, pop)
    gen$Hlm <- draw_haps_cpp(n, eff$lat$freq, pop)
  }
  Fb <- .rmvn(n, model$VF0)
  .assemble(gen, model, eff, Fb, .draw_env(model, n), .pop_env(model, anc))
}

# Assortative mating ---------------------------------------------------------
.msqrt_inv <- function(S) {
  S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE)
  v <- pmax(e$values, max(e$values) * 1e-10)
  e$vectors %*% (1 / sqrt(v) * t(e$vectors))
}

.cca_init <- function(Zm, Zf, Rt) {
  n <- nrow(Zm)
  if (all(Rt == 0)) return(sample.int(n))
  Smi <- .msqrt_inv(crossprod(Zm) / n); Sfi <- .msqrt_inv(crossprod(Zf) / n)
  sv <- svd(Smi %*% Rt %*% Sfi)
  u <- Smi %*% sv$u[, 1]; v <- Sfi %*% sv$v[, 1]
  d <- min(sv$d[1], 0.999)
  a <- as.vector(Zm %*% u); b <- as.vector(Zf %*% v)
  t1 <- stats::rnorm(n); t2 <- d * t1 + sqrt(1 - d^2) * stats::rnorm(n)
  row_of_male <- order(t1)[rank(a, ties.method = "random")]
  fem_for_row <- integer(n); fem_for_row[order(t2)] <- order(b)
  fem_for_row[row_of_male]
}

# Pair males and females in one mating pool.
.pair_pool <- function(gen, males, females, Rt, tol = 5e-4) {
  nm <- length(males); nf <- length(females)
  n <- min(nm, nf)
  if (n < 2) return(NULL)
  if (nm > n) males <- sample(males, n)
  if (nf > n) females <- sample(females, n)
  relM <- cbind(gen$father[males], gen$gp[males, , drop = FALSE], if (!is.null(gen$tag)) gen$tag[males])
  relF <- cbind(gen$father[females], gen$gp[females, , drop = FALSE], if (!is.null(gen$tag)) gen$tag[females])
  storage.mode(relM) <- "integer"; storage.mode(relF) <- "integer"
  m <- ncol(gen$MP)
  if (all(Rt == 0)) {
    Zm <- matrix(0, n, 1); Zf <- matrix(0, n, 1)
    perm <- sample.int(n)
    res <- am_swap_cpp(Zm, Zf, matrix(0, 1, 1), perm - 1L, relM, relF, TRUE, 1, 0)
  } else {
    Zm <- .pstd(gen$MP[males, , drop = FALSE]); Zf <- .pstd(gen$MP[females, , drop = FALSE])
    perm <- .cca_init(Zm, Zf, Rt)
    res <- am_swap_cpp(Zm, Zf, Rt, perm - 1L, relM, relF, TRUE, tol, 400)
  }
  fem <- females[res$perm + 1L]
  list(couples = data.frame(m = males, f = fem),
       stats = c(n = n, max_dev = res$max_dev, accepted = res$accepted,
                 repaired = res$repaired, related_remaining = res$related_remaining))
}

.mate <- function(gen, model, Rt, cross_mating = 0) {
  males <- which(gen$male == 1L); females <- which(gen$male == 0L)
  pools <- list()
  if (model$strat) {
    # cross_mating = proportion of all couples that join the two populations,
    # split equally between the two directions; each population contributes
    # the same number of people to cross-population couples, so neither
    # population mates at a lower rate than the other.
    m1 <- males[gen$pop[males] == 1]; m2 <- males[gen$pop[males] == 2]
    f1 <- females[gen$pop[females] == 1]; f2 <- females[gen$pop[females] == 2]
    sm <- function(x, n) if (n <= 0) integer(0) else if (length(x) == 1) x else sample(x, n)
    c12 <- min(round(cross_mating * gen$n / 4), length(m1), length(f2))
    c21 <- min(round(cross_mating * gen$n / 4), length(m2), length(f1))
    xm1 <- sm(m1, c12); xf2 <- sm(f2, c12); xm2 <- sm(m2, c21); xf1 <- sm(f1, c21)
    pools[[1]] <- list(m = setdiff(m1, xm1), f = setdiff(f1, xf1))
    pools[[2]] <- list(m = setdiff(m2, xm2), f = setdiff(f2, xf2))
    if (c12 > 0) pools[[3]] <- list(m = xm1, f = xf2)
    if (c21 > 0) pools[[length(pools) + 1]] <- list(m = xm2, f = xf1)
  } else pools[[1]] <- list(m = males, f = females)
  if (!is.null(gen$tag) && any(gen$tag != 0)) pools <- .split_tagged(pools, gen$tag)
  res <- lapply(pools, function(pl) .pair_pool(gen, pl$m, pl$f, Rt))
  res <- Filter(Negate(is.null), res)
  couples <- do.call(rbind, lapply(res, `[[`, "couples"))
  st <- do.call(rbind, lapply(res, `[[`, "stats"))
  list(couples = couples,
       stats = c(n_couples = nrow(couples), n_unmated = gen$n - 2 * nrow(couples),
                 max_dev = max(st[, "max_dev"]), related_remaining = sum(st[, "related_remaining"])))
}

# People with a non-zero tag (members of sampled families) may not marry one
# another. Each mating pool is split so that tagged men are matched with a
# random set of untagged women, tagged women with a random set of untagged
# men, and the rest with each other; every sub-pool is matched to the full
# assortative-mating target, so tagged people's spouses are as similar to
# them as anyone else's.
.split_tagged <- function(pools, tag) {
  out <- list()
  for (pl in pools) {
    tm <- pl$m[tag[pl$m] != 0]; tf <- pl$f[tag[pl$f] != 0]
    um <- pl$m[tag[pl$m] == 0]; uf <- pl$f[tag[pl$f] == 0]
    sm <- function(x, n) if (n <= 0 || !length(x)) integer(0) else if (length(x) <= n) x else x[sample.int(length(x), n)]
    uf1 <- sm(uf, length(tm)); um1 <- sm(um, length(tf))
    out[[length(out) + 1]] <- list(m = tm, f = uf1)
    out[[length(out) + 1]] <- list(m = um1, f = tf)
    out[[length(out) + 1]] <- list(m = setdiff(um, um1), f = setdiff(uf, uf1))
  }
  out
}

# Reproduction ---------------------------------------------------------------
.allocate_offspring <- function(ncouples, Nt, plan) {
  if (plan$distribution == "poisson") return(as.vector(stats::rmultinom(1, Nt, rep(1, ncouples))))
  cnt <- rep(plan$nfix, ncouples)
  d <- Nt - sum(cnt)
  if (d > 0) {
    add <- d %/% ncouples; cnt <- cnt + add; r <- d - add * ncouples
    if (r > 0) { i <- sample.int(ncouples, r); cnt[i] <- cnt[i] + 1L }
  } else if (d < 0) {
    while (d < 0) {
      pos <- which(cnt > 0); i <- sample(pos, min(-d, length(pos)))
      cnt[i] <- cnt[i] - 1L; d <- d + length(i)
    }
  }
  cnt
}

# kseed: NULL for free recombination, or the keyed-RNG seed for meiosis on
# the genetic map (pedigree generations). counts: children per couple (drawn
# from the offspring distribution when NULL).
.reproduce <- function(par, couples, model, eff, Nt, ctx, kseed = NULL, counts = NULL) {
  cnt <- if (is.null(counts)) .allocate_offspring(nrow(couples), Nt, model$plan) else counts
  fr <- rep(couples$m, cnt); mr <- rep(couples$f, cnt)
  n <- length(fr)
  anc <- (par$anc[fr] + par$anc[mr]) / 2
  pop <- ifelse(anc > 0.5, 1L, ifelse(anc < 0.5, 2L, sample(1:2, n, replace = TRUE)))
  child <- list(n = n, id = .new_ids(ctx, n), father = par$id[fr], mother = par$id[mr],
                gp = cbind(par$father[fr], par$mother[fr], par$father[mr], par$mother[mr]),
                male = stats::rbinom(n, 1, 0.5), pop = pop, anc = anc,
                father_row = fr, mother_row = mr)
  gf <- .gametes(child$id, 1, kseed); gm <- .gametes(child$id, 0, kseed)
  child$Hop <- .transmit_set(par$Hop, par$Hom, fr, gf, 1, eff$obs$pos)
  child$Hom <- .transmit_set(par$Hop, par$Hom, mr, gm, 0, eff$obs$pos)
  if (eff$lat$M > 0) {
    child$Hlp <- .transmit_set(par$Hlp, par$Hlm, fr, gf, 1, eff$lat$pos)
    child$Hlm <- .transmit_set(par$Hlp, par$Hlm, mr, gm, 0, eff$lat$pos)
  }
  Fb <- .f_from_parents(model, par$PP[fr, , drop = FALSE], par$PP[mr, , drop = FALSE])
  child <- .assemble(child, model, eff, Fb, .draw_env(model, n, cnt), .pop_env(model, anc))
  list(child = child, counts = cnt)
}

# A child's family environment from the father's and the mother's parenting
# phenotypes: as a son and, when the paths differ by sex, as a daughter.
.f_from_parents <- function(model, PPf, PPm) {
  Fs <- PPf %*% t(model$fp) + PPm %*% t(model$fm)
  if (!isTRUE(model$fsex)) return(Fs)
  cbind(Fs, PPf %*% t(model$fpd) + PPm %*% t(model$fmd))
}

# Generation summaries --------------------------------------------------------
.gen_summary <- function(gen, g, model, eff) {
  X <- cbind(gen$comp, gen$Y)
  mu <- colMeans(X); V <- .pcov(X)
  nm <- colnames(X)
  ut <- which(upper.tri(V, diag = TRUE), arr.ind = TRUE)
  out <- rbind(
    data.frame(generation = g, statistic = "mean", var1 = nm, var2 = "", value = mu),
    data.frame(generation = g, statistic = "cov", var1 = nm[ut[, 1]], var2 = nm[ut[, 2]], value = V[ut]),
    data.frame(generation = g, statistic = "N", var1 = "", var2 = "", value = gen$n))
  if (model$strat) {
    out <- rbind(out, data.frame(generation = g, statistic = "mean_ancestry_pop1", var1 = "", var2 = "", value = mean(gen$anc)))
    p1 <- gen$pop == 1
    if (any(p1) && any(!p1)) {
      for (j in seq_along(model$traits))
        out <- rbind(out, data.frame(generation = g, statistic = "mean_difference_pop1_minus_pop2",
                                     var1 = colnames(gen$Y)[j], var2 = "",
                                     value = mean(gen$Y[p1, j]) - mean(gen$Y[!p1, j])))
    }
  }
  out
}

.mating_summary <- function(gen, mt, g, Rt) {
  cp <- mt$couples
  Zm <- gen$MP[cp$m, , drop = FALSE]; Zf <- gen$MP[cp$f, , drop = FALSE]
  Rr <- stats::cor(Zm, Zf)
  Ry <- stats::cor(gen$Y[cp$m, , drop = FALSE], gen$Y[cp$f, , drop = FALSE])
  mk <- function(M, stat, pre1, pre2) {
    ij <- expand.grid(i = seq_len(nrow(M)), j = seq_len(ncol(M)))
    data.frame(generation = g, statistic = stat,
               var1 = paste0(pre1, sub("^(MP_|Y_)", "", rownames(M))[ij$i]),
               var2 = paste0(pre2, sub("^(MP_|Y_)", "", colnames(M))[ij$j]),
               value = M[cbind(ij$i, ij$j)])
  }
  dimnames(Rt) <- dimnames(Rr)
  rbind(mk(Rr, "mate_cor_mating_phenotype", "male_", "female_"),
        mk(Rt, "mate_cor_target", "male_", "female_"),
        mk(Ry, "mate_cor_Y", "male_", "female_"),
        data.frame(generation = g, statistic = names(mt$stats), var1 = "", var2 = "",
                   value = as.numeric(mt$stats)))
}
