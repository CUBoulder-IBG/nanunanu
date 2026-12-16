# Age moderation ---------------------------------------------------------------
#
# A component's contribution at age t is
#     sd * sqrt(m(t)) * (cos theta(t) b1 + sin theta(t) b2)
# where b1 and b2 are two independent unit-variance basis values that a person
# carries for life (for genetic components: scores of two independent sets of
# effects at the same causal variants), sd is the component's standard
# deviation at the reference age (for the person's sex), and
#   u(t)      = 1 - exp(-t / tau), tau = half_change_age / log(2): the share of
#               the lifetime change that has happened by age t (it slows with
#               age: half by half_change_age, three quarters by twice that);
#   theta(t)  = kappa (u(t) - u(ref)): the rotation (qualitative change), 0 at
#               the reference age, with cos(theta(young_age)) =
#               correlation_young, so that the component at ages t1 and t2
#               correlates cos(theta(t1) - theta(t2));
#   m(t)      = 1 + (ratio - 1) (u(ref) - u(t)) / (u(ref) - u(young)): the
#               variance relative to the reference age (quantitative change),
#               1 at the reference age and 'ratio' at young_age.
# At the reference age a component is sd * b1, so the variances in 'variance',
# the specified PGS (the PGS-CV score of b1) and the GWAS all refer to the
# reference age.

# Settings group of each component type: variance ratio key and rotation key.
.age_ratio_key <- c(Apgs = "A_pgs", Alat = "A_latent", F = "F", S = "S", E = "E")
.age_rot_key <- c(Apgs = "A", Alat = "A", S = "S", E = "E")

.build_age <- function(spec, k, log) {
  a <- spec$age; ag <- spec$ages
  out <- list(fx = FALSE, ref = a$reference_age %||% 40)
  if (is.null(a)) return(out)
  ratio <- lapply(.age_ratio_key, function(v) a$variance_ratio_young[[v]] %||% rep(1, k))
  rc <- lapply(c(A = "A", S = "S", E = "E"), function(v) a$correlation_young[[v]] %||% rep(1, k))
  fx <- any(unlist(ratio) != 1) || any(unlist(rc) < 1)
  if (!fx) return(out)
  if (a$young_age >= a$reference_age) {
    .err(log, "age$young_age", sprintf("must be below age: reference_age (%g)", a$reference_age)); return(NULL)
  }
  tau <- a$half_change_age / log(2)
  u <- function(t) 1 - exp(-t / tau)
  uref <- u(a$reference_age); du <- uref - u(a$young_age)
  # the variance multiplier must stay positive at all ages (it is linear in
  # u, so checking birth and old age suffices)
  for (ty in names(ratio)) {
    r <- ratio[[ty]]
    m0 <- 1 + (r - 1) * uref / du; minf <- 1 + (r - 1) * (uref - 1) / du
    bad <- which(m0 < 0 | minf < 0)
    if (length(bad))
      .err(log, paste0("age$variance_ratio_young$", .age_ratio_key[[ty]]),
           sprintf("a ratio of %g implies a negative variance at %s (the variance changes with age along the same curve as the rotation; see ?nanunanu, 'Age moderation'). Use a ratio closer to 1.",
                   r[bad[1]], if (m0[bad[1]] < 0) "birth" else "old age"))
  }
  if (.log_has_errors(log)) return(NULL)
  rot <- names(.age_rot_key)[vapply(names(.age_rot_key), function(ty) any(rc[[.age_rot_key[[ty]]]] < 1), logical(1))]
  list(fx = TRUE, ref = a$reference_age, young = a$young_age, tau = tau, uref = uref, du = du,
       ratio = ratio, rc = rc, kappa = lapply(rc, function(r) acos(pmin(pmax(r, -1), 1)) / du), rot = rot,
       marriage = c(m = ag$marriage_male %||% 28, f = ag$marriage_female %||% 26),
       parenting = c(m = ag$father_mean %||% 30, f = ag$mother_mean %||% 28))
}

# Age multipliers of a component type for people of ages t (vector): g1 (of
# the first basis) and g2 (of the second), each length(t) x k. Without age
# moderation g1 = 1, g2 = 0.
.age_g <- function(model, ty, t) {
  a <- model$age; k <- model$k; n <- length(t)
  if (!isTRUE(a$fx) || !(ty %in% names(.age_ratio_key))) return(list(g1 = matrix(1, n, k), g2 = matrix(0, n, k)))
  x <- (a$uref - (1 - exp(-t / a$tau))) / a$du           # 0 at the reference age, 1 at young_age
  m <- pmax(1 + outer(x, a$ratio[[ty]] - 1), 0)
  kap <- if (ty %in% a$rot) a$kappa[[.age_rot_key[[ty]]]] else rep(0, k)
  th <- -outer(x * a$du, kap)                               # kappa (u(t) - u(ref))
  list(g1 = sqrt(m) * cos(th), g2 = sqrt(m) * sin(th))
}

# Whether a component type rotates with age (has a second basis).
.age_rot <- function(model, ty) isTRUE(model$age$fx) && ty %in% model$age$rot

# Components of people at ages t (vector, recycled) from their components at
# the reference age (comp, n x C) and the second-basis parts A2 (named list,
# one n x k matrix per rotating type, already scaled by the sex's SD).
.comp_at <- function(model, comp, A2, t) {
  if (!isTRUE(model$agefx)) return(comp)
  n <- nrow(comp); k <- model$k
  t <- rep_len(t, n)
  ci <- function(ty) (match(ty, model$types) - 1) * k + seq_len(k)
  out <- comp
  for (ty in intersect(names(.age_ratio_key), model$types)) {
    g <- .age_g(model, ty, t)
    out[, ci(ty)] <- g$g1 * comp[, ci(ty), drop = FALSE]
    if (!is.null(A2[[ty]])) out[, ci(ty)] <- out[, ci(ty)] + g$g2 * A2[[ty]]
  }
  out
}

# Per-person ages at which the mating (marriage) and parenting phenotypes are
# evaluated, by sex.
.age_by_sex <- function(model, male, what) {
  a <- model$age[[what]]
  if (is.null(a)) return(rep(model$age$ref, length(male)))
  ifelse(male == 1, a[["m"]], a[["f"]])
}

# Recompute the components and Y of family-data rows at each person's age
# (column 'age'), from the components at the reference age and the hidden
# second-basis columns (.a2_<type>_<trait>), which are then removed.
.apply_ages <- function(d, model) {
  hid <- grep("^\\.a2_", names(d), value = TRUE)
  if (!isTRUE(model$agefx)) { if (length(hid)) d[hid] <- NULL; return(d) }
  df <- as.data.frame(d)
  tr <- model$traits
  comp <- as.matrix(df[, model$cols, drop = FALSE])
  A2 <- list()
  for (ty in model$age$rot) if (ty %in% model$types) A2[[ty]] <- as.matrix(df[, paste0(".a2_", ty, "_", tr), drop = FALSE])
  ca <- .comp_at(model, comp, A2, df$age)
  df[, model$cols] <- ca
  k <- model$k
  Y <- matrix(0, nrow(df), k)
  for (ty in model$types) Y <- Y + ca[, (match(ty, model$types) - 1) * k + seq_len(k), drop = FALSE]
  Y <- Y + .sex_shift(model, df$male == 1)
  df[, paste0("Y_", tr)] <- Y
  df[hid] <- NULL
  if (data.table::is.data.table(d)) data.table::as.data.table(df) else df
}

# Hidden second-basis columns for family-data rows (removed by .apply_ages).
.a2_cols <- function(gen, rows, model) {
  if (!isTRUE(model$agefx)) return(NULL)
  out <- NULL
  for (ty in model$age$rot) {
    x <- gen[[paste0("a2_", ty)]]
    if (is.null(x)) next
    x <- x[rows, , drop = FALSE]; colnames(x) <- paste0(".a2_", ty, "_", model$traits)
    out <- cbind(out, x)
  }
  out
}

# Typical age of each generation of a template family (generation offsets
# -2 .. 1 relative to the index generation), from the 'ages' settings.
.typical_ages <- function(spec_ages) {
  m <- spec_ages$index_generation$mean %||% 44
  gap <- ((spec_ages$mother_mean %||% 28) + (spec_ages$father_mean %||% 30)) / 2
  c("-2" = m + 2 * gap, "-1" = m + gap, "0" = m, "1" = max(m - gap, 0))
}
