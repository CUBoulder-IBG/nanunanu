# Extended-family designs (ETFD, EFD, adoption) ------------------------------
#
# After the forward simulation reaches the index generation G, families are
# chosen around index couples in generation G-1 (the index's parents):
#   ETFD: one child of each index couple gets a co-twin (MZ or DZ);
#   EFD:  index couples with at least two children (an ordinary sibship);
#   adoption: a child of a "birth" couple is placed with an unrelated
#         "adoptive" index couple and raised as one of its children.
# The index generation then mates (with assortative mating, like every other
# generation) and the index children are born (generation G+1). Each extended
# family holds: the index sibship (with twins or the adoptee), their parents,
# all four grandparents, the parents' siblings (aunts and uncles) and their
# spouses, their children (cousins), the spouses and children of the index
# sibship, and the spouses' parents and siblings (in-laws); with adoption also
# the adoptee's birth parents and biological siblings.
#
# Every person belongs to at most one family. Families are chosen so that
# their blood cores (index sibship, parents, grandparents, aunts and uncles)
# never overlap; a spouse or in-law who already belongs to another family is
# left out of the later family (as a relative who did not take part) and
# counted in the log. Sampled people are not allowed to marry one another.

.ext_designs <- c("etfd", "efd", "adoption")

# Rows of the children of each couple in the next generation (children are
# stored couple by couple, in couple order).
.couple_children <- function(counts) {
  first <- cumsum(c(1, counts))[-(length(counts) + 1)]
  lapply(seq_along(counts), function(c) if (counts[c] > 0) first[c] + seq_len(counts[c]) - 1 else integer(0))
}

# Index of sibships within a generation: people with the same two parents.
.sibships <- function(gen) {
  key <- paste(gen$father_row, gen$mother_row)
  split(seq_len(gen$n), key)[key]
}

# Append new people (a list with the same per-person fields) to a generation.
.append_people <- function(gen, add) {
  fields <- c("id", "father", "mother", "male", "pop", "anc", "father_row", "mother_row",
              "rear_father", "rear_mother", "tag")
  for (f in fields) if (!is.null(gen[[f]]) || !is.null(add[[f]])) gen[[f]] <- c(gen[[f]], add[[f]])
  # every per-person matrix (haplotypes, components, phenotypes, basis values)
  for (f in names(gen)) if (is.matrix(gen[[f]]) && nrow(gen[[f]]) == gen$n) gen[[f]] <- rbind(gen[[f]], add[[f]])
  gen$n <- gen$n + add$n
  gen
}

# Keep only the given rows of a generation (to free memory once the people
# who are needed later are known). Row-indexed links (father_row, ...) into
# this generation from other generations are not updated, so call this only
# after they are no longer used.
.subset_gen <- function(gen, rows) {
  if (is.null(gen)) return(NULL)
  n <- gen$n
  for (f in names(gen)) {
    x <- gen[[f]]
    if (is.matrix(x) && nrow(x) == n) gen[[f]] <- x[rows, , drop = FALSE]
    else if (is.atomic(x) && length(x) == n && n > 1) gen[[f]] <- x[rows]
  }
  gen$n <- length(rows)
  gen
}

# Co-twins for the given rows of the index generation (twin1). mz: logical.
.add_cotwins <- function(tgt, par, rows, mz, model, eff, ctx) {
  n <- length(rows)
  k <- model$k
  ci <- function(ty) (match(ty, model$types) - 1) * k + seq_len(k)
  ids <- .new_ids(ctx, n)
  tw <- list(n = n, id = ids, father = tgt$father[rows], mother = tgt$mother[rows],
             gp = tgt$gp[rows, , drop = FALSE], male = ifelse(mz, tgt$male[rows], stats::rbinom(n, 1, 0.5)),
             pop = tgt$pop[rows], anc = tgt$anc[rows], father_row = tgt$father_row[rows],
             mother_row = tgt$mother_row[rows])
  fr <- tgt$father_row[rows]; mr <- tgt$mother_row[rows]
  dz <- !mz
  gf <- .gametes(ids[dz], 1, ctx$kseed); gm <- .gametes(ids[dz], 0, ctx$kseed)
  newhap <- function(set, Hp_t, Hm_t, H1, H2, pos) {
    out <- Hp_t; out2 <- Hm_t
    if (any(dz)) {
      out[dz, ] <- .transmit_set(H1, H2, fr[dz], gf, 1, pos)
      out2[dz, ] <- .transmit_set(H1, H2, mr[dz], gm, 0, pos)
    }
    list(out, out2)
  }
  h <- newhap("obs", tgt$Hop[rows, , drop = FALSE], tgt$Hom[rows, , drop = FALSE], par$Hop, par$Hom, eff$obs$pos)
  tw$Hop <- h[[1]]; tw$Hom <- h[[2]]
  if (eff$lat$M > 0) {
    h <- newhap("lat", tgt$Hlp[rows, , drop = FALSE], tgt$Hlm[rows, , drop = FALSE], par$Hlp, par$Hlm, eff$lat$pos)
    tw$Hlp <- h[[1]]; tw$Hlm <- h[[2]]
  }
  # twins share their family environment and the basis values of S and TW
  # (so opposite-sex twins differ only by the sex-specific read-out), MZ
  # twins also MZ
  Fb <- tgt$bF[rows, , drop = FALSE]
  envd <- .draw_env(model, n)
  for (b in c("S", "S2", "Sa", "S2a", "TW", "TW2")) if (!is.null(envd[[b]])) envd[[b]] <- tgt[[paste0("b", b)]][rows, , drop = FALSE]
  if ("MZ" %in% model$types && any(mz)) envd$MZ[mz, ] <- tgt$bMZ[rows[mz], , drop = FALSE]
  tw <- .assemble(tw, model, eff, Fb, envd, .pop_env(model, tw$anc))
  tw$rear_father <- tw$father; tw$rear_mother <- tw$mother
  tw
}

# Re-rear an adoptee with an adoptive couple: F from the adoptive parents'
# parenting phenotypes, S shared with the adoptive siblings (or new).
.adopt <- function(tgt, par, row, adoptive_m, adoptive_f, sib_row, model, eff, birth_m, birth_f, bF = 0) {
  k <- model$k
  ci <- function(ty) (match(ty, model$types) - 1) * k + seq_len(k)
  male <- tgt$male[row] == 1
  # family environment: from the adoptive (rearing) parents, or a proportion
  # bF of it from the birth parents (e.g. prenatal influences)
  PPm <- (1 - bF) * par$PP[adoptive_m, , drop = FALSE] + bF * par$PP[birth_m, , drop = FALSE]
  PPf <- (1 - bF) * par$PP[adoptive_f, , drop = FALSE] + bF * par$PP[birth_f, , drop = FALSE]
  Fb <- .f_from_parents(model, PPm, PPf)
  tgt$bF[row, ] <- Fb
  tgt$comp[row, ci("F")] <- .f_own(model, Fb, male)
  if ("S" %in% model$types) {
    for (b in c("S", "S2", "Sa", "S2a")) {
      fld <- paste0("b", b)
      if (is.null(tgt[[fld]])) next
      tgt[[fld]][row, ] <- if (!is.na(sib_row)) tgt[[fld]][sib_row, ] else .rmvn(1, model$Rb$S)
    }
    bs <- function(b) if (!is.null(tgt[[b]])) tgt[[b]][row, , drop = FALSE]
    tgt$comp[row, ci("S")] <- .readout(model, male, "S", bs("bS"), bs("bS2"))
    if (!is.null(tgt$a2_S)) tgt$a2_S[row, ] <- .readout(model, male, "S", bs("bSa"), bs("bS2a"))
  }
  tgt <- .finish_person(tgt, model, row)
  tgt$rear_father[row] <- par$id[adoptive_m]; tgt$rear_mother[row] <- par$id[adoptive_f]
  tgt
}

# Selective placement: re-pair the birth couples with the adoptive couples so
# that a placement index of the two couples (the weighted sum of both
# parents' traits) correlates about r: both sorted, after adding noise to the
# birth couples' index (normal noise with SD sqrt(1/r^2 - 1) times the
# index SD gives a correlation of r).
.selective_placement <- function(fams, par, couples, model, ad) {
  r <- ad$selective_placement
  w <- rep_len(unlist(ad$placement_weights), model$k)
  idx <- function(c) as.vector((par$Y[couples$m[c], , drop = FALSE] + par$Y[couples$f[c], , drop = FALSE]) %*% w)
  A <- vapply(fams, function(x) x$couple, numeric(1)); B <- vapply(fams, function(x) x$birth, numeric(1))
  Ia <- idx(A); Ib <- idx(B)
  noisy <- Ib + stats::rnorm(length(Ib), 0, stats::sd(Ib) * sqrt(1 / r^2 - 1))
  newB <- B[order(noisy)][rank(Ia, ties.method = "first")]
  for (i in seq_along(fams)) fams[[i]]$birth <- newB[i]
  fams
}

# Choose index couples (rows of 'couples' in generation G-1) whose blood
# cores do not overlap. Returns, per family, the index couple, the birth
# couple (adoption) and the core rows.
.choose_index <- function(design, par, gp, couples, counts, nf, sib_min = NULL, sib_max = NULL) {
  kids <- .couple_children(counts)
  sib_par <- .sibships(par)                 # siblings of each G-1 person (incl. self)
  claimed_gp <- logical(gp$n); claimed_par <- logical(par$n)
  ok_count <- switch(design, etfd = counts >= 1, efd = counts >= (sib_min %||% 2), adoption = rep(TRUE, length(counts)))
  cand <- sample(which(ok_count))
  birth_cand <- if (design == "adoption") sample(which(counts >= 1)) else integer(0)
  bi <- 1
  fams <- list()
  core_par <- function(c) unique(c(sib_par[[couples$m[c]]], sib_par[[couples$f[c]]]))
  core_gp <- function(c) c(par$father_row[couples$m[c]], par$mother_row[couples$m[c]],
                           par$father_row[couples$f[c]], par$mother_row[couples$f[c]])
  free <- function(c) { cp <- core_par(c); cg <- core_gp(c); !any(claimed_par[cp]) && !any(claimed_gp[cg[cg > 0]]) }
  claim <- function(c) { claimed_par[core_par(c)] <<- TRUE; cg <- core_gp(c); claimed_gp[cg[cg > 0]] <<- TRUE }
  for (c in cand) {
    if (length(fams) >= nf) break
    if (!free(c)) next
    b <- NA_integer_
    if (design == "adoption") {
      claim(c)
      while (bi <= length(birth_cand) && (birth_cand[bi] == c || !free(birth_cand[bi]))) bi <- bi + 1
      if (bi > length(birth_cand)) break
      b <- birth_cand[bi]; bi <- bi + 1
      claimed_par[c(couples$m[b], couples$f[b])] <- TRUE
    } else claim(c)
    ix <- NULL
    if (design == "efd" && !is.null(sib_max) && length(kids[[c]]) > sib_max) ix <- kids[[c]][sort(sample.int(length(kids[[c]]), sib_max))]
    fams[[length(fams) + 1]] <- list(couple = c, birth = b, index = ix)
  }
  list(fams = fams, kids = kids)
}

# Children (G+1) of the index sibship: one draw per couple from the offspring
# distribution.
.index_children <- function(tgt, couples_G, index_rows, model, eff, ctx) {
  keep <- couples_G$m %in% index_rows | couples_G$f %in% index_rows
  cpl <- couples_G[keep, , drop = FALSE]
  pl <- model$plan
  cnt <- if (pl$distribution == "poisson") stats::rpois(nrow(cpl), pl$lambda) else rep(pl$nfix, nrow(cpl))
  if (sum(cnt) == 0) return(list(gen = NULL, couples = cpl, counts = cnt))
  rp <- .reproduce(tgt, cpl, model, eff, NA, ctx, kseed = ctx$kseed, counts = cnt)
  list(gen = rp$child, couples = cpl, counts = cnt)
}

# Build the member list of every family. Returns a data frame with one row per
# person: famid, g (generation object name), row, role, side, cotwin (ID),
# zygosity, adopted.
.family_members <- function(design, sel, couples, gens, matesG, kidsG, twins, adoptees, relatives = "core") {
  grp <- .rel_groups(relatives)
  has <- function(g) g %in% grp
  gp <- gens$gp; par <- gens$par; tgt <- gens$tgt
  kids <- sel$kids
  sib_par <- .sibships(par)
  sib_tgt <- .sibships(tgt)
  spouse_par <- rep(NA_integer_, par$n); spouse_par[couples$m] <- couples$f; spouse_par[couples$f] <- couples$m
  couple_of_par <- rep(NA_integer_, par$n); couple_of_par[couples$m] <- seq_len(nrow(couples)); couple_of_par[couples$f] <- seq_len(nrow(couples))
  spouse_tgt <- rep(NA_integer_, tgt$n); spouse_tgt[matesG$m] <- matesG$f; spouse_tgt[matesG$f] <- matesG$m
  kid_rows <- if (!is.null(kidsG$gen)) .couple_children(kidsG$counts) else list()
  kid_of_couple <- rep(NA_integer_, tgt$n)
  if (nrow(kidsG$couples)) { kid_of_couple[kidsG$couples$m] <- seq_len(nrow(kidsG$couples)); kid_of_couple[kidsG$couples$f] <- seq_len(nrow(kidsG$couples)) }
  # who is already in a family, per generation (separate vectors updated with
  # <<-, which R does in place; a list or environment of vectors would be
  # copied at every update)
  nn <- function(g) if (is.null(gens[[g]])) 0L else gens[[g]]$n
  cl_gp <- logical(nn("gp")); cl_par <- logical(nn("par")); cl_tgt <- logical(nn("tgt")); cl_kid <- logical(nn("kid"))
  is_claimed <- function(g, r) switch(g, gp = cl_gp[r], par = cl_par[r], tgt = cl_tgt[r], kid = cl_kid[r])
  do_claim <- function(g, r) switch(g, gp = cl_gp[r] <<- TRUE, par = cl_par[r] <<- TRUE,
                                    tgt = cl_tgt[r] <<- TRUE, kid = cl_kid[r] <<- TRUE)
  # output columns, preallocated and grown by doubling (growing them one
  # family at a time would copy them over and over)
  cap <- max(1000L, 64L * length(sel$fams)); nout <- 0L
  o_famid <- integer(cap); o_g <- character(cap); o_row <- integer(cap)
  o_role <- character(cap); o_side <- character(cap); o_adopted <- integer(cap)
  dropped <- 0L
  # Two passes: the first only marks every family's core (blood relatives of
  # the index pair and the index sibship) as taken, so that a core member of
  # one family is never listed as, e.g., an aunt's spouse in another family;
  # the second lists everyone, dropping non-core relatives already listed.
  pass <- 1L
  add <- function(f, g, rows, role, side = "", adopted = 0L, core = FALSE) {
    rows <- rows[!is.na(rows) & rows > 0]
    if (!length(rows)) return(integer(0))
    if (pass == 1L) { if (core) do_claim(g, rows); return(if (core) rows else integer(0)) }
    if (!core) {
      cl <- is_claimed(g, rows)
      dropped <<- dropped + sum(cl)
      rows <- rows[!cl]
      if (!length(rows)) return(integer(0))
    }
    do_claim(g, rows)
    nr <- length(rows)
    if (nout + nr > cap) {
      cap <<- 2L * (nout + nr)
      length(o_famid) <<- cap; length(o_g) <<- cap; length(o_row) <<- cap
      length(o_role) <<- cap; length(o_side) <<- cap; length(o_adopted) <<- cap
    }
    k <- nout + seq_len(nr)
    o_famid[k] <<- f; o_g[k] <<- g; o_row[k] <<- rows
    o_role[k] <<- role; o_side[k] <<- side; o_adopted[k] <<- adopted
    nout <<- nout + nr
    rows
  }
  for (pass in 1:2) for (f in seq_along(sel$fams)) {
    c <- sel$fams[[f]]$couple
    pf <- couples$m[c]; pm <- couples$f[c]
    # grandparents
    if (has("grandparents")) {
      add(f, "gp", par$father_row[pf], "grandfather", "paternal", core = TRUE)
      add(f, "gp", par$mother_row[pf], "grandmother", "paternal", core = TRUE)
      add(f, "gp", par$father_row[pm], "grandfather", "maternal", core = TRUE)
      add(f, "gp", par$mother_row[pm], "grandmother", "maternal", core = TRUE)
    }
    # parents (rearing parents in the adoption design)
    add(f, "par", pf, "father", core = TRUE); add(f, "par", pm, "mother", core = TRUE)
    # aunts and uncles, their spouses and children (cousins)
    if (has("aunts_uncles")) for (sd in c("paternal", "maternal")) {
      p0 <- if (sd == "paternal") pf else pm
      au <- setdiff(sib_par[[p0]], p0)
      add(f, "par", au, "aunt_uncle", sd, core = TRUE)
      for (a in au) {
        sp <- spouse_par[a]
        add(f, "par", sp, "aunt_uncle_spouse", sd)
        cc <- couple_of_par[a]
        if (!is.na(cc) && has("cousins")) add(f, "tgt", kids[[cc]], "cousin", sd)
      }
    }
    # index sibship (all the couple's children, or the sampled ones)
    idx <- sel$fams[[f]]$index %||% kids[[c]]
    if (design == "etfd") idx <- c(idx, twins$row2[twins$famid == f])
    adopted_row <- if (design == "adoption") adoptees$row[adoptees$famid == f] else integer(0)
    add(f, "tgt", idx, "index", core = TRUE)
    if (length(adopted_row)) add(f, "tgt", adopted_row, "index", adopted = 1L, core = TRUE)
    if (design == "adoption") {
      b <- sel$fams[[f]]$birth
      add(f, "par", couples$m[b], "birth_father", core = TRUE)
      add(f, "par", couples$f[b], "birth_mother", core = TRUE)
      add(f, "tgt", setdiff(kids[[b]], adopted_row), "biological_sibling")
    }
    # spouses of the index sibship, their parents and siblings; index children
    for (i in c(idx, adopted_row)) {
      sp <- spouse_tgt[i]
      if (!is.na(sp) && has("index_spouses")) {
        got <- add(f, "tgt", sp, "index_spouse")
        if (length(got) && has("spouse_family")) {
          add(f, "par", tgt$father_row[sp], "spouse_father")
          add(f, "par", tgt$mother_row[sp], "spouse_mother")
          add(f, "tgt", setdiff(sib_tgt[[sp]], sp), "spouse_sibling")
        }
      }
      kc <- kid_of_couple[i]
      if (!is.na(kc) && has("index_children")) add(f, "kid", kid_rows[[kc]], "index_child")
    }
  }
  k <- seq_len(nout)
  mem <- data.frame(famid = o_famid[k], g = o_g[k], row = o_row[k], role = o_role[k], side = o_side[k],
                    adopted = o_adopted[k], stringsAsFactors = FALSE)
  attr(mem, "dropped") <- dropped
  mem
}

.gen_offset <- c(ggp = -3L, gp = -2L, par = -1L, tgt = 0L, kid = 1L)

# One data frame row per family member (phenotypes, components, IDs).
.member_rows <- function(mem, gens, model, spouse_ids) {
  parts <- lapply(split(seq_len(nrow(mem)), mem$g), function(ii) {
    g <- mem$g[ii[1]]; gen <- gens[[g]]; r <- mem$row[ii]
    rf <- if (!is.null(gen$rear_father)) gen$rear_father[r] else gen$father[r]
    rm <- if (!is.null(gen$rear_mother)) gen$rear_mother[r] else gen$mother[r]
    d <- data.frame(Famid = mem$famid[ii], ID = gen$id[r], Father_ID = gen$father[r], Mother_ID = gen$mother[r],
                    Rearing_Father_ID = rf, Rearing_Mother_ID = rm,
                    Spouse_ID = spouse_ids[[g]][r], role = mem$role[ii], side = mem$side[ii],
                    generation = .gen_offset[[g]], male = gen$male[r], adopted = mem$adopted[ii],
                    .ord = ii, stringsAsFactors = FALSE)
    if (model$strat) { d$pop <- gen$pop[r]; d$ancestry_pop1 <- gen$anc[r] }
    x <- cbind(d, gen$Y[r, , drop = FALSE], gen$comp[r, , drop = FALSE],
               gen$MP[r, , drop = FALSE], gen$PP[r, , drop = FALSE])
    a2 <- .a2_cols(gen, r, model)
    if (is.null(a2)) x else cbind(x, a2)
  })
  d <- do.call(rbind, parts)
  d <- d[order(d$.ord), ]
  d$.ord <- NULL
  rownames(d) <- NULL
  d
}

# Ages (cross-sectional): one index person per family gets an age drawn from
# the anchor distribution; everyone else follows from mothers' ages at birth
# and spouses' age differences. People whose age comes out negative (index
# children not yet born) are flagged for removal.
.assign_ages <- function(d, ages) {
  n <- nrow(d)
  age <- rep(NA_real_, n)
  byid <- split(seq_len(n), paste(d$Famid, d$ID))
  rowof <- function(f, id) { r <- byid[paste(f, id)]; vapply(r, function(z) if (is.null(z)) NA_integer_ else z[1], integer(1)) }
  bm <- function(m) pmax(14, pmin(48, stats::rnorm(m, ages$mother_mean, ages$sd)))
  diffp <- function(m) stats::rnorm(m, ages$father_mean - ages$mother_mean, 3)
  # anchor
  idx <- which(d$role == "index" & d$adopted == 0)
  if (!length(idx)) idx <- which(d$role %in% "index")
  anc <- idx[!duplicated(d$Famid[idx])]
  age[anc] <- pmax(0, stats::rnorm(length(anc), ages$index_generation$mean, ages$index_generation$sd))
  mo <- rowof(d$Famid, d$Mother_ID); fa <- rowof(d$Famid, d$Father_ID)
  rmo <- rowof(d$Famid, d$Rearing_Mother_ID)
  sp <- rowof(d$Famid, d$Spouse_ID)
  cot <- if (!is.null(d$Cotwin_ID)) rowof(d$Famid, d$Cotwin_ID) else rep(NA_integer_, n)
  for (pass in 1:12) {
    before <- sum(!is.na(age))
    # co-twins share the age
    i <- which(is.na(age) & !is.na(cot) & !is.na(age[cot])); age[i] <- age[cot[i]]
    # mother from a child (biological, and rearing mother for adoptees)
    for (link in list(mo, rmo)) {
      i <- which(!is.na(age) & !is.na(link) & is.na(age[link]))
      i <- i[!duplicated(link[i])]
      age[link[i]] <- age[i] + bm(length(i))
    }
    # spouses (husband older on average)
    i <- which(!is.na(age) & !is.na(sp) & is.na(age[sp]))
    i <- i[!duplicated(sp[i])]
    age[sp[i]] <- age[i] + ifelse(d$male[i] == 1, -1, 1) * diffp(length(i))
    # children from the mother; then from the father if the mother is absent
    i <- which(is.na(age) & !is.na(mo) & !is.na(age[mo])); age[i] <- age[mo[i]] - bm(length(i))
    i <- which(is.na(age) & is.na(mo) & !is.na(fa) & !is.na(age[fa])); age[i] <- age[fa[i]] - bm(length(i)) - diffp(length(i))
    i <- which(is.na(age) & !is.na(rmo) & !is.na(age[rmo])); age[i] <- age[rmo[i]] - bm(length(i))
    if (sum(!is.na(age)) == before) break
  }
  # anyone still unanchored (e.g. a founder with no anchored relative)
  i <- which(is.na(age)); age[i] <- pmax(0, stats::rnorm(length(i), ages$index_generation$mean + ages$mother_mean * (-d$generation[i]), ages$index_generation$sd))
  round(age, 1)
}

# Kinship (coefficient) matrices within each family, from the pedigree of
# the family members (people outside the family count as unrelated founders),
# and the list of pairs of genetic relatives with their relationship.
.relative_pairs <- function(d) {
  # d must be sorted by family and generation (parents before children)
  key <- paste(d$Famid, d$ID)
  rw <- function(ids) { r <- match(paste(d$Famid, ids), key); ifelse(is.na(r), -1L, r - 1L) }
  clone <- if (!is.null(d$Cotwin_ID)) ifelse(d$zygosity == "MZ", rw(d$Cotwin_ID), -1L) else rep(-1L, nrow(d))
  clone[clone >= seq_len(nrow(d)) - 1L] <- -1L          # only the second twin copies the first
  r <- relative_pairs_cpp(as.integer(d$Famid), as.integer(rw(d$Father_ID)), as.integer(rw(d$Mother_ID)), as.integer(clone))
  if (!length(r$row1)) return(NULL)
  p <- data.frame(row1 = r$row1 + 1L, row2 = r$row2 + 1L, expected = r$expected,
                  gdiff = abs(d$generation[r$row1 + 1L] - d$generation[r$row2 + 1L]), lineal = r$lineal)
  p$relationship <- .relationship_label(p)
  p
}

.relationship_label <- function(p) {
  r <- round(p$expected, 4); d <- p$gdiff
  lab <- paste0("relatives (expected relatedness ", r, ", ", d, " generation", ifelse(d == 1, "", "s"), " apart)")
  lab[p$lineal & d == 1] <- "parent-offspring"
  lab[p$lineal & d == 2] <- "grandparent-grandchild"
  lab[p$lineal & d == 3] <- "great-grandparent"
  nl <- !p$lineal
  lab[nl & d == 0 & r == 1] <- "MZ twins"
  lab[nl & d == 0 & r == 0.5] <- "full siblings (incl. DZ twins)"
  lab[nl & d == 0 & r == 0.25] <- "half siblings (genetically; e.g. children of MZ twins)"
  lab[nl & d == 0 & r == 0.125] <- "first cousins"
  lab[nl & d == 1 & r == 0.5] <- "avuncular via an MZ twin"
  lab[nl & d == 1 & r == 0.25] <- "avuncular (aunt/uncle-niece/nephew)"
  lab[nl & d == 1 & r == 0.0625] <- "first cousins once removed"
  lab[nl & d == 2 & r == 0.125] <- "great-avuncular"
  lab
}

# The extended-design part of one replicate: twins or adoptions, mating of the
# index generation, index children, family assembly, ages, relatives' pihat,
# the held-out GWAS sample and the haplotype bundle.
.run_extended <- function(spec, model, eff, ctx, gens, couples, counts, couples_gp, logl) {
  design <- spec$design
  ggp <- gens$ggp; gp <- gens$gp; par <- gens$par; tgt <- gens$tgt
  nf <- spec$n_families
  sel <- .choose_index(design, par, gp, couples, counts, nf, spec$index_sibship$min, spec$index_sibship$max)
  if (length(sel$fams) < nf)
    logl <- c(logl, sprintf("WARNING: only %d non-overlapping families could be formed (requested %d); enlarge population: size",
                            length(sel$fams), nf))
  if (design == "adoption" && spec$adoption$selective_placement > 0)
    sel$fams <- .selective_placement(sel$fams, par, couples, model, spec$adoption)
  .memtrace("choose_index")
  kids <- sel$kids
  tgt$rear_father <- tgt$father; tgt$rear_mother <- tgt$mother
  tgt$tag <- integer(tgt$n)
  famc <- vapply(sel$fams, `[[`, integer(1), "couple")

  twins <- data.frame(famid = integer(0), row1 = integer(0), row2 = integer(0), zygosity = character(0))
  adoptees <- data.frame(famid = integer(0), row = integer(0))
  if (design == "etfd") {
    r1 <- vapply(famc, function(c) { k <- kids[[c]]; if (length(k) == 1) k else sample(k, 1) }, numeric(1))
    mz <- stats::runif(length(r1)) < 0.5
    cot <- .add_cotwins(tgt, par, r1, mz, model, eff, ctx)
    cot$tag <- integer(cot$n)
    r2 <- tgt$n + seq_len(cot$n)
    tgt <- .append_people(tgt, cot)
    twins <- data.frame(famid = seq_along(famc), row1 = r1, row2 = r2, zygosity = ifelse(mz, "MZ", "DZ"))
  }
  if (design == "adoption") {
    rows <- integer(0)
    for (f in seq_along(sel$fams)) {
      b <- sel$fams[[f]]$birth; c <- sel$fams[[f]]$couple
      kb <- kids[[b]]; ad <- if (length(kb) == 1) kb else sample(kb, 1)
      ka <- kids[[c]]; sib <- if (length(ka)) ka[1] else NA_integer_
      tgt <- .adopt(tgt, par, ad, couples$m[c], couples$f[c], sib, model, eff,
                    couples$m[b], couples$f[b], spec$adoption$birth_parent_F)
      rows <- c(rows, ad)
    }
    adoptees <- data.frame(famid = seq_along(sel$fams), row = rows)
  }

  # people of the index generation who belong to sampled families by blood
  sib_par <- .sibships(par)
  couple_of_par <- rep(NA_integer_, par$n)
  couple_of_par[couples$m] <- seq_len(nrow(couples)); couple_of_par[couples$f] <- seq_len(nrow(couples))
  index_rows <- c(unlist(lapply(sel$fams, function(x) x$index %||% kids[[x$couple]])), twins$row2, adoptees$row)
  blood <- index_rows
  if ("cousins" %in% .rel_groups(spec$design_relatives)) for (c in famc) for (p0 in c(couples$m[c], couples$f[c])) for (a in setdiff(sib_par[[p0]], p0)) {
    cc <- couple_of_par[a]; if (!is.na(cc)) blood <- c(blood, kids[[cc]])
  }
  tgt$tag[unique(blood)] <- -1L     # sampled people may not marry one another

  # mating of the index generation and the index children
  cm <- if (model$strat) spec$stratification$cross_mating else 0
  matesG <- .mate(tgt, model, model$Rseq[[length(model$Rseq)]], cm)
  logl <- c(logl, sprintf("index generation: N = %d (including co-twins), couples = %d, max mating deviation = %.5f",
                          tgt$n, matesG$stats["n_couples"], matesG$stats["max_dev"]))
  .memtrace("mating G")
  kidsG <- .index_children(tgt, matesG$couples, index_rows, model, eff, ctx)
  gens <- list(ggp = ggp, gp = gp, par = par, tgt = tgt, kid = kidsG$gen)

  mem <- .family_members(design, sel, couples, gens, matesG$couples, kidsG, twins, adoptees, spec$design_relatives)
  logl <- c(logl, sprintf("families: %d; people: %d; relatives left out because they already belong to another family: %d",
                          length(sel$fams), nrow(mem), attr(mem, "dropped")))
  sid <- function(gen, cp) { s <- integer(gen$n); if (!is.null(cp) && nrow(cp)) { s[cp$m] <- gen$id[cp$f]; s[cp$f] <- gen$id[cp$m] }; s }
  spouse_ids <- list(gp = sid(gp, couples_gp), par = sid(par, couples), tgt = sid(tgt, matesG$couples),
                     kid = if (!is.null(kidsG$gen)) integer(kidsG$gen$n))
  .memtrace("family members")
  d <- .member_rows(mem, gens, model, spouse_ids)
  d$Cotwin_ID <- 0; d$zygosity <- ""
  if (nrow(twins)) {
    i1 <- match(tgt$id[twins$row1], d$ID); i2 <- match(tgt$id[twins$row2], d$ID)
    d$Cotwin_ID[i1] <- d$ID[i2]; d$Cotwin_ID[i2] <- d$ID[i1]
    d$zygosity[i1] <- twins$zygosity; d$zygosity[i2] <- twins$zygosity
  }
  d$age <- .assign_ages(d, spec$ages)
  # relatives at the ends of the pedigree whose computed age is negative were
  # not yet born when the family was measured
  unborn <- d$role %in% c("index_child", "cousin", "spouse_sibling", "biological_sibling") & d$age < 0
  if (any(unborn)) {
    logl <- c(logl, sprintf("%d relatives (%s) were not yet born at the time of measurement and are left out",
                            sum(unborn), paste(sprintf("%s %d", names(table(d$role[unborn])), table(d$role[unborn])), collapse = ", ")))
    d <- d[!unborn, ]
  }
  d$age <- pmax(d$age, 0)
  # traits and components at each person's age (age moderation)
  d <- .apply_ages(d, model)
  first <- c("Famid", "ID", "Father_ID", "Mother_ID", "Rearing_Father_ID", "Rearing_Mother_ID", "Spouse_ID",
             "Cotwin_ID", "zygosity", "role", "side", "generation", "age", "male", "adopted")
  d <- d[, c(first, setdiff(names(d), first))]
  if (design != "adoption") d$Rearing_Father_ID <- d$Rearing_Mother_ID <- d$adopted <- NULL
  if (design != "etfd") d$Cotwin_ID <- d$zygosity <- NULL

  .memtrace("member rows")
  # free the people of earlier generations who are no longer needed: keep
  # family members and their parents (for haplotypic PGS)
  keep_ids <- unique(c(d$ID, d$Father_ID, d$Mother_ID))
  ggp <- .subset_gen(ggp, which(ggp$id %in% keep_ids))
  gp <- .subset_gen(gp, which(gp$id %in% keep_ids))
  par <- .subset_gen(par, which(par$id %in% keep_ids))
  gens <- NULL; sel <- NULL; mem <- NULL; spouse_ids <- NULL
  invisible(gc())
  .memtrace("freed earlier generations")

  # pihat for pairs of genetic relatives
  pihat <- NULL
  if (isTRUE(spec$output$pihat)) {
    cols <- intersect(c("Famid", "ID", "Father_ID", "Mother_ID", "generation", "male", "Cotwin_ID", "zygosity"), names(d))
    dp <- d[, cols]
    dp$.real <- TRUE
    # parents who link sampled relatives but are not sampled themselves (for
    # example the grandparents when aunts and uncles are sampled without
    # them) enter the pedigree as unsampled founders, so that the relatives'
    # relationship and IBD sharing are traced through them
    lk <- rbind(data.frame(Famid = d$Famid, ID = d$Father_ID, generation = d$generation - 1L, male = 1L),
                data.frame(Famid = d$Famid, ID = d$Mother_ID, generation = d$generation - 1L, male = 0L))
    lk <- lk[lk$ID > 0 & !paste(lk$Famid, lk$ID) %in% paste(d$Famid, d$ID), ]
    shared <- table(paste(lk$Famid, lk$ID))
    lk <- lk[paste(lk$Famid, lk$ID) %in% names(shared)[shared >= 2] & !duplicated(paste(lk$Famid, lk$ID)), ]
    if (nrow(lk)) {
      ph <- dp[rep(1, nrow(lk)), ]
      ph$Famid <- lk$Famid; ph$ID <- lk$ID; ph$Father_ID <- 0; ph$Mother_ID <- 0
      ph$generation <- lk$generation; ph$male <- lk$male; ph$.real <- FALSE
      if (!is.null(ph$Cotwin_ID)) { ph$Cotwin_ID <- 0; ph$zygosity <- "" }
      dp <- rbind(dp, ph)
    }
    dp <- dp[order(dp$Famid, dp$generation), ]
    pairs <- .relative_pairs(dp)
    if (!is.null(pairs)) pairs <- pairs[dp$.real[pairs$row1] & dp$.real[pairs$row2], , drop = FALSE]
    if (!is.null(pairs) && nrow(pairs)) {
      key <- paste(dp$Famid, dp$ID)
      pr <- function(ids) { r <- match(paste(dp$Famid, ids), key); ifelse(is.na(r), 0L, r) }
      ped <- data.frame(family = dp$Famid, id = dp$ID, father_row = pr(dp$Father_ID), mother_row = pr(dp$Mother_ID),
                        clone_row = if (!is.null(dp$Cotwin_ID)) ifelse(dp$zygosity == "MZ", pr(dp$Cotwin_ID), 0L) else 0L)
      # an MZ co-twin copies the genome of whichever twin comes first
      cl <- ped$clone_row > seq_len(nrow(ped)); ped$clone_row[cl] <- 0L
      ib <- .ibd_pairs(ped, cbind(pairs$row1, pairs$row2), ctx$kseed, eff)
      pihat <- data.frame(Famid = dp$Famid[pairs$row1], ID1 = dp$ID[pairs$row1], ID2 = dp$ID[pairs$row2],
                          relationship = pairs$relationship, expected = pairs$expected, ib)
    }
  }

  .memtrace("pihat")
  # held-out GWAS sample: people of the index generation outside the families
  # who are not siblings of anyone in a family (one per sibship). More
  # distant relatives (cousins) of family members may be included, as in a
  # real GWAS drawn from the same population.
  in_fam <- d$ID[d$generation == 0]
  trow <- match(in_fam, tgt$id); trow <- trow[!is.na(trow)]
  used_par <- unique(c(tgt$father[trow], tgt$mother[trow]))
  cand <- which(!(tgt$father %in% used_par) & !(tgt$mother %in% used_par) & !(tgt$id %in% d$ID))
  cand <- cand[!duplicated(paste(tgt$father[cand], tgt$mother[cand]))]
  nh <- spec$gwas$n_heldout
  ho <- if (length(cand) <= nh) cand else sample(cand, nh)
  if (length(ho) < nh) logl <- c(logl, sprintf("WARNING: only %d held-out GWAS individuals were available (requested %d)", length(ho), nh))
  gw <- .gwas(tgt, ho, model, eff)

  .memtrace("gwas")
  # haplotype bundle: family members and their parents
  rows_of <- function(gen, ids) { if (is.null(gen)) integer(0) else { r <- match(ids, gen$id); r[!is.na(r)] } }
  ids_all <- unique(c(d$ID, d$Father_ID, d$Mother_ID))
  people <- .hap_people(list(ggp, gp, par, tgt, kidsG$gen),
                        lapply(list(ggp, gp, par, tgt, kidsG$gen), rows_of, ids = ids_all), eff)
  idx <- d$role == "index"
  # PGS calibration (make_pgs) uses the traits at the reference age, as in the population
  hb <- .bundle(people, calib_ids = d$ID[idx], calib_Y = tgt$Y[match(d$ID[idx], tgt$id), , drop = FALSE],
                score_ids = d$ID, eff, model)
  hb$trio_ages <- .trio_ages(d)
  .memtrace("hap bundle")
  d <- as.data.frame(.add_binary(d, model))
  rel <- .relatives_table(model, d, spec$adoption)
  list(data = data.table::as.data.table(d), gw = gw, hb = hb, pihat = pihat, logl = logl,
       tgt = if (spec$output$generations_back > 0) tgt, matesG = matesG$couples,
       heldout = length(ho), relatives = rel)
}
