# Expected covariances between relatives ---------------------------------------
#
# The joint covariance of the states of all members of a template extended
# family is built step by step, with the same two operations as the
# population recursion:
#   * a child's state is a linear function of the parents' states (A_f, A_m:
#     each haplotype is the average of the parent's two haplotypes; F comes
#     from the parents' parenting phenotypes) plus new noise (segregation noise
#     and new environments). Siblings share the S part of the noise; twins
#     also share TW; MZ twins also share MZ and all genetic noise (they carry
#     the same genome);
#   * a marriage between two people from unrelated lines adds, by the
#     multivariate selection formula (Aitken 1934; the copath of Cloninger
#     1980), cov(x, z_h) V_h^-1 C V_w^-1 cov(z_w, y) between every person x of
#     the husband's line and every person y of the wife's line, where z are
#     the mating phenotypes, V their variances and C the target spousal
#     cross-covariance in that generation.
# Founders of generation t have the population state covariance of that
# generation (from the expected trajectory), so the result follows the
# population through its approach to equilibrium.

.ped_builder <- function(model, traj) {
  st <- traj$st
  S <- st$S; k <- st$k
  G <- model$G
  rs <- model$rscale
  sig_t <- function(t) traj$sigs[[min(t, length(traj$sigs) - 1) + 1]]
  R_t <- function(t) .R_gen(model, t, sig_t(t), st)
  # noise blocks shared by siblings / DZ / MZ twins
  blocks <- st$blocks
  sidx <- st$sidx
  share_mask <- function(type) {
    b <- character(0)
    Sb <- c("S", "S2", "Sa", "S2a")       # S and its sex and age bases
    if (type %in% c("sib", "dz", "mz")) b <- c(b, intersect(c(Sb, "P"), blocks))
    if (type == "adopt") b <- c(b, intersect(Sb, blocks))     # adoptive siblings share S only
    if (type %in% c("dz", "mz")) b <- c(b, intersect(c("TW", "TW2"), blocks))
    if (type == "mz") b <- c(b, intersect("MZ", blocks), grep("^H", blocks, value = TRUE))   # and the whole genome
    i <- unlist(lapply(b, sidx))
    M <- matrix(0, S, S); M[i, i] <- st$Nz[i, i]
    M
  }
  Fr <- c(sidx("F"), if (st$fsex) sidx("Fd"))     # F as a son (and as a daughter)
  e <- new.env()
  e$n <- 0; e$J <- matrix(0, 0, 0); e$t <- integer(0); e$male <- integer(0); e$name <- character(0)
  e$noise_owner <- integer(0)
  e$fa <- integer(0); e$mo <- integer(0); e$clone <- integer(0)   # genetic parents, MZ co-twin
  ix <- function(p) (p - 1) * S + seq_len(S)
  grow <- function(block_rows, Vnew, name, t, male) {
    n0 <- nrow(e$J)
    J <- matrix(0, n0 + S, n0 + S)
    if (n0) { J[seq_len(n0), seq_len(n0)] <- e$J; J[n0 + seq_len(S), seq_len(n0)] <- block_rows; J[seq_len(n0), n0 + seq_len(S)] <- t(block_rows) }
    J[n0 + seq_len(S), n0 + seq_len(S)] <- Vnew
    e$J <- J; e$n <- e$n + 1; e$t <- c(e$t, t); e$male <- c(e$male, male); e$name <- c(e$name, name)
    e$fa <- c(e$fa, 0L); e$mo <- c(e$mo, 0L); e$clone <- c(e$clone, 0L)
    e$n
  }
  e$founder <- function(name, t, male) grow(if (nrow(e$J)) matrix(0, S, nrow(e$J)) else NULL, sig_t(t), name, t, male)
  e$marry <- function(h, w, t) {
    Rt <- R_t(t)
    if (all(Rt == 0)) return(invisible(NULL))
    Sg <- sig_t(t)
    Sm <- st$WL_m %*% Sg %*% t(st$WL_m); Sf <- st$WL_f %*% Sg %*% t(st$WL_f)
    C <- .diagm(sqrt(diag(Sm))) %*% Rt %*% .diagm(sqrt(diag(Sf)))
    Bh <- e$J[, ix(h), drop = FALSE] %*% t(st$WL_m)   # cov(x, z_h): the husband's mating phenotypes
    Bw <- e$J[, ix(w), drop = FALSE] %*% t(st$WL_f)   # cov(x, z_w): the wife's
    add <- Bh %*% .inv(Sm) %*% C %*% .inv(Sf) %*% t(Bw)
    e$J <- e$J + add + t(add)
    invisible(NULL)
  }
  # child of genetic parents f, m; F from rearing parents rf, rm (default the
  # genetic parents); 'share' = list of list(id = sibling, type = sib/dz/mz)
  # (bF: proportion of F coming from the genetic parents when they are not the
  # rearing parents)
  e$child <- function(name, f, m, male, share = list(), rf = f, rm = m, bF = 0) {
    t <- e$t[f] + 1
    Af <- st$Af; Am <- st$Am
    Afg <- Af; Afg[Fr, ] <- 0; Amg <- Am; Amg[Fr, ] <- 0
    # D and AA are set from identity by descent below, not transmitted
    for (ty in intersect(c("D", "AA"), model$types)) { Afg[sidx(ty), ] <- 0; Amg[sidx(ty), ] <- 0 }
    Afr <- matrix(0, S, S); Afr[Fr, ] <- Af[Fr, ]
    Amr <- matrix(0, S, S); Amr[Fr, ] <- Am[Fr, ]
    terms <- list(list(Afg, f), list(Amg, m), list((1 - bF) * Afr, rf), list((1 - bF) * Amr, rm))
    if (bF > 0) terms <- c(terms, list(list(bF * Afr, f), list(bF * Amr, m)))
    rows <- matrix(0, S, nrow(e$J))
    for (tm in terms) rows <- rows + tm[[1]] %*% e$J[ix(tm[[2]]), , drop = FALSE]
    V <- matrix(0, S, S)
    for (a in terms) for (b in terms) V <- V + a[[1]] %*% e$J[ix(a[[2]]), ix(b[[2]]), drop = FALSE] %*% t(b[[1]])
    V <- V + st$Nz
    for (ty in intersect(c("D", "AA"), model$types)) V[sidx(ty), sidx(ty)] <- model$Rb[[ty]]
    for (sh in share) rows[, ix(sh$id)] <- rows[, ix(sh$id)] + share_mask(sh$type)
    id <- grow(rows, (V + t(V)) / 2, name, t, male)
    e$fa[id] <- f; e$mo[id] <- m
    mzs <- Filter(function(sh) sh$type == "mz", share)
    if (length(mzs)) e$clone[id] <- mzs[[1]]$id
    # D and AA are not transmitted, but relatives share them through
    # identity by descent: set their covariances with everyone so far
    if (any(c("D", "AA") %in% model$types) && id > 1) {
      K <- e$kinship()
      for (j in seq_len(id - 1)) {
        cf <- e$nonadd_coef(id, j, K)
        for (ty in intersect(c("D", "AA"), model$types)) {
          bi <- ix(id)[sidx(ty)]; bj <- ix(j)[sidx(ty)]
          v <- cf[[ty]] * model$Rb[[ty]]
          e$J[bi, bj] <- e$J[bi, bj] + v; e$J[bj, bi] <- e$J[bj, bi] + t(v)
        }
      }
      # the child's F is built from the rearing parents' traits, which include
      # their D and AA, so it covaries with the child's own D and AA
      fi <- ix(id)[Fr]
      for (ty in intersect(c("D", "AA"), model$types)) {
        ti <- ix(id)[sidx(ty)]
        v <- Reduce(`+`, lapply(terms, function(tm) tm[[1]][Fr, , drop = FALSE] %*% e$J[ix(tm[[2]]), ti, drop = FALSE]))
        e$J[fi, ti] <- e$J[fi, ti] + v; e$J[ti, fi] <- e$J[ti, fi] + t(v)
      }
    }
    id
  }
  # kinship coefficients of the template's members (founders unrelated)
  e$kinship <- function() {
    n <- e$n; K <- matrix(0, n, n)
    for (i in seq_len(n)) {
      if (e$clone[i] > 0) { c0 <- e$clone[i]; K[i, ] <- K[c0, ]; K[, i] <- K[, c0]; K[i, i] <- K[c0, c0]; K[i, c0] <- K[c0, i] <- K[c0, c0]; next }
      f <- e$fa[i]; m <- e$mo[i]
      for (j in seq_len(i - 1)) K[i, j] <- K[j, i] <- 0.5 * ((if (f > 0) K[f, j] else 0) + (if (m > 0) K[m, j] else 0))
      K[i, i] <- 0.5 * (1 + (if (f > 0 && m > 0) K[f, m] else 0))
    }
    K
  }
  # dominance (Delta7 = P(IBD2)) and additive-by-additive ((2 theta)^2)
  # coefficients of a pair (non-inbred; ignores the small effects of
  # assortative mating on these components)
  e$nonadd_coef <- function(a, b, K) {
    if (a == b) return(c(D = 1, AA = 1))
    if (e$clone[a] == b || e$clone[b] == a) return(c(D = 1, AA = 1))
    th <- function(x, y) if (x > 0 && y > 0) K[x, y] else 0
    d7 <- th(e$fa[a], e$fa[b]) * th(e$mo[a], e$mo[b]) + th(e$fa[a], e$mo[b]) * th(e$mo[a], e$fa[b])
    c(D = d7, AA = (2 * K[a, b])^2)
  }
  # trait covariance of a and b, read out for the given sexes (1 = male;
  # default: their sexes in the template)
  lys <- function(male) if (male == 1) st$LyS_m else st$LyS_f
  e$ycov <- function(a, b, sa = e$male[a], sb = e$male[b]) lys(sa) %*% e$J[ix(a), ix(b), drop = FALSE] %*% t(lys(sb))
  # the same averaged over pairs of ages (t1 of a, t2 of b; vectors of equal
  # length): a component's read-out at age t is sd (g1(t) Lu1 + g2(t) Lu2),
  # so the average covariance needs only the moments of g1, g2 over the pairs
  sxn <- function(male) if (male == 1) "m" else "f"
  e$ycov_ages <- function(a, b, sa, sb, t1, t2) {
    if (!isTRUE(model$agefx)) return(e$ycov(a, b, sa, sb))
    Jab <- e$J[ix(a), ix(b), drop = FALSE]
    ga <- st$growv(t1); gb <- st$growv(t2); n <- length(t1)
    La <- lapply(st$Lu[[sxn(sa)]], function(L) st$sdr[[sxn(sa)]] * L)
    Lb <- lapply(st$Lu[[sxn(sb)]], function(L) st$sdr[[sxn(sb)]] * L)
    C <- 0
    for (x in 1:2) for (y in 1:2) {
      M <- crossprod(ga[[x]], gb[[y]]) / n
      if (all(M == 0)) next
      C <- C + st$Ly %*% ((La[[x]] %*% Jab %*% t(Lb[[y]])) * M) %*% t(st$Ly)
    }
    C
  }
  # selective placement: link two unrelated couples A and B through a
  # placement index z = w' (Y of both parents) correlated r between them
  # (the same selection formula as for mating)
  e$place <- function(A, B, w, r) {
    if (r == 0) return(invisible(NULL))
    lw <- function(p) as.vector(t(lys(e$male[p])) %*% w)
    covz <- function(P) Reduce(`+`, lapply(P, function(p) e$J[, ix(p), drop = FALSE] %*% lw(p)))
    a <- covz(A); bb <- covz(B)
    va <- sum(vapply(A, function(p) sum(lw(p) * a[ix(p)]), numeric(1)))
    vb <- sum(vapply(B, function(p) sum(lw(p) * bb[ix(p)]), numeric(1)))
    add <- a %*% t(bb) * (r / sqrt(va * vb))
    e$J <- e$J + add + t(add)
    invisible(NULL)
  }
  e
}

# Relationships whose two members are interchangeable: in the sex-specific
# rows, opposite-sex pairs are listed with the male first.
.symmetric_rel <- c("MZ twins", "DZ twins", "siblings", "siblings (index children)",
                    "children of MZ twins", "children of DZ twins")

# Template extended family (generations G-2 .. G+1). 'v' gives the sexes of
# the people of the index generation who have spouses and children in the
# template (1 = male): the MZ pair (mz), the DZ twin (d1) and co-twin (d2).
# Their spouses have the other sex. Returns the builder, the pairs (label,
# first and second person) and the people whose sex does not affect anyone
# else's state ("free": not parents or spouses in the template), whose
# read-out can be taken for either sex.
.rel_template <- function(model, traj, adoption, adopt_opts, v = c(mz = 1, d1 = 1, d2 = 0)) {
  bF <- adopt_opts$birth_parent_F %||% 0; rsp <- adopt_opts$selective_placement %||% 0
  wpl <- rep_len(unlist(adopt_opts$placement_weights %||% 1), model$k)
  G <- model$G
  b <- .ped_builder(model, traj)
  F_ <- function(nm, t, male) b$founder(nm, t, male)
  wed <- function(x, y, t) if (b$male[x] == 1) b$marry(x, y, t) else b$marry(y, x, t)
  kid <- function(nm, x, y, male, share = list()) if (b$male[x] == 1) b$child(nm, x, y, male, share) else b$child(nm, y, x, male, share)
  # grandparents
  gfp <- F_("paternal grandfather", G - 2, 1); gmp <- F_("paternal grandmother", G - 2, 0); b$marry(gfp, gmp, G - 2)
  gfm <- F_("maternal grandfather", G - 2, 1); gmm <- F_("maternal grandmother", G - 2, 0); b$marry(gfm, gmm, G - 2)
  # parents and their siblings
  fa <- b$child("father", gfp, gmp, 1)
  pu <- b$child("paternal uncle", gfp, gmp, 1, list(list(id = fa, type = "sib")))
  pa <- b$child("paternal aunt", gfp, gmp, 0, list(list(id = fa, type = "sib"), list(id = pu, type = "sib")))
  mo <- b$child("mother", gfm, gmm, 0)
  mu <- b$child("maternal uncle", gfm, gmm, 1, list(list(id = mo, type = "sib")))
  ma <- b$child("maternal aunt", gfm, gmm, 0, list(list(id = mo, type = "sib"), list(id = mu, type = "sib")))
  b$marry(fa, mo, G - 1)
  sp <- list()
  for (au in list(pu, pa, mu, ma)) {
    s <- F_(paste("spouse of", b$name[au]), G - 1, 1 - b$male[au])
    wed(au, s, G - 1)
    sp[[length(sp) + 1]] <- s
  }
  cous <- list()
  for (i in 1:4) cous[[i]] <- kid(paste("child of", b$name[list(pu, pa, mu, ma)[[i]]]), list(pu, pa, mu, ma)[[i]], sp[[i]], 1)
  # index sibship: an MZ pair, a DZ pair and an ordinary sibling (pairs between
  # the pairs are ordinary sibling pairs)
  mz1 <- b$child("MZ twin", fa, mo, v[["mz"]])
  mz2 <- b$child("MZ co-twin", fa, mo, v[["mz"]], list(list(id = mz1, type = "mz")))
  dz1 <- b$child("DZ twin", fa, mo, v[["d1"]], list(list(id = mz1, type = "sib"), list(id = mz2, type = "sib")))
  dz2 <- b$child("DZ co-twin", fa, mo, v[["d2"]], list(list(id = mz1, type = "sib"), list(id = mz2, type = "sib"), list(id = dz1, type = "dz")))
  ix_ <- c(mz1, mz2, dz1, dz2)
  sib <- b$child("sibling", fa, mo, 1, lapply(ix_, function(i) list(id = i, type = "sib")))
  # spouses' families, marriages of the index generation, index children
  spf <- F_("spouse's father", G - 1, 1); spm <- F_("spouse's mother", G - 1, 0); b$marry(spf, spm, G - 1)
  sw <- b$child("spouse", spf, spm, 1 - v[["mz"]])
  ssib <- b$child("spouse's sibling", spf, spm, 1, list(list(id = sw, type = "sib")))
  wed(mz1, sw, G)
  k1 <- kid("child", mz1, sw, 1)
  k2 <- kid("child's sibling", mz1, sw, 0, list(list(id = k1, type = "sib")))
  # children of the MZ co-twin and of the DZ twins (each with an unrelated spouse)
  s2 <- F_("spouse of MZ co-twin", G, 1 - v[["mz"]]); wed(mz2, s2, G)
  kmz <- kid("child of MZ co-twin", mz2, s2, 1)
  s3 <- F_("spouse of DZ twin", G, 1 - v[["d1"]]); wed(dz1, s3, G)
  kdz <- kid("child of DZ twin", dz1, s3, 1)
  s4 <- F_("spouse of DZ co-twin", G, 1 - v[["d2"]]); wed(dz2, s4, G)
  kdz2 <- kid("child of DZ co-twin", dz2, s4, 1)
  pfa <- if (v[["mz"]] == 1) mz1 else sw; pmo <- if (v[["mz"]] == 1) sw else mz1

  pairs <- list(
    c("MZ twins", mz1, mz2), c("DZ twins", dz1, dz2), c("siblings", sib, mz1),
    c("father-child", fa, mz1), c("mother-child", mo, mz1), c("spouses (parents)", fa, mo),
    c("spouses (index generation)", mz1, sw),
    c("paternal grandfather-grandchild", gfp, mz1), c("paternal grandmother-grandchild", gmp, mz1),
    c("maternal grandfather-grandchild", gfm, mz1), c("maternal grandmother-grandchild", gmm, mz1),
    c("paternal uncle-nephew", pu, mz1), c("paternal aunt-nephew", pa, mz1),
    c("maternal uncle-nephew", mu, mz1), c("maternal aunt-nephew", ma, mz1),
    c("cousins via paternal uncle", cous[[1]], mz1), c("cousins via paternal aunt", cous[[2]], mz1),
    c("cousins via maternal uncle", cous[[3]], mz1), c("cousins via maternal aunt", cous[[4]], mz1),
    c("paternal uncle's spouse-nephew", sp[[1]], mz1), c("paternal aunt's spouse-nephew", sp[[2]], mz1),
    c("maternal uncle's spouse-nephew", sp[[3]], mz1), c("maternal aunt's spouse-nephew", sp[[4]], mz1),
    c("spouse's father-index", spf, mz1), c("spouse's mother-index", spm, mz1),
    c("spouse's sibling-index", ssib, mz1),
    c("father-child (index generation)", pfa, k1), c("mother-child (index generation)", pmo, k1),
    c("siblings (index children)", k1, k2), c("grandparent-grandchild (index children)", fa, k1),
    c("MZ co-twin-niece/nephew", mz2, k1), c("DZ twin-niece/nephew", dz2, kdz),
    c("children of MZ twins", k1, kmz), c("children of DZ twins", kdz, kdz2),
    c("sibling-niece/nephew", sib, k1), c("MZ co-twin-spouse of MZ twin", mz2, sw),
    c("MZ twin's spouse-niece/nephew", sw, kmz))
  free <- c(unlist(cous), sib, k1, k2, kmz, kdz, kdz2, ssib)
  if (adoption) {
    # a child born to an unrelated couple, adopted at birth by the parents:
    # F from the adoptive parents, S shared with the adoptive siblings
    bf <- F_("birth father", G - 1, 1); bm <- F_("birth mother", G - 1, 0); b$marry(bf, bm, G - 1)
    b$place(c(bf, bm), c(fa, mo), wpl, rsp)
    ad <- b$child("adoptee", bf, bm, 1, lapply(c(ix_, sib), function(i) list(id = i, type = "adopt")), rf = fa, rm = mo, bF = bF)
    bs <- b$child("biological sibling", bf, bm, 1)
    pairs <- c(pairs, list(
      c("adoptive father-adoptee", fa, ad), c("adoptive mother-adoptee", mo, ad),
      c("adoptive siblings", sib, ad), c("birth father-adoptee", bf, ad), c("birth mother-adoptee", bm, ad),
      c("biological siblings reared apart", bs, ad)))
    free <- c(free, ad, bs)
  }
  list(b = b, pairs = pairs, free = free)
}

# Expected covariance of the traits for each kind of relative pair. Rows with
# sex1 = sex2 = "any" pool the sexes: the average, over the possible sexes of
# the two relatives, of the within-sex covariance (the covariance after
# removing sex differences in means). With sex differences in the model
# (by_sex), rows for each combination of the relatives' sexes follow.
# With age moderation, each covariance is averaged over the ages of the pairs
# given by 'ages': a function(relationship, sex1, sex2) returning list(t1, t2)
# (the ages of the first and second relatives of each pair, sexes "male",
# "female" or "any"), or NULL for the typical ages of the template's
# generations (model$age$typical, or 'ages_typical').
.expected_relatives <- function(model, traj = NULL, adoption = TRUE, adopt_opts = NULL, by_sex = isTRUE(model$sexfx),
                                ages = NULL, ages_typical = NULL) {
  if (is.null(traj)) traj <- .expected_trajectory(model, generations = model$G + 1)
  G <- model$G; tr <- model$traits; k <- model$k
  typ <- ages_typical %||% model$age$typical %||% c("-2" = 100, "-1" = 72, "0" = 44, "1" = 15)
  # the template is built for every combination of the sexes of the index-
  # generation twins who have spouses and children in it: even without sex
  # differences in the traits, whether a twin is the husband or the wife
  # matters when the mating target or the vertical-transmission paths are not
  # the same for men and women
  vers <- as.matrix(expand.grid(mz = 1:0, d1 = 1:0, d2 = 1:0))
  sxn <- c("female", "male")
  agef <- isTRUE(model$agefx)
  pair_ages <- function(lab, sa, sb, ga, gb, sym) {
    if (!agef) return(NULL)
    swap <- sym && sa == 0 && sb == 1
    c1 <- if (by_sex) sxn[(if (swap) sb else sa) + 1] else "any"; c2 <- if (by_sex) sxn[(if (swap) sa else sb) + 1] else "any"
    a <- if (is.null(ages)) NULL else ages(lab, c1, c2)
    if (is.null(a) || !length(a$t1)) a <- list(t1 = typ[[as.character(ga)]], t2 = typ[[as.character(gb)]])
    else if (swap) a <- list(t1 = a$t2, t2 = a$t1)
    a
  }
  recs <- list()
  add <- function(lab, sa, sb, C, Va, Vb, w) recs[[length(recs) + 1]] <<- list(lab = lab, sa = sa, sb = sb, C = C, Va = Va, Vb = Vb, w = w)
  for (vi in seq_len(nrow(vers))) {
    tp <- .rel_template(model, traj, adoption, adopt_opts, vers[vi, ])
    b <- tp$b
    sexes <- function(p) if (isTRUE(model$sexfx) && p %in% tp$free) c(1, 0) else b$male[p]
    cv <- function(a, bb, sa, sb, ag) if (is.null(ag)) b$ycov(a, bb, sa, sb) else b$ycov_ages(a, bb, sa, sb, ag$t1, ag$t2)
    for (p in tp$pairs) {
      a <- as.integer(p[2]); bb <- as.integer(p[3])
      sa_ <- sexes(a); sb_ <- sexes(bb)
      for (sa in sa_) for (sb in sb_) {
        ag <- pair_ages(p[1], sa, sb, b$t[a] - G, b$t[bb] - G, p[1] %in% .symmetric_rel)
        add(p[1], sa, sb, cv(a, bb, sa, sb, ag),
            diag(cv(a, a, sa, sa, if (!is.null(ag)) list(t1 = ag$t1, t2 = ag$t1))),
            diag(cv(bb, bb, sb, sb, if (!is.null(ag)) list(t1 = ag$t2, t2 = ag$t2))),
            1 / (nrow(vers) * length(sa_) * length(sb_)))
      }
    }
    for (t in c(G - 2, G - 1, G, G + 1)) {
      i <- which(b$t == t)[1]
      lab <- sprintf("variance (generation %d)", t - G)
      for (s in c(1, 0)) {
        ag <- pair_ages(lab, s, s, t - G, t - G, FALSE)
        if (!is.null(ag)) ag$t2 <- ag$t1
        V <- cv(i, i, s, s, ag)
        add(lab, s, s, V, diag(V), diag(V), 1 / (2 * nrow(vers)))
      }
    }
  }
  labs <- unique(vapply(recs, `[[`, "", "lab"))
  labs <- c(grep("^variance", labs, value = TRUE), grep("^variance", labs, value = TRUE, invert = TRUE))
  row <- function(lab, s1, s2, sel) {
    w <- vapply(sel, `[[`, 0, "w"); w <- w / sum(w)
    C <- Reduce(`+`, Map(function(r, wi) wi * r$C, sel, w))
    Va <- Reduce(`+`, Map(function(r, wi) wi * r$Va, sel, w)); Vb <- Reduce(`+`, Map(function(r, wi) wi * r$Vb, sel, w))
    cr <- if (grepl("^variance", lab)) stats::cov2cor(C) else C / sqrt(outer(Va, Vb))
    data.frame(relationship = lab, sex1 = s1, sex2 = s2, trait1 = rep(tr, k), trait2 = rep(tr, each = k),
               expected_cov = as.vector(C), expected_cor = as.vector(cr), stringsAsFactors = FALSE)
  }
  out <- list()
  for (lab in labs) {
    sel <- Filter(function(r) r$lab == lab, recs)
    out[[length(out) + 1]] <- row(lab, "any", "any", sel)
    if (!by_sex) next
    # orient opposite-sex pairs of interchangeable relatives male first
    if (lab %in% .symmetric_rel) sel <- lapply(sel, function(r) {
      if (r$sa == 0 && r$sb == 1) list(lab = r$lab, sa = 1, sb = 0, C = t(r$C), Va = r$Vb, Vb = r$Va, w = r$w) else r })
    combos <- unique(t(vapply(sel, function(r) c(r$sa, r$sb), numeric(2))))
    combos <- combos[order(-combos[, 1], -combos[, 2]), , drop = FALSE]
    for (j in seq_len(nrow(combos))) {
      cs <- Filter(function(r) r$sa == combos[j, 1] && r$sb == combos[j, 2], sel)
      out[[length(out) + 1]] <- row(lab, sxn[combos[j, 1] + 1], sxn[combos[j, 2] + 1], cs)
    }
  }
  do.call(rbind, out)
}

# Realized covariances for the same kinds of pairs in simulated extended
# families (for checking against .expected_relatives()). Pairs are formed
# within families from the roles; each pair counts once.
.realized_relatives <- function(d, by_sex = FALSE) {
  d <- as.data.frame(d)
  tr <- sub("^Y_", "", grep("^Y_", names(d), value = TRUE))
  Y <- as.matrix(d[, paste0("Y_", tr), drop = FALSE])
  key <- paste(d$Famid, d$ID)
  row <- function(f, id) match(paste(f, id), key)
  P <- list()
  addp <- function(lab, a, b) { ok <- !is.na(a) & !is.na(b); if (any(ok)) P[[length(P) + 1]] <<- list(lab, a[ok], b[ok]) }
  adp <- if (is.null(d$adopted)) rep(0, nrow(d)) else d$adopted
  idx <- which(d$role == "index" & adp == 0)      # genetic members of the index sibship
  f <- d$Famid
  # members of each family's index sibship, looked up by family (fast for
  # large samples)
  idx_by_f <- split(idx, f[idx])
  fam_idx <- function(rows) { r <- idx_by_f[as.character(f[rows])]; r[vapply(r, is.null, logical(1))] <- list(integer(0)); r }
  # adoption design
  ad <- which(d$role == "index" & adp == 1)
  if (length(ad)) {
    addp("adoptive father-adoptee", row(f[ad], d$Rearing_Father_ID[ad]), ad)
    addp("adoptive mother-adoptee", row(f[ad], d$Rearing_Mother_ID[ad]), ad)
    ai <- fam_idx(ad)
    addp("adoptive siblings", unlist(ai), rep(ad, lengths(ai)))
    addp("birth father-adoptee", row(f[ad], d$Father_ID[ad]), ad)
    addp("birth mother-adoptee", row(f[ad], d$Mother_ID[ad]), ad)
    bsib <- which(d$role == "biological_sibling")
    addp("biological siblings reared apart", bsib, ad[match(f[bsib], f[ad])])
  }
  # twins and siblings
  if (!is.null(d$Cotwin_ID)) {
    tw <- which(d$Cotwin_ID > 0 & d$ID < d$Cotwin_ID)
    co <- row(f[tw], d$Cotwin_ID[tw])
    addp("MZ twins", tw[d$zygosity[tw] == "MZ"], co[d$zygosity[tw] == "MZ"])
    addp("DZ twins", tw[d$zygosity[tw] == "DZ"], co[d$zygosity[tw] == "DZ"])
  }
  nontw <- idx[if (!is.null(d$Cotwin_ID)) d$Cotwin_ID[idx] == 0 else TRUE]
  # one ordinary sibling with one other index person of the family
  s1 <- nontw[!duplicated(f[nontw])]
  fi <- fam_idx(s1)
  other <- vapply(seq_along(s1), function(j) { o <- fi[[j]][fi[[j]] != s1[j]]; if (length(o)) o[1] else NA_integer_ }, integer(1))
  addp("siblings", s1, other)
  fa <- row(f[idx], d$Father_ID[idx]); mo <- row(f[idx], d$Mother_ID[idx])
  addp("father-child", fa, idx); addp("mother-child", mo, idx)
  pf <- which(d$role == "father"); addp("spouses (parents)", pf, row(f[pf], d$Spouse_ID[pf]))
  sp <- row(f[idx], d$Spouse_ID[idx]); addp("spouses (index generation)", idx, sp)
  for (sd in c("paternal", "maternal")) {
    for (sx in c("grandfather", "grandmother")) {
      g <- which(d$role == sx & d$side == sd)
      gi <- fam_idx(g)
      addp(paste(sd, sx, "-grandchild") |> sub(pattern = " -", replacement = "-"), rep(g, lengths(gi)), unlist(gi))
    }
    for (sx in 0:1) {
      au <- which(d$role == "aunt_uncle" & d$side == sd & d$male == sx)
      ai <- fam_idx(au)
      lab <- paste(sd, if (sx == 1) "uncle" else "aunt")
      addp(paste0(lab, "-nephew"), rep(au, lengths(ai)), unlist(ai))
      sps <- row(f[au], d$Spouse_ID[au])
      addp(paste0(lab, "'s spouse-nephew"), rep(sps, lengths(ai)), unlist(ai))
      ch <- which(d$role == "cousin" & d$side == sd)
      par_au <- if (sx == 1) d$Father_ID[ch] else d$Mother_ID[ch]
      ch <- ch[par_au %in% d$ID[au]]
      ci <- fam_idx(ch)
      addp(paste("cousins via", lab), rep(ch, lengths(ci)), unlist(ci))
    }
  }
  # in-laws
  spr <- sp
  only <- function(r, rl) { r[!is.na(r) & d$role[r] != rl] <- NA; r }
  addp("spouse's father-index", only(row(f[idx], d$Father_ID[spr]), "spouse_father"), idx)
  addp("spouse's mother-index", only(row(f[idx], d$Mother_ID[spr]), "spouse_mother"), idx)
  ss <- which(d$role == "spouse_sibling")
  isp <- which(d$role == "index_spouse")
  ssp <- isp[match(paste(f[ss], d$Father_ID[ss], d$Mother_ID[ss]), paste(f[isp], d$Father_ID[isp], d$Mother_ID[isp]))]
  addp("spouse's sibling-index", ss, row(f[ss], d$Spouse_ID[ssp]))
  # index children
  kc <- which(d$role == "index_child")
  kf <- row(f[kc], d$Father_ID[kc]); km <- row(f[kc], d$Mother_ID[kc])
  ip <- ifelse(d$role[kf] == "index", kf, km); spp <- ifelse(d$role[kf] == "index", km, kf)
  # children of adoptees are left out of the index-children relationships
  # (their parent's family environment differs from that of the template)
  keep <- is.na(ip) | adp[ip] == 0
  kc <- kc[keep]; kf <- kf[keep]; km <- km[keep]; ip <- ip[keep]; spp <- spp[keep]
  addp("father-child (index generation)", kf, kc)
  addp("mother-child (index generation)", km, kc)
  # ordinary (non-twin) siblings of the index parent with that parent's children
  istw <- if (!is.null(d$Cotwin_ID)) d$Cotwin_ID > 0 else rep(FALSE, nrow(d))
  fk <- fam_idx(kc)
  sn <- lapply(seq_along(kc), function(j) {
    if (is.na(ip[j]) || adp[ip[j]] == 1) return(integer(0))   # an adoptee's siblings are not genetic relatives
    o <- fk[[j]]; o[o != ip[j] & !istw[o]]
  })
  addp("sibling-niece/nephew", unlist(sn), rep(kc, lengths(sn)))
  sibkey <- paste(f[kc], d$Father_ID[kc], d$Mother_ID[kc])
  k1 <- kc[!duplicated(sibkey)]
  rest <- kc[duplicated(sibkey)]
  k2 <- rest[match(paste(f[k1], d$Father_ID[k1], d$Mother_ID[k1]), sibkey[duplicated(sibkey)])]
  addp("siblings (index children)", k1, k2)
  gpk <- row(f[kc], d$Father_ID[ip])
  addp("grandparent-grandchild (index children)", gpk, kc)
  if (!is.null(d$Cotwin_ID)) {
    for (z in c("MZ", "DZ")) {
      ipz <- ip[d$zygosity[ip] == z & !is.na(ip)]; kcz <- kc[d$zygosity[ip] == z & !is.na(ip)]
      cot <- row(f[ipz], d$Cotwin_ID[ipz])
      addp(paste(z, if (z == "MZ") "co-twin-niece/nephew" else "twin-niece/nephew"), cot, kcz)
      # children of the two twins
      kc_by_ip <- split(kc[!is.na(ip)], ip[!is.na(ip)])
      a <- kcz[ipz < cot]
      bb <- kc_by_ip[as.character(cot[ipz < cot])]; bb[vapply(bb, is.null, logical(1))] <- list(integer(0))
      addp(paste("children of", z, "twins"), rep(a, lengths(bb)), unlist(bb))
    }
    mz <- which(d$Cotwin_ID > 0 & d$zygosity == "MZ")
    addp("MZ co-twin-spouse of MZ twin", mz, row(f[mz], d$Spouse_ID[row(f[mz], d$Cotwin_ID[mz])]))
    ipz <- ip[!is.na(ip) & d$zygosity[ip] == "MZ"]; kcz <- kc[!is.na(ip) & d$zygosity[ip] == "MZ"]
    cot <- row(f[ipz], d$Cotwin_ID[ipz])
    addp("MZ twin's spouse-niece/nephew", row(f[ipz], d$Spouse_ID[cot]), kcz)
  }
  for (g in sort(unique(d$generation))) {
    i <- which(d$generation == g & adp == 0 & d$role != "index_spouse" &
                 !d$role %in% c("spouse_father", "spouse_mother", "spouse_sibling", "aunt_uncle_spouse", "birth_father", "birth_mother", "biological_sibling"))
    if (g == 1) i <- intersect(i, kc)
    if (length(i) > 1) P[[length(P) + 1]] <- list(sprintf("variance (generation %d)", g), i, i)
  }
  bin <- intersect(paste0("B_", tr), names(d))
  Bm <- if (length(bin)) as.matrix(d[, bin, drop = FALSE]) else NULL
  male <- d$male
  k <- length(tr)
  # covariances of sex-centred values (sex differences in means removed),
  # pooled over the sexes, and optionally for each combination of sexes
  csex <- function(X, mm) { for (s in unique(mm)) { i <- mm == s; X[i, ] <- sweep(X[i, , drop = FALSE], 2, colMeans(X[i, , drop = FALSE])) }; X }
  stat <- function(lab, a, b, s1, s2) {
    A <- csex(Y[a, , drop = FALSE], male[a]); B <- csex(Y[b, , drop = FALSE], male[b])
    C <- crossprod(A, B) / nrow(A)
    V <- sqrt(outer(colMeans(A^2), colMeans(B^2)))
    r <- data.frame(relationship = lab, sex1 = s1, sex2 = s2, trait1 = rep(tr, k), trait2 = rep(tr, each = k),
                    realized_cov = as.vector(C), realized_cor = as.vector(C / V), n_pairs = nrow(A))
    if (!is.null(Bm)) {
      # tetrachoric correlation between the binary versions of the traits
      # (estimates the liability correlation, expected_cor)
      tt <- rep(NA_real_, nrow(r))
      if (!grepl("^variance", lab)) for (q in seq_len(nrow(r))) {
        b1 <- paste0("B_", r$trait1[q]); b2 <- paste0("B_", r$trait2[q])
        if (b1 %in% bin && b2 %in% bin) tt[q] <- .tetrachoric(Bm[a, b1], Bm[b, b2])
      }
      r$realized_tetrachoric <- tt
    }
    r
  }
  sxn <- c("female", "male")
  out <- list()
  ages_of <- list()     # ages of the pairs, by relationship and sexes (for the expected values)
  age <- if (is.null(d$age)) rep(NA_real_, nrow(d)) else d$age
  keep_ages <- function(lab, s1, s2, a, b) ages_of[[paste(lab, s1, s2, sep = "|")]] <<- list(t1 = age[a], t2 = age[b])
  for (p in P) {
    a <- p[[2]]; b <- p[[3]]
    out[[length(out) + 1]] <- stat(p[[1]], a, b, "any", "any")
    keep_ages(p[[1]], "any", "any", a, b)
    if (!by_sex) next
    if (p[[1]] %in% .symmetric_rel) {   # opposite-sex pairs: male first
      sw <- male[a] == 0 & male[b] == 1
      a0 <- a; a[sw] <- b[sw]; b[sw] <- a0[sw]
    }
    for (s1 in 1:0) for (s2 in 1:0) {
      i <- male[a] == s1 & male[b] == s2
      if (sum(i) >= 2) out[[length(out) + 1]] <- stat(p[[1]], a[i], b[i], sxn[s1 + 1], sxn[s2 + 1])
      if (any(i)) keep_ages(p[[1]], sxn[s1 + 1], sxn[s2 + 1], a[i], b[i])
    }
  }
  res <- do.call(rbind, out)
  attr(res, "ages") <- ages_of
  res
}

# Bivariate standard normal probability P(X > h, Y > k) with correlation rho
# (by integrating over the correlation; Drezner & Wesolowsky's identity).
.pbvn_upper <- function(h, k, rho) {
  base <- stats::pnorm(-h) * stats::pnorm(-k)
  if (rho == 0) return(base)
  f <- function(r) exp(-(h^2 - 2 * r * h * k + k^2) / (2 * (1 - r^2))) / sqrt(1 - r^2)
  base + stats::integrate(f, 0, rho)$value / (2 * pi)
}

# Tetrachoric correlation of two 0/1 vectors: the correlation of bivariate
# normal liabilities, with thresholds set by the observed prevalences, that
# reproduces the observed proportion of pairs in which both are 1.
.tetrachoric <- function(x, y) {
  ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
  px <- mean(x); py <- mean(y); p11 <- mean(x == 1 & y == 1)
  if (length(x) < 10 || px %in% c(0, 1) || py %in% c(0, 1)) return(NA_real_)
  h <- stats::qnorm(1 - px); k <- stats::qnorm(1 - py)
  g <- function(r) .pbvn_upper(h, k, r) - p11
  lo <- -0.999; hi <- 0.999
  if (g(lo) > 0) return(lo); if (g(hi) < 0) return(hi)
  stats::uniroot(g, c(lo, hi), tol = 1e-7)$root
}

#' Expected covariances between relatives, without simulating
#'
#' @description
#' Computes, with exact algebra, the expected covariance of the traits between
#' each kind of relative in an extended twin-family: MZ and DZ twins,
#' siblings, parents and children, spouses, grandparents, aunts and uncles,
#' cousins, in-laws, the twins' children, and so on, under the settings in a
#' file. These are the values that a correctly specified twin-family model
#' (such as the Cascade model of Keller et al., 2009) should reproduce, and the
#' values around which the covariances in simulated extended families
#' scatter. Each extended-design run writes them, together with the realized
#' covariances in its sample, to \code{relatives_cov.csv}.
#'
#' @details
#' The calculation builds the joint covariance of all members of a template
#' extended family with the same two steps as \code{\link{expected_trajectory}}:
#' transmission from parents to children (siblings share the sibling
#' environment S; twins also share TW; MZ twins also share MZ and their whole
#' genome), and assortative mating, which links the husband's and the wife's
#' families through the copath (Cloninger, 1980; the selection formula of
#' Aitken, 1934). Founders of each generation have that generation's expected
#' population covariance, so the result is correct whether or not the
#' population has reached equilibrium. With one trait, phenotypic assortment,
#' and the population at equilibrium, the results agree exactly with the
#' algebraic expectations of the Cascade model (Keller et al., 2009, Appendix
#' A); this is checked in the package's tests. Relationships are named from
#' the point of view of the index (twin) generation; "index generation" pairs
#' and the index children belong to the generation after the parents.
#'
#' @param spec The path of a YAML settings file, or a specification returned by
#'   \code{\link{read_spec}}. The template family, and so the table, is the
#'   same for every design: it includes twins, the extended relatives and the
#'   adoption relationships (adoptive parents and siblings, birth parents,
#'   biological siblings reared apart).
#' @param ages Only matters with age moderation (section \code{age}): the
#'   ages at which the relatives are compared. \code{NULL} (the default) uses
#'   the typical age of each generation from the \code{ages} settings (the
#'   index generation at \code{ages: index_generation: mean}, each generation
#'   before it older by the mean age of parents at a birth, the index children
#'   younger by the same). One number puts everyone at that age; a vector
#'   named by generation (\code{"-2"}, \code{"-1"}, \code{"0"}, \code{"1"})
#'   sets the ages of those generations. In \code{relatives_cov.csv} the
#'   expected values are instead averaged over the actual ages of the pairs in
#'   the sample.
#' @return A data frame with columns \code{relationship}, \code{sex1},
#'   \code{sex2}, \code{trait1},
#'   \code{trait2}, \code{expected_cov} (the covariance of \code{trait1} in
#'   the first relative with \code{trait2} in the second) and
#'   \code{expected_cor} (the same as a correlation, which for a binary trait
#'   is the correlation of the liabilities).
#'   \code{sex1} and \code{sex2} are "any" for rows that pool the sexes
#'   (the average, over the possible sexes of the two relatives, of the
#'   covariance within sex combinations, that is after removing sex
#'   differences in means). With sex differences in the settings (section
#'   \code{sex}, or \code{vt: daughters}), rows for each combination of the
#'   first and the second relative's sex follow ("male", "female"); for
#'   interchangeable relatives such as DZ twins, the opposite-sex row lists the
#'   male first.
#'   Rows named "variance (generation g)" give the trait (co)variances in the
#'   grandparents' (-2), parents' (-1), index (0) and index children's (1)
#'   generations.
#' @references
#' Aitken, A. C. (1934). Note on selection from a multivariate normal population. \emph{Proceedings of the Edinburgh Mathematical Society}, 4, 106-110. \doi{10.1017/S0013091500008063}
#'
#' Cloninger, C. R. (1980). Interpretation of intrinsic and extrinsic structural relations by path analysis: theory and applications to assortative mating. \emph{Genetical Research}, 36, 133-145. \doi{10.1017/S0016672300019765}
#'
#' Keller, M. C., Medland, S. E., Duncan, L. E., Hatemi, P. K., Neale, M. C., Maes, H. H. M., & Eaves, L. J. (2009). Modeling extended twin family data I: description of the Cascade model. \emph{Twin Research and Human Genetics}, 12, 8-18. \doi{10.1375/twin.12.1.8}
#' @examples
#' \dontrun{
#' ex <- expected_relatives("etfd.yml")
#' subset(ex, relationship %in% c("MZ twins", "DZ twins", "spouses (parents)"))
#' }
#' @export
expected_relatives <- function(spec, ages = NULL) {
  spec <- read_spec(spec)
  model <- attr(spec, "model")
  typ <- model$age$typical
  if (!is.null(ages)) {
    if (length(ages) == 1 && is.null(names(ages))) typ[] <- ages
    else { nm <- names(ages); if (is.null(nm) || !all(nm %in% names(typ))) stop("ages must be one number or a vector named by generation: '-2', '-1', '0', '1'", call. = FALSE); typ[nm] <- ages }
  }
  .expected_relatives(model, adopt_opts = spec$adoption, ages_typical = typ)
}

# Expected and realized covariances between relatives, for relatives_cov.csv.
# The rows are the same for every design and choice of design_relatives;
# relationships that the sample does not contain have realized_cov NA and
# n_pairs 0.
.relatives_table <- function(model, d, adopt_opts = NULL) {
  tryCatch({
    re <- .realized_relatives(d, by_sex = isTRUE(model$sexfx))
    ag <- attr(re, "ages")
    agef <- function(lab, s1, s2) { a <- ag[[paste(lab, s1, s2, sep = "|")]]; if (is.null(a) || all(is.na(a$t1))) NULL else a }
    ex <- .expected_relatives(model, adopt_opts = adopt_opts, ages = agef)
    key <- c("relationship", "sex1", "sex2", "trait1", "trait2")
    r <- merge(ex, re, by = key, all.x = TRUE, sort = FALSE)
    r$n_pairs[is.na(r$n_pairs)] <- 0L
    ord <- match(do.call(paste, r[key]), do.call(paste, ex[key]))
    r <- r[order(ord), ]
    rownames(r) <- NULL
    r
  }, error = function(e) NULL)
}
