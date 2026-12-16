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
  R_t <- function(t) model$R * rs[min(t + 1, length(rs))]
  # noise blocks shared by siblings / DZ / MZ twins
  blocks <- st$blocks
  sidx <- st$sidx
  share_mask <- function(type) {
    b <- character(0)
    if (type %in% c("sib", "dz", "mz")) b <- c(b, intersect(c("S", "P"), blocks))
    if (type == "adopt") b <- c(b, intersect("S", blocks))     # adoptive siblings share S only
    if (type %in% c("dz", "mz")) b <- c(b, intersect("TW", blocks))
    if (type == "mz") b <- c(b, intersect(c("MZ", "HOp", "HOm", "HLp", "HLm", "HPp", "HPm"), blocks))
    i <- unlist(lapply(b, sidx))
    M <- matrix(0, S, S); M[i, i] <- st$Nz[i, i]
    M
  }
  e <- new.env()
  e$n <- 0; e$J <- matrix(0, 0, 0); e$t <- integer(0); e$male <- integer(0); e$name <- character(0)
  e$noise_owner <- integer(0)
  ix <- function(p) (p - 1) * S + seq_len(S)
  grow <- function(block_rows, Vnew, name, t, male) {
    n0 <- nrow(e$J)
    J <- matrix(0, n0 + S, n0 + S)
    if (n0) { J[seq_len(n0), seq_len(n0)] <- e$J; J[n0 + seq_len(S), seq_len(n0)] <- block_rows; J[seq_len(n0), n0 + seq_len(S)] <- t(block_rows) }
    J[n0 + seq_len(S), n0 + seq_len(S)] <- Vnew
    e$J <- J; e$n <- e$n + 1; e$t <- c(e$t, t); e$male <- c(e$male, male); e$name <- c(e$name, name)
    e$n
  }
  e$founder <- function(name, t, male) grow(if (nrow(e$J)) matrix(0, S, nrow(e$J)) else NULL, sig_t(t), name, t, male)
  e$marry <- function(h, w, t) {
    Rt <- R_t(t)
    if (all(Rt == 0)) return(invisible(NULL))
    Sg <- sig_t(t)
    Smm <- st$WL %*% Sg %*% t(st$WL)
    sd <- sqrt(diag(Smm)); C <- .diagm(sd) %*% Rt %*% .diagm(sd)
    Si <- .inv(Smm)
    Bh <- e$J[, ix(h), drop = FALSE] %*% t(st$WL)   # cov(x, z_h)
    Bw <- e$J[, ix(w), drop = FALSE] %*% t(st$WL)   # cov(x, z_w)
    add <- Bh %*% Si %*% C %*% Si %*% t(Bw)
    e$J <- e$J + add + t(add)
    invisible(NULL)
  }
  # child of genetic parents f, m; F from rearing parents rf, rm (default the
  # genetic parents); 'share' = list of list(id = sibling, type = sib/dz/mz)
  e$child <- function(name, f, m, male, share = list(), rf = f, rm = m) {
    t <- e$t[f] + 1
    gen_rows <- setdiff(seq_len(S), sidx("F"))
    Af <- st$Af; Am <- st$Am
    Afg <- Af; Afg[sidx("F"), ] <- 0; Amg <- Am; Amg[sidx("F"), ] <- 0
    Afr <- matrix(0, S, S); Afr[sidx("F"), ] <- Af[sidx("F"), ]
    Amr <- matrix(0, S, S); Amr[sidx("F"), ] <- Am[sidx("F"), ]
    terms <- list(list(Afg, f), list(Amg, m), list(Afr, rf), list(Amr, rm))
    rows <- matrix(0, S, nrow(e$J))
    for (tm in terms) rows <- rows + tm[[1]] %*% e$J[ix(tm[[2]]), , drop = FALSE]
    V <- matrix(0, S, S)
    for (a in terms) for (b in terms) V <- V + a[[1]] %*% e$J[ix(a[[2]]), ix(b[[2]]), drop = FALSE] %*% t(b[[1]])
    V <- V + st$Nz
    for (sh in share) rows[, ix(sh$id)] <- rows[, ix(sh$id)] + share_mask(sh$type)
    grow(rows, (V + t(V)) / 2, name, t, male)
  }
  e$ycov <- function(a, b) st$LyS %*% e$J[ix(a), ix(b), drop = FALSE] %*% t(st$LyS)
  e
}

# Template extended family (generations G-2 .. G+1) and the expected
# covariance of the traits for each kind of relative pair.
.expected_relatives <- function(model, traj = NULL, adoption = TRUE) {
  if (is.null(traj)) traj <- .expected_trajectory(model, generations = model$G + 1)
  G <- model$G
  b <- .ped_builder(model, traj)
  F_ <- function(nm, t, male) b$founder(nm, t, male)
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
    if (b$male[au] == 1) b$marry(au, s, G - 1) else b$marry(s, au, G - 1)
    sp[[length(sp) + 1]] <- s
  }
  cous <- list()
  for (i in 1:4) {
    au <- list(pu, pa, mu, ma)[[i]]; s <- sp[[i]]
    f <- if (b$male[au] == 1) au else s; m <- if (b$male[au] == 1) s else au
    cous[[i]] <- b$child(paste("child of", b$name[au]), f, m, 1)
  }
  # index sibship: an MZ pair, a DZ pair and an ordinary sibling (pairs between
  # the pairs are ordinary sibling pairs)
  mz1 <- b$child("MZ twin", fa, mo, 1)
  mz2 <- b$child("MZ co-twin", fa, mo, 1, list(list(id = mz1, type = "mz")))
  dz1 <- b$child("DZ twin", fa, mo, 1, list(list(id = mz1, type = "sib"), list(id = mz2, type = "sib")))
  dz2 <- b$child("DZ co-twin", fa, mo, 0, list(list(id = mz1, type = "sib"), list(id = mz2, type = "sib"), list(id = dz1, type = "dz")))
  ix_ <- c(mz1, mz2, dz1, dz2)
  sib <- b$child("sibling", fa, mo, 1, lapply(ix_, function(i) list(id = i, type = "sib")))
  # spouses' families, marriages of the index generation, index children
  spf <- F_("spouse's father", G - 1, 1); spm <- F_("spouse's mother", G - 1, 0); b$marry(spf, spm, G - 1)
  sw <- b$child("spouse", spf, spm, 0)
  ssib <- b$child("spouse's sibling", spf, spm, 1, list(list(id = sw, type = "sib")))
  b$marry(mz1, sw, G)
  k1 <- b$child("child", mz1, sw, 1)
  k2 <- b$child("child's sibling", mz1, sw, 0, list(list(id = k1, type = "sib")))
  # children of the MZ co-twin and of the DZ twin (each with an unrelated spouse)
  s2 <- F_("spouse of MZ co-twin", G, 0); b$marry(mz2, s2, G)
  kmz <- b$child("child of MZ co-twin", mz2, s2, 1)
  s3 <- F_("spouse of DZ twin", G, 0); b$marry(dz1, s3, G)
  kdz <- b$child("child of DZ twin", dz1, s3, 1)
  s4 <- F_("spouse of DZ co-twin", G, 1); b$marry(s4, dz2, G)
  kdz2 <- b$child("child of DZ co-twin", s4, dz2, 1)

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
    c("father-child (index generation)", mz1, k1), c("mother-child (index generation)", sw, k1),
    c("siblings (index children)", k1, k2), c("grandparent-grandchild (index children)", fa, k1),
    c("MZ co-twin-niece/nephew", mz2, k1), c("DZ twin-niece/nephew", dz2, kdz),
    c("children of MZ twins", k1, kmz), c("children of DZ twins", kdz, kdz2),
    c("sibling-niece/nephew", sib, k1), c("MZ co-twin-spouse of MZ twin", mz2, sw),
    c("MZ twin's spouse-niece/nephew", sw, kmz))
  if (adoption) {
    # a child born to an unrelated couple, adopted at birth by the parents:
    # F from the adoptive parents, S shared with the adoptive siblings
    bf <- F_("birth father", G - 1, 1); bm <- F_("birth mother", G - 1, 0); b$marry(bf, bm, G - 1)
    ad <- b$child("adoptee", bf, bm, 1, lapply(c(ix_, sib), function(i) list(id = i, type = "adopt")), rf = fa, rm = mo)
    bs <- b$child("biological sibling", bf, bm, 1)
    pairs <- c(pairs, list(
      c("adoptive father-adoptee", fa, ad), c("adoptive mother-adoptee", mo, ad),
      c("adoptive siblings", sib, ad), c("birth father-adoptee", bf, ad), c("birth mother-adoptee", bm, ad),
      c("biological siblings reared apart", bs, ad)))
  }
  tr <- model$traits
  out <- lapply(pairs, function(p) {
    a <- as.integer(p[2]); bb <- as.integer(p[3])
    C <- b$ycov(a, bb)
    data.frame(relationship = p[1], trait1 = rep(tr, length(tr)), trait2 = rep(tr, each = length(tr)),
               expected_cov = as.vector(C), stringsAsFactors = FALSE)
  })
  vy <- lapply(c(G - 2, G - 1, G, G + 1), function(t) {
    i <- which(b$t == t)[1]
    data.frame(relationship = paste0("variance (generation ", t - G, ")"), trait1 = rep(tr, length(tr)),
               trait2 = rep(tr, each = length(tr)), expected_cov = as.vector(b$ycov(i, i)))
  })
  do.call(rbind, c(vy, out))
}

# Realized covariances for the same kinds of pairs in simulated extended
# families (for checking against .expected_relatives()). Pairs are formed
# within families from the roles; each pair counts once.
.realized_relatives <- function(d) {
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
  addp("spouse's father-index", row(f[idx], d$Father_ID[spr]), idx)
  addp("spouse's mother-index", row(f[idx], d$Mother_ID[spr]), idx)
  ss <- which(d$role == "spouse_sibling")
  isp <- which(d$role == "index_spouse")
  ssp <- isp[match(paste(f[ss], d$Father_ID[ss], d$Mother_ID[ss]), paste(f[isp], d$Father_ID[isp], d$Mother_ID[isp]))]
  addp("spouse's sibling-index", ss, row(f[ss], d$Spouse_ID[ssp]))
  # index children
  kc <- which(d$role == "index_child")
  kf <- row(f[kc], d$Father_ID[kc]); km <- row(f[kc], d$Mother_ID[kc])
  ip <- ifelse(d$role[kf] == "index", kf, km); spp <- ifelse(d$role[kf] == "index", km, kf)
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
    i <- which(d$generation == g & d$role != "index_spouse" & !d$role %in% c("spouse_father", "spouse_mother", "spouse_sibling", "aunt_uncle_spouse"))
    if (length(i) > 1) P[[length(P) + 1]] <- list(sprintf("variance (generation %d)", g), i, i)
  }
  out <- lapply(P, function(p) {
    A <- Y[p[[2]], , drop = FALSE]; B <- Y[p[[3]], , drop = FALSE]
    C <- crossprod(sweep(A, 2, colMeans(A)), sweep(B, 2, colMeans(B))) / nrow(A)
    data.frame(relationship = p[[1]], trait1 = rep(tr, length(tr)), trait2 = rep(tr, each = length(tr)),
               realized_cov = as.vector(C), n_pairs = nrow(A))
  })
  do.call(rbind, out)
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
#' @return A data frame with columns \code{relationship}, \code{trait1},
#'   \code{trait2} and \code{expected_cov} (the covariance of
#'   \code{trait1} in the first relative with \code{trait2} in the second).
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
expected_relatives <- function(spec) {
  spec <- read_spec(spec)
  .expected_relatives(attr(spec, "model"))
}

# Expected and realized covariances between relatives, for relatives_cov.csv.
# The rows are the same for every design and choice of design_relatives;
# relationships that the sample does not contain have realized_cov NA and
# n_pairs 0.
.relatives_table <- function(model, d) {
  tryCatch({
    ex <- .expected_relatives(model)
    re <- .realized_relatives(d)
    r <- merge(ex, re, by = c("relationship", "trait1", "trait2"), all.x = TRUE, sort = FALSE)
    r$n_pairs[is.na(r$n_pairs)] <- 0L
    r[order(match(r$relationship, unique(ex$relationship)), match(r$trait2, model$traits), match(r$trait1, model$traits)), ]
  }, error = function(e) NULL)
}
