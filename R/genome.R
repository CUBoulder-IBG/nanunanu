# Genetic map, causal-variant positions and map-based meiosis ---------------
#
# During most of the forward simulation, causal variants (CVs) recombine
# freely. In the last generations (the pedigree generations, from the index
# generation's grandparents on) transmission follows the deCODE 2019
# sex-specific genetic map (Halldorsson et al. 2019), so that relatives share
# realistic chromosome segments and pihat varies around its expectation as it
# does in real data. See inst/extdata/README_genetic_map.txt.

.map_cache <- new.env()

.genetic_map <- function() {
  if (!is.null(.map_cache$map)) return(.map_cache$map)
  f <- system.file("extdata", "genetic_map_decode2019.rds", package = "nanunanu")
  d <- readRDS(f)
  ch <- split(d, d$chrom)
  map <- list(mb = lapply(ch, function(x) x$Mb), cm_male = lapply(ch, function(x) x$cM_male),
              cm_female = lapply(ch, function(x) x$cM_female))
  map$len_male <- vapply(map$cm_male, max, numeric(1))
  map$len_female <- vapply(map$cm_female, max, numeric(1))
  map$len_mb <- vapply(map$mb, max, numeric(1))
  # crossover interference parameters (Campbell et al. 2015, as distributed
  # with Ped-sim): gamma shape nu and escape proportion p, per chromosome
  it <- utils::read.delim(system.file("extdata", "crossover_interference_campbell2015.tsv", package = "nanunanu"),
                          comment.char = "#", header = FALSE, col.names = c("chr", "male_nu", "male_p", "female_nu", "female_p"))
  it <- it[match(seq_along(map$mb), it$chr), ]
  map$nu_male <- it$male_nu; map$p_male <- it$male_p; map$nu_female <- it$female_nu; map$p_female <- it$female_p
  .map_cache$map <- map
  map
}

# Random positions for M causal variants, uniform over the physical genome,
# sorted by chromosome and position (so CV order is genome order).
.place_cvs <- function(M) {
  if (M == 0) return(data.frame(chrom = integer(0), Mb = numeric(0), cM_male = numeric(0), cM_female = numeric(0)))
  map <- .genetic_map()
  chrom <- sample.int(length(map$len_mb), M, replace = TRUE, prob = map$len_mb)
  mb <- stats::runif(M) * map$len_mb[chrom]
  o <- order(chrom, mb); chrom <- chrom[o]; mb <- mb[o]
  cmm <- cmf <- numeric(M)
  for (c in unique(chrom)) {
    i <- chrom == c
    cmm[i] <- stats::approx(map$mb[[c]], map$cm_male[[c]], mb[i], ties = "ordered", rule = 2)$y
    cmf[i] <- stats::approx(map$mb[[c]], map$cm_female[[c]], mb[i], ties = "ordered", rule = 2)$y
  }
  data.frame(chrom = chrom, Mb = mb, cM_male = cmm, cM_female = cmf)
}

# Crossovers for the gametes children receive from one parent sex: NULL for
# free recombination, or drawn on the genetic map (keyed by child ID).
.gametes <- function(ids, male, kseed) {
  if (is.null(kseed)) return(NULL)
  map <- .genetic_map()
  xi <- .xo_interference(map)
  if (male == 1) gametes_cpp(as.numeric(ids), 1L, kseed, map$len_male, xi$nu_male, xi$p_male)
  else gametes_cpp(as.numeric(ids), 0L, kseed, map$len_female, xi$nu_female, xi$p_female)
}

# Transmission of one CV set from parents (rows of H1/H2) to children.
.transmit_set <- function(H1, H2, rows, gam, male, pos) {
  if (is.null(gam)) return(meiosis_free_cpp(H1, H2, rows))
  meiosis_apply_cpp(H1, H2, rows, gam, pos$chrom - 1L, if (male == 1) pos$cM_male else pos$cM_female, .threads())
}

# IBD between pairs of relatives. ped: data frame ordered within family with
# parents before children, columns family, id, father_row, mother_row
# (1-based rows within ped, 0 = founder of the pedigree), clone_row (row of
# the MZ co-twin whose genome is shared, 0 = none). pairs: 2-column matrix of
# rows. Returns IBD0, IBD1, IBD2 and pihat.
.ibd_pairs <- function(ped, pairs, kseed, eff = NULL) {
  map <- .genetic_map()
  xi <- .xo_interference(map)
  # loci and pairs of loci with AA epistasis, for pihat_AA
  aa <- .aa_loci(eff)
  res <- ibd_pairs_cpp(as.integer(ped$family), as.numeric(ped$id), as.integer(ped$father_row) - 1L,
                       as.integer(ped$mother_row) - 1L, as.integer(ped$clone_row) - 1L,
                       matrix(as.integer(pairs) - 1L, ncol = 2), kseed,
                       unname(map$mb), unname(map$cm_male), unname(map$cm_female),
                       unname(map$len_male), unname(map$len_female),
                       xi$nu_male, xi$p_male, xi$nu_female, xi$p_female, .threads(),
                       aa$chrom, aa$mb, aa$pairs)
  # pihat_D, the proportion of the genome shared on both chromosomes (IBD2),
  # is the dominance relationship of a non-inbred pair; pihat_AA the realized
  # additive-by-additive relationship over the pairs of epistatic CVs
  colnames(res) <- c("IBD0", "IBD1", "pihat_D", "pihat", if (ncol(res) == 5) "pihat_AA")
  res
}

# Positions (0-based chromosome, Mb; sorted) of the CVs, and the AA pairs as
# 0-based indices into them.
.aa_loci <- function(eff) {
  none <- list(chrom = integer(0), mb = numeric(0), pairs = matrix(0L, 0, 2))
  if (is.null(eff) || (is.null(eff$obs$aa_pairs) && is.null(eff$lat$aa_pairs))) return(none)
  pos <- rbind(eff$obs$pos, if (eff$lat$M > 0) eff$lat$pos)
  o <- order(pos$chrom, pos$Mb); rank_of <- integer(nrow(pos)); rank_of[o] <- seq_along(o)
  pr <- rbind(if (!is.null(eff$obs$aa_pairs)) eff$obs$aa_pairs,
              if (!is.null(eff$lat$aa_pairs)) eff$lat$aa_pairs + eff$obs$M)
  list(chrom = as.integer(pos$chrom[o] - 1L), mb = pos$Mb[o],
       pairs = matrix(as.integer(rank_of[pr] - 1L), ncol = 2))
}

# Number of threads for compiled steps that run in parallel (IBD, meiosis):
# options(nanunanu.threads = n), else all (logical) cores.
.threads <- function() {
  n <- getOption("nanunanu.threads")
  if (is.null(n)) n <- parallel::detectCores()
  if (is.na(n) || n < 1) n <- 1L
  as.integer(n)
}

# Interference parameters in use: those of the map, or none (Haldane) with
# options(nanunanu.crossover_interference = FALSE).
.xo_interference <- function(map) {
  if (isFALSE(getOption("nanunanu.crossover_interference", TRUE)))
    return(list(nu_male = numeric(0), p_male = numeric(0), nu_female = numeric(0), p_female = numeric(0)))
  map[c("nu_male", "p_male", "nu_female", "p_female")]
}
