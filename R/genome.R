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
  f <- system.file("extdata", "genetic_map_decode2019.rds", package = "ETFD.PGS")
  d <- readRDS(f)
  ch <- split(d, d$chrom)
  map <- list(mb = lapply(ch, function(x) x$Mb), cm_male = lapply(ch, function(x) x$cM_male),
              cm_female = lapply(ch, function(x) x$cM_female))
  map$len_male <- vapply(map$cm_male, max, numeric(1))
  map$len_female <- vapply(map$cm_female, max, numeric(1))
  map$len_mb <- vapply(map$mb, max, numeric(1))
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
  gametes_cpp(as.numeric(ids), as.integer(male), kseed, if (male == 1) map$len_male else map$len_female)
}

# Transmission of one CV set from parents (rows of H1/H2) to children.
.transmit_set <- function(H1, H2, rows, gam, male, pos) {
  if (is.null(gam)) return(meiosis_free_cpp(H1, H2, rows))
  meiosis_apply_cpp(H1, H2, rows, gam, pos$chrom - 1L, if (male == 1) pos$cM_male else pos$cM_female)
}

# IBD between pairs of relatives. ped: data frame ordered within family with
# parents before children, columns family, id, father_row, mother_row
# (1-based rows within ped, 0 = founder of the pedigree), clone_row (row of
# the MZ co-twin whose genome is shared, 0 = none). pairs: 2-column matrix of
# rows. Returns IBD0, IBD1, IBD2 and pihat.
.ibd_pairs <- function(ped, pairs, kseed) {
  map <- .genetic_map()
  res <- ibd_pairs_cpp(as.integer(ped$family), as.numeric(ped$id), as.integer(ped$father_row) - 1L,
                       as.integer(ped$mother_row) - 1L, as.integer(ped$clone_row) - 1L,
                       matrix(as.integer(pairs) - 1L, ncol = 2), kseed,
                       unname(map$mb), unname(map$cm_male), unname(map$cm_female),
                       unname(map$len_male), unname(map$len_female))
  colnames(res) <- c("IBD0", "IBD1", "IBD2", "pihat")
  res
}
