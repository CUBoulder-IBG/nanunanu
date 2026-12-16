# Helpers for working with simulated data ------------------------------------

# Read one replicate's file (data, pihat, relatives_cov, ...) as a data.table.
.read_rep_file <- function(sim, name, replicate = 1, required = TRUE) {
  dir <- .rep_dir(sim, replicate)
  f <- .data_file(dir, name)
  if (is.na(f)) {
    if (required) stop(sprintf("No %s file in %s.", name, dir), call. = FALSE)
    return(NULL)
  }
  data.table::as.data.table(.read_table(f))
}

.is_sim <- function(x) inherits(x, "nanunanu_sim") || (is.character(x) && length(x) == 1 && dir.exists(x))

# Number of replicates of a simulation.
.n_reps <- function(sim) {
  if (inherits(sim, "nanunanu_sim")) return(length(sim$replicates))
  length(load_sim(sim)$replicates)
}

#' Extend sampled families with relatives from the whole-generation files
#'
#' @description
#' A run with \code{output: generations_back: k} writes the whole population
#' of the index generation and of the k generations before it
#' (\code{generation_0.csv}, \code{generation_minus1.csv}, ...). People have
#' the same IDs there as in \code{data.csv}, so the sampled families can be
#' extended with any of their relatives in those generations.
#' \code{build_pedigree()} does this: for each family it adds the ancestors
#' of the family members up to \code{generations_back} generations before the
#' index generation, all their descendants down to the index generation
#' (aunts and uncles, cousins, great-aunts, second cousins, ...), and the
#' other parent of every added child (a "married-in" spouse, entered as a
#' founder). The result is a pedigree file of the kind that pedigree-based
#' software (for example for mixed models with a kinship matrix) uses.
#'
#' @details
#' \strong{Overlapping families.} Families of the extended designs are not
#' related as closely as first cousins (nuclear families can be), but more
#' distant ancestors can be shared: two families may descend from the same
#' great-grandparents, and in a population of a few tens of thousands most
#' families share some ancestors a few generations back. Three ways to
#' handle this: \code{overlap = "merge"} (the default) joins families that
#' share anyone into one pedigree, numbered by \code{Pedid} (with many
#' generations back this can make one very large pedigree);
#' \code{overlap = "drop"} keeps a family only if it shares no one with the
#' families kept before it, which gives independent, complete pedigrees but
#' fewer of them; \code{overlap = "first"} keeps every family but gives each
#' added person only to the first family that reaches them, so later families
#' can lose some ancestors (their descendants then appear as founders). For
#' many independent deep pedigrees, simulate a larger population.
#'
#' \strong{Traits of added relatives.} The generation files hold the
#' population at the reference age (with age moderation) and no ages; added
#' relatives have \code{age} \code{NA}. Their components, mating and
#' parenting phenotypes and the specified PGS (\code{dPGS_}, \code{PGS_Tp_},
#' \code{PGS_Tm_}) come from the generation files. Binary traits are added
#' from the liability with the run's threshold when the data have them.
#'
#' @param sim A simulation (\code{\link{simulate}}, \code{\link{load_sim}}) or
#'   its output directory.
#' @param generations_back How many generations before the index generation
#'   (generation 0) to search: 1 adds the parents' generation (the index
#'   people's siblings' spouses' families are not added; only blood relatives
#'   and the other parents of added children), 2 also the grandparents'
#'   generation (aunts, uncles, cousins), and so on. Default: all generation
#'   files the run wrote.
#' @param overlap \code{"merge"}, \code{"drop"} or \code{"first"}; see
#'   Details.
#' @param replicate Which replicate to use.
#' @return A data.table with one row per person: \code{Pedid} (connected
#'   pedigree), \code{Famid} (the sampled family a person belongs to,
#'   \code{NA} for people found only through the generation files when
#'   families were merged), \code{ID}, \code{Father_ID}, \code{Mother_ID} (0
#'   when the parent is not in the pedigree), \code{in_sample} (1 for people
#'   in \code{data.csv}), \code{role} (\code{"relative"} or
#'   \code{"married_in"} for added people), \code{generation}, and the other
#'   columns of \code{data.csv}.
#' @examples
#' \dontrun{
#' sim <- simulate("my.yml", override = list(output = list(generations_back = 3)))
#' ped <- build_pedigree(sim)
#' table(ped$role)
#' }
#' @export
build_pedigree <- function(sim, generations_back = NULL, overlap = c("merge", "drop", "first"), replicate = 1) {
  overlap <- match.arg(overlap)
  dir <- .rep_dir(sim, replicate)
  d <- data.table::as.data.table(.read_table(.data_file(dir)))
  gf <- list.files(dir, pattern = "^generation_(0|minus[0-9]+)\\.(csv|csv\\.gz|rds)$")
  if (!length(gf)) stop("This run has no whole-generation files: run it with 'output: generations_back: k' (k >= 1).", call. = FALSE)
  gnum <- function(f) { x <- sub("\\..*$", "", sub("^generation_", "", f)); ifelse(x == "0", 0L, -as.integer(sub("minus", "", x))) }
  have <- sort(unique(gnum(gf)), decreasing = TRUE)
  if (is.null(generations_back)) generations_back <- -min(have)
  use <- have[have >= -generations_back]
  if (!length(use) || min(use) > -1) stop("No generation files before the index generation are available for generations_back = ", generations_back, call. = FALSE)
  pop <- data.table::rbindlist(lapply(use, function(g) {
    nm <- if (g == 0) "generation_0" else paste0("generation_minus", -g)
    x <- data.table::as.data.table(.read_table(.data_file(dir, nm)))
    x[, generation := g]
    x
  }), use.names = TRUE, fill = TRUE)
  pop <- pop[!duplicated(pop$ID)]
  fa <- stats::setNames(pop$Father_ID, pop$ID); mo <- stats::setNames(pop$Mother_ID, pop$ID)
  # children of each person in the generation files
  kids <- split(c(pop$ID, pop$ID), c(pop$Father_ID, pop$Mother_ID))
  inpop <- function(x) x[x %in% pop$ID]
  # blood relatives of each family: ancestors, then all their descendants
  fams <- split(d$ID, d$Famid)
  blood <- lapply(fams, function(ids) {
    anc <- inpop(ids); front <- anc
    for (i in seq_len(generations_back + 2)) {
      up <- inpop(unique(c(fa[as.character(front)], mo[as.character(front)])))
      up <- setdiff(up, anc); if (!length(up)) break
      anc <- c(anc, up); front <- up
    }
    all <- anc; front <- anc
    repeat {
      dn <- inpop(unique(unlist(kids[as.character(front)])))
      dn <- setdiff(dn, all); if (!length(dn)) break
      all <- c(all, dn); front <- dn
    }
    all
  })
  # the other parent of every child in the pedigree (married-in spouses)
  marr <- lapply(seq_along(blood), function(i) {
    b <- blood[[i]]
    nonf <- b[(fa[as.character(b)] %in% b) | (mo[as.character(b)] %in% b)]
    p <- inpop(unique(c(fa[as.character(nonf)], mo[as.character(nonf)])))
    setdiff(p, c(b, fams[[i]]))
  })
  famid <- as.integer(names(fams))
  ndrop <- 0L
  if (overlap == "drop") {   # keep a family only if it shares no one with the families kept before it
    seen <- integer(0); keep <- logical(length(fams))
    for (i in seq_along(fams)) {
      all_i <- unique(c(fams[[i]], blood[[i]], marr[[i]]))
      if (!any(all_i %in% seen)) { keep[i] <- TRUE; seen <- c(seen, all_i) }
    }
    ndrop <- sum(!keep)
    fams <- fams[keep]; blood <- blood[keep]; marr <- marr[keep]; famid <- famid[keep]
    d <- d[Famid %in% famid]
  }
  add <- data.table::rbindlist(lapply(seq_along(fams), function(i) {
    b <- setdiff(blood[[i]], fams[[i]]); m <- marr[[i]]
    data.table::data.table(Famid = famid[i], ID = c(b, m), role = c(rep("relative", length(b)), rep("married_in", length(m))))
  }))
  # people of the sampled families take precedence over added relatives
  add <- add[!ID %in% d$ID]
  n_shared <- length(unique(add$ID[duplicated(add$ID)]))
  # connected pedigrees (union-find over families that share a person)
  parent <- seq_along(famid); names(parent) <- famid
  findp <- function(x) { while (parent[x] != x) x <- parent[x]; x }
  if (n_shared) {
    sh <- add[ID %in% add$ID[duplicated(add$ID)]]
    for (g in split(match(sh$Famid, famid), sh$ID)) {
      r <- vapply(g, findp, integer(1)); parent[r] <- min(r)
    }
  }
  if (overlap != "merge") { add <- add[!duplicated(ID)]; ped_of <- seq_along(famid) }
  else ped_of <- vapply(seq_along(famid), findp, integer(1))
  ped_of <- match(ped_of, unique(ped_of))
  if (overlap == "merge") add <- add[!duplicated(data.table::data.table(p = ped_of[match(add$Famid, famid)], ID = add$ID))]
  # rows of added people from the generation files
  pr <- pop[match(add$ID, pop$ID)]
  pr[, `:=`(Famid = add$Famid, role = add$role, in_sample = 0L, age = NA_real_)]
  dd <- data.table::copy(d); dd[, in_sample := 1L]
  out <- data.table::rbindlist(list(dd, pr), use.names = TRUE, fill = TRUE)
  out[, Pedid := ped_of[match(Famid, famid)]]
  shared_ids <- unique(add$ID[duplicated(add$ID)])
  if (overlap == "merge" && length(shared_ids)) out[in_sample == 0L & ID %in% shared_ids, Famid := NA_integer_]
  # binary traits for added people, with the run's threshold
  th <- .threshold_from_log(dir)
  for (tr in names(th)) {
    b <- paste0("B_", tr); y <- paste0("Y_", tr)
    if (b %in% names(out)) out[in_sample == 0L, (b) := as.integer(get(y) > th[[tr]])]
  }
  # parents outside the pedigree become 0 (founders)
  key <- paste(out$Pedid, out$ID)
  out[!paste(Pedid, Father_ID) %in% key, Father_ID := 0]
  out[!paste(Pedid, Mother_ID) %in% key, Mother_ID := 0]
  first <- c("Pedid", "Famid", "ID", "Father_ID", "Mother_ID", "in_sample", "role", "generation")
  data.table::setcolorder(out, c(first, setdiff(names(out), first)))
  data.table::setorderv(out, c("Pedid", "generation", "ID"))
  attr(out, "shared_people") <- n_shared
  if (n_shared && overlap == "merge")
    message(sprintf(paste0("build_pedigree(): %d added relatives were reached from more than one family; the %d families form %d pedigree%s",
                           " (the largest has %d people). For independent families use overlap = \"drop\", fewer generations_back,",
                           " or a larger population: size."),
                    n_shared, length(famid), length(unique(ped_of)), if (length(unique(ped_of)) > 1) "s" else "",
                    max(table(out$Pedid))))
  if (ndrop) message(sprintf("build_pedigree(): %d families were dropped because they share relatives with families kept before them; %d remain.",
                             ndrop, length(famid)))
  out[]
}

# Liability thresholds of binary traits, from a run's log.
.threshold_from_log <- function(dir) {
  f <- file.path(dir, "log.txt")
  if (!file.exists(f)) return(list())
  l <- grep("^binary trait .* threshold", readLines(f), value = TRUE)
  stats::setNames(as.list(as.numeric(sub(".*threshold ([-0-9.e]+) on.*", "\\1", l))), sub("^binary trait ([^:]+):.*", "\\1", l))
}

#' Add PGS from make_pgs() to long or wide family data
#'
#' @description
#' \code{\link{make_pgs}} returns its scores keyed by \code{ID}. \code{add_pgs()}
#' attaches them to the family data: to long data (one row per person, as in
#' \code{data.csv}) as new columns, and to wide data (\code{\link{to_wide}})
#' as new columns for every slot, named \code{<slot>_<score>} like the other
#' wide columns.
#'
#' @param data Long or wide family data (a data frame or data.table), or a
#'   simulation (then its \code{data.csv} is used).
#' @param pgs A result of \code{\link{make_pgs}}, its \code{scores} table, or
#'   any table with an \code{ID} column.
#' @param cols Score columns to add (default: all but \code{ID}).
#' @param replicate Which replicate to read when \code{data} is a simulation.
#' @return \code{data} with the scores added (missing scores are \code{NA}).
#' @examples
#' \dontrun{
#' sim <- simulate("etfd.yml")
#' noisy <- make_pgs(sim, weights = "direct", r2 = 0.05, label = "noisy")
#' w <- add_pgs(to_wide(sim), noisy)
#' }
#' @export
add_pgs <- function(data, pgs, cols = NULL, replicate = 1) {
  if (.is_sim(data)) data <- .read_rep_file(data, "data", replicate)
  sc <- if (inherits(pgs, "nanunanu_pgs")) pgs$scores else pgs
  sc <- data.table::as.data.table(sc)
  if (!"ID" %in% names(sc)) stop("The PGS table needs an ID column.", call. = FALSE)
  if (is.null(cols)) cols <- setdiff(names(sc), "ID")
  bad <- setdiff(cols, names(sc)); if (length(bad)) stop("Unknown column(s): ", paste(bad, collapse = ", "), call. = FALSE)
  out <- data.table::as.data.table(data)
  if ("ID" %in% names(out)) {                          # long
    clash <- intersect(cols, names(out))
    if (length(clash)) stop("Columns already in the data: ", paste(clash, collapse = ", "), call. = FALSE)
    m <- match(out$ID, sc$ID)
    for (cc in cols) out[, (cc) := sc[[cc]][m]]
    return(out[])
  }
  slots <- sub("_ID$", "", grep("_ID$", names(out), value = TRUE))
  if (!length(slots)) stop("The data have neither an ID column (long) nor <slot>_ID columns (wide).", call. = FALSE)
  for (s in slots) {
    m <- match(out[[paste0(s, "_ID")]], sc$ID)
    for (cc in cols) {
      nm <- paste0(s, "_", cc)
      if (nm %in% names(out)) stop("Column already in the data: ", nm, call. = FALSE)
      out[, (nm) := sc[[cc]][m]]
    }
  }
  out[]
}

#' Add the realized genetic relatedness of pairs of relatives to wide data
#'
#' @description
#' Extended designs write \code{pihat.csv}: for every pair of genetic
#' relatives in a family, the proportion of the genome they share identical
#' by descent, computed from the simulated crossovers. \code{add_pihat()} puts
#' these values into wide data (\code{\link{to_wide}}), one column per pair of
#' slots, so that models with measured relatedness (for example
#' twin-family models that use each pair's realized pihat rather than its
#' expected value) can read them.
#'
#' @param wide Wide data from \code{\link{to_wide}} for the same simulation
#'   and replicate.
#' @param sim The simulation (or its output directory).
#' @param what Which pair measures to add: any of \code{"pihat"},
#'   \code{"pihat_D"} (probability of sharing both alleles, IBD2),
#'   \code{"IBD0"}, \code{"IBD1"}, \code{"expected"} (expected pihat from the
#'   pedigree) and, with AA epistasis, \code{"pihat_AA"}.
#' @param slots Slots to pair (default: all slots in \code{wide}). Columns are
#'   added only for pairs of slots that are genetic relatives in at least one
#'   family.
#' @param replicate Which replicate.
#' @return \code{wide} with columns \code{<what>__<slot1>__<slot2>}
#'   (\code{NA} where the pair is not present or not related).
#' @examples
#' \dontrun{
#' sim <- simulate("etfd.yml")
#' w <- add_pihat(to_wide(sim), sim, slots = c("index1", "index2", "father", "mother"))
#' summary(w$pihat__index1__index2)
#' }
#' @export
add_pihat <- function(wide, sim, what = "pihat", slots = NULL, replicate = 1) {
  ph <- .read_rep_file(sim, "pihat", replicate, required = FALSE)
  if (is.null(ph)) stop("This run has no pihat.csv (extended designs with 'output: pihat: true' write it).", call. = FALSE)
  bad <- setdiff(what, names(ph)); if (length(bad)) stop("Not in pihat.csv: ", paste(bad, collapse = ", "), call. = FALSE)
  out <- data.table::as.data.table(wide)
  if ("ID" %in% names(out) && !"index1_ID" %in% names(out)) stop("add_pihat() needs wide data (to_wide()); for long data pihat.csv already lists the pairs.", call. = FALSE)
  all_slots <- sub("_ID$", "", grep("_ID$", names(out), value = TRUE))
  slots <- if (is.null(slots)) all_slots else intersect(slots, all_slots)
  key <- paste(ph$Famid, pmin(ph$ID1, ph$ID2), pmax(ph$ID1, ph$ID2))
  for (i in seq_along(slots)) for (j in seq_len(i - 1)) {
    a <- out[[paste0(slots[j], "_ID")]]; b <- out[[paste0(slots[i], "_ID")]]
    m <- match(paste(out$Famid, pmin(a, b), pmax(a, b)), key)
    if (all(is.na(m))) next
    for (w in what) out[, (paste0(w, "__", slots[j], "__", slots[i])) := ph[[w]][m]]
  }
  out[]
}

#' Compare realized with expected values across replicates
#'
#' @description
#' Every run writes expected values (exact algebra) beside the values realized
#' in its sample: covariances between relatives (\code{relatives_cov.csv})
#' and SEM-PGS parameters (\code{pgs_truth.csv}). In a single replicate the
#' two differ by sampling error. \code{check_sim()} pools several replicates
#' (of one run, or of several runs with the same settings): for each value it
#' reports the mean realized value, its standard error across replicates, and
#' \eqn{z} = (mean realized - expected) / SE. When the simulation and the
#' algebra agree, the \eqn{z} values scatter around 0 with standard deviation
#' about 1 (a little more with few replicates: with r replicates, \eqn{z} has
#' a t distribution with r - 1 degrees of freedom), and values beyond 3 are
#' rare.
#'
#' @param ... Simulations (\code{\link{simulate}}, \code{\link{load_sim}}) or
#'   output directories; all their replicates are pooled.
#' @param what \code{"relatives"} (\code{relatives_cov.csv}),
#'   \code{"pgs_truth"} (\code{pgs_truth.csv}) or both.
#' @param stat For relatives: compare covariances (\code{"cov"}, default) or
#'   correlations (\code{"cor"}).
#' @return A data frame (class \code{nanunanu_check}) with one row per value:
#'   \code{source}, the identifying columns, \code{expected},
#'   \code{realized} (mean over replicates), \code{se}, \code{z} (only with
#'   3 or more replicates) and \code{n_reps}. Printing it gives a summary and the largest deviations of each kind of value (\code{print(x, n = 10)} shows more).
#' @examples
#' \dontrun{
#' sim <- simulate("my.yml", nsim = 10)
#' ck <- check_sim(sim)
#' ck
#' plot(sim, type = "relatives")
#' }
#' @export
check_sim <- function(..., what = c("relatives", "pgs_truth"), stat = c("cov", "cor")) {
  stat <- match.arg(stat)
  sims <- list(...)
  dirs <- unlist(lapply(sims, function(s) {
    if (inherits(s, "nanunanu_sim")) vapply(s$replicates, `[[`, "", "directory")
    else vapply(load_sim(s)$replicates, `[[`, "", "directory")
  }))
  out <- list()
  if ("relatives" %in% what) {
    rc <- data.table::rbindlist(lapply(seq_along(dirs), function(i) {
      f <- .data_file(dirs[i], "relatives_cov"); if (is.na(f)) return(NULL)
      x <- data.table::as.data.table(.read_table(f)); x[, rep := i]; x
    }), fill = TRUE)
    if (nrow(rc)) {
      if (!"sex1" %in% names(rc)) rc[, `:=`(sex1 = "any", sex2 = "any")]
      ec <- if (stat == "cov") "expected_cov" else "expected_cor"; rcn <- if (stat == "cov") "realized_cov" else "realized_cor"
      rc <- rc[n_pairs > 0 & !is.na(get(rcn))]
      a <- rc[, list(expected = mean(get(ec)), realized = mean(get(rcn)), se = stats::sd(get(rcn)) / sqrt(.N),
                     n_reps = .N, n_pairs = mean(n_pairs)), by = c("relationship", "sex1", "sex2", "trait1", "trait2")]
      a[, source := paste0("relatives_", stat)]
      out$rel <- a
    }
  }
  if ("pgs_truth" %in% what) {
    pt <- data.table::rbindlist(lapply(seq_along(dirs), function(i) {
      f <- .data_file(dirs[i], "pgs_truth"); if (is.na(f)) return(NULL)
      x <- data.table::as.data.table(.read_table(f)); x[, rep := i]; x
    }), fill = TRUE)
    if (nrow(pt)) {
      pt <- pt[!is.na(realized_sample) & !is.na(expected)]
      a <- pt[, list(expected = mean(expected), realized = mean(realized_sample), se = stats::sd(realized_sample) / sqrt(.N),
                     n_reps = .N), by = c("parameter", "row", "col")]
      a[, source := "pgs_truth"]
      out$pgs <- a
    }
  }
  if (!length(out)) stop("No relatives_cov or pgs_truth files with realized values were found.", call. = FALSE)
  res <- data.table::rbindlist(out, fill = TRUE)
  res[, z := ifelse(se > 0 & n_reps >= 3, (realized - expected) / se, NA_real_)]
  first <- c("source", "relationship", "sex1", "sex2", "trait1", "trait2", "parameter", "row", "col")
  data.table::setcolorder(res, c(intersect(first, names(res)), setdiff(names(res), first)))
  res <- as.data.frame(res)
  attr(res, "n_reps") <- length(dirs)
  class(res) <- c("nanunanu_check", class(res))
  res
}

#' @export
print.nanunanu_check <- function(x, n = 6, ...) {
  nr <- attr(x, "n_reps")
  cat("<nanunanu_check> ", nr, " replicate(s); realized (mean over replicates) vs expected\n", sep = "")
  df <- as.data.frame(unclass(x))
  if (nr < 3) {
    cat("With fewer than 3 replicates the standard error is too unreliable for z values; use more replicates (simulate(..., nsim = 10)).\n")
    df$diff <- df$realized - df$expected
    print(utils::head(df[order(-abs(df$diff)), setdiff(names(df), c("se", "z"))], n), row.names = FALSE, digits = 4)
    return(invisible(x))
  }
  for (s in unique(df$source)) {
    z <- df$z[df$source == s & !is.na(df$z)]
    if (!length(z)) next
    cat(sprintf("  %-17s %4d values: mean z %6.2f, sd z %5.2f, |z| > 2: %d (%.0f%%), |z| > 3: %d\n", s, length(z),
                mean(z), stats::sd(z), sum(abs(z) > 2), 100 * mean(abs(z) > 2), sum(abs(z) > 3)))
  }
  cat(sprintf("  (with %d replicates z has a t distribution with %d df: |z| > 2 in about %.0f%% of values, |z| > 3 in about %.1f%%)\n",
              nr, nr - 1, 200 * stats::pt(-2, nr - 1), 200 * stats::pt(-3, nr - 1)))
  # the largest deviations of each kind of value, each with its own columns
  keep <- intersect(c("relationship", "sex1", "sex2", "trait1", "trait2", "parameter", "row", "col",
                      "expected", "realized", "se", "z"), names(df))
  for (s in unique(df$source)) {
    top <- df[df$source == s & !is.na(df$z), keep, drop = FALSE]
    if (!nrow(top)) next
    top <- top[order(-abs(top$z)), , drop = FALSE]
    top <- top[, vapply(top, function(v) !all(is.na(v)), logical(1)), drop = FALSE]
    cat("Largest deviations, ", s, ":\n", sep = "")
    print(utils::head(top, n), row.names = FALSE, digits = 4)
  }
  invisible(x)
}
