# Long-to-wide conversion and combining runs -----------------------------------

#' Reshape family data to one row per family (wide format)
#'
#' @description
#' \code{data.csv} has one row per person ("long" format), which suits most
#' modern software. Classical twin and family models (for example in OpenMx or
#' Mx) often expect one row per family, with a fixed set of columns for each
#' kind of relative ("wide" format). \code{to_wide()} produces that layout.
#'
#' Every kind of relative becomes a set of numbered "slots", for example
#' \code{index1}, \code{index2}, ..., \code{father}, \code{aunt_uncle_paternal1},
#' ... Each slot gets the chosen variables as columns, named
#' \code{<slot>_<variable>}, e.g. \code{index1_Y_edu}. Families with fewer
#' relatives of a kind than there are slots have missing values (\code{NA}) in
#' the unused slots.
#'
#' The columns are the same, with the same names and order, for every design
#' and every choice of \code{design_relatives}: slots for relatives that a
#' design does not sample (grandparents in a \code{core} run, birth parents
#' outside the adoption design, ...) are present and entirely \code{NA}. So
#' wide data from different designs can be stacked or compared directly
#' (drop all-\code{NA} columns if you prefer). Two family-level columns come
#' first: \code{zygosity} of the twin pair (\code{"MZ"}, \code{"DZ"}, or
#' \code{NA} when the family has no twins) and \code{index1_adopted} (1 when
#' \code{index1} is an adoptee).
#'
#' @details
#' \strong{Order of the index slots.} In the ETFD design the two twins always
#' occupy \code{index1} and \code{index2}; other siblings follow in random
#' order. In the adoption design the adoptee is \code{index1}. In the
#' nuclear design the children are the index slots.
#'
#' \strong{Relatives tied to an index person.} An index person's spouse, the
#' spouse's parents and siblings, and the index person's children are placed
#' in slots numbered after that index person: \code{index1_spouse},
#' \code{index1_spouse_father}, \code{index1_spouse_sibling1},
#' \code{index1_child1}, and so on, so that each family's structure is kept.
#'
#' \strong{Caps.} The number of slots per kind of relative is limited by
#' \code{caps}. When a family has more relatives of a kind than slots, the ones
#' kept are chosen at random (twins and adoptees are always kept), and the
#' number left out is reported in a message and in the attribute
#' \code{"dropped"} of the result.
#'
#' @param data The long data: a data frame or data.table as in
#'   \code{data.csv}, or the result of \code{\link{simulate}} /
#'   \code{\link{load_sim}} (then replicate \code{replicate} is read).
#' @param vars Columns to spread, without the slot prefix. Default: the traits
#'   (\code{Y_}), \code{age}, \code{male} and the specified PGS
#'   (\code{dPGS_}), when present. \code{ID} is always included.
#' @param caps Named list of the maximum number of slots per kind of relative;
#'   the names are \code{index}, \code{aunt_uncle}, \code{aunt_uncle_spouse},
#'   \code{cousin}, \code{spouse_sibling}, \code{index_child},
#'   \code{biological_sibling}. Values you do not give keep their defaults:
#'   index 4, aunt_uncle 4 per side, aunt_uncle_spouse 4 per side, cousin 8
#'   per side, spouse_sibling 3 per index person, index_child 3 per index
#'   person, biological_sibling 3. Changing a cap changes the columns, so use
#'   the same caps for data you want to stack.
#' @param replicate Which replicate to read when \code{data} is a simulation.
#' @param seed Optional seed for the random choice of kept relatives.
#' @return A data.table with one row per family (\code{Famid}), with the
#'   attribute \code{"dropped"}: the number of people left out by the caps,
#'   by kind of relative.
#' @examples
#' \dontrun{
#' sim <- simulate("etfd.yml")
#' w <- to_wide(sim)
#' w <- to_wide(sim, vars = c("Y_edu", "dPGS_edu"), caps = list(index = 2))
#' }
#' @export
to_wide <- function(data, vars = NULL, caps = list(), replicate = 1, seed = NULL) {
  if (inherits(data, "nanunanu_sim") || (is.character(data) && length(data) == 1 && dir.exists(data))) {
    dir <- .rep_dir(data, replicate)
    data <- .read_table(.data_file(dir))
  }
  d <- as.data.frame(data)
  if (!is.null(seed)) set.seed(seed)
  cp <- list(index = 4, aunt_uncle = 4, aunt_uncle_spouse = 4, cousin = 8, spouse_sibling = 3,
             index_child = 3, biological_sibling = 3)
  bad <- setdiff(names(caps), names(cp))
  if (length(bad)) stop("Unknown cap(s): ", paste(bad, collapse = ", "), call. = FALSE)
  cp[names(caps)] <- caps
  if (is.null(vars)) vars <- intersect(c(grep("^Y_", names(d), value = TRUE), "age", "male",
                                         grep("^dPGS_", names(d), value = TRUE)), names(d))
  vars <- unique(c("ID", vars))
  bad <- setdiff(vars, names(d))
  if (length(bad)) stop("Unknown column(s): ", paste(bad, collapse = ", "), call. = FALSE)
  # side is empty for everyone in core designs, which fread() reads as an
  # all-NA logical column: treat missing as ""
  side <- if (is.null(d$side)) rep("", nrow(d)) else as.character(d$side)
  side[is.na(side)] <- ""
  d$.slot <- NA_character_
  dropped <- list()
  note_drop <- function(kind, n) if (n > 0) dropped[[kind]] <<- (dropped[[kind]] %||% 0) + n
  pick <- function(ii, cap, kind, first = integer(0)) {
    rest <- setdiff(ii, first)
    rest <- rest[sample.int(length(rest))]
    keep <- c(first, rest)
    note_drop(kind, max(0, length(keep) - cap))
    keep[seq_len(min(cap, length(keep)))]
  }
  for (fam in split(seq_len(nrow(d)), d$Famid)) {
    r <- d$role[fam]
    one <- function(role, sd = "", nm = role) {
      i <- fam[r == role & side[fam] == sd]
      if (length(i)) d$.slot[i[1]] <<- nm
      if (length(i) > 1) note_drop(nm, length(i) - 1)
    }
    one("father"); one("mother")
    for (sd in c("paternal", "maternal")) {
      one("grandfather", sd, paste0("grandfather_", sd)); one("grandmother", sd, paste0("grandmother_", sd))
      for (kind in c("aunt_uncle", "aunt_uncle_spouse", "cousin")) {
        k <- pick(fam[r == kind & side[fam] == sd], cp[[kind]], paste0(kind, "_", sd))
        d$.slot[k] <- paste0(kind, "_", sd, seq_along(k))
      }
    }
    one("birth_father"); one("birth_mother")
    k <- pick(fam[r == "biological_sibling"], cp$biological_sibling, "biological_sibling")
    d$.slot[k] <- paste0("biological_sibling", seq_along(k))
    idx <- fam[r == "index"]
    first <- integer(0)
    if (!is.null(d$Cotwin_ID)) first <- idx[d$Cotwin_ID[idx] > 0]
    if (!is.null(d$adopted)) first <- c(idx[d$adopted[idx] == 1], first)
    k <- pick(idx, cp$index, "index", first)
    d$.slot[k] <- paste0("index", seq_along(k))
    for (j in seq_along(k)) {
      i <- k[j]; pre <- paste0("index", j, "_")
      sp <- fam[d$ID[fam] == d$Spouse_ID[i] & r == "index_spouse"]
      if (length(sp)) {
        d$.slot[sp[1]] <- paste0(pre, "spouse")
        sf <- fam[r == "spouse_father" & d$ID[fam] == d$Father_ID[sp[1]]]; if (length(sf)) d$.slot[sf[1]] <- paste0(pre, "spouse_father")
        sm <- fam[r == "spouse_mother" & d$ID[fam] == d$Mother_ID[sp[1]]]; if (length(sm)) d$.slot[sm[1]] <- paste0(pre, "spouse_mother")
        ss <- fam[r == "spouse_sibling" & d$Father_ID[fam] == d$Father_ID[sp[1]] & d$Mother_ID[fam] == d$Mother_ID[sp[1]]]
        ss <- pick(ss, cp$spouse_sibling, "spouse_sibling")
        d$.slot[ss] <- paste0(pre, "spouse_sibling", seq_along(ss))
      }
      ch <- fam[r == "index_child" & (d$Father_ID[fam] == d$ID[i] | d$Mother_ID[fam] == d$ID[i])]
      ch <- pick(ch, cp$index_child, "index_child")
      d$.slot[ch] <- paste0(pre, "child", seq_along(ch))
    }
    # relatives of index people who were not kept
    left <- fam[is.na(d$.slot[fam]) & r %in% c("index", "index_spouse", "spouse_father", "spouse_mother", "spouse_sibling", "index_child")]
    for (i in left) note_drop(r[match(i, fam)], 1)
  }
  dd <- data.table::as.data.table(d[!is.na(d$.slot), c("Famid", ".slot", vars)])
  for (v in vars) data.table::set(dd, j = v, value = as.numeric(dd[[v]]))
  long <- data.table::melt(dd, id.vars = c("Famid", ".slot"), measure.vars = vars, variable.factor = FALSE,
                           value.name = "value")
  long[, col := paste0(.slot, "_", variable)]
  # every possible slot, in a fixed order, so that the columns are the same
  # whatever the design (slots a design does not have are NA)
  num <- function(base, n) if (n > 0) paste0(base, seq_len(n)) else character(0)
  per_index <- function(j) { pre <- paste0("index", j)
    c(pre, paste0(pre, c("_spouse", "_spouse_father", "_spouse_mother")),
      num(paste0(pre, "_spouse_sibling"), cp$spouse_sibling), num(paste0(pre, "_child"), cp$index_child)) }
  slot_order <- c(unlist(lapply(seq_len(cp$index), per_index)), "father", "mother",
                  "grandfather_paternal", "grandmother_paternal", "grandfather_maternal", "grandmother_maternal",
                  unlist(lapply(c("paternal", "maternal"), function(sd)
                    c(num(paste0("aunt_uncle_", sd), cp$aunt_uncle), num(paste0("aunt_uncle_spouse_", sd), cp$aunt_uncle_spouse),
                      num(paste0("cousin_", sd), cp$cousin)))),
                  "birth_father", "birth_mother", num("biological_sibling", cp$biological_sibling))
  cols <- as.vector(t(outer(slot_order, vars, paste, sep = "_")))
  w <- data.table::dcast(long, Famid ~ col, value.var = "value")
  miss <- setdiff(cols, names(w))
  if (length(miss)) w[, (miss) := NA_real_]
  w <- w[, c("Famid", cols), with = FALSE]
  # family-level columns: the twins' zygosity (twins are index1 and index2)
  # and whether index1 is an adoptee
  fam1 <- d[!is.na(d$.slot) & d$.slot == "index1", , drop = FALSE]
  zy <- if (!is.null(d$zygosity)) ifelse(fam1$zygosity %in% c("MZ", "DZ"), fam1$zygosity, NA_character_) else rep(NA_character_, nrow(fam1))
  ad <- if (!is.null(d$adopted)) as.integer(fam1$adopted == 1) else rep(0L, nrow(fam1))
  w[, `:=`(zygosity = zy[match(Famid, fam1$Famid)], index1_adopted = ad[match(Famid, fam1$Famid)])]
  data.table::setcolorder(w, c("Famid", "zygosity", "index1_adopted"))
  dropped <- unlist(dropped)
  if (length(dropped))
    message("to_wide(): left out by the caps: ", paste(sprintf("%s %d", names(dropped), dropped), collapse = ", "))
  attr(w, "dropped") <- dropped
  w
}

#' Combine the data of several simulations
#'
#' @description
#' Stacks the long data of several runs (for example an ETFD run and an
#' adoption run with the same settings, or several replicates) into one data
#' set, with family numbers made unique and a column saying where each family
#' came from.
#'
#' @param ... Simulations (results of \code{\link{simulate}} or
#'   \code{\link{load_sim}}), output directories, or data frames, optionally
#'   named; the names become the \code{source} column.
#' @param replicate Which replicate to read from each simulation.
#' @return A data.table: the stacked data, with \code{Famid} renumbered
#'   consecutively and a \code{source} column. Columns missing from some runs
#'   (e.g. \code{Cotwin_ID} in non-twin designs) are filled with \code{NA}.
#'   Person IDs are only unique within a run, so a column \code{ID_source}
#'   (\code{source:ID}) is added as a unique person key.
#' @examples
#' \dontrun{
#' both <- merge_designs(twins = simulate("etfd.yml"), adoption = simulate("adopt.yml"))
#' }
#' @export
merge_designs <- function(..., replicate = 1) {
  x <- list(...)
  nm <- names(x); if (is.null(nm)) nm <- rep("", length(x))
  nm[nm == ""] <- paste0("run", which(nm == ""))
  parts <- lapply(seq_along(x), function(i) {
    a <- x[[i]]
    if (inherits(a, "nanunanu_sim") || (is.character(a) && length(a) == 1 && dir.exists(a))) {
      dir <- .rep_dir(a, replicate)
      a <- .read_table(.data_file(dir))
    }
    a <- data.table::as.data.table(a)
    a[, source := nm[i]]
    a
  })
  out <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
  out[, Famid := as.integer(factor(paste(source, Famid), levels = unique(paste(source, Famid))))]
  out[, ID_source := paste0(source, ":", ID)]
  out[]
}
