# Reading, validating and resolving a specification file -------------------

#' Read and check a settings file
#'
#' @description
#' Reads a YAML settings file, checks every setting, fills in defaults for
#' anything left out, and returns the complete ("resolved") specification.
#' \code{\link{preview}} and \code{\link{simulate}} call it for you, so you
#' rarely need it directly; it is useful when you want to inspect or modify a
#' specification in R.
#'
#' @details
#' \strong{All problems at once.} Rather than stopping at the first mistake,
#' \code{read_spec()} collects every problem and reports them together, sorted
#' by line number, so you can fix a file in one pass. Problems include
#' misspelled or unknown settings (with a "did you mean" suggestion), values
#' of the wrong type or outside their allowed range, matrices of the wrong
#' size, and combinations that cannot work: for example variance components
#' that add up to more than 1 (leaving a negative unique-environment
#' variance), or mating targets that no population could reach (correlations
#' that are impossible given the traits' correlations, or that make the
#' variance grow without limit over generations).
#'
#' \strong{A note on YAML.} YAML is a simple text format: \code{key: value},
#' with indentation showing nesting and \code{[a, b]} for lists. One trap: YAML
#' reads the unquoted words \code{y, n, yes, no, on, off, true, false} as
#' yes/no values, so a trait called \code{y} must be written \code{"y"}.
#' \code{read_spec()} tells you when this has happened.
#'
#' \strong{Warnings} (for example a unique-environment variance below 0.01, or
#' a setting that has no effect given the others) do not stop anything but are
#' shown by \code{preview()} and at the start of \code{simulate()}.
#'
#' @param file The path of a YAML file, or a specification already returned
#'   by \code{read_spec()} (returned unchanged unless \code{override} is
#'   given).
#' @param override Optional named list of settings that replace those in the
#'   file, nested like the file, for example
#'   \code{list(mating = list(r = 0.3), seed = 7)}. Handy for running one file
#'   with several values of a parameter.
#' @return An object of class \code{nanunanu_spec}: a nested list of every
#'   setting, with the model derived from it attached as an attribute.
#'   Printing it shows the settings.
#' @seealso \code{\link{write_template}} for a commented file listing every
#'   setting; \code{\link{write_resolved_spec}}.
#' @export
read_spec <- function(file, override = NULL) {
  if (inherits(file, "nanunanu_spec")) {
    if (is.null(override)) return(file)
    raw <- attr(file, "raw"); lines <- attr(file, "lines"); src <- attr(file, "file")
  } else {
    if (!is.character(file) || length(file) != 1)
      stop("'file' must be the path to a YAML specification file.", call. = FALSE)
    if (!file.exists(file)) stop("Specification file not found: ", file, call. = FALSE)
    lines <- readLines(file, warn = FALSE)
    raw <- tryCatch(yaml::yaml.load(paste(lines, collapse = "\n")),
                    error = function(e) e)
    if (inherits(raw, "error"))
      stop(sprintf("Spec file '%s' is not valid YAML; nothing was run.\n  %s",
                   file, conditionMessage(raw)), call. = FALSE)
    src <- file
  }
  if (is.null(raw)) raw <- list()
  if (!is.list(raw) || is.null(names(raw)))
    stop(sprintf("Spec file '%s' must contain 'key: value' settings at the top level.", src),
         call. = FALSE)
  # 'run_info' is written by simulate() into resolved_spec.yml as a record of
  # the run; it is not a setting and is ignored when the file is read back.
  raw$run_info <- NULL
  user <- raw
  if (!is.null(override)) {
    if (!is.list(override)) stop("'override' must be a named list.", call. = FALSE)
    user <- utils::modifyList(raw, override)
  }

  log <- .new_log()
  lmap <- .key_lines(lines)
  if (!is.null(override)) {
    ov_paths <- .list_paths(override)
    for (p in ov_paths) lmap[p] <- NA_integer_
    attr(lmap, "override") <- ov_paths
  }

  # 1. unknown keys -----------------------------------------------------------
  .check_keys(user, .spec_schema(), character(0), log)

  # 2. traits first (they set k) ---------------------------------------------
  spec <- list()
  tr <- .parse_leaf(user$traits, .spec_schema()$traits, "traits", NULL, log)
  k <- if (is.null(tr)) NA_integer_ else length(tr)

  # 3. every leaf --------------------------------------------------------------
  given <- character(0)
  for (p in .schema_paths()) {
    sch <- .schema_get(p)
    val <- .get_path(user, p)
    if (!is.null(val)) given <- c(given, p)
    if (p == "traits") { parsed <- tr }
    else if (is.null(val)) { parsed <- .default_value(sch, k) }
    else parsed <- .parse_leaf(val, sch, p, k, log)
    spec <- .set_path(spec, p, parsed)
  }

  # defaults that depend on the design
  dd <- .design_defaults(spec$design %||% "nuclear")
  for (p in names(dd)) if (is.null(.get_path(spec, p))) spec <- .set_path(spec, p, dd[[p]])

  structure(spec, class = "nanunanu_spec", raw = raw, lines = lines, file = src,
            given = given, lmap = lmap, override = override) -> spec

  # 4. checks that combine settings -------------------------------------------
  # These also run when individual values had problems (invalid values are
  # left at their defaults), so as many problems as possible are reported in
  # one pass; internal failures caused by earlier problems are not reported.
  had_leaf_errors <- .log_has_errors(log)
  if (!is.na(k)) {
    quiet_fail <- function(e) { if (!had_leaf_errors) .err(log, "", paste("internal problem:", conditionMessage(e))); NULL }
    spec2 <- .fill_null_defaults(spec, k)
    tryCatch(.check_combined(spec2, log), error = quiet_fail)
    if (!.log_has_errors(log) || had_leaf_errors) {
      mdl <- tryCatch(.build_model(spec2, log), error = quiet_fail)
      if (had_leaf_errors) mdl <- NULL
      attr(spec, "model") <- mdl
      if (!is.null(mdl)) {
        traj <- tryCatch(.expected_trajectory(mdl), error = function(e) {
          .err(log, "", paste("the projected trajectory could not be computed:", conditionMessage(e))); NULL })
        if (!is.null(traj)) {
          bad <- which(!traj$feasible)
          if (length(bad))
            .err(log, "mating$r", if (identical(mdl$hold, "mu"))
              sprintf("with mating: hold: mu the spouse correlation grows with the variance of the mating phenotypes, and becomes impossible (a correlation above 1, or an impossible set of correlations) at generation %d; lower r or the vertical transmission paths, or use hold: correlation",
                      bad[1] - 1)
              else sprintf("the cross-mate correlation target becomes impossible at generation %d (AM and VT change the within-person correlations of the mating phenotypes); lower the cross-trait entries of r",
                           bad[1] - 1))
          VYf <- diag(.vy(traj$st, traj$sigs[[length(traj$sigs)]])$avg)
          if (any(!is.finite(VYf)) || any(VYf > 1e3))
            .err(log, "vt", "the projected phenotypic variance explodes over generations; reduce the f paths or the assortative mating")
          attr(spec, "trajectory") <- traj
        }
      }
    }
  }
  attr(spec, "warnings") <- .log_messages(log, "warning", lmap)
  if (.log_has_errors(log)) stop(.format_errors(log, src, lmap), call. = FALSE)
  spec
}

# ---------------------------------------------------------------------------
# Logging problems

.new_log <- function() { e <- new.env(); e$items <- list(); e }
.err <- function(log, path, msg) log$items[[length(log$items) + 1]] <- list(level = "error", path = path, msg = msg)
.warn <- function(log, path, msg) log$items[[length(log$items) + 1]] <- list(level = "warning", path = path, msg = msg)
.log_has_errors <- function(log) any(vapply(log$items, function(z) z$level == "error", logical(1)))

.path_label <- function(path) if (!nzchar(path)) "" else gsub("$", ": ", path, fixed = TRUE)

.path_line <- function(path, lmap) {
  if (!nzchar(path)) return(NA_integer_)
  p <- path
  repeat {
    if (!is.null(lmap) && p %in% names(lmap)) return(unname(lmap[[p]]))
    if (!grepl("$", p, fixed = TRUE)) return(NA_integer_)
    p <- sub("\\$[^$]*$", "", p)
  }
}

.log_messages <- function(log, level, lmap) {
  its <- Filter(function(z) z$level == level, log$items)
  ov <- attr(lmap, "override")
  vapply(its, function(z) {
    ln <- .path_line(z$path, lmap)
    where <- if (!is.null(ov) && z$path %in% ov) "override" else if (!is.na(ln)) paste("Line", ln) else ""
    lab <- .path_label(z$path)
    head <- paste0(where, if (nzchar(where) && nzchar(lab)) " " else "",
                   if (nzchar(lab)) paste0("(", lab, ")") else "")
    paste0(if (nzchar(head)) paste0(head, ": ") else "", z$msg)
  }, character(1))
}

.format_errors <- function(log, src, lmap) {
  msgs <- .log_messages(log, "error", lmap)
  ln <- suppressWarnings(as.integer(sub("^Line ([0-9]+).*", "\\1", msgs)))
  msgs <- unique(msgs[order(is.na(ln), ln)])
  sprintf("Error in spec file '%s': %d problem%s found; nothing was run.\n%s",
          src, length(msgs), if (length(msgs) == 1) "" else "s",
          paste0("  ", msgs, collapse = "\n"))
}

# Replace values that failed to parse (NULL) by their defaults so that the
# combined checks can still run.
.fill_null_defaults <- function(spec, k) {
  for (p in .schema_paths()) {
    if (is.null(.get_path(unclass(spec), p))) {
      d <- .default_value(.schema_get(p), k)
      if (!is.null(d)) spec <- .set_path(spec, p, d)
    }
  }
  spec
}

# ---------------------------------------------------------------------------
# Line numbers of keys in the raw YAML text (the yaml package does not keep them)

.key_lines <- function(lines) {
  out <- integer(0); ind <- integer(0); keys <- character(0)
  for (i in seq_along(lines)) {
    ln <- lines[i]
    if (grepl("^\\s*#", ln) || !nzchar(trimws(ln))) next
    m <- regmatches(ln, regexec("^( *)([A-Za-z0-9_.]+)[ \t]*:([ \t]|$)", ln))[[1]]
    if (length(m) == 0) next
    indent <- nchar(m[2]); key <- m[3]
    while (length(ind) && ind[length(ind)] >= indent) {
      ind <- ind[-length(ind)]; keys <- keys[-length(keys)]
    }
    ind <- c(ind, indent); keys <- c(keys, key)
    out[paste(keys, collapse = "$")] <- i
  }
  out
}

.list_paths <- function(x, prefix = character(0)) {
  out <- character(0)
  for (nm in names(x)) {
    p <- c(prefix, nm)
    out <- c(out, paste(p, collapse = "$"))
    if (is.list(x[[nm]]) && !is.null(names(x[[nm]]))) out <- c(out, .list_paths(x[[nm]], p))
  }
  out
}

.get_path <- function(x, path) {
  for (nm in strsplit(path, "$", fixed = TRUE)[[1]]) {
    if (!is.list(x) || is.null(x[[nm]])) return(NULL)
    x <- x[[nm]]
  }
  x
}

.set_path <- function(x, path, value) {
  parts <- strsplit(path, "$", fixed = TRUE)[[1]]
  if (length(parts) == 1) { x[parts] <- list(value); return(x) }
  sub <- x[[parts[1]]] %||% list()
  x[[parts[1]]] <- .set_path(sub, paste(parts[-1], collapse = "$"), value)
  x
}

# ---------------------------------------------------------------------------
# Unknown keys

# Settings renamed in earlier versions, so old files get a clear message.
.renamed_keys <- c(A_observed = "A_pgs", n_cv_observed = "n_cv_pgs",
                   index_mean = "index_generation: mean", index_sd = "index_generation: sd")

.check_keys <- function(x, schema, prefix, log) {
  for (nm in names(x)) {
    p <- c(prefix, nm); ps <- paste(p, collapse = "$")
    if (!nm %in% names(schema)) {
      if (nm %in% c("TRUE", "FALSE")) {
        .err(log, ps, paste0("a key was read as ", nm, ": YAML treats keys such as y, n, yes, no, on and off as true/false. ",
                             "Valid keys here: ", paste(names(schema), collapse = ", ")))
        next
      }
      if (nm %in% names(.renamed_keys)) {
        .err(log, ps, paste0("'", nm, "' has been renamed '", .renamed_keys[[nm]], "'"))
        next
      }
      .err(log, ps, paste0("unknown key '", nm, "'", .suggest(nm, schema, prefix)))
      next
    }
    sch <- schema[[nm]]
    if (.is_leaf(sch)) next
    if (!is.list(x[[nm]]) || is.null(names(x[[nm]]))) {
      .err(log, ps, paste0("'", nm, "' must be a section containing the keys: ",
                           paste(names(sch), collapse = ", ")))
      next
    }
    .check_keys(x[[nm]], sch, p, log)
  }
}

.suggest <- function(nm, schema, prefix) {
  cands <- names(schema)
  d <- utils::adist(tolower(nm), tolower(cands))[1, ]
  best <- cands[which.min(d)]
  msg <- ""
  if (length(d) && min(d) <= max(2, floor(nchar(nm) / 3))) msg <- paste0(". Did you mean '", best, "'?")
  # the key may belong to another section
  allp <- .schema_paths()
  hit <- allp[vapply(strsplit(allp, "$", fixed = TRUE), function(z) utils::tail(z, 1) == nm, logical(1))]
  if (length(hit)) {
    secs <- vapply(hit, function(h) .path_label(h), character(1))
    msg <- paste0(msg, " ('", nm, "' is a valid key under: ", paste(secs, collapse = "; "), ")")
  } else if (!nzchar(msg)) {
    msg <- paste0(". Valid keys here: ", paste(cands, collapse = ", "))
  }
  msg
}

# ---------------------------------------------------------------------------
# Leaf values

.default_value <- function(sch, k) {
  d <- sch$default
  if (is.null(d)) return(NULL)
  if (sch$type == "pertrait" && !is.na(k)) return(rep(d, k))
  if (sch$type == "traitcor" && !is.na(k)) return(diag(k))
  if (sch$type == "matrix") return(as.matrix(d))
  d
}

.as_num_matrix <- function(val) {
  if (is.null(val)) return(NULL)
  # YAML gives a row that mixes integers and decimals ([0.1, 0]) as a list
  if (is.list(val)) val <- lapply(val, function(r) if (is.list(r) && length(r) && all(vapply(r, function(e) is.numeric(e) && length(e) == 1, logical(1)))) unlist(r) else r)
  if (is.numeric(val) && is.null(dim(val)) && length(val) == 1) return(matrix(val, 1, 1))
  if (is.list(val) && length(val) > 0 && all(vapply(val, function(r) is.numeric(r) && is.null(dim(r)), logical(1)))) {
    lens <- vapply(val, length, integer(1))
    if (length(unique(lens)) != 1) return(NULL)
    return(matrix(unlist(val), nrow = length(val), byrow = TRUE))
  }
  if (is.numeric(val) && is.matrix(val)) return(val)
  if (is.numeric(val) && is.null(dim(val))) return(matrix(val, 1))  # single row
  NULL
}

.parse_leaf <- function(val, sch, path, k, log) {
  bad <- function(msg) { .err(log, path, msg); NULL }
  type <- sch$type
  # YAML returns a list when a flat sequence mixes integers and decimals ([0, 0.2])
  if (is.list(val) && length(val) && all(vapply(val, function(e) is.numeric(e) && length(e) == 1, logical(1))))
    val <- unlist(val)
  rng <- function(x) {
    if (!is.null(sch$min) && any(x < sch$min)) return(paste0("must be >= ", sch$min))
    if (!is.null(sch$max) && any(x > sch$max)) return(paste0("must be <= ", sch$max))
    ""
  }
  switch(type,
    string = {
      if (is.null(val)) return("")
      if (length(val) != 1 || is.list(val)) return(bad("must be a single piece of text"))
      as.character(val)
    },
    int = {
      if (!is.numeric(val) || length(val) != 1 || is.na(val) || val != round(val))
        return(bad(paste0("must be a whole number (got ", .show(val), ")")))
      r <- rng(val); if (nzchar(r)) return(bad(paste0(r, " (got ", val, ")")))
      as.integer(val)
    },
    num = {
      if (!is.numeric(val) || length(val) != 1 || is.na(val))
        return(bad(paste0("must be a single number (got ", .show(val), ")")))
      r <- rng(val); if (nzchar(r)) return(bad(paste0(r, " (got ", val, ")")))
      as.numeric(val)
    },
    bool = {
      if (!is.logical(val) || length(val) != 1 || is.na(val))
        return(bad(paste0("must be true or false (got ", .show(val), ")")))
      val
    },
    relgroups = {
      v <- unlist(val)
      if (!is.character(v) || !length(v)) return(bad("must be core, extended, or a list of groups of relatives"))
      if (length(v) == 1 && v %in% c("core", "extended")) return(v)
      badg <- setdiff(v, .rel_group_names)
      if (length(badg)) return(bad(paste0("unknown group(s): ", paste(badg, collapse = ", "), ". Use core, extended, or a list of: ",
                                          paste(.rel_group_names, collapse = ", "))))
      if ("cousins" %in% v && !"aunts_uncles" %in% v) return(bad("cousins are sampled through their parents: add aunts_uncles"))
      if ("spouse_family" %in% v && !"index_spouses" %in% v) return(bad("spouse_family needs index_spouses"))
      unique(v)
    },
    choice = {
      if (!is.character(val) || length(val) != 1)
        return(bad(paste0("must be one of: ", paste(sch$choices, collapse = ", "))))
      if (!val %in% sch$choices) {
        d <- utils::adist(val, sch$choices)[1, ]
        sug <- if (min(d) <= 3) paste0(" Did you mean '", sch$choices[which.min(d)], "'?") else ""
        if (identical(val, "convergence"))
          sug <- paste0(" 'convergence' was removed: true convergence (spouses becoming alike after marriage) ",
                        "needs a spouse-to-spouse path and is planned for a later version. What it used to ",
                        "do (sorting on E) can be set with custom weights.")
        return(bad(paste0("'", val, "' is not allowed; use one of: ",
                          paste(sch$choices, collapse = ", "), ".", sug)))
      }
      if (!is.null(sch$available) && !val %in% sch$available)
        return(bad(paste0("'", val, "' is planned but not available in this version (",
                          .pkg_version(), "); available: ", paste(sch$available, collapse = ", "))))
      val
    },
    seed = {
      if (is.character(val) && length(val) == 1 && val == "random") return("random")
      if (is.numeric(val) && length(val) == 1 && !is.na(val) && val == round(val) &&
          val >= 1 && val <= .Machine$integer.max) return(as.integer(val))
      bad(paste0("must be a whole number between 1 and ", .Machine$integer.max,
                 " or \"random\" (got ", .show(val), ")"))
    },
    traitnames = {
      if (is.null(val)) return(bad("is required: give 1 to 3 trait names, e.g. traits: [edu, height]"))
      if (is.list(val) && any(vapply(val, is.logical, logical(1))) || is.logical(val))
        return(bad(paste0("one of the names was read as TRUE/FALSE. The YAML format treats unquoted ",
                          "y, n, yes, no, on, off, true and false as yes/no values; put such names in quotes, ",
                          "e.g. traits: [x, \"y\"]")))
      if (is.list(val)) val <- unlist(val)
      if (!is.character(val) && !is.numeric(val)) return(bad("must be a list of 1 to 3 names"))
      val <- as.character(unlist(val))
      if (length(val) < 1 || length(val) > 3) return(bad(paste0("must contain 1 to 3 names (got ", length(val), ")")))
      okn <- grepl("^[A-Za-z][A-Za-z0-9_]{0,19}$", val)
      if (!all(okn)) return(bad(paste0("invalid name(s): ", paste(val[!okn], collapse = ", "),
                                       ". Use letters, digits and underscores, starting with a letter (max 20 characters)")))
      if (anyDuplicated(val)) return(bad("trait names must be unique"))
      val
    },
    pertrait = {
      if (is.na(k)) return(NULL)
      if (!is.numeric(val) || any(is.na(val))) return(bad("must be a number for each trait"))
      if (length(val) != k) return(bad(paste0("must have one value per trait (", k, " value",
                                              if (k > 1) "s" else "", "; got ", length(val), ")")))
      r <- rng(val); if (nzchar(r)) return(bad(r))
      as.numeric(val)
    },
    traitcor = {
      if (is.na(k)) return(NULL)
      M <- .as_num_matrix(val)
      if (k == 1) {
        if (!is.null(M) && length(M) == 1 && M[1] == 0) return(diag(1))
        return(bad("cross-trait correlations need 2 or 3 traits; remove this key"))
      }
      if (is.null(M)) return(bad("must be a correlation (2 traits), three correlations (3 traits) or a full matrix"))
      if (k == 2 && length(M) == 1) R <- matrix(c(1, M[1], M[1], 1), 2)
      else if (k == 3 && length(M) == 3) {
        v <- as.numeric(M); R <- diag(3); R[1, 2] <- R[2, 1] <- v[1]; R[1, 3] <- R[3, 1] <- v[2]; R[2, 3] <- R[3, 2] <- v[3]
      } else if (k == 3 && length(M) == 1 && M[1] == 0) R <- diag(3)
      else if (all(dim(M) == c(k, k))) R <- M
      else return(bad(paste0("wrong size for ", k, " traits: give ",
                             if (k == 2) "one correlation" else "three correlations in the order (1,2), (1,3), (2,3)",
                             " or a ", k, " x ", k, " matrix")))
      if (any(abs(R[upper.tri(R)]) >= 1)) return(bad("correlations must be between -1 and 1"))
      if (any(abs(diag(R) - 1) > 1e-12)) return(bad("a correlation matrix must have 1 on the diagonal"))
      if (max(abs(R - t(R))) > 1e-12) return(bad("the correlation matrix must be symmetric"))
      if (!.is_psd(R)) return(bad("these correlations are not jointly possible (the correlation matrix is not positive semidefinite)"))
      R
    },
    matrix = {
      M <- .as_num_matrix(val)
      if (is.null(M) || any(is.na(M))) return(bad("must be a number or a matrix written as rows, e.g. [[0.1, 0.0], [0.05, 0.2]]"))
      M
    },
    numvec = {
      if (!is.numeric(val) || any(is.na(val))) return(bad("must be a list of numbers"))
      as.numeric(unlist(val))
    },
    weights = {
      if (is.null(val)) return(NULL)
      if (!is.list(val) || is.null(names(val)))
        return(bad("must name each phenotype and give its component weights, e.g.\n      mp1: {F_edu: 1, E_edu: 1}"))
      out <- list()
      for (nm in names(val)) {
        w <- val[[nm]]
        if (!is.list(w) || is.null(names(w)) || !all(vapply(w, is.numeric, logical(1)))) {
          .err(log, paste0(path, "$", nm), "must be a set of 'component_trait: weight' pairs, e.g. {F_edu: 1, E_edu: 1}")
          next
        }
        out[[nm]] <- unlist(w)
      }
      out
    },
    stop("internal: unknown leaf type ", type)
  )
}

.show <- function(x) {
  if (is.null(x)) return("nothing")
  s <- paste(utils::capture.output(dput(x)), collapse = "")
  if (nchar(s) > 40) paste0(substr(s, 1, 37), "...") else s
}

# ---------------------------------------------------------------------------
# Checks across settings (before the model is built)

.check_combined <- function(spec, log) {
  k <- length(spec$traits)
  given <- attr(spec, "given")
  G <- spec$population$generations

  # environments shared only by relatives the design does not sample
  des <- spec$design %||% "nuclear"
  if (des != "etfd") for (v in c("TW", "MZ")) {
    vv <- spec$variance[[v]]
    if (!is.null(vv) && any(unlist(vv) != 0))
      .warn(log, paste0("variance$", v), sprintf(
        "is not zero, but the %s design samples no twins, so %s is shared by no one in the data and acts as extra unique environment (E)",
        des, v))
  }

  isb <- spec$index_sibship
  if (!is.null(isb$min) || !is.null(isb$max)) {
    if (!des %in% c("nuclear", "efd"))
      .err(log, "index_sibship", sprintf("applies to the nuclear and efd designs only (the %s design samples its own index sibship)", des))
    else if (!is.null(isb$min) && !is.null(isb$max) && isb$min > isb$max)
      .err(log, "index_sibship$min", "must not be larger than index_sibship$max")
  }
  if (des == "nuclear" && !identical(spec$design_relatives, "core") && "design_relatives" %in% given)
    .warn(log, "design_relatives", "applies to the extended designs only; it is ignored in the nuclear design (use design: efd for parents' siblings and cousins)")

  g <- spec$genetics
  if (g$maf_min > g$maf_max) .err(log, "genetics$maf_min", "must not be larger than maf_max")
  if (any(spec$variance$A_pgs > 0) && g$n_cv_pgs < k)
    .err(log, "genetics$n_cv_pgs", paste0("must be at least the number of traits (", k, ")"))
  if (any(spec$variance$A_latent > 0) && g$n_cv_latent < k)
    .err(log, "genetics$n_cv_latent", paste0("must be at least the number of traits (", k, ") when A_latent > 0"))

  for (sec in c("mating", "vt")) {
    key <- if (sec == "mating") "phenotype" else "parenting"
    kw <- spec[[sec]][[key]]
    if (kw == "custom" && is.null(spec[[sec]]$weights))
      .err(log, paste0(sec, "$", key), "is 'custom', so 'weights' must be given")
    if (kw != "custom" && !is.null(spec[[sec]]$weights))
      .err(log, paste0(sec, "$weights"), paste0("is only used when ", key, ": custom (", key, " is '", kw, "')"))
    if (!is.null(spec[[sec]]$weights) && length(spec[[sec]]$weights) > 3)
      .err(log, paste0(sec, "$weights"), "at most 3 phenotypes are allowed")
  }

  rs <- spec$mating$r_scale_by_generation
  if (!is.null(rs) && length(rs) != G)
    .err(log, "mating$r_scale_by_generation",
         paste0("must have one value per generation (", G, "; got ", length(rs), ")"))

  vt <- spec$vt
  if (!is.null(vt$f) && (!is.null(vt$f_paternal) || !is.null(vt$f_maternal)))
    .err(log, "vt$f", "give either 'f' (same for both parents) or 'f_paternal'/'f_maternal', not both")

  off <- spec$population$offspring
  if (off$distribution == "poisson" && !is.null(off$mean) && "population$growth" %in% given)
    .err(log, "population$offspring$mean",
         "conflicts with 'population: growth'. Give one: growth sets the population-size change; mean sets children per couple (growth = mean / 2)")
  if (off$distribution == "fixed") {
    if (is.null(off$mean) && !"population$growth" %in% given) {
      # default fixed number is 2
    } else if (!is.null(off$mean) && off$mean != round(off$mean)) {
      .err(log, "population$offspring$mean", "must be a whole number when distribution is 'fixed'")
    }
  }

  st <- spec$stratification
  st_given <- given[startsWith(given, "stratification$") & given != "stratification$enabled"]
  st_given <- st_given[vapply(st_given, function(p) {
    d <- .default_value(.schema_get(p), k); v <- .get_path(spec, p)
    !isTRUE(all.equal(as.numeric(v), as.numeric(d)))
  }, logical(1))]
  if (!st$enabled && length(st_given))
    .warn(log, st_given[1], "stratification settings are ignored because 'stratification: enabled' is false")

  invisible(NULL)
}

#' @export
print.nanunanu_spec <- function(x, ...) {
  cat("<nanunanu_spec> ", if (nzchar(x$title)) x$title else "(untitled)", "\n", sep = "")
  cat("  file:   ", attr(x, "file"), "\n", sep = "")
  cat("  traits: ", paste(x$traits, collapse = ", "), "\n", sep = "")
  cat("  design: ", x$design, "\n", sep = "")
  cat("Use preview() to see what these settings imply.\n")
  invisible(x)
}

#' Write a complete settings file, with every default filled in
#'
#' @description
#' Writes a checked specification back to a YAML file, including every
#' setting that took its default value. \code{\link{simulate}} does this
#' automatically (as \code{resolved_spec.yml} in the output directory, with the
#' seed actually used), so that a run is fully documented and can be repeated
#' exactly even if defaults change in a later version of the package.
#'
#' @param spec A specification returned by \code{\link{read_spec}}.
#' @param file Path of the file to write.
#' @param extra Optional named list recorded under \code{run_info} at the end
#'   of the file (ignored when the file is read back). If it contains
#'   \code{seed_used}, that value also replaces \code{seed}, so the file
#'   reproduces the run.
#' @return The file path, invisibly.
#' @export
write_resolved_spec <- function(spec, file, extra = list()) {
  x <- unclass(spec)
  attributes(x) <- list(names = names(x))
  tomat <- function(z) {
    if (is.matrix(z)) return(lapply(seq_len(nrow(z)), function(i) as.numeric(z[i, ])))
    if (is.list(z)) return(lapply(z, tomat))
    z
  }
  if (length(x$traits) == 1) x$correlation <- NULL   # not a setting for one trait
  x <- tomat(x)
  if (!is.null(extra$seed_used)) x$seed <- extra$seed_used
  if (length(extra)) x$run_info <- extra
  hdr <- c(paste0("# Resolved nanunanu specification (package version ", .pkg_version(), ")"),
           paste0("# Written ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                  " from '", attr(spec, "file"), "'"),
           "# All defaults are filled in and 'seed' is the seed actually used, so running this",
           "# file reproduces the simulation exactly (choose a new output directory, or set",
           "# overwrite: true). 'run_info' at the end is a record only and is ignored when read.", "")
  writeLines(c(hdr, yaml::as.yaml(x)), file)
  invisible(file)
}
