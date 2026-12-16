#' Write a commented settings file to start from
#'
#' @description
#' Writes a YAML settings file that lists every setting at its default value,
#' with a comment explaining each one. Settings are grouped from most to least
#' used. Edit the copy (any text editor, or RStudio), check it with
#' \code{\link{preview}}, and run it with \code{\link{simulate}}. You only need
#' to keep the lines you change: anything you delete takes its default.
#'
#' The one setting without a default is \code{traits} (one to three trait
#' names).
#'
#' @param file Where to write the file, for example \code{"my_sim.yml"}.
#' @param overwrite Replace the file if it already exists (default
#'   \code{FALSE}).
#' @return The file path, invisibly.
#' @examples
#' f <- file.path(tempdir(), "my_sim.yml")
#' write_template(f)
#' \dontrun{
#' file.edit(f)    # opens the file in RStudio
#' preview(f)
#' }
#' @export
write_template <- function(file = "nanunanu_settings.yml", overwrite = FALSE) {
  if (file.exists(file) && !overwrite) stop("'", file, "' already exists; use overwrite = TRUE.", call. = FALSE)
  src <- system.file("templates", "template.yml", package = "nanunanu")
  if (!nzchar(src)) stop("Template not found in the installed package.", call. = FALSE)
  file.copy(src, file, overwrite = TRUE)
  message("Template written to ", file, ". Edit it, then run preview(\"", file, "\").")
  invisible(file)
}

#' Ready-made settings files (presets)
#'
#' @description
#' nanunanu comes with settings files for common questions: classical
#' designs, SEM-PGS scenarios, assortative mating of several kinds, extended
#' twin-family, adoption and trio designs, sex and age effects, non-additive
#' genetic effects and binary traits. \code{list_presets()} lists them with
#' their titles; \code{use_preset()} copies one to a file you can edit, and
#' prints what it shows. Each file starts with a title, a paragraph on what
#' the preset illustrates and what to look for in the output, and a
#' reference; its settings are commented. Sizes are set so that a run takes
#' about a minute or less; raise \code{n_families}, \code{population: size}
#' and the numbers of causal variants for final analyses.
#'
#' @param name The preset's name (see \code{list_presets()}).
#' @param file Where to write the copy (default \code{"<name>.yml"}).
#' @param overwrite Replace \code{file} if it exists.
#' @return \code{list_presets()}: a data frame with columns \code{name},
#'   \code{title}, \code{design} and \code{traits}. \code{use_preset()}: the
#'   file path, invisibly.
#' @examples
#' list_presets()
#' f <- use_preset("trio_quad", file.path(tempdir(), "trio_quad.yml"))
#' \dontrun{
#' preview(f)
#' sim <- simulate(f)
#' }
#' @export
list_presets <- function() {
  dir <- system.file("presets", package = "nanunanu")
  f <- sort(list.files(dir, pattern = "\\.yml$", full.names = TRUE))
  rows <- lapply(f, function(x) {
    y <- yaml::read_yaml(x)
    data.frame(name = sub("\\.yml$", "", basename(x)), title = y$title %||% "", design = y$design %||% "nuclear",
               traits = paste(unlist(y$traits), collapse = ", "), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out <- out[order(match(out$name, .preset_order)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @rdname list_presets
#' @export
use_preset <- function(name, file = paste0(name, ".yml"), overwrite = FALSE) {
  src <- system.file("presets", paste0(name, ".yml"), package = "nanunanu")
  if (!nzchar(src)) {
    av <- list_presets()$name
    d <- utils::adist(name, av)[1, ]
    stop("No preset '", name, "'.", if (min(d) <= 4) paste0(" Did you mean '", av[which.min(d)], "'?"),
         " See list_presets().", call. = FALSE)
  }
  if (file.exists(file) && !overwrite) stop("'", file, "' already exists; use overwrite = TRUE.", call. = FALSE)
  file.copy(src, file, overwrite = TRUE)
  y <- yaml::read_yaml(src)
  message(y$title, "\n\n", paste(strwrap(y$description, 78), collapse = "\n"),
          "\n\nWritten to ", file, ". Check it with preview(\"", file, "\"), run it with simulate(\"", file, "\").")
  invisible(file)
}

# Order in which list_presets() shows the presets (simplest first).
.preset_order <- c("classical_baseline", "am_only", "genetic_nurture", "sempgs_univariate", "social_homogamy",
                   "strong_am_modest_pgs", "cross_trait_am", "sempgs_bivariate", "not_at_equilibrium",
                   "stratification", "admixture", "trio_quad", "trio_quad_avuncular", "twins_am_vt", "cascade_etfd",
                   "etfd_measured", "adoption_placement", "sex_limitation", "age_moderation", "etfd_age",
                   "dominance_epistasis", "binary_disease")
