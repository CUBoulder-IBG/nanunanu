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
write_template <- function(file = "etfd_pgs_spec.yml", overwrite = FALSE) {
  if (file.exists(file) && !overwrite) stop("'", file, "' already exists; use overwrite = TRUE.", call. = FALSE)
  src <- system.file("templates", "template.yml", package = "ETFD.PGS")
  if (!nzchar(src)) stop("Template not found in the installed package.", call. = FALSE)
  file.copy(src, file, overwrite = TRUE)
  message("Template written to ", file, ". Edit it, then run preview(\"", file, "\").")
  invisible(file)
}
