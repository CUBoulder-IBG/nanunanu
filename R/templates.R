#' Write a fully commented specification template
#'
#' @param file Where to write the template.
#' @param overwrite Overwrite an existing file.
#' @export
write_template <- function(file = "etfd_pgs_spec.yml", overwrite = FALSE) {
  if (file.exists(file) && !overwrite) stop("'", file, "' already exists; use overwrite = TRUE.", call. = FALSE)
  src <- system.file("templates", "template.yml", package = "ETFD.PGS")
  if (!nzchar(src)) stop("Template not found in the installed package.", call. = FALSE)
  file.copy(src, file, overwrite = TRUE)
  message("Template written to ", file, ". Edit it, then run preview(\"", file, "\").")
  invisible(file)
}
