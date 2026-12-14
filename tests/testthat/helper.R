suppressPackageStartupMessages(library(data.table))
write_spec <- function(lines) {
  f <- tempfile(fileext = ".yml")
  writeLines(lines, f)
  f
}
