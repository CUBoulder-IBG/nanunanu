# Builds the user guide (all vignettes in one PDF) into doc/ at the package
# root. Run from the package root after installing the package:
#   Rscript vignettes/handout/build_guide.R
out_dir <- normalizePath(file.path("doc"), mustWork = FALSE)
dir.create(out_dir, showWarnings = FALSE)
rmarkdown::render("vignettes/handout/nanunanu-guide.Rmd", output_dir = out_dir,
                  intermediates_dir = tempdir(), quiet = TRUE)
message("Written: ", file.path(out_dir, "nanunanu-guide.pdf"))
