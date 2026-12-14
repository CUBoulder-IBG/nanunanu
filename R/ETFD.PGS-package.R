#' ETFD.PGS: forward-time simulation of family and polygenic score data
#'
#' Typical use:
#' \preformatted{
#' write_template("my_sim.yml")   # edit the file
#' preview("my_sim.yml")          # instant check of what the inputs imply
#' sim <- simulate("my_sim.yml")  # run
#' pgs <- make_pgs(sim, weights = "population", r2 = 0.05)
#' }
#' See DESIGN.md in the source package for the full design.
#'
#' @keywords internal
#' @useDynLib ETFD.PGS, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats simulate
"_PACKAGE"
