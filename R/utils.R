# Small internal helpers -----------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

# Symmetric matrix square root and multivariate normal draws that tolerate
# positive semidefinite (rank-deficient) covariance matrices.
.msqrt <- function(S) {
  S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE)
  v <- pmax(e$values, 0)
  e$vectors %*% (sqrt(v) * t(e$vectors))
}

.rmvn <- function(n, Sigma) {
  k <- ncol(Sigma)
  if (all(Sigma == 0)) return(matrix(0, n, k))
  Z <- matrix(stats::rnorm(n * k), n, k)
  Z %*% .msqrt(Sigma)
}

.is_psd <- function(S, tol = 1e-10) {
  S <- (S + t(S)) / 2
  min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) >= -tol
}

.is_pd <- function(S, tol = 1e-10) {
  S <- (S + t(S)) / 2
  min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) > tol
}

.inv <- function(S) {
  out <- tryCatch(solve(S), error = function(e) NULL)
  if (is.null(out)) out <- MASS::ginv(S)
  out
}

# Population covariance (denominator n) of the columns of X.
.pcov <- function(X, Y = X) {
  X <- as.matrix(X); Y <- as.matrix(Y)
  n <- nrow(X)
  Xc <- sweep(X, 2, colMeans(X)); Yc <- sweep(Y, 2, colMeans(Y))
  crossprod(Xc, Yc) / n
}

# Standardize columns with population SD (denominator n); constant columns -> 0.
.pstd <- function(X) {
  X <- as.matrix(X)
  mu <- colMeans(X)
  Xc <- sweep(X, 2, mu)
  s <- sqrt(colMeans(Xc^2))
  s[s == 0] <- 1
  sweep(Xc, 2, s, "/")
}

.diagm <- function(x) {
  if (length(x) == 1) matrix(x, 1, 1) else diag(x)
}

.fmt <- function(x, d = 3) formatC(x, digits = d, format = "f")

.cat <- function(..., quiet = FALSE) if (!quiet) cat(..., sep = "")

.pkg_version <- function() {
  as.character(tryCatch(utils::packageVersion("nanunanu"), error = function(e) "dev"))
}

# Write a data frame/table as CSV or RDS.
.write_table <- function(x, path_noext, format = "csv") {
  if (format == "rds") {
    p <- paste0(path_noext, ".rds"); saveRDS(x, p)
  } else if (format == "csv.gz") {
    p <- paste0(path_noext, ".csv.gz"); data.table::fwrite(x, p, compress = "gzip")
  } else {
    p <- paste0(path_noext, ".csv"); data.table::fwrite(x, p)
  }
  p
}

# Read a table written by .write_table(), whatever its format.
.read_table <- function(f) {
  if (grepl("rds$", f)) return(readRDS(f))
  if (grepl("gz$", f) && !requireNamespace("R.utils", quietly = TRUE)) {
    # fread() needs R.utils for .gz files; fall back to a slower reader
    return(data.table::as.data.table(utils::read.csv(gzfile(f), stringsAsFactors = FALSE)))
  }
  data.table::fread(f, showProgress = FALSE)
}

# The data file of a run directory (data.csv, data.csv.gz or data.rds).
.data_file <- function(dir, name = "data") {
  f <- list.files(dir, pattern = paste0("^", name, "\\.(csv|csv\\.gz|rds)$"), full.names = TRUE)
  if (length(f)) f[1] else NA_character_
}

# Lets data.table syntax work in code evaluated in this namespace (and its tests).
.datatable.aware <- TRUE

# data.table column names used with non-standard evaluation
utils::globalVariables(c("col", ".slot", "variable", "source", "Famid", "ID_source", "generation", "in_sample",
                         "Pedid", "ID", "Father_ID", "Mother_ID", "n_pairs", "realized_sample", "expected", "realized",
                         "se", "z", ".N"))

# Memory tracing for development: options(nanunanu.memtrace = TRUE) prints the
# resident and peak memory of the R process at labelled points.
.memtrace <- function(label) {
  if (!isTRUE(getOption("nanunanu.memtrace"))) return(invisible())
  st <- tryCatch(readLines("/proc/self/status"), error = function(e) character(0))
  g <- function(k) { x <- grep(k, st, value = TRUE); if (length(x)) as.numeric(gsub("[^0-9]", "", x)) / 1e6 else NA }
  message(sprintf("[mem] %-28s rss %.2f GB  peak %.2f GB  (%s)", label, g("VmRSS"), g("VmHWM"), format(Sys.time(), "%H:%M:%S")))
}

# stats::simulate is re-exported so that nanunanu::simulate("my.yml") works
# (documented in ?simulate, whose topic is the methods for settings files)
#' @importFrom stats simulate
#' @rawNamespace export(simulate)
NULL
