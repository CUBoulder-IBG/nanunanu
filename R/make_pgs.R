# make_pgs(): polygenic scores from a finished simulation ---------------------

#' Make polygenic scores (and their true SEM-PGS parameters) for a simulation
#'
#' @description
#' Builds polygenic scores (PGS) for everyone in a finished simulation's sample
#' and reports the TRUE values of the SEM-PGS parameters for exactly that PGS.
#' A PGS is a weighted sum of a person's alleles: an estimate of their
#' genetic predisposition for a trait. For every sampled person you get the
#' full score (\code{dPGS}) and four "haplotypic" scores, each computed on one
#' copy of the genome: the copy the person received from the father
#' (\code{PGS_Tp}, transmitted) and the father's other copy, which the person
#' did not receive (\code{PGS_NTp}, non-transmitted), and likewise from the
#' mother (\code{PGS_Tm}, \code{PGS_NTm}). Non-transmitted scores matter
#' because they can be associated with the child's trait only through the
#' environment the parents provide or through assortative mating, not through
#' the child's own genes (Kong et al., 2018; Balbona et al., 2021). The scores are
#' returned (and written to \code{pgs_<label>.csv}) keyed by \code{ID}, so they
#' merge directly with \code{data.csv}.
#'
#' You can call \code{make_pgs()} several times on the same simulation to get
#' PGS of different quality (for example a perfect PGS and a noisy GWAS-based
#' one); give each a different \code{label}.
#'
#' @section Which weights? The three choices:
#' A PGS is a weighted sum of a person's alleles. Only the "observed" causal
#' variants (CVs) are ever used; the "latent" CVs stand for genetic variation
#' that no PGS captures.
#' \describe{
#'   \item{\code{"true"} (default)}{Each observed CV is weighted by its true
#'     direct effect, with no error. This PGS is exactly the genetic value of
#'     the observed CVs, so it captures all of \code{A_observed} and none of
#'     \code{A_latent}. Its true SEM-PGS parameters are the ones in
#'     \code{sempgs_parameters.csv}, and all of the model's assumptions hold,
#'     including those of the multivariate model. \code{r2} is ignored.}
#'   \item{\code{"direct"}}{The true direct effects plus random error, like a
#'     PGS from a within-family GWAS of limited size. The error is scaled so
#'     the PGS explains \code{r2} of the trait's variance. Requires \code{r2}.}
#'   \item{\code{"population"}}{Effects estimated in an ordinary GWAS of the
#'     held-out sample of unrelated people from the target generation, plus
#'     random error scaled to reach \code{r2}. Population GWAS estimates also
#'     pick up indirect effects (through vertical transmission),
#'     assortative-mating-induced correlations between variants, and, with
#'     stratification, ancestry differences. This is the realistic case.
#'     Requires \code{r2}.}
#' }
#'
#' @section Which weights for which question:
#' \describe{
#'   \item{Does a model recover the truth when its assumptions hold?}{Use
#'     \code{"true"}. To study a less predictive PGS while keeping every
#'     assumption satisfied, lower \code{A_observed} (and raise
#'     \code{A_latent}) in the settings file: the PGS then captures a smaller
#'     share of the genetic variance, with no error in its weights.}
#'   \item{How does an imperfect but unbiased PGS behave?}{Use \code{"direct"}
#'     with \code{r2}. SEM-PGS is built for an imperfect PGS: whatever the PGS
#'     misses is absorbed by the latent genetic factor, so a noisier PGS simply
#'     has a smaller \code{delta} and a larger \code{a}. With one trait, the
#'     model's assumptions still hold. With two or three traits that share
#'     genetic effects, random error in the weights breaks two assumptions of
#'     the multivariate model (see "Assumption checks"), so this is also the way
#'     to measure the bias that causes.}
#'   \item{What happens with a PGS from an ordinary GWAS?}{Use
#'     \code{"population"} with \code{r2}: for example, to study population
#'     stratification (compare \code{gwas_adjust = FALSE} and \code{TRUE}), or
#'     weights inflated by indirect effects (vertical transmission) and by the
#'     correlations between variants that assortative mating creates.}
#'   \item{Is a problem due to how predictive the PGS is, or to what its
#'     weights contain?}{Build a \code{"direct"} and a \code{"population"} PGS
#'     with the same \code{r2} (and different labels) from the same simulation.
#'     Both predict the trait equally well in the target generation, so
#'     differences in the results come from the systematic content of the
#'     population-GWAS weights rather than from their noise. The \code{r2}
#'     must not exceed the maximum of either kind (printed by
#'     \code{make_pgs()}). Because the GWAS is run once per simulated
#'     population, use several replicates to separate systematic effects from
#'     chance.}
#' }
#'
#' @section What "true SEM-PGS parameters" means for an imperfect PGS:
#' SEM-PGS (Balbona et al., 2021; Lyu et al., 2026) is a structural equation
#' model for trios (father, mother, child) with haplotypic PGS. It splits each
#' trait's additive genetic value into two parts: the part captured by the PGS
#' you have, whose effect on the trait is called \code{delta}, and a latent
#' (unmeasured) remainder, the "latent genetic score", whose effect is called
#' \code{a}. The model's parameters are therefore defined relative to a
#' particular PGS: a better PGS has a larger \code{delta} and a smaller
#' \code{a}, even though the simulated biology is the same. \code{make_pgs()} uses the
#' same definitions for every PGS:
#' \itemize{
#'   \item \code{delta} is the regression, in the base population (generation
#'     0, before assortative mating or vertical transmission have had any
#'     effect), of a trait's direct additive genetic value (the sum of the
#'     true effects of all its causal variants) on that trait's PGS;
#'   \item the latent genetic score is what remains of the direct additive
#'     genetic value after removing \code{delta} times the PGS. By construction
#'     it is uncorrelated with the same trait's PGS in the base population, as
#'     SEM-PGS assumes. It is scaled so that its base-population variance per
#'     haplotype (\code{j}) equals the PGS's (\code{k}), the convention of Lyu
#'     et al. (2026), and \code{a} is its effect;
#'   \item all other quantities are then computed for this PGS and this latent
#'     score. These include, for example, \code{w} (covariance between the
#'     child's family environment and the PGS: gene-environment covariance),
#'     \code{thetaNT} (covariance between the child's trait and the parents'
#'     non-transmitted haplotypic PGS: the signature of genetic nurture and
#'     assortative mating; Kong et al., 2018) and \code{gt} (covariance between
#'     the father's and mother's haplotypic PGS created by assortative mating).
#'     Every quantity is listed and explained in words in the
#'     \code{description} column of the output, and in
#'     \code{\link{ETFD.PGS-package}}.
#' }
#' Nothing about the simulated population changes when you build a different
#' PGS: the genetic effects, the variance components, assortative mating and
#' vertical transmission are fixed by \code{simulate()}. What changes is how
#' SEM-PGS divides that same genetic value into a "PGS part" and a "latent
#' part", and therefore what the model's parameters mean and the values an
#' estimator should recover. With \code{weights = "true"}, the PGS part is
#' exactly the observed CVs and the latent part exactly the latent CVs, so the
#' SEM-PGS parameters coincide with the simulation's own input values (for
#' example, \code{delta} = sqrt(\code{A_observed}) on the default scale).
#' With noisy weights the PGS captures less of the genetic value, and the
#' latent genetic factor of SEM-PGS takes up the rest, as the model intends:
#' the true \code{delta} for that PGS is smaller and the true \code{a}
#' larger, and the latent score contains both the latent CVs and whatever the
#' noisy weights miss of the observed CVs. Total genetic variance is the same
#' either way.
#'
#' The parameters are reported in two ways, in \code{x$truth} and in
#' \code{pgs_<label>_truth.csv}:
#' \describe{
#'   \item{\code{expected}}{From exact algebra (the state-covariance recursion
#'     extended to carry this PGS): the average over infinitely many replicate
#'     populations.}
#'   \item{\code{realized_sample}}{Computed in the sampled families of this
#'     replicate. It differs from \code{expected} by sampling error (and,
#'     slightly, because a finite number of CVs is simulated). If you fit
#'     SEM-PGS to this sample, these are the values that a perfect estimator
#'     would return.}
#' }
#' Note that \code{sempgs_parameters.csv} (written by \code{simulate}) reports
#' realized values in the WHOLE target generation, whereas
#' \code{realized_sample} uses only the sampled families, so the two differ
#' slightly even for \code{weights = "true"}. For a trait with no latent
#' genetic component (\code{A_latent} = 0) and \code{weights = "true"}, all
#' latent-score quantities are 0.
#'
#' @section Assumption checks:
#' With two or three traits, multivariate SEM-PGS makes two assumptions about
#' the PGS that a perfect PGS satisfies but a noisy PGS generally does not when
#' the traits share genetic effects (a non-zero genetic correlation):
#' \enumerate{
#'   \item In the base population, each trait's PGS is uncorrelated with every
#'     OTHER trait's latent score. (It is uncorrelated with its own trait's
#'     latent score by construction.) A noisy PGS for trait 1 misses part of
#'     trait 1's genetic value; because the same variants affect trait 2, the
#'     missed part is correlated with trait 2's PGS.
#'   \item The cross-trait genetic correlation is the same for the PGS part as
#'     for the latent part. In the notation of Lyu et al. (2026), the
#'     base-population covariance between the two traits' haplotypic PGS (k12)
#'     equals that between their latent scores (j12), on the correlation
#'     scale. Noise in the
#'     weights that is uncorrelated across traits (\code{noise_cor = 0})
#'     lowers the correlation between the two PGS; noise that is correlated
#'     across traits (as with overlapping GWAS samples) can raise it.
#' }
#' The printed summary and \code{x$info$diagnostics} report both in base-
#' population correlation units: the correlation between each trait's latent
#' score and each other trait's PGS, and the PGS-part genetic correlation minus
#' the latent-part genetic correlation. Values near 0 mean the assumptions hold;
#' values away from 0 mean that SEM-PGS fitted to this PGS will give somewhat
#' biased cross-trait estimates even with infinite data. That bias is a real
#' property of using an imperfect PGS, which is exactly what a simulation can
#' measure: compare the estimates with the true values in \code{x$truth}.
#' (Lyu et al., 2026, discuss these assumptions; Kim et al., 2021, studied the
#' bias and precision of PGS-based parental-effect models more generally.)
#'
#' @section How noise is added and how r2 is reached:
#' For \code{"direct"} and \code{"population"}, normally distributed noise is
#' added to every CV's weight. Its size is found numerically so that the
#' squared correlation between dPGS and the trait, in the sampled offspring of
#' the target generation, equals \code{r2} exactly. Because adding noise can
#' only lower the R-squared, \code{r2} cannot exceed the value the weights reach
#' without noise; that maximum is reported (and given in the error message if
#' \code{r2} is too high). The R-squared is measured in the target generation,
#' after assortative mating and vertical transmission have had their effects,
#' because that is the generation in which a real PGS would be evaluated.
#'
#' @section Scaling of the scores:
#' A PGS has no natural units. SEM-PGS fixes the scale through k, the variance
#' of one haplotypic PGS in the base population (generation 0, before
#' assortative mating and vertical transmission); other parameters, such as
#' delta, change with the scale accordingly. The options are:
#' \describe{
#'   \item{\code{"base"} (default)}{dPGS has variance 1 in the base population
#'     (generation 0), so each haplotypic score has base variance k = 1/2. This
#'     matches the SEM-PGS convention. In the target generation the variance is
#'     usually larger than 1 because of assortative mating.}
#'   \item{\code{"current_full"}}{dPGS has variance 1 in the sampled target
#'     generation, as a researcher would usually standardize a real PGS. The
#'     implied base k is then less than 1/2 under positive assortative mating;
#'     it is reported.}
#'   \item{\code{"current_haplotype"}}{each haplotypic score has variance 1/2 in
#'     the sampled target generation.}
#' }
#' Whichever you choose, the true parameters in \code{x$truth} are on the same
#' scale as the scores.
#'
#' @param sim The result of \code{\link{simulate}} or \code{\link{load_sim}},
#'   or the path of a run's output directory.
#' @param weights \code{"true"} (default), \code{"direct"} or
#'   \code{"population"}; see the section "Which weights?".
#' @param r2 For \code{"direct"} and \code{"population"} only: the R-squared
#'   the full PGS should have with the trait in the target generation, one value
#'   per trait (for example \code{c(0.05, 0.10)}). Must not exceed what the
#'   weights reach with no noise.
#' @param noise_cor Correlation between traits of the noise added to the
#'   weights. 0 (default) treats the PGS for different traits as coming from
#'   independent GWAS; positive values mimic GWAS with overlapping samples. One
#'   number for 2 traits; three numbers (1-2, 1-3, 2-3) or a matrix for 3.
#' @param gwas_adjust For \code{"population"} with population stratification
#'   only: use GWAS estimates adjusted for each person's ancestry (removing most
#'   stratification bias) instead of the unadjusted ones (default \code{FALSE}).
#' @param scale \code{"base"} (default), \code{"current_full"} or
#'   \code{"current_haplotype"}; see "Scaling of the scores".
#' @param label A short name (letters, digits, underscores) added to column and
#'   file names so that several PGS can be kept side by side, for example
#'   \code{dPGS_noisy_edu}. Defaults to \code{"true"}, \code{"direct"} or
#'   \code{"pop"}. Use \code{""} for no label.
#' @param replicate For runs with several replicates: which one to use.
#' @param seed Optional random seed for the weight noise, so that the same PGS
#'   can be rebuilt.
#' @param write Write \code{pgs_<label>.csv} (scores) and
#'   \code{pgs_<label>_truth.csv} (true parameters) into the run directory
#'   (default \code{TRUE}).
#'
#' @return An object of class \code{etfd_pgs}, a list with
#' \describe{
#'   \item{\code{scores}}{A data.table with one row per sampled person:
#'     \code{ID}, then \code{dPGS_<label>_<trait>}, \code{PGS_Tp_...},
#'     \code{PGS_Tm_...}, \code{PGS_NTp_...} and \code{PGS_NTm_...}. For the
#'     sampled parents, T and NT refer to what they received from (and did not
#'     receive from) the grandparents.}
#'   \item{\code{truth}}{The true parameters for this PGS (see above): a long
#'     table with columns \code{parameter}, \code{row}, \code{col},
#'     \code{expected}, \code{realized_sample} and \code{description} (what
#'     the row means, in words). Rows whose parameter starts with
#'     \code{check_} are the assumption checks.}
#'   \item{\code{info}}{Details: the r2 targeted, reached and maximal; the
#'     noise scale; the implied k; \code{delta}, \code{a} and \code{j} for this
#'     PGS; the assumption checks (\code{diagnostics}); simple realized
#'     PGS statistics in the sample (\code{realized}).}
#'   \item{\code{file}, \code{truth_file}}{Paths of the files written.}
#' }
#' Printing the object gives a plain-language summary.
#'
#' @references
#' Balbona, J. V., Kim, Y., & Keller, M. C. (2021). Estimation of parental effects using polygenic scores. \emph{Behavior Genetics}, 51, 264-278. \doi{10.1007/s10519-020-10032-w}
#'
#' Kim, Y., Balbona, J. V., & Keller, M. C. (2021). Bias and precision of parameter estimates from models using polygenic scores to estimate environmental and genetic parental influences. \emph{Behavior Genetics}, 51, 279-288. \doi{10.1007/s10519-020-10033-9}
#'
#' Kong, A., Thorleifsson, G., Frigge, M. L., et al. (2018). The nature of nurture: effects of parental genotypes. \emph{Science}, 359, 424-428. \doi{10.1126/science.aan6877}
#'
#' Lyu, X., Balbona, J., Chen, T., & Keller, M. C. (2026). The multivariate SEM-PGS model: using polygenic scores to investigate cross-trait genetic nurture and assortative mating. \emph{eLife}, 15, RP109470 (reviewed preprint). \doi{10.7554/eLife.109470.1}
#' @seealso \code{\link{ETFD.PGS-package}} for a glossary and the meaning of
#'   every parameter name; \code{\link{simulate}}.
#' @examples
#' \dontrun{
#' sim <- simulate("my_sim.yml")
#' perfect <- make_pgs(sim)                       # the model's ideal PGS
#' noisy   <- make_pgs(sim, weights = "population",
#'                     r2 = c(0.05, 0.10), label = "gwas", seed = 1)
#' noisy                                          # summary and assumption checks
#' subset(noisy$truth, parameter %in% c("delta", "a", "w", "thetaNT"))
#' d <- merge(data.table::fread(file.path(sim$directory, "data.csv")),
#'            noisy$scores, by = "ID")
#' }
#' @export
make_pgs <- function(sim, weights = c("true", "population", "direct"), r2 = NULL, noise_cor = 0,
                     gwas_adjust = FALSE, scale = c("base", "current_full", "current_haplotype"),
                     label = NULL, replicate = 1, seed = NULL, write = TRUE) {
  weights <- match.arg(weights); scale <- match.arg(scale)
  dir <- .rep_dir(sim, replicate)
  hb <- readRDS(file.path(dir, "haplotypes.rds"))
  tr <- hb$traits; k <- length(tr)
  label <- label %||% c(population = "pop", direct = "direct", true = "true")[[weights]]
  if (!grepl("^[A-Za-z0-9_]*$", label)) stop("'label' may contain only letters, digits and underscores.", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)

  # base weights --------------------------------------------------------------
  if (weights == "population") {
    gw <- data.table::fread(file.path(dir, "gwas_sumstats.csv"))
    col <- if (gwas_adjust) "beta_adj" else "beta"
    if (gwas_adjust && !"beta_adj" %in% names(gw))
      stop("gwas_adjust = TRUE needs population stratification in the simulation (there is no ancestry to adjust for).", call. = FALSE)
    Wb <- sapply(tr, function(t) { g <- gw[gw$trait == t, ]; g[[col]][order(g$cv)] })
    Wb <- matrix(Wb, ncol = k)
  } else {
    if (gwas_adjust) warning("gwas_adjust is ignored for weights = '", weights, "'.", call. = FALSE)
    Wb <- hb$alpha
  }
  Mo <- nrow(Wb)

  # target-generation calibration data ------------------------------------------
  Xt <- dosage_cpp(hb$target$Hp, hb$target$Hm, seq_len(nrow(hb$target$Hp)), seq_len(Mo))
  Yt <- hb$target_Y
  r2fun <- function(w, j) { s <- Xt %*% w; if (stats::sd(s) == 0) return(0); stats::cor(s, Yt[, j])^2 }

  W <- Wb; noise_scale <- rep(0, k); r2max <- vapply(seq_len(k), function(j) r2fun(Wb[, j], j), numeric(1))
  if (weights == "true") {
    if (!is.null(r2)) warning("r2 is ignored for weights = 'true' (no noise is added).", call. = FALSE)
  } else {
    if (is.null(r2)) stop("r2 (target R-squared in the target generation, one per trait) is required for weights = '", weights, "'.", call. = FALSE)
    if (length(r2) != k) stop("r2 must have one value per trait (", k, ").", call. = FALSE)
    too_high <- r2 > r2max
    if (any(too_high))
      stop(sprintf("r2 is higher than these weights can reach for %s (maximum %s with no added noise).",
                   paste(tr[too_high], collapse = ", "), paste(sprintf("%.4f", r2max[too_high]), collapse = ", ")), call. = FALSE)
    Rn <- .noise_cor_matrix(noise_cor, k)
    v <- .locus_var(hb$freq, hb$w)
    E0 <- .rmvn(Mo, Rn) / sqrt(Mo * v)
    for (j in seq_len(k)) {
      f <- function(s) r2fun(Wb[, j] + s * E0[, j], j) - r2[j]
      hi <- 1
      while (f(hi) > 0 && hi < 1e8) hi <- hi * 4
      s <- if (f(0) <= 0) 0 else stats::uniroot(f, c(0, hi), tol = 1e-10)$root
      W[, j] <- Wb[, j] + s * E0[, j]; noise_scale[j] <- s
    }
  }

  # haplotypic scores for everyone saved --------------------------------------
  sc <- function(H) score_haps_cpp(H, W)
  grp <- list(target = hb$target, parents = hb$parents, grandparents = hb$grandparents)
  for (nm in names(grp)) { if (is.null(grp[[nm]])) next; grp[[nm]]$Sp <- sc(grp[[nm]]$Hp); grp[[nm]]$Sm <- sc(grp[[nm]]$Hm) }
  nt <- function(person, pargrp) {
    fi <- match(person$father, pargrp$id); mi <- match(person$mother, pargrp$id)
    Gp <- pargrp$Sp + pargrp$Sm
    list(NTp = Gp[fi, , drop = FALSE] - person$Sp, NTm = Gp[mi, , drop = FALSE] - person$Sm)
  }
  ntt <- nt(grp$target, grp$parents)
  ntp <- if (!is.null(grp$grandparents)) nt(grp$parents, grp$grandparents) else
    list(NTp = matrix(NA, length(grp$parents$id), k), NTm = matrix(NA, length(grp$parents$id), k))

  # scaling -------------------------------------------------------------------
  Vb <- .score_cov_base(W, hb$freq, hb$w)
  dt <- grp$target$Sp + grp$target$Sm
  cfac <- switch(scale,
    base = sqrt(diag(Vb)),
    current_full = apply(dt, 2, stats::sd),
    current_haplotype = sqrt(2) * apply(rbind(grp$target$Sp, grp$target$Sm), 2, stats::sd))
  kmat <- 0.5 * Vb / tcrossprod(cfac); dimnames(kmat) <- list(tr, tr)
  scl <- function(M) sweep(M, 2, cfac, "/")

  lab <- if (nzchar(label)) paste0("_", label) else ""
  build <- function(g, ntl) {
    out <- data.frame(ID = g$id)
    pieces <- list(dPGS = scl(g$Sp + g$Sm), PGS_Tp = scl(g$Sp), PGS_Tm = scl(g$Sm),
                   PGS_NTp = scl(ntl$NTp), PGS_NTm = scl(ntl$NTm))
    for (pn in names(pieces)) {
      M <- pieces[[pn]]; colnames(M) <- paste0(pn, lab, "_", tr)
      out <- cbind(out, M)
    }
    out
  }
  scores <- data.table::as.data.table(rbind(build(grp$parents, ntp), build(grp$target, ntt)))

  # true SEM-PGS values for this PGS ------------------------------------------
  Wsc <- sweep(W, 2, cfac, "/")
  if (is.null(hb$model)) {
    warning("This run was made by an older version of ETFD.PGS that did not save the latent-CV ",
            "haplotypes, so true SEM-PGS values for this PGS cannot be computed. Re-run simulate() ",
            "to get them.", call. = FALSE)
    truth <- NULL; diag_tab <- NULL; base <- list(delta = NULL, a = NULL, j = NULL); realized <- NULL
  } else {
    base <- .pgs_base(hb, Wsc)
    expected <- .pgs_expected(hb, base)
    realized <- .pgs_realized_full(dir, hb, Wsc, base)
    truth <- .pgs_truth_table(base, expected, realized)
    diag_tab <- .pgs_diagnostics(base)
  }

  # realized PGS-related quantities ----------------------------------------------
  rep_tab <- .pgs_realized(dir, scores, tr, lab)
  achieved <- vapply(seq_len(k), function(j) r2fun(W[, j], j), numeric(1))
  info <- list(weights = weights, label = label, scale = scale, gwas_adjust = gwas_adjust,
               r2_target = r2, r2_achieved = achieved, r2_max = r2max, noise_scale = noise_scale,
               k = kmat, realized = rep_tab, traits = tr, directory = dir,
               delta = base$delta, a = base$a, j = base$j, diagnostics = diag_tab,
               n_offspring_realized = if (!is.null(realized)) realized$n_offspring)
  file <- NULL; truth_file <- NULL
  if (write) {
    file <- file.path(dir, paste0("pgs", lab, ".csv"))
    data.table::fwrite(scores, file)
    if (!is.null(truth)) {
      truth_file <- file.path(dir, paste0("pgs", lab, "_truth.csv"))
      data.table::fwrite(truth, truth_file)
    }
  }
  structure(list(scores = scores, truth = truth, info = info, file = file, truth_file = truth_file),
            class = "etfd_pgs")
}

.noise_cor_matrix <- function(x, k) {
  if (k == 1) return(diag(1))
  if (length(x) == 1 && k == 2) return(matrix(c(1, x, x, 1), 2))
  if (length(x) == 1 && x == 0) return(diag(k))
  if (k == 3 && length(x) == 3) { R <- diag(3); R[1, 2] <- R[2, 1] <- x[1]; R[1, 3] <- R[3, 1] <- x[2]; R[2, 3] <- R[3, 2] <- x[3]; return(R) }
  if (is.matrix(x) && all(dim(x) == k)) return(x)
  stop("noise_cor must be one correlation (2 traits), three correlations (3 traits) or a matrix.", call. = FALSE)
}

.rep_dir <- function(sim, replicate = 1) {
  if (inherits(sim, "etfd_sim")) return(sim$replicates[[replicate]]$directory)
  if (is.character(sim) && dir.exists(sim)) {
    if (file.exists(file.path(sim, "haplotypes.rds"))) return(normalizePath(sim))
    d <- file.path(sim, sprintf("rep%03d", replicate))
    if (dir.exists(d)) return(normalizePath(d))
  }
  stop("Could not find a simulation run (with haplotypes.rds) in '", as.character(sim)[1], "'.", call. = FALSE)
}

.pgs_realized <- function(dir, scores, tr, lab) {
  df <- list.files(dir, pattern = "^data\\.(csv|rds)$", full.names = TRUE)
  if (!length(df)) return(NULL)
  d <- if (grepl("rds$", df[1])) readRDS(df[1]) else data.table::fread(df[1])
  d <- as.data.frame(d)
  sc <- as.data.frame(scores)
  kids <- d[d$role == "offspring", ]
  ix <- match(kids$ID, sc$ID); fx <- match(kids$Father.ID, d$ID); mx <- match(kids$Mother.ID, d$ID)
  cols <- function(pre) paste0(pre, lab, "_", tr)
  X <- cbind(as.matrix(kids[, paste0("Y_", tr), drop = FALSE]),
             as.matrix(d[fx, paste0("Y_", tr), drop = FALSE]), as.matrix(d[mx, paste0("Y_", tr), drop = FALSE]),
             as.matrix(sc[ix, cols("PGS_Tp"), drop = FALSE]), as.matrix(sc[ix, cols("PGS_Tm"), drop = FALSE]),
             as.matrix(sc[ix, cols("PGS_NTp"), drop = FALSE]), as.matrix(sc[ix, cols("PGS_NTm"), drop = FALSE]))
  nm <- c("Yo", "Yf", "Ym", "Tp", "Tm", "NTp", "NTm")
  colnames(X) <- unlist(lapply(nm, function(n) paste0(n, "_", tr)))
  ok <- stats::complete.cases(X)
  Q <- .pcov(X[ok, , drop = FALSE])
  g <- function(a, b) Q[paste0(a, "_", tr), paste0(b, "_", tr), drop = FALSE]
  P <- list(thetaT = g("Yo", "Tp") + g("Yo", "Tm"), thetaNT = g("Yo", "NTp") + g("Yo", "NTm"),
            Omega = (g("Yf", "Tp") + g("Yf", "NTp") + g("Ym", "Tm") + g("Ym", "NTm")) / 4,
            hapvar = (g("Tp", "Tp") + g("Tm", "Tm") + g("NTp", "NTp") + g("NTm", "NTm")) / 4,
            gc = (g("Tp", "NTp") + t(g("Tp", "NTp")) + g("Tm", "NTm") + t(g("Tm", "NTm"))) / 4,
            gt = (g("Tp", "Tm") + g("Tp", "NTm") + g("NTp", "Tm") + g("NTp", "NTm")) / 4)
  P <- lapply(P, function(M) { dimnames(M) <- list(tr, tr); M })
  .params_long(P, "realized")[, c("parameter", "row", "col", "value")]
}

#' @export
print.etfd_pgs <- function(x, ...) {
  i <- x$info
  cat("<etfd_pgs> weights = '", i$weights, "', scale = '", i$scale, "'",
      if (i$gwas_adjust) ", ancestry-adjusted GWAS", "\n\n", sep = "")
  tab <- data.frame(trait = i$traits, r2_target = if (is.null(i$r2_target)) NA else i$r2_target,
                    r2_achieved = round(i$r2_achieved, 4), r2_max_no_noise = round(i$r2_max, 4),
                    delta = round(i$delta, 4), a = round(i$a, 4))
  print(tab, row.names = FALSE)
  cat("\nr2_*: R-squared of dPGS on the phenotype in the sampled target-generation offspring.\n",
      "delta, a: true SEM-PGS paths for THIS PGS (base population): delta is the effect of the\n",
      "  PGS, a the effect of the latent score (everything in the direct additive genetic value\n",
      "  that this PGS does not capture). These describe how SEM-PGS divides the simulated genetic\n",
      "  value for this PGS; the simulation itself is the same for every PGS. With weights = 'true'\n",
      "  they equal the simulation's input values.\n", sep = "")
  cat("\nk: variance (diagonal) and cross-trait covariance of one haplotypic PGS in generation 0,\n",
      "on the scale of these scores (1/2 when the full PGS has variance 1 in generation 0):\n", sep = "")
  print(round(i$k, 4))
  d <- i$diagnostics
  if (!is.null(d) && nrow(d)) {
    cat("\nAssumption checks for multivariate SEM-PGS (see ?make_pgs, 'Assumption checks'):\n")
    dd <- d; dd$value <- round(dd$value, 4); print(dd, row.names = FALSE)
    if (anyNA(d$value))
      cat("  NA: not defined because a trait has no latent component (a = 0) or no PGS signal.\n")
    if (any(abs(d$value) > 0.01, na.rm = TRUE))
      cat("  Some values are not ~0: fitting SEM-PGS to this PGS will give somewhat biased\n",
          "  cross-trait estimates. This is expected for noisy PGS when traits share genetic effects.\n", sep = "")
  }
  cat("\n")
  if (!is.null(x$file)) cat("Scores written to:      ", x$file, "\n", sep = "")
  if (!is.null(x$truth_file)) cat("True values written to: ", x$truth_file, "\n", sep = "")
  cat("Merge the scores with the main data by 'ID'. True SEM-PGS values (expected and\n",
      "realized in the sample) for this PGS, each explained in words, are in x$truth.\n",
      "Parameter names follow Lyu et al. (2026, eLife); see ?ETFD.PGS for a glossary.\n", sep = "")
  invisible(x)
}

#' Re-open a finished simulation
#'
#' @description
#' Recreates the object that \code{\link{simulate}} returned, from the output
#' directory on disk, for example after restarting R. The result can be passed
#' to \code{\link{make_pgs}}. (You can also pass the directory path to
#' \code{make_pgs()} directly.)
#'
#' @param dir The output directory of a run (the \code{output: directory}
#'   setting).
#' @return An object of class \code{etfd_sim} listing the replicate
#'   directories and their files. Printing it lists the files.
#' @examples
#' \dontrun{
#' sim <- load_sim("etfd_pgs_output")
#' pgs <- make_pgs(sim)
#' }
#' @export
load_sim <- function(dir) {
  if (!dir.exists(dir)) stop("Directory not found: ", dir, call. = FALSE)
  reps <- if (file.exists(file.path(dir, "haplotypes.rds")) || file.exists(file.path(dir, "data.csv")) ||
              file.exists(file.path(dir, "data.rds"))) dir else
    sort(list.files(dir, pattern = "^rep[0-9]+$", full.names = TRUE))
  structure(list(directory = normalizePath(dir),
                 replicates = lapply(reps, function(r) list(directory = normalizePath(r),
                                                            files = list.files(r, full.names = TRUE))),
                 spec = NULL), class = "etfd_sim")
}

#' @export
print.etfd_sim <- function(x, ...) {
  cat("<etfd_sim> ", length(x$replicates), " replicate(s) in ", x$directory, "\n", sep = "")
  r1 <- x$replicates[[1]]
  if (!is.null(r1$files)) cat("Files (replicate 1):\n", paste0("  ", basename(unlist(r1$files)), "\n"), sep = "")
  cat("Next: make_pgs(sim) adds a perfect PGS; make_pgs(sim, weights = \"population\", r2 = ...) a GWAS-based one.\n")
  invisible(x)
}
