#' ETFD.PGS: simulate families, genotypes and polygenic scores under realistic
#' assortative mating and family influences
#'
#' @description
#' ETFD.PGS simulates a human population forward in time, generation by
#' generation, and then samples families from the last generation. You choose
#' how genes, the family environment and the unique environment contribute to
#' up to three traits, how spouses resemble each other (assortative mating),
#' and how parents' traits shape their children's environment (vertical
#' transmission). The package produces data that look like what a family or
#' biobank study would collect (phenotypes, relationships and, through
#' \code{\link{make_pgs}}, polygenic scores), together with the TRUE values of
#' the parameters that generated them, so you can see whether a method such as
#' SEM-PGS recovers the truth.
#'
#' Because the true values are known, the most common uses are:
#' \itemize{
#'   \item checking whether a statistical model gives unbiased estimates when
#'     its assumptions hold, and how badly it is biased when they do not;
#'   \item teaching (for example at the Boulder workshop): showing what
#'     assortative mating or vertical transmission does to family
#'     resemblance and to polygenic-score associations;
#'   \item power analysis: how many families are needed to detect an effect.
#' }
#'
#' @section A typical session:
#' \preformatted{
#' library(ETFD.PGS)
#' write_template("my_sim.yml")     # 1. a fully commented settings file to edit
#' preview("my_sim.yml")            # 2. instant check: errors, what the settings imply
#' sim <- simulate("my_sim.yml")    # 3. run the simulation (writes files to disk)
#' pgs <- make_pgs(sim)             # 4. add polygenic scores (+ their true parameters)
#' pgs                              #    prints a summary and assumption checks
#' d <- merge(data.table::fread(file.path(sim$directory, "data.csv")),
#'            pgs$scores, by = "ID") # 5. one data set ready for analysis
#' }
#' Settings live in a plain-text YAML file rather than in function arguments,
#' so that a simulation is fully described by one small file that you can keep,
#' share and re-run. \code{\link{write_template}} writes a file that lists
#' every setting with its default and an explanation. Any setting you leave out
#' takes its default.
#'
#' @section How the simulation works, in brief:
#' \enumerate{
#'   \item \strong{Generation 0 (the "base population").} Everyone receives
#'     genotypes at a set of causal variants (CVs) drawn in Hardy-Weinberg and
#'     linkage equilibrium, a family-environment value, and a unique-environment
#'     value. Variances are scaled so that every trait has variance 1 in
#'     generation 0, and the variance components you enter (for example
#'     \code{A_observed: 0.2}) are proportions of that variance. Generation 0 is
#'     the reference point of the SEM-PGS model: it is a population that has not
#'     yet experienced assortative mating or vertical transmission.
#'   \item \strong{Mating.} In each generation, people are paired so that the
#'     correlations between spouses' "mating phenotypes" match the targets you
#'     set (\code{mating: r}). Close relatives (siblings and first cousins) are
#'     not allowed to pair.
#'   \item \strong{Reproduction.} Each couple has children. Each child gets one
#'     randomly chosen allele from each parent at each CV, a family environment
#'     built from the parents' "parenting phenotypes" (vertical transmission,
#'     \code{vt: f}), and a new unique environment.
#'   \item \strong{Sampling.} After the last generation, families are sampled
#'     from the final ("target") generation. A separate set of unrelated people
#'     from the same generation is held out to run a genome-wide association
#'     study (GWAS), whose results \code{\link{make_pgs}} can use as PGS weights.
#' }
#' Alongside the simulation, ETFD.PGS computes the EXPECTED value of every
#' variance and covariance with exact algebra (a "state-covariance
#' recursion"), so you can compare what happened in one simulated population
#' with what should happen on average. \code{\link{preview}} shows these
#' expectations instantly, before anything is simulated.
#'
#' @section Glossary:
#' \describe{
#'   \item{Y}{A trait (phenotype). Each trait has a name you choose (for
#'     example \code{edu}); columns in the output are named \code{Y_edu} etc.}
#'   \item{CV (causal variant)}{A genetic locus with a true effect on one or
#'     more traits. Each CV has two alleles; the minor allele frequency is drawn
#'     between \code{maf_min} and \code{maf_max}.}
#'   \item{Observed CVs / A_observed (Aobs)}{The CVs that a polygenic score can
#'     "see". \code{A_observed} is the proportion of phenotypic variance in
#'     generation 0 due to their additive effects. A PGS built with the true
#'     effects of these CVs (the default in \code{\link{make_pgs}}) captures
#'     exactly this component.}
#'   \item{Latent CVs / A_latent (Alat)}{CVs that no PGS uses: the part of the
#'     additive genetic variance that a PGS misses (the "missing" or
#'     "untagged" heritability). The latent and observed CVs have the same
#'     cross-trait genetic correlation.}
#'   \item{A}{Total additive genetic value = Aobs + Alat.}
#'   \item{F (family environment, vertical transmission)}{The part of a
#'     child's trait caused by the parents' traits (for example, educated
#'     parents providing more books). It is created by the paths \code{f}
#'     (mother to child and father to child) from the parents' "parenting
#'     phenotypes". Its variance is not entered directly; it follows from
#'     \code{f}.}
#'   \item{E (unique environment)}{Everything else: environmental influences
#'     not shared with relatives, plus measurement error. Never entered; it is
#'     whatever is left so that var(Y) = 1 in generation 0.}
#'   \item{P (population environment)}{Only with population stratification: an
#'     environmental difference between the two populations.}
#'   \item{AM (assortative mating)}{Spouses resembling each other more than
#'     chance. Set by a matrix of target correlations between the male and the
#'     female mating phenotypes (\code{mating: r}). AM accumulates over
#'     generations: it increases genetic variance and creates correlations
#'     between genetic variants that would otherwise be independent.}
#'   \item{Mating phenotype}{What people actually sort on when choosing a
#'     spouse. By default it is the trait itself (\code{phenotypic}); it can
#'     also be the additive genetic value only (\code{genetic}), the
#'     environmental components only (\code{social}: F + E, plus P with
#'     stratification), the unique environment only (\code{convergence}), or a
#'     custom weighted combination of components.}
#'   \item{Parenting phenotype}{The parental characteristic that shapes the
#'     child's family environment (same choices as the mating phenotype).}
#'   \item{VT (vertical transmission)}{Parent-to-child transmission through the
#'     environment, measured by the paths \code{f}.}
#'   \item{PGS (polygenic score)}{A weighted sum of a person's alleles at the
#'     observed CVs. \code{dPGS} is the full ("diploid") score.}
#'   \item{Haplotypic PGS: transmitted (T) and non-transmitted (NT)}{Each parent
#'     has two copies (haplotypes) of the genome and passes one to the child.
#'     The PGS computed on the copy the child received is the transmitted score
#'     (\code{PGS_Tp} from the father, \code{PGS_Tm} from the mother); the PGS
#'     of the copy the child did NOT receive is the non-transmitted score
#'     (\code{PGS_NTp}, \code{PGS_NTm}). A child's dPGS equals PGS_Tp + PGS_Tm.
#'     Non-transmitted scores cannot affect the child through genes, so their
#'     association with the child's trait reveals indirect effects (vertical
#'     transmission) and the genetic correlations induced by assortative
#'     mating.}
#'   \item{Latent genetic score (LGS)}{The haplotypic counterpart of the
#'     latent genetic component: the part of the direct additive genetic value
#'     that the PGS in hand does not capture. SEM-PGS treats it as an
#'     unmeasured factor.}
#'   \item{Target generation}{The last simulated generation; families and the
#'     held-out GWAS sample come from it.}
#'   \item{Expected vs realized}{"Expected" values come from algebra and are
#'     what you would get on average over infinitely many replicate
#'     populations. "Realized" values are computed in the simulated population
#'     or sample and differ from the expected values by chance (and, slightly,
#'     because a finite number of CVs is simulated).}
#' }
#'
#' @section SEM-PGS parameter names:
#' The parameters reported in \code{sempgs_parameters.csv} and by
#' \code{\link{make_pgs}} follow Balbona et al. (2021) and Lyu et al. (2026).
#' For two or three traits each is a matrix; rows are the "downstream" trait
#' (the offspring trait, the family environment, or the latent score) and
#' columns the "upstream" one (the PGS, or the parental trait).
#' \describe{
#'   \item{delta}{Direct effect of a person's PGS on their own trait.}
#'   \item{a}{Direct effect of the latent genetic score on the trait.}
#'   \item{k}{Variance (and cross-trait covariance) of each haplotypic PGS in
#'     the base population. Equal to 1/2 when the full PGS has variance 1 in
#'     generation 0.}
#'   \item{j}{The same for the latent score (fixed equal to k by convention).}
#'   \item{f}{Vertical-transmission paths, parental trait (column) to offspring
#'     family environment (row).}
#'   \item{w, v}{Covariance of the offspring's family environment F with the
#'     offspring's own PGS (w) and own latent score (v). Both arise because
#'     parents who pass on genes also provide the environment.}
#'   \item{Omega, Gamma}{Covariance of a parent's trait with one of that
#'     parent's haplotypic PGS (Omega) or latent scores (Gamma).}
#'   \item{thetaT, thetaNT}{Covariance of the child's trait with the sum of the
#'     transmitted (thetaT) or non-transmitted (thetaNT) haplotypic PGS.}
#'   \item{thetaLT, thetaLNT}{The same for the latent score.}
#'   \item{hapvar_obs, hapvar_lat}{Variance of a haplotypic PGS (latent score)
#'     in the target generation. Larger than k (j) under assortative mating.}
#'   \item{gc, gt (hc, ht)}{Covariances between haplotypic PGS (latent scores):
#'     within one parent's two haplotypes (gc, "cis") and between the father's
#'     and mother's haplotypes (gt, "trans"). Zero in generation 0; created by
#'     assortative mating.}
#'   \item{ic}{Covariance between a latent score and a PGS (rows latent,
#'     columns PGS) created by assortative mating.}
#'   \item{mate_cov, mate_cor, mu}{Spousal covariance and correlation of the
#'     traits (rows male, columns female), and the copath coefficient mu, defined
#'     so that the spousal covariance equals VY mu VY.}
#'   \item{VY, VF}{Phenotypic and family-environment (co)variance.}
#' }
#'
#' @section Output files of a run:
#' \describe{
#'   \item{\code{data.csv}}{One row per sampled person (parents and children
#'     of each family): IDs, family, role, generation, sex, each trait
#'     (\code{Y_}), each true component (\code{Aobs_}, \code{Alat_}, \code{F_},
#'     \code{E_}, and \code{P_} with stratification), and the mating
#'     (\code{MP_}) and parenting (\code{PP_}) phenotypes. The parents'
#'     \code{Father.ID}/\code{Mother.ID} point to the grandparents, who are not
#'     rows in this design but whose genomes are kept for \code{make_pgs}.}
#'   \item{\code{sempgs_parameters.csv}}{True SEM-PGS parameters for the PGS
#'     that captures exactly the observed CVs: expected (algebra) and realized
#'     (computed in the WHOLE target generation, not only the sample), plus the
#'     input values.}
#'   \item{\code{generation_summary.csv}}{Means, variances and covariances of
#'     every component in every generation, and spousal correlations.}
#'   \item{\code{cv_effects.csv}}{Each CV's allele frequency and true effect on
#'     each trait.}
#'   \item{\code{gwas_sumstats.csv}}{GWAS results from the held-out sample.}
#'   \item{\code{haplotypes.rds}}{Genomes of the sampled people, their parents
#'     and grandparents, used by \code{make_pgs}.}
#'   \item{\code{resolved_spec.yml}}{Every setting actually used (defaults
#'     filled in) and the seed: running it again reproduces the run exactly.}
#'   \item{\code{log.txt}}{What happened in each generation, with notes.}
#' }
#'
#' @section What this version does not do yet:
#' This is stage 1 of the package. It simulates nuclear families (parents and
#' their children). Extended twin-family designs (twins, grandparents, aunts and
#' uncles, cousins, in-laws), adoption designs, age effects, sibling and twin
#' environments, dominance, epistasis, sex differences, binary traits, plots and
#' preset scenarios are planned. See DESIGN.md in the source package.
#'
#' @references
#' Balbona, J. V., Kim, Y., & Keller, M. C. (2021). Estimation of parental
#' effects using polygenic scores. \emph{Behavior Genetics}, 51, 264-278.
#'
#' Lyu, X., Balbona, J., Chen, T., & Keller, M. C. (2026). The multivariate
#' SEM-PGS model: using polygenic scores to investigate cross-trait genetic
#' nurture and assortative mating. \emph{eLife} (reviewed preprint).
#'
#' Keller, M. C., et al. (2009). Modeling extended twin family data I.
#' \emph{Twin Research and Human Genetics}, 12, 8-18.
#'
#' @keywords internal
#' @useDynLib ETFD.PGS, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats simulate
"_PACKAGE"
