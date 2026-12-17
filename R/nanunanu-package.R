#' nanunanu: nature and nurture, generation after generation
#'
#' @description
#' nanunanu simulates a human population forward in time, generation by
#' generation, and then samples families from the last generation. You choose
#' how genes, the family environment and the unique environment contribute to
#' up to three traits, how spouses resemble each other (assortative mating),
#' and how parents' traits shape their children's environment (vertical
#' transmission). The package produces data like those a family or biobank
#' study would collect (traits, family relationships and, through
#' \code{\link{make_pgs}}, polygenic scores), together with the TRUE values of
#' the parameters that generated them. Because the truth is known, you can see
#' whether a statistical method recovers it.
#'
#' The name, \strong{nanunanu} (NAH-noo-NAH-noo): (1) \emph{interjection},
#' traditional Orkan greeting, typically accompanied by a distinctive hand
#' gesture of four fingers separated into two pairs, forming a V (from the
#' television series \emph{Mork & Mindy}, 1978--1982); (2) \emph{noun}, this
#' package: NAture and NUrture in one generation give rise to NAture and NUrture
#' in the next. It is written in lower case: \code{library(nanunanu)}. The
#' user guide is in the vignettes: \code{browseVignettes("nanunanu")}.
#'
#' nanunanu combines two earlier tools of the Keller lab: GeneEvolve, a
#' forward-time simulator of genomes in extended families (Tahmasbi & Keller,
#' 2017), and the simulations used to evaluate the SEM-PGS model (Balbona et
#' al., 2021; Lyu et al., 2026). "ETFD" (a design in the settings) stands for
#' extended twin-family design (Keller et al., 2009); "PGS" for polygenic
#' score.
#'
#' Typical uses:
#' \itemize{
#'   \item checking whether a statistical model gives unbiased estimates when
#'     its assumptions hold, and how badly it is biased when they do not;
#'   \item teaching: showing what assortative mating or vertical transmission
#'     does to family resemblance and to polygenic-score associations;
#'   \item power analysis: how many families are needed to detect an effect.
#' }
#'
#' @section A typical session:
#' \preformatted{
#' library(nanunanu)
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
#'   \item \strong{Generation 0, the "base population".} Everyone receives
#'     genotypes at a set of causal variants, a family-environment value and a
#'     unique-environment value. Genotypes are drawn independently at each
#'     variant and for each of a person's two genome copies (no linkage
#'     disequilibrium; Hardy-Weinberg proportions). Variances are scaled so that
#'     every trait has variance 1 in generation 0, and the variance components
#'     you enter (for example \code{A_pgs: 0.2}) are proportions of that
#'     variance. Generation 0 is the reference point of the SEM-PGS model: a
#'     population not yet affected by assortative mating or vertical
#'     transmission.
#'   \item \strong{Mating.} In each generation, people are paired so that the
#'     correlations between spouses' "mating phenotypes" match the targets you
#'     set (\code{mating: r}). Siblings and first cousins are not allowed to pair.
#'   \item \strong{Reproduction.} Each couple has children. At each causal
#'     variant a child receives one of the father's two alleles and one of the
#'     mother's (Mendelian segregation). In most generations the choice is
#'     made independently at each variant; in the last generations, from which
#'     families are sampled, it follows crossovers placed on a real,
#'     sex-specific genetic map (Halldorsson et al., 2019), so that relatives
#'     share realistic stretches of genome identical by descent. The child's
#'     family environment is a weighted sum of the parents' "parenting
#'     phenotypes" (vertical transmission, \code{vt: f}); the child also
#'     receives a sibling environment shared with full siblings (S), a twin
#'     environment (TW) and an MZ environment (MZ), which only twins and MZ
#'     twins share, and a new unique environment.
#'   \item \strong{Sampling.} After the last generation, families are sampled
#'     from the final ("target") generation: nuclear families, or extended
#'     (twin, adoption) families spanning four generations (see
#'     \code{\link{simulate}}, section Designs). A separate set of unrelated people
#'     from the same generation is held out to run a genome-wide association
#'     study (GWAS: a regression of each trait on each variant, one variant at a
#'     time), whose estimates \code{\link{make_pgs}} can use as PGS weights.
#' }
#' Alongside the simulation, nanunanu computes the EXPECTED value of every
#' variance and covariance exactly, with matrix algebra that follows the same
#' model generation by generation (see \code{\link{expected_trajectory}}). You
#' can therefore compare what happened in one simulated population with what
#' should happen on average. \code{\link{preview}} shows these expectations
#' instantly, before anything is simulated.
#'
#' @section Glossary of terms:
#' \describe{
#'   \item{Trait (phenotype), Y}{A measured characteristic, such as years of
#'     education or height. Each trait has a name you choose (for example
#'     \code{edu}); output columns are named \code{Y_edu} and so on.}
#'   \item{Causal variant (CV)}{A position in the genome with two alleles, one
#'     of which changes one or more traits. Each CV's minor-allele frequency is
#'     drawn between \code{maf_min} and \code{maf_max}. A person carries 0, 1
#'     or 2 copies of the effect allele.}
#'   \item{Haplotype}{One of a person's two copies of the genome: one came from
#'     the father (paternal) and one from the mother (maternal).}
#'   \item{Additive genetic value, A}{The sum, over CVs, of each allele's
#'     effect: the part of a trait that is passed on genetically on average.
#'     Its variance divided by the trait's variance is the (narrow-sense)
#'     heritability, h2.}
#'   \item{A_pgs (Apgs) and the specified PGS}{\code{A_pgs} is the proportion
#'     of the trait's variance in generation 0 captured by the study's polygenic
#'     score, the "specified PGS": its R-squared in generation 0. It sets how
#'     good the PGS is. \code{\link{simulate}} builds this PGS and adds it to
#'     the data. It does not represent a perfect GWAS: imperfect weights are
#'     represented by \code{A_latent}. Internally it is the genetic value of
#'     one set of causal variants (the "PGS CVs").}
#'   \item{A_latent (Alat)}{The additive genetic variance the PGS misses,
#'     carried by a second set of causal variants (the latent CVs). The two
#'     sets have the same cross-trait genetic correlation.}
#'   \item{Genetic correlation (rg)}{The correlation between two traits'
#'     additive genetic values, arising when the same variants affect both
#'     traits (pleiotropy). Entered as \code{correlation: A}.}
#'   \item{Family environment, F, and vertical transmission (VT)}{F is the part
#'     of a child's trait caused by the parents' traits (for example, parents'
#'     education affecting the books in the home). It is created by the paths
#'     \code{f} from each parent's "parenting phenotype" to the child's F. Its
#'     variance is not entered directly; it follows from \code{f}. Parents pass
#'     on both genes and this environment, so a child's genes and F become
#'     correlated: a gene-environment covariance.}
#'   \item{Genetic nurture}{The effect of parents' genes on their child that
#'     works through the environment the parents provide rather than through the
#'     genes the child inherits; one consequence of vertical transmission (Kong
#'     et al., 2018).}
#'   \item{Sibling environment, S}{Environmental influences shared by
#'     siblings reared together (including twins and adopted siblings) but not
#'     by parents and children; for example, the family's circumstances while
#'     the children grow up. Everyone has one; it is drawn once per sibship.}
#'   \item{Twin environment, TW}{Influences shared by the two members of a twin
#'     pair, MZ or DZ, beyond those siblings share (being the same age at the
#'     same time). In people who are not twins it behaves like unique
#'     environment.}
#'   \item{MZ environment, MZ}{Influences shared only by MZ co-twins (for
#'     example, being treated more alike), beyond TW. In everyone else it
#'     behaves like unique environment.}
#'   \item{MZ and DZ twins}{Monozygotic (identical) twins share their whole
#'     genome; dizygotic (fraternal) twins share half of it on average, like
#'     other full siblings.}
#'   \item{Extended twin-family design (ETFD)}{A study of twins together with
#'     their parents, siblings, spouses and children (and here also
#'     grandparents, aunts and uncles, cousins and in-laws). Comparing so many
#'     kinds of relatives separates genetic effects, vertical transmission,
#'     shared environments and assortative mating, which twins alone cannot
#'     (Eaves et al., 1999; Keller et al., 2009).}
#'   \item{Index sibship, role}{In an extended family, the sibship (twins and
#'     their siblings) around which the family is built. Every other member's
#'     \code{role} (father, cousin, spouse_sibling, ...) is relative to it.}
#'   \item{Identity by descent (IBD), pihat, pihat_D}{Two relatives share a
#'     stretch of genome IBD when both inherited it from the same ancestor. At
#'     any point of the genome a pair shares 0, 1 or 2 copies IBD; pihat =
#'     P(IBD2) + P(IBD1)/2 is the proportion of the genome shared (the
#'     realized additive genetic relationship), which varies around its
#'     pedigree expectation (0.5 for siblings, 0.25 for grandparents, ...)
#'     because crossovers are random (Visscher et al., 2006). pihat_D =
#'     P(IBD2), the proportion shared on both chromosomes, is the realized
#'     dominance relationship (expected 0.25 for full siblings, 0 for parents
#'     and children).}
#'   \item{Binary trait, liability}{A binary trait (affected or not) is
#'     modelled as a continuous liability, here the trait Y itself, with the
#'     person affected when the liability exceeds a threshold (the
#'     liability-threshold model; Falconer, 1965). Set \code{binary:
#'     prevalence} per trait (0 = continuous). The threshold is fixed from the
#'     expected variance of the liability in the index generation, so the
#'     expected prevalence there is the one requested (the realized prevalence
#'     differs a little between replicates); the same threshold applies to
#'     every generation. The data get a 0/1 column \code{B_<trait>} beside the
#'     liability \code{Y_<trait>}. Assortative mating and vertical
#'     transmission act on the liability; the held-out GWAS is of the 0/1
#'     outcome (linear regression), as a population GWAS of a disease would
#'     be. The correlation of two relatives' liabilities is estimated from
#'     their binary values by the tetrachoric correlation.}
#'   \item{Crossover interference}{A crossover makes another one nearby less
#'     likely, so crossovers are more evenly spaced than at random. This
#'     narrows the spread of pihat between pairs of relatives by about 10\%
#'     (Caballero et al., 2019). Simulated with the Housworth-Stahl model and
#'     the sex- and chromosome-specific parameters of Campbell et al. (2015)
#'     (\code{genetics: crossover_interference}, on by default).}
#'   \item{Core and extended relatives}{\code{design_relatives: core} (the
#'     default) samples the index sibship (twins and their siblings), their
#'     parents, spouses and children (plus, in the adoption design, the birth
#'     parents and biological siblings): the relatives used by standard
#'     extended twin-family models. \code{extended} adds grandparents, aunts and
#'     uncles with their spouses, cousins, and the spouses' parents and
#'     siblings. Larger pedigrees can also be built from the whole-generation
#'     files (\code{output: generations_back}).}
#'   \item{Dominance (D) and additive-by-additive epistasis (AA)}{Non-additive
#'     genetic effects (\code{variance: D}, \code{variance: AA}). D is the
#'     dominance deviation at every CV (the part of a genotype's effect not
#'     explained by adding its two alleles); AA the interaction of the allele
#'     counts at random pairs of CVs. Neither is passed from parent to child
#'     the way additive effects are: relatives share D only where they share
#'     both alleles identical by descent (a quarter of the genome for full
#'     siblings, none for parent and child) and AA in proportion to the square
#'     of their additive relationship (a quarter for siblings and for parent
#'     and child, 1/16 for grandparents, 1/64 for first cousins; Cockerham,
#'     1954). Expected covariances use these coefficients; they are exact under
#'     random mating and approximate under assortative mating, which induces
#'     small correlations between additive and non-additive values that the
#'     expectations ignore (with D and AA each 0.15 and a spouse correlation
#'     of 0.2, realized covariances are about 2 to 4\% above the expected
#'     values). \code{pihat.csv} gives each pair's realized dominance
#'     (\code{pihat_D}) and AA (\code{pihat_AA}) relationships. D and AA are
#'     part of the "phenotypic" mating and parenting phenotypes, not of the
#'     "genetic" ones (additive only).}
#'   \item{Sex differences}{Optional (\code{sex} section). \emph{Mean
#'     differences}: \code{sex: mean_difference} (males minus females, in
#'     generation-0 standard deviations) is added as +d/2 to males' and -d/2 to
#'     females' traits; it does not enter the mating or parenting phenotypes
#'     (a constant for everyone of one sex changes neither who marries whom nor
#'     anyone's family environment relative to others). \emph{Scalar} (or
#'     quantitative) sex differences: \code{sex: variance_male} and
#'     \code{sex: variance_female} give any component a different variance in
#'     each sex; the same genes and environments act, with effects of
#'     different size (Eaves et al., 1978; Neale et al., 2006). E is the remainder
#'     in each sex, so the trait variance is 1 in each sex in generation 0.
#'     \emph{Qualitative} sex differences: \code{sex: correlation_mf} below 1
#'     means partly different genes (A_latent) or environments (S, TW) act in
#'     the two sexes. Each person carries two independent sets of values; a
#'     male's component is the first, a female's \eqn{r} times the first plus
#'     \eqn{\sqrt{1 - r^2}} times the second, so the male-female correlation
#'     of the component (for example between opposite-sex DZ twins' latent
#'     genetic values, relative to same-sex pairs) is \eqn{r}. The specified PGS
#'     is the same score in both sexes (as a PGS from a GWAS of both sexes
#'     would be), so qualitative genetic differences act through the latent
#'     CVs; its effect can still differ in size by sex (\code{variance_male} /
#'     \code{variance_female} for \code{A_pgs}). \emph{Vertical transmission}:
#'     \code{vt: daughters} gives different paths from parents to daughters.
#'     All expected values take sex differences into account exactly: the
#'     expectations carry each person's values as a son and as a daughter and
#'     read them out by sex. In \code{relatives_cov.csv} the rows with
#'     \code{sex1} and \code{sex2} "any" pool the sexes (covariances after
#'     removing sex differences in means, averaged over the sexes), and rows
#'     for each combination of the two relatives' sexes follow. The SEM-PGS
#'     model has the same paths in both sexes; with sex differences
#'     \code{pgs_truth.csv} gives the parameters of the trio covariances
#'     averaged over sons and daughters (offspring traits centred within sex),
#'     with delta and a defined from the additive genetic value averaged over
#'     the sexes.}
#'   \item{Age moderation}{Optional (\code{age} section): components that
#'     change with age. The variances in \code{variance} (and \code{sex})
#'     are those at \code{age: reference_age} (default 40). Two kinds of
#'     change, both following the same time course, which slows with age:
#'     \eqn{u(t) = 1 - e^{-t/\tau}}, the share of the lifetime change that has
#'     happened by age \eqn{t}, with half of it by \code{half_change_age}
#'     (default 15). \emph{Qualitative} change (\code{correlation_young}, for
#'     A, S and E): each person carries two independent sets of values (for A,
#'     the scores of two independent sets of effects at the same causal
#'     variants) and the component at age \eqn{t} is
#'     \eqn{\cos\theta(t)} times the first plus \eqn{\sin\theta(t)} times the
#'     second, with \eqn{\theta} proportional to \eqn{u(t) - u(ref)}; the
#'     component at ages \eqn{t_1} and \eqn{t_2} then correlates
#'     \eqn{\cos(\theta(t_1) - \theta(t_2))}, and \code{correlation_young} is
#'     this correlation between \code{young_age} (default 10) and the
#'     reference age. This is a rotation model: the variance does not change,
#'     only which genes or environments act.
#'     \emph{Quantitative} change (\code{variance_ratio_young}, for A_pgs,
#'     A_latent, F, S and E): the variance at \code{young_age} divided by that
#'     at the reference age, changing linearly in \eqn{u(t)}. With sex
#'     differences, male-female and age differences combine: the component's
#'     correlation between a male at one age and a female at another is the
#'     product of the two correlations. D, AA, TW and MZ do not change with
#'     age. Where ages are used: traits in the family data are measured at
#'     each person's age; mating phenotypes at \code{ages: marriage_male} and
#'     \code{marriage_female}; parenting phenotypes at the parents' mean ages
#'     at a birth (\code{ages: father_mean}, \code{mother_mean}); population
#'     files (\code{generations_back}), the GWAS and the PGS calibration of
#'     \code{make_pgs} at the reference age. The specified PGS is the PGS-CV
#'     score at the reference age, so its correlation with the PGS-CV
#'     genetic value at age \eqn{t} falls as \eqn{t} moves away from it. The
#'     expected covariances in \code{relatives_cov.csv} are averaged over the
#'     actual ages of the pairs in the sample; those of
#'     \code{\link{expected_relatives}} use typical ages (or the ages given).
#'     Because spouses are chosen on their traits at marriage and measured
#'     later, their correlation in the data is below \code{mating: r} when a
#'     component changes qualitatively. \code{pgs_truth.csv} computes the
#'     expected values at the mean ages of the sampled offspring, fathers and
#'     mothers.}
#'   \item{Unique environment, E}{Everything else: environmental influences not
#'     shared with relatives, plus measurement error. Never entered; it is
#'     whatever is left so that the trait's variance is 1 in generation 0.}
#'   \item{Population stratification, P}{Optional: two populations with
#'     different allele frequencies (differentiation set by Fst, under the
#'     model of Balding & Nichols, 1995) and possibly different mean
#'     environments (P). Ancestry differences can then make variants look
#'     associated with a trait in a GWAS when they are not.}
#'   \item{Assortative mating (AM)}{Spouses resembling each other more than
#'     chance. Set by the target correlations between the male and female
#'     mating phenotypes (\code{mating: r}). Under AM, alleles that raise a
#'     trait tend to come together in the same children, which over the
#'     generations increases genetic variance and the resemblance of relatives
#'     (Fisher, 1918) and creates correlations between variants that would
#'     otherwise be independent. AM on one trait with another (cross-trait AM)
#'     also inflates genetic correlations between traits (Border et al., 2022).}
#'   \item{Mating phenotype}{What people actually sort on when choosing a
#'     spouse. By default it is the trait itself (\code{phenotypic}); it can
#'     also be the additive genetic value only (\code{genetic}), the
#'     environment people were raised in (\code{social}: the family
#'     environment F and the sibling environment S; social homogamy; Keller et
#'     al., 2009), all the environmental components (\code{environmental}: F,
#'     S, TW, MZ and E, plus P with stratification), or a custom weighted
#'     combination of components.}
#'   \item{Parenting phenotype}{The parental characteristic that shapes the
#'     child's family environment: the same choices as the mating phenotype.
#'     A parenting phenotype made only of the family environment F (for
#'     example \code{social} when S is 0) is an error: a child's F would then be
#'     built only from the parents' F, with no new input each generation, so its
#'     variance could never settle (it would die out or grow without limit).
#'     \code{environmental} models transmission of the environmentally caused
#'     part of the parents' traits.}
#'   \item{Copath (mu)}{A way to describe assortative mating in path models:
#'     the spouses' traits are linked by a matrix mu chosen so that the
#'     covariance between husbands' and wives' traits equals
#'     VY_male x mu x VY_female (Cloninger, 1980). The effects of mating on all
#'     other variables follow from the selection formula of Aitken (1934). By
#'     default the spouse correlations r are held fixed in every generation
#'     (so mu changes as the variances change); with \code{mating: hold: mu},
#'     r applies to the founders and mu is held at its generation-0 value
#'     instead, so the spouse correlations change (usually rise) as AM and VT
#'     change the variances.}
#'   \item{Polygenic score (PGS)}{A weighted sum of a person's alleles: an
#'     estimate of their genetic predisposition. \code{dPGS} is the full score
#'     (both genome copies).}
#'   \item{Transmitted (T) and non-transmitted (NT) haplotypic PGS}{A parent
#'     passes one of their two haplotypes to the child. The PGS computed on the
#'     haplotype the child received is the transmitted score (\code{PGS_Tp}
#'     from the father, \code{PGS_Tm} from the mother); the PGS of the haplotype
#'     the child did NOT receive is the non-transmitted score (\code{PGS_NTp},
#'     \code{PGS_NTm}). A child's dPGS equals PGS_Tp + PGS_Tm. Non-transmitted
#'     alleles cannot affect the child through its genes, so their association
#'     with the child's trait reveals genetic nurture and the allele
#'     correlations created by assortative mating (Kong et al., 2018; Balbona
#'     et al., 2021).}
#'   \item{Latent genetic score (LGS)}{The haplotypic counterpart of the
#'     latent genetic component: the part of the additive genetic value that
#'     the PGS in hand does not capture. SEM-PGS treats it as an unmeasured
#'     (latent) variable (Lyu et al., 2026).}
#'   \item{SEM-PGS}{A structural equation model, fitted to trios (father,
#'     mother, child) with transmitted and non-transmitted haplotypic PGS, that
#'     estimates direct genetic effects, vertical transmission, assortative
#'     mating and gene-environment covariance together (Balbona et al., 2021;
#'     multivariate version: Lyu et al., 2026).}
#'   \item{Target generation}{The last simulated generation; families and the
#'     held-out GWAS sample come from it.}
#'   \item{Equilibrium}{Under assortative mating and vertical transmission,
#'     variances change from generation to generation until they settle;
#'     SEM-PGS assumes they have settled. \code{\link{preview}} says whether
#'     they have by the target generation.}
#'   \item{Expected vs realized}{"Expected" values come from algebra: the
#'     average over infinitely many replicate populations. "Realized" values
#'     are computed in the simulated population or sample, and differ from the
#'     expected values by chance (and slightly because a finite number of CVs
#'     is simulated).}
#' }
#'
#' @section SEM-PGS parameters (the names used in output files):
#' Output files and printouts use short names for the parameters of SEM-PGS,
#' following the notation of Lyu et al. (2026), which extends Balbona et al.
#' (2021) to several traits. Each file also has a \code{description} column
#' explaining every row in words. With two or three traits each parameter is a
#' matrix: the \code{row} is the "downstream" variable (the offspring's trait,
#' the family environment, a latent score, or the husband) and the \code{col}
#' the "upstream" one (the PGS, the parent's trait, or the wife).
#' \describe{
#'   \item{delta (\eqn{\delta})}{Direct effect of a person's PGS on their own
#'     trait.}
#'   \item{a}{Direct effect of the latent genetic score on the trait.}
#'   \item{k, j}{Variance (and cross-trait covariance) of one haplotypic PGS
#'     (k) or latent score (j) in the base population. k = 1/2 when the full
#'     PGS has variance 1 in generation 0; j = k by convention.}
#'   \item{f}{Vertical-transmission paths: from a parent's parenting phenotype
#'     (column) to the child's family environment (row); \code{f_paternal} and
#'     \code{f_maternal}.}
#'   \item{w, v}{Gene-environment covariance: covariance of the child's family
#'     environment F with the PGS (w) or latent score (v).}
#'   \item{Omega (\eqn{\Omega}), Gamma (\eqn{\Gamma})}{Covariance of a parent's
#'     trait with one of that parent's haplotypic PGS (Omega) or latent scores
#'     (Gamma).}
#'   \item{thetaT, thetaNT (\eqn{\theta_T}, \eqn{\theta_{NT}})}{Covariance of
#'     the child's trait with the transmitted (thetaT) or non-transmitted
#'     (thetaNT) haplotypic PGS, summed over father and mother. thetaNT is the
#'     signature of genetic nurture and assortative mating.}
#'   \item{thetaLT, thetaLNT}{The same for the latent score (not observable in
#'     real data; reported because the simulation knows it).}
#'   \item{gc, gt (\eqn{g_c}, \eqn{g_t})}{Covariances between haplotypic PGS
#'     created by assortative mating: between the two haplotypes within one
#'     person (gc, "cis") and between the father's and mother's haplotypes
#'     (gt, "trans"). Both are 0 under random mating.}
#'   \item{hc, ht, ic}{The same for latent scores (hc, ht), and between a
#'     latent score and a PGS within a person (ic).}
#'   \item{hapvar_pgs, hapvar_lat}{Variance of one haplotypic PGS (k + gc) or
#'     latent score (j + hc) in the offspring generation.}
#'   \item{VY, VY_parents, VF}{Phenotypic (co)variance in offspring and
#'     parents, and family-environment (co)variance.}
#'   \item{mate_cov, mate_cor, mu}{Spousal covariance and correlation of the
#'     traits, and the copath matrix mu.}
#' }
#'
#' @section Output files of a run:
#' \describe{
#'   \item{\code{data.csv}}{One row per sampled person: IDs, family, role
#'     (the children of a nuclear family have role \code{index}), generation, sex (\code{male}),
#'     population and ancestry (with stratification), each trait (\code{Y_}),
#'     each true component (\code{Apgs_}, \code{Alat_}, \code{F_}, \code{E_},
#'     and \code{P_} with stratification), and the mating (\code{MP_}) and
#'     parenting (\code{PP_}) phenotypes, and the specified PGS: \code{dPGS_},
#'     \code{PGS_Tp_}, \code{PGS_Tm_}, \code{PGS_NTp_} and \code{PGS_NTm_}
#'     for each trait (scaled so dPGS has variance 1 in generation 0).
#'     Genetic values and PGS are centred at their base-population means, so
#'     every component, and the liability, has mean 0. In the
#'     nuclear design the parents' \code{Father_ID} and \code{Mother_ID} point
#'     to the grandparents, who are not rows but whose genomes are kept so the
#'     parents' haplotypic PGS can be computed. Extended designs add
#'     \code{Famid} (each family once; families do not overlap),
#'     \code{Spouse_ID}, \code{Cotwin_ID} and \code{zygosity} (etfd),
#'     \code{Rearing_Father_ID}, \code{Rearing_Mother_ID} and
#'     \code{adopted} (adoption), \code{role}, \code{side},
#'     \code{generation} (-2 grandparents to 1 index children), \code{age},
#'     and the \code{S_}, \code{TW_} and \code{MZ_} components. An ID of 0
#'     means the person is not in the data.}
#'   \item{\code{pihat.csv}}{Extended designs: one row per pair of genetic
#'     relatives within a family: their IDs, relationship, expected pihat
#'     (from the pedigree) and the realized IBD0, IBD1, \code{pihat_D} (=
#'     IBD2), \code{pihat} and, with AA epistasis, \code{pihat_AA}.}
#'   \item{\code{relatives_cov.csv}}{For each kind of relative pair (MZ
#'     twins, cousins, spouse's father, adoptive siblings, ...) and pair of
#'     traits, the expected covariance and correlation
#'     (\code{\link{expected_relatives}}) and the realized covariance,
#'     correlation and number of pairs in the sample (for binary traits also
#'     the realized tetrachoric correlation, which estimates the liability
#'     correlation). Covariances are computed after removing sex differences
#'     in means. \code{sex1} and \code{sex2} are "any" (the sexes pooled) or,
#'     with sex differences in the model, the sexes of the first and the
#'     second relative (opposite-sex pairs of interchangeable relatives, such
#'     as DZ twins, list the male first). The rows are
#'     the same for every design, so runs can be compared directly;
#'     relationships that a design does not sample have \code{n_pairs} 0 and
#'     \code{realized_cov} \code{NA}.}
#'   \item{\code{generation_0.csv}, \code{generation_minus1.csv}, ...}{With
#'     \code{output: generations_back: k}: the whole population of the index
#'     generation and of each of the k generations before it, one row per
#'     person: IDs (\code{ID}, \code{Father_ID}, \code{Mother_ID},
#'     \code{Spouse_ID}), sex, traits, all components, mating and parenting
#'     phenotypes, and the specified PGS with its two haplotypic parts. IDs are
#'     unique within a run, so these files link to \code{data.csv} and to one
#'     another (a person's parents are in the next file back), and larger
#'     pedigrees can be assembled from them. The parents' non-transmitted PGS
#'     follows by merging: for example, \code{PGS_NTp} is the father's
#'     \code{dPGS} minus the child's \code{PGS_Tp}.}
#'   \item{\code{base_population.csv}}{With \code{output: base_population:
#'     true}: the same for generation 0 of the simulation (the founders,
#'     before any assortative mating or vertical transmission).}
#'   \item{\code{pgs_truth.csv}}{The true SEM-PGS parameters (see above) for
#'     the specified PGS: \code{expected} (from algebra) and
#'     \code{realized_sample} (computed in the sampled families, the values a
#'     perfect estimator would recover from this sample), with a
#'     \code{description} of each row, the input values and the assumption
#'     checks. \code{\link{make_pgs}} writes the same table for any other PGS
#'     (\code{pgs_<label>_truth.csv}).}
#'   \item{\code{generation_summary.csv}}{Means, variances and covariances of
#'     every component in every generation; spousal correlations (target and
#'     achieved).}
#'   \item{\code{cv_effects.csv}}{Each CV's allele frequency and true effect on
#'     each trait.}
#'   \item{\code{gwas_sumstats.csv}}{GWAS results from the held-out sample:
#'     effect estimate (\code{beta}), standard error, and, with
#'     stratification, estimates adjusted for ancestry (\code{beta_adj}).}
#'   \item{\code{haplotypes.rds}}{Genomes of the sampled people and of the
#'     parents of sampled parents, used by \code{make_pgs}. Alleles are stored
#'     bit-packed (8 per byte).}
#'   \item{\code{resolved_spec.yml}}{Every setting actually used (defaults
#'     filled in) and the seed: running it again reproduces the run exactly.}
#'   \item{\code{log.txt}}{What happened in each generation, with notes.}
#' }
#'
#' @section Computational efficiency:
#' Run time and memory grow about linearly with the number of families and
#' the number of causal variants (CVs). \code{\link{preview}} estimates both
#' before anything runs, and warns when the memory needed would exceed most
#' of the computer's.
#' \itemize{
#'   \item \strong{Size of the population.} The last generations are enlarged
#'     so that they can supply the families and the held-out GWAS sample
#'     without families overlapping: about 8 people per generation per family
#'     with \code{design_relatives: core}, 60 with \code{extended} (whose
#'     aunts', uncles', cousins' and in-laws' families must not overlap
#'     either), and 2.5 per held-out GWAS person. \code{extended} is
#'     therefore 3 to 4 times as costly as \code{core}.
#'   \item \strong{Memory.} Genomes are stored bit-packed (8 alleles per
#'     byte), only the generations a design samples from are kept, and earlier
#'     generations are reduced to the people who are needed once the families
#'     are chosen. As a guide, with 500 + 500 CVs and two threads: 10,000 ETFD
#'     families (core) take about 1 GB and 1 minute; 50,000 about 4 GB and 4
#'     minutes; 100,000 about 8 GB and 8 minutes (faster with more cores).
#'     10,000 families with \code{extended} relatives take about 4 GB and 5
#'     minutes; 50,000 nuclear families under 1 GB and 1 minute.
#'     Replicates run in parallel (\code{replicates: cores}) each need their
#'     own memory.
#'   \item \strong{Fewer CVs.} Halving \code{genetics: n_cv_pgs} and
#'     \code{n_cv_latent} roughly halves the time of the forward simulation
#'     and the size of the haplotype file. The expected values assume very
#'     many CVs; with fewer, realized genetic variances fall slightly short of
#'     them (about 0.1\% with 500 + 500), more so as the number falls.
#'   \item \strong{Threads.} Crossovers, meiosis on the genetic map and IBD
#'     are computed in parallel threads, by default one per core; set
#'     \code{options(nanunanu.threads = n)} to change this (for example when
#'     several R sessions share a machine).
#'   \item \strong{Output.} \code{output: format: csv.gz} writes compressed
#'     tables (reading them with \code{data.table::fread()} needs the R.utils
#'     package); \code{rds} is fastest in R. \code{output: pihat: false}
#'     skips the IBD computation and \code{pihat.csv}; \code{save_haplotypes:
#'     false} skips the haplotype file (then \code{\link{make_pgs}} cannot
#'     be used). Whole-generation files (\code{generations_back}) hold the
#'     whole population of each generation and can be large.
#' }
#'
#' @section What this version does not do yet:
#' Age effects on the traits, deaths, dominance, epistasis, sex differences,
#' binary traits, plots and preset scenarios are planned. See DESIGN.md in the
#' source package.
#'
#' @references
#' Aitken, A. C. (1934). Note on selection from a multivariate normal population. \emph{Proceedings of the Edinburgh Mathematical Society}, 4, 106-110. \doi{10.1017/S0013091500008063}
#'
#' Balbona, J. V., Kim, Y., & Keller, M. C. (2021). Estimation of parental effects using polygenic scores. \emph{Behavior Genetics}, 51, 264-278. \doi{10.1007/s10519-020-10032-w}
#'
#' Balding, D. J., & Nichols, R. A. (1995). A method for quantifying differentiation between populations at multi-allelic loci and its implications for investigating identity and paternity. \emph{Genetica}, 96, 3-12. \doi{10.1007/BF01441146}
#'
#' Border, R., Athanasiadis, G., Buil, A., et al. (2022). Cross-trait assortative mating is widespread and inflates genetic correlation estimates. \emph{Science}, 378, 754-761. \doi{10.1126/science.abo2059}
#'
#' Caballero, M., Seidman, D. N., Qiao, Y., Sannerud, J., Dyer, T. D., Lehman, D. M., Curran, J. E., Duggirala, R., Blangero, J., Carmi, S., & Williams, A. L. (2019). Crossover interference and sex-specific genetic maps shape identical by descent sharing in close relatives. \emph{PLoS Genetics}, 15, e1007979. \doi{10.1371/journal.pgen.1007979}
#'
#' Campbell, C. L., Furlotte, N. A., Eriksson, N., Hinds, D., & Auton, A. (2015). Escape from crossover interference increases with maternal age. \emph{Nature Communications}, 6, 6260. \doi{10.1038/ncomms7260}
#'
#' Cloninger, C. R. (1980). Interpretation of intrinsic and extrinsic structural relations by path analysis: theory and applications to assortative mating. \emph{Genetical Research}, 36, 133-145. \doi{10.1017/S0016672300019765}
#'
#' Cockerham, C. C. (1954). An extension of the concept of partitioning hereditary variance for analysis of covariances among relatives when epistasis is present. \emph{Genetics}, 39, 859-882. \doi{10.1093/genetics/39.6.859}
#'
#' Eaves, L. J., Last, K. A., Young, P. A., & Martin, N. G. (1978). Model-fitting approaches to the analysis of human behaviour. \emph{Heredity}, 41, 249-320. \doi{10.1038/hdy.1978.101}
#'
#' Eaves, L. J., Heath, A. C., Martin, N. G., Maes, H. H., Neale, M. C., Kendler, K. S., Kirk, K. M., & Corey, L. A. (1999). Comparing the biological and cultural inheritance of personality and social attitudes in the Virginia 30,000 study of twins and their relatives. \emph{Twin Research}, 2, 62-80. \doi{10.1375/twin.2.2.62}
#'
#' Falconer, D. S. (1965). The inheritance of liability to certain diseases, estimated from the incidence among relatives. \emph{Annals of Human Genetics}, 29, 51-76. \doi{10.1111/j.1469-1809.1965.tb00500.x}
#'
#' Fisher, R. A. (1918). The correlation between relatives on the supposition of Mendelian inheritance. \emph{Transactions of the Royal Society of Edinburgh}, 52, 399-433. \doi{10.1017/S0080456800012163}
#'
#' Halldorsson, B. V., Palsson, G., Stefansson, O. A., et al. (2019). Characterizing mutagenic effects of recombination through a sequence-level genetic map. \emph{Science}, 363, eaau1043. \doi{10.1126/science.aau1043}
#'
#' Housworth, E. A., & Stahl, F. W. (2003). Crossover interference in humans. \emph{American Journal of Human Genetics}, 73, 188-197. \doi{10.1086/376610}
#'
#' Keller, M. C., Medland, S. E., Duncan, L. E., Hatemi, P. K., Neale, M. C., Maes, H. H. M., & Eaves, L. J. (2009). Modeling extended twin family data I: description of the Cascade model. \emph{Twin Research and Human Genetics}, 12, 8-18. \doi{10.1375/twin.12.1.8}
#'
#' Kong, A., Thorleifsson, G., Frigge, M. L., et al. (2018). The nature of nurture: effects of parental genotypes. \emph{Science}, 359, 424-428. \doi{10.1126/science.aan6877}
#'
#' Lyu, X., Balbona, J., Chen, T., & Keller, M. C. (2026). The multivariate SEM-PGS model: using polygenic scores to investigate cross-trait genetic nurture and assortative mating. \emph{eLife}, 15, RP109470 (reviewed preprint). \doi{10.7554/eLife.109470.1}
#'
#' Neale, M. C., Røysamb, E., & Jacobson, K. (2006). Multivariate genetic analysis of sex limitation and G x E interaction. \emph{Twin Research and Human Genetics}, 9, 481-489. \doi{10.1375/twin.9.4.481}
#'
#' Tahmasbi, R., & Keller, M. C. (2017). GeneEvolve: a fast and memory efficient forward-time simulator of realistic whole-genome sequence and SNP data. \emph{Bioinformatics}, 33, 294-296. \doi{10.1093/bioinformatics/btw606}
#'
#' Visscher, P. M., Medland, S. E., Ferreira, M. A. R., et al. (2006). Assumption-free estimation of heritability from genome-wide identity-by-descent sharing between full siblings. \emph{PLoS Genetics}, 2, e41. \doi{10.1371/journal.pgen.0020041}
#'
#' @keywords internal
#' @useDynLib nanunanu, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats simulate
"_PACKAGE"
