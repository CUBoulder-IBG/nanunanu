# ETFD.PGS design document

This file records the design agreed for ETFD.PGS (December 2026). It travels with
the code so later changes can be checked against the original intent.

## Purpose

A research tool (also used for the ISG 2027 workshop dataset) that combines
GeneEvolve-ETFD (extended twin-family pedigrees) with the multivariate SEM-PGS
simulation (observed and latent causal variants, transmitted/non-transmitted
haplotypic PGS). It simulates a population forward in time to (or toward)
equilibrium under assortative mating (AM), vertical transmission (VT) and
optional population stratification, then samples study designs from the final
generations.

## User workflow

1. Copy a preset YAML file (or `write_template()`) and edit it.
2. `preview("spec.yml")`: instant; validation, implied quantities, projected
   equilibrium, dataset size, run time. No simulation is run.
3. `simulate("spec.yml")`: always revalidates; prints a short preview; runs.
   `override =` supports parameter sweeps; replicates via `replicates: number`.
4. `make_pgs(sim, ...)`: builds PGS files (merge by ID) from saved haplotypes,
   GWAS summary statistics and true effects. All PGS decisions live here.
5. Helpers: `to_wide()`, `merge_designs()`, `plot_sim()`, later `add_missingness()`.

`simulate()` is an S3 method for `stats::simulate` (classes `character` and
`etfd_spec`), so `stats::simulate()` is not masked.

## Specification file

* YAML. Most-used settings first. Every key has a default; files list only
  what differs. Presets start with a title and a descriptive paragraph that
  points to the relevant sections.
* All problems (unknown keys with "did you mean", impossible values, conflicts)
  are reported together with line numbers before anything runs.
* `seed`: a number or `"random"` (the drawn seed is recorded).
* The fully resolved spec (defaults filled, seed, package version) is saved
  with every run.
* Trait names are required (1 to 3 traits); they set k and appear in all
  column headers.
* Variances are proportions of generation-0 variance, entered per trait.
  Cross-trait relationships are entered separately as correlations (scalar for
  2 traits, 3 values for 3 traits, or a full matrix).
* E is never entered: it is 1 minus everything else (per sex, at the reference
  age). Negative E is an error; E < 0.01 is a warning.
* Matrix orientation follows Lyu et al.: VT rows = offspring trait, columns =
  parental (parenting) phenotype; mating rows = male, columns = female.

## Model

* Components: A (observed and latent CVs), AA, D, F, S, E, MZ, TW, population
  environment (stratification only), sex main effect. No age main effect.
* var(Y) = 1 at generation 0 (the base population, before AM or VT effects).
* CVs: biallelic, MAF ~ U(0.10, 0.50); at most 1,000 observed and 1,000 latent.
  Same CVs for all traits, effects correlated at rg (same rg for observed and
  latent), standardized so each CV contributes equally in expectation.
  D: separate dominance draws at the same CVs. AA: random pairs of CVs, number
  of pairs = total number of CVs.
* Free recombination during evolution; real 22-chromosome map in the pedigree
  generations (CVs carried on the transmitted segments), which also gives
  genome-wide pihat. (Approved: linkage in the last few generations changes
  sampling variance, not expected relative covariances.)
* Moderation (rotation model, variance preserved): qualitative age via
  theta(t) = theta_max (1 - exp(-t / tau)); users give r(child, adult) and the
  half-change age. Quantitative age via a variance-by-age curve. Sex: scalar
  (separate male/female paths, all components) and qualitative (fixed angle;
  A, E, F, S). Age and sex together: four basis factors, r = cos(dtheta) cos(dphi).
  Age moderation applies to A, E, F, S. PGS targets A at a stated reference age.
* VT: up to 3 parenting phenotypes (keywords phenotypic / social / genetic /
  convergence, or custom weights), same weights for both sexes; separate
  maternal and paternal f matrices entered directly (`f_from_VF()` helper).
  Parenting phenotype evaluated at the parent's age at each child's birth
  (warning when age moderation is on). One proportion sets F from birth vs.
  rearing parents (only matters for adoptees).
* AM: up to 3 mating phenotypes (same keywords), evaluated at marriage age.
  Target = m x m cross-mate correlation matrix (rows male), constant across
  generations by default (constant mu optional); optional per-generation
  scaling vector. Matching: rank pairing on the first canonical dimension,
  then a C++ partner-swap search to the full target, with sibling and
  first-cousin pairings rejected inside the search.
* Population: N, growth multiplier, generations. Sex random. Everyone who can
  mate does. Total offspring fixed at the target N each generation (Poisson:
  multinomial allocation; fixed: n each plus random top-up).
* Stratification (off by default): two populations, Balding-Nichols Fst,
  a separate population-level environmental component, optional
  cross-population mating (admixture; ancestry tracked). AM within population.
* The three generations before the target are enlarged automatically when
  needed (extra children come from couples four generations back, so people
  related through the enlarged sibships are third cousins) so the target
  generation can supply both the sampled families and the held-out GWAS sample.

## Designs (stage 2)

* Target generation = index generation (twins + siblings in ETFD; index
  siblings in EFD; adoptees + adoptive siblings in adoption).
* ETFD: one twin pair per family, 50% MZ (MZ same sex). Siblings, parents, all
  four grandparents, parents' siblings with spouses and children (cousins),
  spouses of twins/siblings and their children, in-laws (spouses' parents and
  siblings). EFD: same with an ordinary sibling pair. Adoption: one adoptee per
  adoptive family (never a twin); adoptive extended family is primary;
  biological side = birth parents and biological siblings only; selective
  placement = correlation on a user-weighted placement index.
* Ages cross-sectional: user sets the parents' measurement-age distribution;
  sex-specific age-at-birth distributions give everyone else's age.
* Same long-format schema for all designs; `to_wide()` caps each relative
  class (default 4 index-generation offspring), choosing kept members at random
  and reporting drops.
* Optional pihat pairs within the sample (pedigree IBD on the genetic map).

## GWAS and PGS

* `simulate()` saves phased haplotypes at observed and latent CVs (sample,
  parents, grandparents), true effects, base allele frequencies, the model,
  and GWAS summary statistics from a held-out sample of unrelated people in
  the target generation (GWAS on the liability, sex covariate; with and
  without ancestry adjustment).
* `make_pgs()`: weights = true (default; exactly the observed-CV genetic
  value, i.e. the SEM-PGS data-generating model) / direct effects + noise /
  population GWAS + noise; target R2 in the target generation via calibrated
  noise; noise correlation across traits; `gwas_adjust` (default FALSE);
  scaling base (var(dPGS) = 1 in generation 0, k = 1/2), current full PGS, or
  current haplotypic PGS, with the implied k reported. Outputs dPGS, PGS_Tp,
  PGS_Tm, PGS_NTp, PGS_NTm for everyone.
* True SEM-PGS values are defined relative to the PGS actually built:
  delta_PGS = base-population regression of the direct additive genetic value
  on the PGS; latent score = remainder (uncorrelated with the same trait's PGS
  at base by construction), scaled so j = k; a_PGS its path. Expected values
  come from the state recursion augmented with PGS haplotype blocks (exact
  base cross-covariances of all genetic scores; segregation 1/4 of base);
  realized values from the sampled families. Written to
  `pgs_<label>_truth.csv`.
* Assumption checks reported by `make_pgs()`: base correlation of each
  trait's PGS with each other trait's latent score (SEM-PGS assumes 0) and
  PGS-part minus latent-part genetic correlation (SEM-PGS assumes k12 = j12).
  Both hold for true weights; noisy weights with rg != 0 violate them.

## Output

CSV by default (RDS optional): one row per person (IDs, family, relationship,
sex, age, population/ancestry, continuous and binary phenotypes, all true
components, mating and parenting phenotypes); generation-by-generation
summaries; realized and expected SEM-PGS (and later Cascade) parameters;
haplotypes; GWAS summary statistics; CV effects; resolved spec; log.
Binary traits: one threshold per trait solved for the target-generation
prevalence and applied to all relatives; realized prevalences reported.

## preview()

Pure algebra and bookkeeping (< 1 s): errors and warnings; defaults in effect;
generation-0 decomposition; projected equilibrium (general multivariate
state-covariance recursion with copath AM and parenting-phenotype VT) with the
path across generations; feasibility; dataset size; run time and memory;
design-specific checks. Items the algebra cannot project are labelled.

## Build stages

1. Core engine + preview + GWAS + make_pgs (nuclear families), validated
   against the SEM-PGS recursion. Review.
2. Pedigree generations with map-based meiosis, ETFD/EFD/adoption, ages,
   S/MZ/TW, pihat, to_wide, merge_designs; validated against Cascade. Review.
3. D, AA, sex effects, age moderation, thresholds, selective placement,
   birth/rearing F, constant-mu option; one feature at a time with tests.
4. plot_sim(), 10+ presets (incl. ISG 2027 workshop), vignettes, README.

## Expectation engine (stage 1 implementation note)

Each person's state is s = (HOp, HOm, HLp, HLm, F, E, P), where HO/HL are
haplotypic scores of observed/latent CVs (base variance 1/2 per haplotype,
cross-trait covariance rg/2). AM: cov(s_father, s_mother) =
Sigma L' W' M W L Sigma with M = Smm^-1 C Smm^-1 (C = target cross-mate
covariance of mating phenotypes, Smm their covariance). Offspring:
HOp_o = (HOp_f + HOm_f)/2 + segregation (variance rg/4), likewise maternal and
latent; F_o = f_p V L s_f + f_m V L s_m; new E. This reproduces the
multivariate SEM-PGS recursion for primary phenotypic AM and VT from Y, and
extends it to arbitrary mating/parenting phenotypes. Stratification is not
Gaussian, so projections with stratification are labelled approximate.
