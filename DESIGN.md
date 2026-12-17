# nanunanu design document

This file records the design agreed for nanunanu (December 2026). It travels with
the code so later changes can be checked against the original intent.

## Notation and references

Parameter names follow the multivariate SEM-PGS notation of Lyu et al. (2026),
which extends Balbona et al. (2021). Plain-language definitions of every term
and symbol are in README.md ("Key terms"), in `?nanunanu` in R, and in the
`description` column of every parameter file the package writes. Full
references are at the end of this file.

## Purpose

A research tool (also used for the ISG 2027 workshop dataset) that combines
GeneEvolve's forward-time simulation of extended twin-family pedigrees
(Tahmasbi & Keller, 2017) with the multivariate SEM-PGS
simulation (PGS and latent causal variants, transmitted/non-transmitted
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
`nanunanu_spec`), so `stats::simulate()` is not masked.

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

* Components: A (PGS and latent CVs: A_pgs, A_latent), AA, D, F, S, E, MZ, TW, population
  environment (stratification only), sex main effect. No age main effect.
* var(Y) = 1 at generation 0 (the base population, before AM or VT effects).
* CVs: biallelic, MAF ~ U(0.10, 0.50); default 500 PGS and 500 latent CVs
  (finite-locus shortfall ~0.1%), at most 1,000 of each.
  Same CVs for all traits, effects correlated at rg (same rg for PGS and
  latent), standardized so each CV contributes equally in expectation.
  D: separate dominance draws at the same CVs. AA: random pairs of CVs, number
  of pairs = total number of CVs.
* Genetic map: deCODE 2019 sex-specific map (Halldorsson et al. 2019, GRCh38),
  as thinned in the R package ibdsim2 (GPL-3), bundled as
  inst/extdata/genetic_map_decode2019.rds (13,496 points).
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
* Phenotype keywords (mating and parenting): phenotypic (all components),
  genetic (A), social (F only: social homogamy; mating only, because a
  parenting phenotype made only of F gives F no new input and no equilibrium,
  which is an error), environmental (F + E [+ P]), custom. Convergence
  (spouses becoming alike after marriage) is deferred: it needs a
  spouse-to-spouse path, not a mating phenotype.
* VT: up to 3 parenting phenotypes (keywords above, or custom weights), same weights for both sexes; separate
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

## Designs (stage 2, implemented)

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
* Optional pihat for pairs of genetic relatives within each extended family
  only (no unrelated pairs, spouses or in-laws): one long file with ID1, ID2,
  relationship, expected (pedigree) relatedness and realized pihat from IBD
  segments on the genetic map.
* Decisions (Dec 2026): one extra generation simulated for the index
  generation's children (GWAS sample stays in the index generation); every
  design includes all relative types (twins only change one sibship; twin
  pairs are created in sampled families, 50% MZ); S, TW and MZ environments
  exist for everyone in every generation and are shared only by the relevant
  relatives (S: children raised together incl. adoptees, and half-siblings if
  added; TW: MZ and DZ twins; MZ: extra for MZ twins), each entered as a
  proportion of generation-0 variance; age defaults: age at birth mean 28
  (mothers) / 30 (fathers), SD 5; Cascade check by deriving relatives'
  covariances from the package recursion and spot-checking against Keller
  et al. (2009).
* As implemented (stage 2):
  - Ages are anchored on the index sibship (nuclear: mean 16, SD 3; extended
    designs: mean 40, SD 10, so most index people have children) and spread
    outwards through parent, spouse and child links; no deaths are modelled.
    Index children, cousins, spouses' siblings and biological siblings whose
    age comes out negative were not yet born and are left out (logged).
  - Index couples are chosen so that families' blood cores (grandparents,
    parents and their sibships, index sibship) never overlap; non-core
    relatives (aunts' and uncles' spouses, cousins, index spouses and their
    families, index children) who already belong to another family are left
    out (about 1% of relatives; logged), so every person appears once.
  - Assortative mating with sampled twins: the extra co-twins are "tagged" and
    paired with untagged people so the population's spousal correlation is
    unchanged.
  - Meiosis in the last two generations uses the deCODE 2019 sex-specific map
    (Halldorsson et al., 2019) with Haldane's map function; crossovers are
    keyed by seed, child and parent sex, so IBD segments are recomputed
    without storing them. pihat means match pedigree expectations; their SDs
    are slightly larger than in real data (no crossover interference).
  - `relatives_cov.csv`: expected covariance for each relative type from a
    template family built with the package recursion plus copath links
    (`expected_relatives()`), beside the realized covariance. Agrees exactly
    (to 1e-15) with the Cascade algebra of Keller et al. (2009, Appendix A)
    for one trait at equilibrium (unit test).

## Stage-2 follow-ups (Dec 2026, version 0.2.1)

* `design_relatives: core | extended` (default core). core = index sibship,
  parents, index spouses, index children (+ birth parents and biological
  siblings in adoption); extended = also grandparents, aunts/uncles and their
  spouses, cousins, spouses' parents and siblings. Index people never marry
  into another sampled family (tagged mating); families share no
  grandparents. Population enlargement: 8 (core) or 60 (extended) people per
  family per generation + 2.5 per held-out GWAS person.
* Held-out GWAS: one per sibship, not in or siblings of sampled families
  (cousins of family members allowed).
* Ages: `ages: index_generation: {mean, sd}`; defaults make the youngest
  generation average about 16 (nuclear 16/3; extended 44/5, index children
  ~16, parents ~73). Grandparents (extended only) ~100: no mortality.
* Crossover interference: Housworth-Stahl gamma model with sex- and
  chromosome-specific nu and p from Campbell et al. (2015), as distributed
  with Ped-sim (inst/extdata/crossover_interference_campbell2015.tsv);
  burn-in of 3 Morgans for stationarity. Full-sib pihat SD 0.045 -> 0.040
  (observed 0.036 from marker data; Visscher et al. 2006). Option
  `genetics: crossover_interference` (default true).
* pihat.csv: IBD2 renamed `pihat_D` (dominance relationship).
* `relatives_cov.csv`: identical rows for every design (nuclear included);
  absent relationships have n_pairs 0.
* `to_wide()`: fixed columns for every design (absent slots NA), family-level
  `zygosity` and `index1_adopted`; nuclear children have role `index`.
* Whole-generation files (`output: generations_back`, `base_population`),
  linked by globally unique IDs; no separate family-link file is needed.
* Scale: bit-packed haplotypes in memory and on disk; great-grandparents
  kept only for extended; earlier generations subset to needed people once
  families are chosen; quadratic R loops removed; IBD, meiosis on the map and
  relatives' pairs in C++ with std::thread (`options(nanunanu.threads)`).
  Measured (2-core cloud machine, 500+500 CVs, ETFD core): 10k families 54 s
  and 1.0 GB; 50k 250 s and 4.1 GB; 100k estimated ~8 min and ~8 GB;
  ETFD extended 10k 286 s and 3.7 GB (was 1k: 97 s, 2.0 GB); nuclear 50k
  50 s and 0.8 GB.
  `preview()` estimates time and peak memory and warns above 80% of RAM.
* `output: format: csv.gz` added.

## Stage 3, part 1 (Dec 2026, version 0.3.0-dev)

* Binary traits: `binary: prevalence` per trait (0 = continuous). Liability
  = Y; threshold fixed in advance from the expected liability SD of the index
  generation (mean 0), same threshold in every generation. `B_<trait>` beside
  `Y_<trait>` in data and generation files. AM and VT act on the liability;
  the held-out GWAS is of the 0/1 outcome (linear regression). relatives_cov
  gains expected_cor, realized_cor and, for binary traits,
  realized_tetrachoric. Genetic values and PGS are now centred at their
  base-population means (needed for a known threshold; covariances unchanged).
* `mating: hold: correlation | mu`. With mu, r applies to generation 0 and the
  copath mu is held at its generation-0 value; r then follows the variances.
  Targets for every generation come from the expected trajectory
  (`model$Rseq`), so engine and expectations agree.
* Adoption: `adoption: birth_parent_F` (proportion of the adoptee's F from the
  birth parents' parenting phenotypes) and `selective_placement` (correlation
  of birth and adoptive couples' placement index, the weighted sum of both
  parents' traits; `placement_weights`). Engine: sort-matching with noise
  SD sqrt(1/r^2 - 1). Expectations: the same selection formula as mating,
  linking the two couples.
* D and AA: `variance: D`, `variance: AA` (+ `correlation: D`, `AA`). D at
  every CV (orthogonal dominance code), AA at M random pairs of CVs within
  each CV set; variance shared between the PGS and latent sets by number of
  CVs. Expectations: fresh components in the population recursion, except AA
  regresses 1/4 on each parent's AA (so VT carries it into F); in the
  relatives' template, D and AA covariances are set from Delta7 and
  (2 theta)^2 (Cockerham 1954). Exact under random mating (checked with VT);
  under AM, realized covariances ran 2-4% above expected with D = AA = 0.15,
  r = 0.2 (accepted approximation). pihat.csv gains pihat_AA (realized AA
  relationship at the epistatic pairs).

## Stage 3, part 2: sex differences (Dec 2026)

* `sex: mean_difference` (male minus female, generation-0 SD units): +d/2 to
  males' and -d/2 to females' Y; not in mating or parenting phenotypes.
  Binary thresholds give the requested prevalence over both sexes.
* Scalar: `sex: variance_male` / `variance_female` override any key of
  `variance` for one sex; E is the remainder in each sex (VY = 1 per sex in
  generation 0).
* Qualitative: `sex: correlation_mf` for A_latent, S and TW. Each person
  carries two independent basis values; males read out the first, females
  r b1 + sqrt(1 - r^2) b2. The specified PGS is the same score in both sexes
  (qualitative genetic differences act through the latent CVs); A_pgs can
  differ in size. Second latent effects are drawn last (default runs keep
  their random-number sequence).
* VT: `vt: daughters: {f | f_paternal, f_maternal}`; sons use the top-level
  paths. F is carried as son-F and daughter-F (both computed for everyone).
* Expectations: the state is sex-independent; sex-specific read-out matrices
  L_m, L_f. Copath uses the men's and women's mating-phenotype covariances
  (Mu = Smm_m^-1 C Smm_f^-1). Relatives' template built for all 8 sex
  combinations of the index-generation twins who have spouses and children
  (this also fixed a pre-existing error: with an asymmetric mating target or
  fp != fm, rows through an index-generation marriage assumed the twin was
  always the husband); people who are not parents or spouses in the template
  are read out as either sex. relatives_cov.csv gains sex1/sex2 ("any" =
  pooled within-sex covariance; per-sex rows when the model has sex
  differences; opposite-sex interchangeable pairs male first). Realized
  covariances are of sex-centred values.
* pgs_truth: trio covariances averaged over sons and daughters (offspring Y
  centred within sex); delta and a from the sex-averaged additive value.
* Checked: closed forms (tests); 20 replicates x 3000 two-trait ETFD
  families with every sex feature, AM with an asymmetric target and VT:
  300 relatives_cov cells, 2 with |z| > 3, sd(z) 0.91; pgs_truth 84 cells,
  2 with |z| > 3.
* Also fixed: YAML matrices whose rows mix integers and decimals
  ([[0.1, 0], [0, 0.1]]) were rejected.

## Stage 3, part 3: age moderation (Dec 2026)

* Section `age`: reference_age (40; `variance` is at this age), young_age
  (10), half_change_age (15), correlation_young {A, S, E} (qualitative,
  rotation) and variance_ratio_young {A_pgs, A_latent, F, S, E}
  (quantitative). u(t) = 1 - exp(-t/tau), tau = half_change_age / ln 2;
  theta(t) = kappa (u(t) - u(ref)) with cos theta(young) = correlation_young;
  m(t) linear in u, 1 at ref and the ratio at young_age (error if it would be
  negative at birth or in old age). D, AA, TW, MZ do not change with age.
* Each rotating component has a second basis (for A: independent effects at
  the same CVs, drawn last; S's bases shared by siblings; E unique).
  theta(ref) = 0, so at the reference age everything equals the
  no-age model: the specified PGS, GWAS and make_pgs calibration are at the
  reference age.
* Ages: family data at each person's age (components recomputed after ages
  are assigned from hidden second-basis columns); mating phenotypes at
  ages: marriage_male / marriage_female (new, 28 / 26); parenting phenotypes
  at ages: father_mean / mother_mean; population files at the reference age.
* Expectations: read-out Lat(sex, age) = sd (g1(t) Lu1 + g2(t) Lu2).
  relatives_cov expected values are averaged over the sampled pairs' ages
  (moments of g1, g2 over the pairs, per sex cell); expected_relatives(spec,
  ages =) uses typical generation ages or the ages given. pgs_truth expected
  at the mean ages of the sampled trios (approximation).
* Fixed while validating: siblings must share all of S's bases and MZ twins
  all genetic bases in the relatives' template.
* Checked: closed forms (tests); 10 replicates x 3000 two-trait ETFD families
  with every age feature, AM and VT: 84 cells, mean z -0.05, sd 0.97, one
  |z| = 3.0. Sex and age together (the sex check's settings plus every age
  feature): 300 cells, 3 with |z| > 3 (largest 3.4), sd(z) 1.18 (10
  replicates, so t with 9 df: sd about 1.13 expected).

## Stage 4 (Dec 2026, version 0.4.0)

* Presets: 22 files in inst/presets (list_presets(), use_preset()). Each has
  `title` and `description` keys (shown by preview()), a header with the
  reference, and only the settings that matter, commented (not the whole
  template, which write_template() gives). Sizes run in 6 to 35 seconds.
  Added at the user's request: trio_quad (nuclear, index_sibship {min: 1,
  max: 2}, parents ~45) and trio_quad_avuncular (efd with
  design_relatives: [aunts_uncles, cousins]); also split sex_limitation /
  age_moderation and added etfd_age.
* New settings: `design_relatives` can be a list of groups (grandparents,
  aunts_uncles, cousins, index_spouses, index_children, spouse_family);
  `index_sibship: {min, max}` for nuclear and efd.
* pihat: unsampled linking ancestors (e.g. grandparents when aunts are
  sampled without them) enter the IBD pedigree as founders, so avuncular and
  cousin pairs get realized pihat.
* Helpers: build_pedigree() (ancestors and collateral relatives from the
  generation files; overlap = merge | drop | first), add_pgs(), add_pihat(),
  check_sim() (z-scores pooled over replicates; needs >= 3 replicates).
* Plots: plot(sim, type = trajectory | relatives | pgs_truth | age | mating),
  base graphics; preview(spec, plot = TRUE).

## Version 0.5.0 (Dec 2026): rename and user guide

* Renamed from ETFD.PGS to nanunanu ("NAture and NUrture in one generation give
  rise to NAture and NUrture in the next"). Classes, options and the default
  output directory follow (`nanunanu_sim`, `options(nanunanu.threads)`,
  `nanunanu_output`); design names (`etfd`), preset names and file formats are
  unchanged. `simulate` is re-exported so `nanunanu::simulate()` works.
* User guide: five R Markdown vignettes (getting started; settings reference,
  generated from the schema with a description of every setting in
  vignettes/parts/settings-help.R, checked for completeness when the vignette
  builds; presets, generated from inst/presets; how it works and validation;
  limitations, pitfalls and FAQ). Their bodies are in vignettes/parts/ and are
  also assembled into one PDF (vignettes/handout/, output doc/nanunanu-guide.pdf).
* Fixes found while writing it: to_wide() lost the parents and birth parents
  of core designs read from CSV (an all-empty `side` column is read as NA);
  the documentation of the `social` and `environmental` keywords now matches
  the code (social = F + S; environmental = F, S, TW, MZ, E, P; social as a
  parenting phenotype is an error only when S is 0); check_sim() prints the
  largest deviations separately for relatives and SEM-PGS parameters.
* Finite numbers of CVs: with 300 + 300 CVs and AM (sempgs_univariate preset),
  the variance of a haplotypic PGS (k + gc) is about 1% below its expected
  value (20 replicates, z = -3.1); with 1000 + 1000 no difference is
  detectable. Documented as an approximation.

## GWAS and PGS

* `A_pgs` sets the quality of the study's PGS (its R-squared in generation 0);
  `A_latent` is everything it misses. `simulate()` builds this "specified
  PGS" (the exact genetic value of the PGS CVs: an implementation device, not
  a perfect-GWAS claim), adds dPGS/PGS_Tp/PGS_Tm/PGS_NTp/PGS_NTm to data.csv
  and writes its true SEM-PGS parameters to `pgs_truth.csv` (expected, and
  realized in the sampled families). This is the single source of truth.
* `simulate()` also saves phased haplotypes at all CVs (sample, parents,
  grandparents), true effects, base allele frequencies, the model, and GWAS
  summary statistics from a held-out sample of unrelated people in the target
  generation (GWAS on the liability, or on the 0/1 outcome for binary traits;
  sex covariate; with and without ancestry
  adjustment).
* `make_pgs()` builds additional PGS: weights = specified (default; rebuilds
  the specified PGS, e.g. on another scale) / direct (specified weights +
  noise) / population (GWAS + noise); target R2 in the target generation via
  calibrated noise; noise correlation across traits; `gwas_adjust` (default
  FALSE); scaling base (var(dPGS) = 1 in generation 0, k = 1/2) or current
  full PGS, with the implied k reported. Outputs dPGS, PGS_Tp, PGS_Tm,
  PGS_NTp, PGS_NTm for everyone.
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
components, mating and parenting phenotypes, specified PGS);
generation-by-generation summaries; realized (in the sample) and expected
SEM-PGS (and later Cascade) parameters;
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
4. plot_sim(), presets, vignettes, README. Presets agreed (Dec 2026), each with
   a title and a descriptive paragraph:
   available after stage 1: classical baseline (random mating, no VT);
   univariate SEM-PGS (Balbona et al. 2021); genetic nurture only; AM only;
   social homogamy vs phenotypic AM; strong AM with a modest PGS; cross-trait
   AM without pleiotropy (Border et al. 2022); bivariate multivariate SEM-PGS
   (Lyu et al. 2026); population stratification; admixture; not at
   equilibrium (AM starting late);
   after stages 2-3: classical twin design under AM and VT; extended
   twin-family (Cascade) design; ETFD data with measured pihats and PGS;
   adoption with selective placement; sex limitation and age moderation;
   dominance/epistasis; binary disease trait.
   The workshop dataset is decided after the package is complete.

## Expectation engine (stage 1 implementation note)

Each person's state is s = (HOp, HOm, HLp, HLm, F, E, P), where HO/HL are
haplotypic scores of PGS/latent CVs (base variance 1/2 per haplotype,
cross-trait covariance rg/2). AM: cov(s_father, s_mother) =
Sigma L' W' M W L Sigma with M = Smm^-1 C Smm^-1 (C = target cross-mate
covariance of mating phenotypes, Smm their covariance). Offspring:
HOp_o = (HOp_f + HOm_f)/2 + segregation (variance rg/4), likewise maternal and
latent; F_o = f_p V L s_f + f_m V L s_m; new E. This reproduces the
multivariate SEM-PGS recursion for primary phenotypic AM and VT from Y, and
extends it to arbitrary mating/parenting phenotypes. Stratification is not
Gaussian, so projections with stratification are labelled approximate.

## References

- Aitken, A. C. (1934). Note on selection from a multivariate normal population. *Proceedings of the Edinburgh Mathematical Society*, 4, 106–110. https://doi.org/10.1017/S0013091500008063
- Balbona, J. V., Kim, Y., & Keller, M. C. (2021). Estimation of parental effects using polygenic scores. *Behavior Genetics*, 51, 264–278. https://doi.org/10.1007/s10519-020-10032-w
- Balding, D. J., & Nichols, R. A. (1995). A method for quantifying differentiation between populations at multi-allelic loci and its implications for investigating identity and paternity. *Genetica*, 96, 3–12. https://doi.org/10.1007/BF01441146
- Border, R., et al. (2022). Cross-trait assortative mating is widespread and inflates genetic correlation estimates. *Science*, 378, 754–761. https://doi.org/10.1126/science.abo2059
- Cloninger, C. R. (1980). Interpretation of intrinsic and extrinsic structural relations by path analysis: theory and applications to assortative mating. *Genetical Research*, 36, 133–145. https://doi.org/10.1017/S0016672300019765
- Fisher, R. A. (1918). The correlation between relatives on the supposition of Mendelian inheritance. *Transactions of the Royal Society of Edinburgh*, 52, 399–433. https://doi.org/10.1017/S0080456800012163
- Keller, M. C., et al. (2009). Modeling extended twin family data I: description of the Cascade model. *Twin Research and Human Genetics*, 12, 8–18. https://doi.org/10.1375/twin.12.1.8
- Kim, Y., Balbona, J. V., & Keller, M. C. (2021). Bias and precision of parameter estimates from models using polygenic scores to estimate environmental and genetic parental influences. *Behavior Genetics*, 51, 279–288. https://doi.org/10.1007/s10519-020-10033-9
- Kong, A., et al. (2018). The nature of nurture: effects of parental genotypes. *Science*, 359, 424–428. https://doi.org/10.1126/science.aan6877
- Lyu, X., Balbona, J., Chen, T., & Keller, M. C. (2026). The multivariate SEM-PGS model: using polygenic scores to investigate cross-trait genetic nurture and assortative mating. *eLife*, 15, RP109470 (reviewed preprint). https://doi.org/10.7554/eLife.109470.1
- Tahmasbi, R., & Keller, M. C. (2017). GeneEvolve: a fast and memory efficient forward-time simulator of realistic whole-genome sequence and SNP data. *Bioinformatics*, 33, 294–296. https://doi.org/10.1093/bioinformatics/btw606
