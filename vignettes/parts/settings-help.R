# Descriptions of every setting, used by the "Settings reference" vignette.
# Keys are schema paths (sections joined by $); a key ending in $* covers all
# settings under that section that have no key of their own. The vignette
# stops with an error if a setting in the schema has no description here, so
# the reference cannot fall behind the package.
#
# Each entry: text (required) and, optionally, default (shown instead of the
# schema's default value) and allowed (shown instead of the schema's range).

settings_help <- list(
  # ---- top level ---------------------------------------------------------
  "title" = list(default = "empty",
    text = "A short name for the simulation, printed by preview() and simulate() and stored with the output."),
  "description" = list(default = "empty",
    text = "A paragraph saying what the simulation is for. Presets use it to explain what they show; preview() prints it."),
  "traits" = list(default = "none: required", allowed = "1 to 3 names",
    text = "The names of the traits. They appear in every column name (Y_edu, Apgs_edu, ...) and set the size of every per-trait list and matrix. Use letters, digits and underscores; quote names that YAML reads as yes/no values (\"y\", \"n\", \"no\", \"on\", ...)."),
  "design" = list(
    text = "Who is sampled from the last generations. nuclear: two parents and their children. etfd: extended twin families built around a twin pair (half MZ, half DZ) and its siblings. efd: the same families without twins. adoption: as efd, with one adopted child per family, the adoptee's birth parents and biological siblings."),
  "design_relatives" = list(allowed = "core | extended | a list of groups",
    text = "Extended designs: which relatives of the index sibship are sampled. core: the index sibship, its parents, the index people's spouses and children (plus birth parents and biological siblings in the adoption design). extended: also grandparents, aunts and uncles with their spouses, cousins, and the spouses' parents and siblings (3 to 4 times the time and memory). A list adds chosen groups to the index sibship and its parents: grandparents, aunts_uncles, cousins, index_spouses, index_children, spouse_family."),
  "index_sibship$min" = list(default = "1 (nuclear), 2 (efd)",
    text = "Nuclear and efd designs: only families with at least this many children are sampled."),
  "index_sibship$max" = list(default = "all children",
    text = "Nuclear and efd designs: at most this many children per family are sampled, chosen at random. {min: 1, max: 2} gives trios and quads."),
  "n_families" = list(default = "5000 (nuclear), 1000 (other designs)",
    text = "Number of families sampled from the last generation."),
  "seed" = list(allowed = "a whole number or random",
    text = "Seed of the random-number generator. With random, a seed is drawn, printed and recorded in resolved_spec.yml, so every run can be repeated exactly."),

  # ---- variance ----------------------------------------------------------
  "variance$A_pgs" = list(
    text = "Additive genetic variance captured by the study's polygenic score: the R-squared of the specified PGS in generation 0. It sets how good the PGS is; it is not a perfect-GWAS PGS. Carried by the PGS causal variants."),
  "variance$A_latent" = list(
    text = "Additive genetic variance the PGS misses, carried by a second set of causal variants. A_pgs + A_latent is the narrow-sense heritability in generation 0."),
  "variance$S" = list(
    text = "Sibling environment: shared by all children raised together (twins, siblings, adoptive siblings), not by parents and children."),
  "variance$TW" = list(
    text = "Twin environment: shared by both members of a twin pair, MZ or DZ, beyond S. Acts as unique environment in everyone else (and in designs without twins)."),
  "variance$MZ" = list(
    text = "MZ environment: shared only by MZ co-twins, beyond TW. Acts as unique environment in everyone else."),
  "variance$D" = list(
    text = "Dominance variance, at every causal variant. Relatives share it in proportion to their probability of sharing both alleles IBD (1/4 for full siblings, 0 for parent and child)."),
  "variance$AA" = list(
    text = "Additive-by-additive epistatic variance, from random pairs of causal variants. Shared in proportion to the square of the additive relationship (1/4 siblings and parent-child, 1/16 grandparents, 1/64 cousins)."),

  # ---- binary ------------------------------------------------------------
  "binary$prevalence" = list(
    text = "Per trait: 0 for a continuous trait; otherwise the trait is binary under the liability-threshold model, with Y the liability; a 0/1 column B_trait (for example B_edu) is 1 above the threshold that gives this prevalence in the index generation."),

  # ---- correlation -------------------------------------------------------
  "correlation$A" = list(default = "0",
    allowed = "one value (2 traits), three values (3 traits) or a matrix",
    text = "Cross-trait genetic correlation in generation 0, the same for the PGS and the latent causal variants (pleiotropy). With 3 traits the values are in the order (1,2), (1,3), (2,3)."),
  "correlation$E" = list(default = "0", allowed = "as correlation: A",
    text = "Cross-trait correlation of the unique environments."),
  "correlation$*" = list(default = "0", allowed = "as correlation: A",
    text = "Cross-trait correlations of the other components with the same name in 'variance' (S, TW, MZ, D, AA)."),

  # ---- mating ------------------------------------------------------------
  "mating$phenotype" = list(
    text = "What people sort on when choosing a spouse. phenotypic: the trait itself; genetic: the additive genetic value; social: the environment people were raised in, F + S (social homogamy); environmental: every environmental component, F + S + TW + MZ + E (+ P with stratification); custom: weighted sums given in 'weights'."),
  "mating$weights" = list(default = "none", allowed = "up to 3 named phenotypes",
    text = "With phenotype: custom, the mating phenotypes as named weighted sums of components, e.g. mp1: {Apgs_edu: 1, Alat_edu: 1, F_edu: 1}. Components are written type_trait, with type one of Apgs, Alat, F, E and, when they are in the model, D, AA, S, TW, MZ and P."),
  "mating$r" = list(default = "0 (random mating)", allowed = "an m x m matrix (m mating phenotypes)",
    text = "Target correlations between husbands' (rows) and wives' (columns) mating phenotypes. The diagonal is same-trait assortment, off-diagonal values cross-trait assortment. Spouses are paired to reach these values in every generation. A single number is accepted only for one trait."),
  "mating$hold" = list(
    text = "correlation: the spouse correlations r are held in every generation. mu: r applies to generation 0 and the copath mu is then held fixed, so the spouse correlations follow the changing variances (Cloninger, 1980)."),
  "mating$r_scale_by_generation" = list(default = "none (1 in every generation)", allowed = "one value per generation",
    text = "Multiplies r generation by generation, for example zeros followed by ones for assortative mating that starts late."),

  # ---- vt ----------------------------------------------------------------
  "vt$parenting" = list(
    text = "The parental characteristic that shapes the child's family environment F: the same keywords as for mating. A parenting phenotype made only of F (social when S is 0) is an error: F would get no new input and have no equilibrium."),
  "vt$weights" = list(default = "none", allowed = "up to 3 named phenotypes",
    text = "With parenting: custom, the parenting phenotypes as named weighted sums of components, as for mating: weights."),
  "vt$f" = list(default = "0 (no vertical transmission)", allowed = "a traits x parenting-phenotypes matrix",
    text = "Paths from each parent's parenting phenotype (columns) to the child's F for each trait (rows), the same for fathers and mothers. Off-diagonal values are cross-trait transmission. F's variance follows from these paths."),
  "vt$f_paternal" = list(default = "none", allowed = "as f",
    text = "Paths from the father only; give f_paternal and f_maternal instead of f for different paths from the two parents."),
  "vt$f_maternal" = list(default = "none", allowed = "as f",
    text = "Paths from the mother only (see f_paternal)."),
  "vt$daughters$*" = list(default = "none (the same paths as sons)", allowed = "as f, f_paternal, f_maternal",
    text = "Different paths to daughters: daughters: {f: ...} or daughters: {f_paternal: ..., f_maternal: ...}. The top-level paths then apply to sons."),

  # ---- sex ---------------------------------------------------------------
  "sex$mean_difference" = list(
    text = "Mean of males minus females, in generation-0 standard deviations, added as +d/2 to males and -d/2 to females. It does not enter the mating or parenting phenotypes."),
  "sex$variance_male$*" = list(default = "the values in 'variance'", allowed = "as in 'variance'",
    text = "Scalar sex differences: any of A_pgs, A_latent, S, TW, MZ, D, AA with a different value in males. E is the remainder in each sex, so the trait has variance 1 in each sex in generation 0."),
  "sex$variance_female$*" = list(default = "the values in 'variance'", allowed = "as in 'variance'",
    text = "The same for females."),
  "sex$correlation_mf$*" = list(
    text = "Qualitative sex differences: the correlation between the effects acting in males and in females, for A_latent, S and TW (1 = the same effects). The specified PGS is the same score in both sexes."),

  # ---- population ----------------------------------------------------------
  "population$size" = list(
    text = "People per generation. The last generations are enlarged automatically when the sampled families and the held-out GWAS sample need more people (this changes no expected value)."),
  "population$generations" = list(
    text = "Generations of mating before the target generation. Under assortative mating and vertical transmission variances take several generations to settle; preview() says whether they have."),
  "population$growth" = list(
    text = "Population-size multiplier per generation (1 = constant size)."),
  "population$offspring$distribution" = list(
    text = "Number of children per couple: poisson (random; total fixed by the population size), or fixed (every couple has 'mean' children)."),
  "population$offspring$mean" = list(default = "2 (set by growth)",
    text = "Children per couple; an alternative to growth (growth = mean / 2)."),

  # ---- genetics ------------------------------------------------------------
  "genetics$n_cv_pgs" = list(
    text = "Causal variants carrying A_pgs."),
  "genetics$n_cv_latent" = list(
    text = "Causal variants carrying A_latent."),
  "genetics$maf_min" = list(
    text = "Minor-allele frequencies of the causal variants are drawn uniformly between maf_min and maf_max."),
  "genetics$maf_max" = list(
    text = "See maf_min."),
  "genetics$crossover_interference" = list(
    text = "Extended designs: crossovers in the pedigree generations follow the Housworth-Stahl interference model with the parameters of Campbell et al. (2015); false places them independently (Haldane)."),

  # ---- stratification ------------------------------------------------------
  "stratification$enabled" = list(
    text = "true simulates two populations that differ in allele frequencies and possibly in mean environment."),
  "stratification$proportion_pop1" = list(
    text = "Share of people in population 1."),
  "stratification$fst" = list(
    text = "Allele-frequency differentiation of the two populations (Balding-Nichols model)."),
  "stratification$env_difference" = list(
    text = "Per trait: mean environmental difference, population 1 minus population 2, in generation-0 standard deviations (the component P)."),
  "stratification$cross_mating" = list(
    text = "Proportion of matings between the populations (admixture; each person's ancestry is tracked). Assortative mating acts within populations."),

  # ---- adoption -------------------------------------------------------------
  "adoption$birth_parent_F" = list(
    text = "Adoption design: proportion of the adoptee's family environment that comes from the birth parents (for example prenatal or early influences)."),
  "adoption$selective_placement" = list(
    text = "Adoption design: correlation between the birth and the adoptive couple's placement index (0 = random placement)."),
  "adoption$placement_weights" = list(
    text = "Per trait: weights of the placement index, a weighted sum of both parents' traits."),

  # ---- ages ------------------------------------------------------------------
  "ages$index_generation$mean" = list(default = "16 (nuclear), 44 (other designs)",
    text = "Mean age at measurement of the index generation (twins and their siblings; the children in the nuclear design). Everyone else's age follows through the parents' ages at a birth."),
  "ages$index_generation$sd" = list(default = "3 (nuclear), 5 (other designs)",
    text = "Its standard deviation."),
  "ages$mother_mean" = list(text = "Mother's mean age at a child's birth."),
  "ages$father_mean" = list(text = "Father's mean age at a child's birth."),
  "ages$sd" = list(text = "Standard deviation of parents' ages at a birth."),
  "ages$marriage_male" = list(text = "Age at which men choose a spouse (matters only with age moderation)."),
  "ages$marriage_female" = list(text = "Age at which women choose a spouse (matters only with age moderation)."),

  # ---- age moderation --------------------------------------------------------------
  "age$reference_age" = list(
    text = "The age at which the values in 'variance' (and 'sex') hold, and at which the PGS, the GWAS and the population files are computed."),
  "age$young_age" = list(
    text = "The age compared with reference_age in correlation_young and variance_ratio_young."),
  "age$half_change_age" = list(
    text = "Age by which half of the change from birth has happened; the change follows u(t) = 1 - exp(-t / tau)."),
  "age$correlation_young$*" = list(
    text = "Qualitative change, for A, S and E: the correlation of the component's effects at young_age with those at reference_age (1 = no change). A rotation: the variance does not change."),
  "age$variance_ratio_young$*" = list(
    text = "Quantitative change, for A_pgs, A_latent, F, S and E: the component's variance at young_age divided by that at reference_age (1 = no change)."),

  # ---- gwas, output, replicates ------------------------------------------------
  "gwas$n_heldout" = list(
    text = "Unrelated people from the target generation (one per sibship, none in or a sibling of a sampled family) in whom a GWAS of every causal variant is run; make_pgs(weights = \"population\") uses its estimates."),
  "output$directory" = list(text = "Output folder. With several replicates, each goes to rep001, rep002, ... inside it."),
  "output$format" = list(text = "Format of the tables: csv, csv.gz (compressed; reading it with data.table needs R.utils) or rds."),
  "output$save_haplotypes" = list(text = "Save the phased genomes needed by make_pgs()."),
  "output$pihat" = list(text = "Extended designs: write pihat.csv (realized IBD sharing of every pair of genetic relatives in a family)."),
  "output$generations_back" = list(text = "Also write the whole population of the index generation and of this many generations before it (generation_0.csv, generation_minus1.csv, ...), linked to the family data by ID."),
  "output$base_population" = list(text = "Also write the founders (base_population.csv)."),
  "output$overwrite" = list(text = "Allow a run to replace the contents of an existing, non-empty output folder."),
  "replicates$number" = list(text = "Independent replicate populations (also set by simulate(nsim = ))."),
  "replicates$cores" = list(text = "Replicates run in parallel on this many cores (Mac and Linux); each needs its own memory.")
)
