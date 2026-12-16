# Specification schema: every allowed key, its type and its default ----------

.leaf <- function(type, default = NULL, ...) {
  structure(list(type = type, default = default, ...), class = "etfd_leaf")
}
.is_leaf <- function(x) inherits(x, "etfd_leaf")

.phen_keywords <- c("phenotypic", "genetic", "social", "environmental", "custom")

.spec_schema <- function() {
  list(
    title = .leaf("string", ""),
    description = .leaf("string", ""),
    traits = .leaf("traitnames", NULL, required = TRUE),
    design = .leaf("choice", "nuclear", choices = c("nuclear", "etfd", "efd", "adoption")),
    design_relatives = .leaf("choice", "core", choices = c("core", "extended")),
    n_families = .leaf("int", NULL, min = 1),   # default: 5000 (nuclear) or 1000 (extended designs)
    seed = .leaf("seed", "random"),
    variance = list(
      A_pgs = .leaf("pertrait", 0, min = 0, max = 1),
      A_latent = .leaf("pertrait", 0, min = 0, max = 1),
      S = .leaf("pertrait", 0, min = 0, max = 1),
      TW = .leaf("pertrait", 0, min = 0, max = 1),
      MZ = .leaf("pertrait", 0, min = 0, max = 1)),
    correlation = list(
      A = .leaf("traitcor", 0),
      E = .leaf("traitcor", 0),
      S = .leaf("traitcor", 0),
      TW = .leaf("traitcor", 0),
      MZ = .leaf("traitcor", 0)),
    mating = list(
      phenotype = .leaf("choice", "phenotypic", choices = .phen_keywords),
      weights = .leaf("weights", NULL),
      r = .leaf("matrix", 0),
      r_scale_by_generation = .leaf("numvec", NULL)),
    vt = list(
      parenting = .leaf("choice", "phenotypic", choices = .phen_keywords),
      weights = .leaf("weights", NULL),
      f = .leaf("matrix", NULL),
      f_paternal = .leaf("matrix", NULL),
      f_maternal = .leaf("matrix", NULL)),
    population = list(
      size = .leaf("int", 20000L, min = 100),
      generations = .leaf("int", 20L, min = 2, max = 500),
      growth = .leaf("num", 1, min = 0.1, max = 5),
      offspring = list(
        distribution = .leaf("choice", "poisson", choices = c("poisson", "fixed")),
        mean = .leaf("num", NULL, min = 0.1, max = 20))),
    genetics = list(
      n_cv_pgs = .leaf("int", 500L, min = 1, max = 1000),
      n_cv_latent = .leaf("int", 500L, min = 0, max = 1000),
      maf_min = .leaf("num", 0.1, min = 0.001, max = 0.5),
      maf_max = .leaf("num", 0.5, min = 0.001, max = 0.5),
      crossover_interference = .leaf("bool", TRUE)),
    stratification = list(
      enabled = .leaf("bool", FALSE),
      proportion_pop1 = .leaf("num", 0.5, min = 0.01, max = 0.99),
      fst = .leaf("num", 0.01, min = 0, max = 0.5),
      env_difference = .leaf("pertrait", 0, min = -10, max = 10),
      cross_mating = .leaf("num", 0, min = 0, max = 1)),
    ages = list(
      index_generation = list(
        mean = .leaf("num", NULL, min = 0, max = 100),  # default: 16 (nuclear) or 44
        sd = .leaf("num", NULL, min = 0, max = 30)),    # default: 3 (nuclear) or 5
      mother_mean = .leaf("num", 28, min = 14, max = 50),
      father_mean = .leaf("num", 30, min = 14, max = 70),
      sd = .leaf("num", 5, min = 0, max = 15)),
    gwas = list(
      n_heldout = .leaf("int", 20000L, min = 100)),
    output = list(
      directory = .leaf("string", "etfd_pgs_output"),
      format = .leaf("choice", "csv", choices = c("csv", "csv.gz", "rds")),
      save_haplotypes = .leaf("bool", TRUE),
      pihat = .leaf("bool", TRUE),
      generations_back = .leaf("int", 0L, min = 0, max = 500),
      base_population = .leaf("bool", FALSE),
      overwrite = .leaf("bool", FALSE)),
    replicates = list(
      number = .leaf("int", 1L, min = 1),
      cores = .leaf("int", 1L, min = 1))
  )
}

# Defaults that depend on the design (the schema default is NULL for these).
.design_defaults <- function(design) {
  ext <- design != "nuclear"
  list(n_families = if (ext) 1000L else 5000L,
       "ages$index_generation$mean" = if (ext) 44 else 16,
       "ages$index_generation$sd" = if (ext) 5 else 3)
}

# All leaf paths of the schema, e.g. "mating$r".
.schema_paths <- function(s = .spec_schema(), prefix = character(0)) {
  out <- character(0)
  for (nm in names(s)) {
    p <- c(prefix, nm)
    if (.is_leaf(s[[nm]])) out <- c(out, paste(p, collapse = "$"))
    else out <- c(out, .schema_paths(s[[nm]], p))
  }
  out
}

.schema_get <- function(path, s = .spec_schema()) {
  for (nm in strsplit(path, "$", fixed = TRUE)[[1]]) {
    if (is.null(s[[nm]])) return(NULL)
    s <- s[[nm]]
  }
  s
}
