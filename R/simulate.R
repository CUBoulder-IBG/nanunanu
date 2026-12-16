# simulate(): run a specification -------------------------------------------

#' Run a simulation
#'
#' @description
#' Runs the simulation described by a settings (YAML) file and writes the
#' results to disk. "Forward-time" means that the population is simulated one
#' generation after another, from a starting population (generation 0) to the
#' last ("target") generation, as in GeneEvolve (Tahmasbi & Keller, 2017).
#' The results are: the sampled families (\code{data.csv}); the true values
#' of the parameters of the SEM-PGS model (a model of parents, children and
#' their polygenic scores; Balbona et al., 2021; Lyu et al., 2026);
#' generation-by-generation summaries; the results of a genome-wide
#' association study (GWAS) run in a separate sample of unrelated people; and
#' the genomes needed by \code{\link{make_pgs}}. See
#' \code{\link{nanunanu-package}} for a glossary of terms and a description
#' of each output file.
#'
#' The file is always checked first with \code{\link{read_spec}}; if there is
#' any problem, every problem is listed (with line numbers) and nothing is run.
#' It is usually worth running \code{\link{preview}} first: it shows, in under
#' a second, what your settings imply (variance components, how they will
#' change over generations, sample size, run time and memory).
#'
#' @details
#' \code{simulate()} is R's standard \code{\link[stats]{simulate}} generic.
#' nanunanu adds methods for a file path and for a checked specification, so
#' \code{simulate()} keeps working as before for fitted models of other
#' packages.
#'
#' \strong{What happens during a run.} Generation 0 is created with the
#' variance components you entered. Then, for each generation, people are
#' paired so that spouses' mating phenotypes (what people sort on when
#' choosing a spouse; see \code{\link{nanunanu-package}}) reach the target
#' correlations,
#' couples have children (who receive one allele from each parent at each
#' causal variant, a family environment shaped by the parents, and a new unique
#' environment), and the children become the next generation. Afterwards,
#' families are sampled from the last ("target") generation, and a separate
#' set of unrelated people (one per family, from families not sampled) is used
#' for a GWAS.
#'
#' \strong{Designs.} \code{design} says who is sampled from the last
#' generations. \code{nuclear}: two parents and their children. The three
#' extended designs sample families built around an "index" sibship in the
#' target generation. Which relatives are sampled is set by
#' \code{design_relatives}: \code{core} (the default; about 15 people per
#' family) samples the index sibship, their parents, their spouses and their
#' children, the relatives used by standard extended twin-family models;
#' \code{extended} (about 45 people per family, and 3 to 4 times the run
#' time and memory) adds the four grandparents, aunts and uncles with their
#' spouses, cousins, and the spouses' parents and siblings.
#' \code{design_relatives} can also be a list of groups to add to the index
#' sibship and its parents: \code{grandparents}, \code{aunts_uncles} (the
#' parents' siblings with their spouses), \code{cousins} (their children),
#' \code{index_spouses}, \code{index_children} and \code{spouse_family}
#' (the spouses' parents and siblings); \code{core} is
#' \code{[index_spouses, index_children]}. For example
#' \code{design: efd} with \code{design_relatives: [aunts_uncles, cousins]}
#' samples the parents' sibships, their spouses and children: avuncular and
#' cousin pairs around a nuclear family. \code{index_sibship: {min, max}}
#' (nuclear and efd designs) sets how many children per family are sampled:
#' families need at least \code{min} children (default 1, or 2 for efd), and
#' at most \code{max} of them (chosen at random) are sampled, so
#' \code{{min: 1, max: 2}} gives trios and quads. Relatives linked only
#' through unsampled people (aunts and cousins without the grandparents)
#' still get their realized pihat: the linking ancestors enter the IBD
#' calculation without being sampled.
#' \itemize{
#'   \item \code{etfd} (extended twin family design; Eaves et al., 1999;
#'   Keller et al., 2009): the index sibship contains a twin pair (half MZ,
#'   half DZ; an MZ co-twin is a copy of the twin's genome, a DZ co-twin a new
#'   full sibling, born at the same time), and the twins' other siblings.
#'   \item \code{efd}: the same family without twins (index sibships of two or
#'   more).
#'   \item \code{adoption}: as \code{efd}, plus one child in each family who
#'   was born to another couple and adopted at birth. The adoptee's family
#'   environment F comes from the adoptive (rearing) parents and the sibling
#'   environment S is shared with the adoptive siblings; the genome comes from
#'   the birth parents, who are sampled too (in \code{core} as well), with
#'   the adoptee's biological siblings. Two settings (section
#'   \code{adoption}) refine this: \code{birth_parent_F}, the proportion of
#'   the adoptee's family environment that comes from the birth parents (for
#'   example prenatal or early influences; default 0), and
#'   \code{selective_placement}, the correlation between the birth couple's
#'   and the adoptive couple's placement index (the sum of both parents'
#'   traits, weighted by \code{placement_weights}; default 0, random
#'   placement). Both are included in the expected covariances.
#' }
#' Every person has a \code{role} (index, father, mother, grandfather,
#' grandmother, aunt_uncle, aunt_uncle_spouse, cousin, index_spouse,
#' spouse_father, spouse_mother, spouse_sibling, index_child, birth_father,
#' birth_mother, biological_sibling) and, where it matters, a \code{side}
#' (paternal or maternal). Families do not overlap and are not related to
#' one another as closely as first cousins: index couples are chosen so that
#' no two families share grandparents, index people never marry into
#' another sampled family, and (with \code{extended}) a relative who would
#' belong to two families appears only in the first (the log says how many
#' relatives this left out, usually about 1\%). The index sibship's children are one
#' generation beyond the target generation; they are produced by an extra
#' round of mating among the target generation. Ages (\code{ages} settings)
#' are assigned from the index generation outwards with no deaths modelled:
#' \code{ages: index_generation: mean} is the mean age of the index
#' generation (the twins and their siblings; the children in the nuclear
#' design). Its default makes the youngest generation in the data average
#' about 16: 16 (SD 3) in the nuclear design and 44 (SD 5) in the extended
#' designs, whose index children are then about 16 and the parents about 73.
#' Index children, cousins and spouses' siblings whose age comes out negative
#' were not yet born and are left out.
#'
#' Extended designs also write \code{pihat.csv}: for each pair of genetic
#' relatives in a family, the proportion of the genome shared identical by
#' descent (IBD0, IBD1, \code{pihat_D} = IBD2, and pihat), from crossovers
#' simulated on the sex-specific deCODE genetic map (Halldorsson et al.,
#' 2019) with crossover interference (Housworth & Stahl, 2003; parameters of
#' Campbell et al., 2015). Every design writes \code{relatives_cov.csv}: the
#' expected covariance between each kind of relative (see
#' \code{\link{expected_relatives}}) beside the covariance realized in the
#' sample, with the same rows for every design. Use \code{\link{to_wide}}
#' for a one-row-per-family table, as most twin-family software needs; its
#' columns are also the same for every design.
#'
#' \strong{Sex differences.} The \code{sex} section adds a mean difference
#' between males and females, different variances of any component in each
#' sex (scalar differences), and partly different latent genetic effects or
#' sibling and twin environments in the two sexes (qualitative differences);
#' \code{vt: daughters} gives different vertical-transmission paths to
#' daughters. Expected values include all of them; see "Sex differences" in
#' \code{\link{nanunanu-package}}.
#'
#' \strong{Age moderation.} The \code{age} section lets components change
#' with age, in size (\code{variance_ratio_young}) or in which genes and
#' environments act (\code{correlation_young}); the family data then hold
#' each person's traits at their age, and spouses are matched on their traits
#' at marriage. See "Age moderation" in \code{\link{nanunanu-package}}.
#'
#' \strong{Whole generations.} \code{output: generations_back: k} writes
#' the whole population of the index generation and of the k generations
#' before it (\code{generation_0.csv}, \code{generation_minus1.csv}, ...),
#' and \code{output: base_population: true} the founders. IDs are unique
#' within a run, so these files can be merged with the family data and with
#' one another to build pedigrees of any depth.
#'
#' \strong{Population size and enlargement.} The target generation must supply
#' both the sampled families and the held-out GWAS sample. If
#' \code{population: size} is too small for that, the last three generations
#' before the target are automatically enlarged. This does not change any
#' expected variance or covariance: people related only through the enlarged
#' sibships are third cousins. The log file and \code{preview()} explain when
#' this happens. The held-out GWAS sample has one person per sibship, none of
#' them in a sampled family or a sibling of anyone in one (more distant
#' relatives of family members can be included, as in a real GWAS of the
#' same population).
#'
#' \strong{Reproducibility.} The seed actually used is printed and stored in
#' \code{resolved_spec.yml} (together with every setting, defaults included),
#' so \code{simulate("out/resolved_spec.yml")} reproduces a run exactly (with
#' a different output directory or \code{overwrite: true}).
#'
#' \strong{Replicates.} With \code{replicates: number} greater than 1 (or
#' \code{nsim}), each replicate is an independent population, written to
#' \code{rep001}, \code{rep002}, ... inside the output directory. On Mac and
#' Linux, replicates run in parallel when \code{replicates: cores} is greater
#' than 1.
#'
#' \strong{Safety.} If the output directory already exists and is not empty,
#' nothing is run unless you allow it, with \code{overwrite = TRUE} or
#' \code{output: overwrite: true} in the file.
#'
#' @param object The path of a YAML settings file, or a specification already
#'   checked by \code{\link{read_spec}}.
#' @param nsim Optional number of replicates; overrides \code{replicates:
#'   number} in the file.
#' @param seed Optional whole-number seed; overrides \code{seed} in the file.
#' @param override Optional named list replacing settings in the file, nested
#'   like the file, for example \code{list(mating = list(r = 0.3), n_families
#'   = 2000)}. Useful for running the same file with several values.
#' @param quiet \code{TRUE} to suppress progress messages.
#' @param directory Optional output directory; overrides \code{output:
#'   directory} in the file.
#' @param overwrite Optional \code{TRUE}/\code{FALSE}; overrides \code{output:
#'   overwrite} in the file. \code{TRUE} lets a run replace the contents of an
#'   existing, non-empty output directory.
#' @param ... Not used. Any other argument is an error, so that a misspelled
#'   argument is not silently ignored.
#' @return Invisibly, an object of class \code{nanunanu_sim}: the output
#'   directory, the seed used, the checked specification, run times, and for
#'   each replicate its directory, file paths and the SEM-PGS parameter table.
#'   Pass it to \code{\link{make_pgs}}. If you restart R, recreate it with
#'   \code{\link{load_sim}}.
#' @references
#' Balbona, J. V., Kim, Y., & Keller, M. C. (2021). Estimation of parental effects using polygenic scores. \emph{Behavior Genetics}, 51, 264-278. \doi{10.1007/s10519-020-10032-w}
#'
#' Lyu, X., Balbona, J., Chen, T., & Keller, M. C. (2026). The multivariate SEM-PGS model: using polygenic scores to investigate cross-trait genetic nurture and assortative mating. \emph{eLife}, 15, RP109470 (reviewed preprint). \doi{10.7554/eLife.109470.1}
#'
#' Campbell, C. L., Furlotte, N. A., Eriksson, N., Hinds, D., & Auton, A. (2015). Escape from crossover interference increases with maternal age. \emph{Nature Communications}, 6, 6260. \doi{10.1038/ncomms7260}
#'
#' Eaves, L. J., Heath, A. C., Martin, N. G., Maes, H. H., Neale, M. C., Kendler, K. S., Kirk, K. M., & Corey, L. A. (1999). Comparing the biological and cultural inheritance of personality and social attitudes in the Virginia 30,000 study of twins and their relatives. \emph{Twin Research}, 2, 62-80. \doi{10.1375/twin.2.2.62}
#'
#' Halldorsson, B. V., Palsson, G., Stefansson, O. A., et al. (2019). Characterizing mutagenic effects of recombination through a sequence-level genetic map. \emph{Science}, 363, eaau1043. \doi{10.1126/science.aau1043}
#'
#' Housworth, E. A., & Stahl, F. W. (2003). Crossover interference in humans. \emph{American Journal of Human Genetics}, 73, 188-197. \doi{10.1086/376610}
#'
#' Keller, M. C., Medland, S. E., Duncan, L. E., Hatemi, P. K., Neale, M. C., Maes, H. H. M., & Eaves, L. J. (2009). Modeling extended twin family data I: description of the Cascade model. \emph{Twin Research and Human Genetics}, 12, 8-18. \doi{10.1375/twin.12.1.8}
#'
#' Tahmasbi, R., & Keller, M. C. (2017). GeneEvolve: a fast and memory efficient forward-time simulator of realistic whole-genome sequence and SNP data. \emph{Bioinformatics}, 33, 294-296. \doi{10.1093/bioinformatics/btw606}
#' @seealso \code{\link{preview}}, \code{\link{make_pgs}}, \code{\link{to_wide}},
#'   \code{\link{expected_relatives}},
#'   \code{\link{write_template}}, \code{\link{nanunanu-package}} (output files
#'   and glossary).
#' @examples
#' \dontrun{
#' write_template("my_sim.yml")
#' sim <- simulate("my_sim.yml")
#' d <- data.table::fread(file.path(sim$directory, "data.csv"))
#' # same settings, stronger assortative mating, 20 replicates on 4 cores:
#' sims <- simulate("my_sim.yml", nsim = 20,
#'                  override = list(mating = list(r = 0.4),
#'                                  replicates = list(cores = 4),
#'                                  output = list(directory = "out_r04")))
#' }
#' @name simulate
#' @export
simulate.character <- function(object, nsim = NULL, seed = NULL, override = NULL, quiet = FALSE,
                              directory = NULL, overwrite = NULL, ...) {
  .check_dots(...)
  .simulate_impl(object, nsim, seed, override, quiet, directory, overwrite)
}

#' @rdname simulate
#' @export
simulate.nanunanu_spec <- function(object, nsim = NULL, seed = NULL, override = NULL, quiet = FALSE,
                              directory = NULL, overwrite = NULL, ...) {
  .check_dots(...)
  .simulate_impl(object, nsim, seed, override, quiet, directory, overwrite)
}

# simulate() is a generic with '...', so a misspelled or unknown argument would
# otherwise be ignored without a word.
.check_dots <- function(...) {
  d <- list(...)
  if (length(d)) {
    nm <- names(d); nm[is.na(nm) | nm == ""] <- "(unnamed)"
    stop("Unknown argument(s) to simulate(): ", paste(nm, collapse = ", "),
         ". Its arguments are object, nsim, seed, override, quiet, directory and overwrite; ",
         "other settings go in the YAML file or in 'override'.", call. = FALSE)
  }
}

.simulate_impl <- function(object, nsim, seed, override, quiet, directory = NULL, overwrite = NULL) {
  ov <- override %||% list()
  if (!is.null(nsim)) ov$replicates$number <- as.integer(nsim)
  if (!is.null(seed)) ov$seed <- seed
  if (!is.null(directory)) ov$output$directory <- directory
  if (!is.null(overwrite)) ov$output$overwrite <- isTRUE(overwrite)
  if (length(ov) == 0) ov <- NULL
  spec <- read_spec(object, ov)
  model <- attr(spec, "model")
  pv <- preview(spec, print = FALSE)

  outdir <- spec$output$directory
  if (dir.exists(outdir) && length(list.files(outdir)) > 0 && !spec$output$overwrite)
    stop(sprintf("Output directory '%s' already exists and is not empty; nothing was run. Choose another directory, or allow overwriting: simulate(..., overwrite = TRUE) or 'output: overwrite: true' in the file.", outdir), call. = FALSE)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  seed_used <- if (identical(spec$seed, "random")) sample.int(.Machine$integer.max, 1) else spec$seed
  set.seed(seed_used)
  nrep <- spec$replicates$number
  rep_seeds <- sample.int(.Machine$integer.max, nrep)

  w <- attr(spec, "warnings")
  .cat("nanunanu ", .pkg_version(), ": ", if (nzchar(spec$title)) spec$title else attr(spec, "file"), "\n", quiet = quiet)
  if (length(w)) .cat(paste0("  WARNING ", w, "\n"), quiet = quiet)
  .cat(sprintf("  %d replicate%s, seed %d, estimated %s per replicate\n", nrep, if (nrep > 1) "s" else "",
               seed_used, .fmt_time(pv$time$seconds_per_rep)), quiet = quiet)

  write_resolved_spec(spec, file.path(outdir, "resolved_spec.yml"),
                      extra = list(seed_used = seed_used, replicate_seeds = rep_seeds,
                                   package_version = .pkg_version()))
  dirs <- if (nrep == 1) outdir else file.path(outdir, sprintf("rep%03d", seq_len(nrep)))
  run <- function(r) .run_one(spec, model, pv$traj, dirs[r], rep_seeds[r], quiet = quiet || nrep > 1)
  cores <- min(spec$replicates$cores, nrep)
  t0 <- Sys.time()
  if (cores > 1 && .Platform$OS.type == "unix") {
    reps <- parallel::mclapply(seq_len(nrep), run, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    reps <- lapply(seq_len(nrep), function(r) {
      if (nrep > 1) .cat(sprintf("  replicate %d of %d\n", r, nrep), quiet = quiet)
      run(r)
    })
  }
  errs <- vapply(reps, function(z) inherits(z, "try-error") || inherits(z, "error"), logical(1))
  if (any(errs)) stop("Replicate(s) ", paste(which(errs), collapse = ", "), " failed: ",
                      as.character(reps[[which(errs)[1]]]), call. = FALSE)
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  .cat(sprintf("Done in %s. Output: %s\n", .fmt_time(el), normalizePath(outdir)), quiet = quiet)
  sim <- structure(list(directory = normalizePath(outdir), replicates = reps, seed = seed_used,
                        spec = spec, elapsed = el), class = "nanunanu_sim")
  invisible(sim)
}

# One replicate ---------------------------------------------------------------
.run_one <- function(spec, model, traj, dir, seed, quiet = FALSE) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  set.seed(seed)
  op <- options(nanunanu.crossover_interference = isTRUE(spec$genetics$crossover_interference))
  on.exit(options(op), add = TRUE)
  t0 <- Sys.time()
  plan <- model$plan; G <- model$G
  logf <- file.path(dir, "log.txt")
  logl <- c(sprintf("nanunanu %s replicate run, seed %d, started %s", .pkg_version(), seed, format(t0)))
  logl <- c(logl, .enlarge_note(spec, plan))
  ctx <- new.env(); ctx$next_id <- 0
  ctx$kseed <- as.numeric(sample.int(.Machine$integer.max, 1))  # key for map-based meiosis
  eff <- .make_effects(spec, model)
  gen <- .make_gen0(spec, model, eff, ctx, plan$sizes[1])
  # binary traits: liability thresholds giving the requested prevalence in the
  # index generation (expected liability SD of that generation; mean 0)
  model$threshold <- .binary_thresholds(spec, model, gen)
  # spouse correlation targets for the matings of generations 0..G (fixed in
  # advance from the expected trajectory when mating: hold: mu)
  model$Rseq <- .mating_targets(model)
  # whole-generation files (output: base_population, generations_back)
  gb <- spec$output$generations_back; fmt <- spec$output$format
  pgs_cfac <- sqrt(diag(.score_cov_base(eff$obs$alpha, eff$obs$freq, eff$w)))
  wgen <- function(gen, rel, couples, name) .write_generation(gen, rel, couples, model, eff, pgs_cfac, file.path(dir, name), fmt)
  gen_files <- character(0)
  if (isTRUE(spec$output$base_population)) gen_files <- c(gen_files, wgen(gen, -G, NULL, "base_population"))
  summ <- list(.gen_summary(gen, 0, model, eff))
  ggp <- NULL; gp <- NULL; par <- NULL; last_counts <- NULL; last_couples <- NULL; prev_couples <- NULL
  cm <- if (model$strat) spec$stratification$cross_mating else 0
  keep_ggp <- spec$design %in% .ext_designs && "grandparents" %in% .rel_groups(spec$design_relatives)
  for (g in seq_len(G)) {
    Rt <- model$Rseq[[g]]
    mt <- .mate(gen, model, Rt, cm)
    summ[[length(summ) + 1]] <- .mating_summary(gen, mt, g - 1, Rt)
    if (gb > 0 && G - (g - 1) <= gb)
      gen_files <- c(gen_files, wgen(gen, (g - 1) - G, mt$couples, sprintf("generation_minus%d", G - (g - 1))))
    rp <- .reproduce(gen, mt$couples, model, eff, plan$sizes[g + 1], ctx,
                     kseed = if (g >= G - 1) ctx$kseed else NULL)
    logl <- c(logl, sprintf("generation %d: N = %d, couples = %d, unmated = %d, max mating deviation = %.5f, related couples = %d",
                            g - 1, gen$n, mt$stats["n_couples"], mt$stats["n_unmated"],
                            mt$stats["max_dev"], mt$stats["related_remaining"]))
    if (!quiet) .cat(sprintf("\r  generation %d of %d", g, G))
    # keep the generations the design samples from (great-grandparents only
    # for extended pedigrees, whose grandparents need their parents' haplotypes)
    ggp <- if (keep_ggp) gp else NULL; gp <- par; par <- gen; gen <- rp$child
    .memtrace(sprintf("generation %d", g))
    prev_couples <- last_couples
    last_counts <- rp$counts; last_couples <- mt$couples
    summ[[length(summ) + 1]] <- .gen_summary(gen, g, model, eff)
  }
  if (!quiet) .cat("\n")
  tgt <- gen
  .memtrace("after generations")

  pihat <- NULL; relatives <- NULL
  if (spec$design %in% .ext_designs) {
    ex <- .run_extended(spec, model, eff, ctx, list(ggp = ggp, gp = gp, par = par, tgt = tgt),
                        last_couples, last_counts, prev_couples, logl)
    data <- ex$data; gw <- ex$gw; hb <- ex$hb; pihat <- ex$pihat; logl <- ex$logl; relatives <- ex$relatives
    if (gb > 0) gen_files <- c(gen_files, wgen(ex$tgt, 0L, ex$matesG, "generation_0"))
    ex <- NULL
  } else {
    # sample families and the held-out GWAS sample --------------------------
    smp <- .sample_nuclear(spec, par, tgt, last_couples, last_counts)
    if (smp$heldout_short > 0)
      logl <- c(logl, sprintf("WARNING: only %d held-out GWAS individuals were available (requested %d)",
                              length(smp$heldout_rows), spec$gwas$n_heldout))
    data <- .family_table(spec, model, par, tgt, smp)
    data$age <- .assign_ages(as.data.frame(data), spec$ages)
    data <- data.table::as.data.table(.apply_ages(data, model))   # traits at each person's age
    data.table::setcolorder(data, c(names(data)[seq_len(match("generation", names(data)))], "age"))
    gw <- .gwas(tgt, smp$heldout_rows, model, eff)
    hb <- .hap_bundle(gp, par, tgt, smp, eff, model)
    hb$trio_ages <- .trio_ages(data)
    data <- .add_binary(data, model)
    relatives <- .relatives_table(model, data, spec$adoption)
    if (gb > 0) gen_files <- c(gen_files, wgen(tgt, 0L, NULL, "generation_0"))
  }
  if (!is.null(model$threshold)) logl <- c(logl, .binary_log(model, tgt, data))

  .memtrace("after sampling")
  # the specified PGS and its true SEM-PGS parameters --------------------------
  pg <- .build_pgs(hb, data, gw, "specified", label = "")
  ord <- seq_len(nrow(data))
  data <- cbind(data, pg$scores[match(data$ID, pg$scores$ID), -1])
  truth <- pg$truth

  .memtrace("after PGS")
  # write -------------------------------------------------------------------
  fmt <- spec$output$format
  files <- list()
  files$data <- .write_table(data, file.path(dir, "data"), fmt)
  gs <- do.call(rbind, summ)
  files$generation_summary <- .write_table(gs, file.path(dir, "generation_summary"), "csv")
  files$truth <- .write_table(truth, file.path(dir, "pgs_truth"), "csv")
  files$gwas <- .write_table(gw, file.path(dir, "gwas_sumstats"), "csv")
  if (!is.null(pihat)) files$pihat <- .write_table(pihat, file.path(dir, "pihat"), "csv")
  if (!is.null(relatives)) files$relatives <- .write_table(relatives, file.path(dir, "relatives_cov"), "csv")
  if (length(gen_files)) files$generations <- gen_files
  files$effects <- .write_table(.effects_table(eff, model), file.path(dir, "cv_effects"), "csv")
  if (spec$output$save_haplotypes) {
    files$haplotypes <- file.path(dir, "haplotypes.rds")
    saveRDS(hb, files$haplotypes, compress = FALSE)   # bit-packed alleles do not compress
  }
  .memtrace("after writing")
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  logl <- c(logl, sprintf("finished in %.1f seconds", el))
  writeLines(logl, logf); files$log <- logf
  list(directory = normalizePath(dir), files = files, seed = seed, elapsed = el,
       n_people = nrow(data), truth = truth, diagnostics = pg$info$diagnostics)
}

# One whole generation of the population, written to a file: IDs (unique in
# the run, so these files link to data.csv and to each other through ID,
# Father_ID, Mother_ID and Spouse_ID), sex, phenotypes, all components, mating
# and parenting phenotypes, and the specified PGS with its two haplotypic
# parts (the parents' non-transmitted parts follow by merging with the
# parents' rows: e.g. PGS_NTp = father's dPGS - PGS_Tp).
.write_generation <- function(gen, rel, couples, model, eff, cfac, path_noext, fmt) {
  sp <- integer(gen$n)
  if (!is.null(couples) && nrow(couples)) { sp[couples$m] <- gen$id[couples$f]; sp[couples$f] <- gen$id[couples$m] }
  d <- data.table::data.table(ID = gen$id, Father_ID = gen$father, Mother_ID = gen$mother, Spouse_ID = sp,
                              generation = rel, male = gen$male)
  if (model$strat) { d$pop <- gen$pop; d$ancestry_pop1 <- gen$anc }
  hc <- eff$obs$center / 2      # base-population mean of a haplotype's score
  Sp <- sweep(sweep(score_haps_cpp(gen$Hop, eff$obs$alpha), 2, hc), 2, cfac, "/")
  Sm <- sweep(sweep(score_haps_cpp(gen$Hom, eff$obs$alpha), 2, hc), 2, cfac, "/")
  tr <- model$traits
  pg <- cbind(Sp + Sm, Sp, Sm)
  colnames(pg) <- c(paste0("dPGS_", tr), paste0("PGS_Tp_", tr), paste0("PGS_Tm_", tr))
  d <- cbind(d, gen$Y, gen$comp, gen$MP, gen$PP, pg)
  d <- .add_binary(d, model)
  .write_table(d, path_noext, fmt)
}

.mating_targets <- function(model) {
  G <- model$G
  if (!identical(model$hold, "mu")) {
    rs <- model$rscale
    return(lapply(0:G, function(t) model$R * rs[min(t + 1, length(rs))]))
  }
  traj <- .expected_trajectory(model, generations = G + 1)
  lapply(traj$steps, function(s) s$Rt)
}

# Binary traits ---------------------------------------------------------------
# Each binary trait is the liability Y above a threshold. The threshold is
# fixed in advance from the expected variance of Y in the index generation,
# (the mean liability is 0: genetic values are centred at base allele
# frequencies, and environments, including the population environment P with
# stratification, have mean 0) so that the expected prevalence there is the one requested; the same
# threshold applies to every generation (whose prevalence may differ if the
# variance changes over generations).
.binary_thresholds <- function(spec, model, gen0) {
  K <- unlist(spec$binary$prevalence); K <- rep_len(K, model$k)
  if (!any(K > 0)) return(NULL)
  traj <- attr(spec, "trajectory") %||% .expected_trajectory(model)
  Sig <- traj$sigs[[length(traj$sigs)]]
  vy <- .vy(traj$st, Sig)
  # genetic values are centred and environments have mean 0; the sex main
  # effect puts the male mean at +d/2 and the female mean at -d/2. The
  # threshold gives the requested prevalence over both sexes together.
  d <- model$sexmean %||% rep(0, model$k)
  t <- vapply(seq_len(model$k), function(j) {
    if (K[j] <= 0) return(NA_real_)
    sm <- sqrt(vy$m[j, j]); sf <- sqrt(vy$f[j, j])
    if (d[j] == 0 && abs(sm - sf) < 1e-12) return(sm * stats::qnorm(1 - K[j]))
    g <- function(x) 0.5 * stats::pnorm((x - d[j] / 2) / sm, lower.tail = FALSE) +
      0.5 * stats::pnorm((x + d[j] / 2) / sf, lower.tail = FALSE) - K[j]
    stats::uniroot(g, c(-20, 20), tol = 1e-10)$root
  }, numeric(1))
  stats::setNames(t, model$traits)
}

# Add B_<trait> (0/1) after Y_<trait> for binary traits.
.add_binary <- function(d, model) {
  th <- model$threshold
  if (is.null(th)) return(d)
  d <- data.table::as.data.table(d)
  for (tr in names(th)[!is.na(th)]) {
    y <- paste0("Y_", tr); b <- paste0("B_", tr)
    if (!y %in% names(d)) next
    d[, (b) := as.integer(get(y) > th[[tr]])]
    data.table::setcolorder(d, append(setdiff(names(d), b), b, after = match(y, setdiff(names(d), b))))
  }
  d
}

.binary_log <- function(model, tgt, data) {
  th <- model$threshold; out <- character(0)
  for (j in which(!is.na(th))) {
    tr <- model$traits[j]
    out <- c(out, sprintf("binary trait %s: threshold %.4f on the liability; prevalence %.4f in the index generation (population), %.4f in the sampled data",
                          tr, th[[j]], mean(tgt$Y[, j] > th[[j]]), mean(data[[paste0("B_", tr)]], na.rm = TRUE)))
    if (isTRUE(model$sexfx))
      out <- c(out, sprintf("  prevalence of %s in the index generation: males %.4f, females %.4f",
                            tr, mean(tgt$Y[tgt$male == 1, j] > th[[j]]), mean(tgt$Y[tgt$male == 0, j] > th[[j]])))
  }
  out
}

# Nuclear-family sample (stage 1 design) --------------------------------------
.sample_nuclear <- function(spec, par, tgt, couples, counts) {
  smin <- spec$index_sibship$min %||% 1L; smax <- spec$index_sibship$max
  has <- which(counts >= smin)
  nf <- spec$n_families; nh <- spec$gwas$n_heldout
  if (length(has) < nf)
    stop(sprintf("only %d couples had at least %d child%s in the last generation; %d families were requested",
                 length(has), smin, if (smin > 1) "ren" else "", nf), call. = FALSE)
  fam <- if (length(has) == nf) has else sample(has, nf)
  rest <- setdiff(has, fam)
  ho <- if (length(rest) <= nh) rest else sample(rest, nh)
  first <- cumsum(c(1, counts))[-(length(counts) + 1)]
  child_rows <- lapply(fam, function(cpl) {
    r <- first[cpl] + seq_len(counts[cpl]) - 1
    # index_sibship: max: a random subset of the couple's children
    if (!is.null(smax) && length(r) > smax) r <- r[sort(sample.int(length(r), smax))]
    r
  })
  ho_rows <- vapply(ho, function(cpl) first[cpl] + sample.int(counts[cpl], 1) - 1, numeric(1))
  list(fam_couples = couples[fam, , drop = FALSE], child_rows = child_rows,
       heldout_rows = as.integer(ho_rows), heldout_short = max(0, nh - length(ho)))
}

.family_table <- function(spec, model, par, tgt, smp) {
  nf <- nrow(smp$fam_couples)
  G <- model$G
  pr <- c(rbind(smp$fam_couples$m, smp$fam_couples$f))
  cr <- unlist(smp$child_rows)
  nkid <- lengths(smp$child_rows)
  row_tab <- function(gen, rows, role, famid, generation, spouse) {
    d <- data.frame(Famid = famid, ID = gen$id[rows], Father_ID = gen$father[rows],
                    Mother_ID = gen$mother[rows], Spouse_ID = spouse, role = role,
                    generation = generation, male = gen$male[rows])
    if (model$strat) { d$pop <- gen$pop[rows]; d$ancestry_pop1 <- gen$anc[rows] }
    x <- cbind(d, gen$Y[rows, , drop = FALSE], gen$comp[rows, , drop = FALSE],
               gen$MP[rows, , drop = FALSE], gen$PP[rows, , drop = FALSE])
    a2 <- .a2_cols(gen, rows, model)
    if (is.null(a2)) x else cbind(x, a2)
  }
  spouse_p <- c(rbind(par$id[smp$fam_couples$f], par$id[smp$fam_couples$m]))
  dp <- row_tab(par, pr, rep(c("father", "mother"), nf), rep(seq_len(nf), each = 2), -1L, spouse_p)
  dc <- row_tab(tgt, cr, "index", rep(seq_len(nf), nkid), 0L, 0)
  d <- rbind(dp, dc)
  d <- d[order(d$Famid, match(d$role, c("father", "mother", "index"))), ]
  rownames(d) <- NULL
  # note: parents' Father_ID/Mother_ID refer to grandparents, who are not rows
  # in this design but whose haplotypes are saved for make_pgs()
  data.table::as.data.table(d)
}

# Held-out GWAS -------------------------------------------------------------
.gwas <- function(tgt, rows, model, eff) {
  M <- eff$obs$M; n <- length(rows)
  Y <- tgt$Y[rows, , drop = FALSE]
  # binary traits: the GWAS is of the 0/1 outcome (linear regression), as in a
  # population GWAS of a disease
  if (!is.null(model$threshold)) for (j in which(!is.na(model$threshold))) Y[, j] <- as.numeric(Y[, j] > model$threshold[[j]])
  Z1 <- cbind(1, tgt$male[rows])
  Z2 <- if (model$strat) cbind(Z1, tgt$anc[rows]) else NULL
  resid <- function(A, Z) A - Z %*% solve(crossprod(Z), crossprod(Z, A))
  out <- list()
  chunks <- split(seq_len(M), ceiling(seq_len(M) / 200))
  for (adj in c(FALSE, TRUE)) {
    if (adj && is.null(Z2)) next
    Z <- if (adj) Z2 else Z1
    Yr <- resid(Y, Z)
    res <- lapply(chunks, function(cols) {
      X <- dosage_cpp(tgt$Hop, tgt$Hom, rows, as.integer(cols))
      fr <- colMeans(X) / 2
      Xr <- resid(X, Z)
      sxx <- colSums(Xr^2)
      do.call(rbind, lapply(seq_len(model$k), function(j) {
        b <- colSums(Xr * Yr[, j]) / sxx
        rv <- (sum(Yr[, j]^2) - b^2 * sxx) / (n - 1 - ncol(Z))
        data.frame(cv = cols, trait = model$traits[j], freq = fr, beta = b, se = sqrt(rv / sxx))
      }))
    })
    r <- do.call(rbind, res)
    if (adj) { names(r)[names(r) == "beta"] <- "beta_adj"; names(r)[names(r) == "se"] <- "se_adj"; r$freq <- NULL }
    out[[length(out) + 1]] <- r
  }
  g <- out[[1]]
  if (length(out) == 2) g <- merge(g, out[[2]], by = c("cv", "trait"), sort = FALSE)
  g$n <- n
  g[order(g$trait, g$cv), ]
}



.effects_table <- function(eff, model) {
  mk <- function(set, nm) {
    if (set$M == 0) return(NULL)
    d <- data.frame(cv = seq_len(set$M), set = nm, maf_base = set$maf)
    if (ncol(set$freq) == 2) { d$freq_pop1 <- set$freq[, 1]; d$freq_pop2 <- set$freq[, 2] }
    al <- set$alpha; colnames(al) <- paste0("alpha_", model$traits)
    cbind(d, al)
  }
  rbind(mk(eff$obs, "pgs"), mk(eff$lat, "latent"))
}

# Everything make_pgs() needs: observed- and latent-CV haplotypes for the
# sample, their parents and the sampled parents' parents; base frequencies;
# true effects; the model (for expected values of PGS-specific parameters).
.hap_bundle <- function(gp, par, tgt, smp, eff, model) {
  pr <- sort(unique(c(smp$fam_couples$m, smp$fam_couples$f)))
  cr <- sort(unlist(smp$child_rows))
  gpr <- sort(unique(c(par$father_row[pr], par$mother_row[pr])))
  people <- .hap_people(list(gp, par, tgt), list(gpr, pr, cr), eff)
  .bundle(people, calib_ids = tgt$id[cr], calib_Y = tgt$Y[cr, , drop = FALSE],
          score_ids = c(par$id[pr], tgt$id[cr]), eff, model)
}

# Haplotypes of selected rows of several generations, stacked.
.hap_people <- function(gens, rows, eff) {
  hasL <- eff$lat$M > 0
  keep <- which(!vapply(gens, is.null, logical(1)))
  take <- function(f, cols = TRUE) {
    m <- lapply(keep, function(i) { g <- gens[[i]]; r <- rows[[i]]; if (is.null(g[[f]])) NULL else
      if (is.matrix(g[[f]])) g[[f]][r, , drop = FALSE] else g[[f]][r] })
    if (is.matrix(m[[1]])) do.call(rbind, m) else unlist(m)
  }
  list(id = take("id"), father = take("father"), mother = take("mother"),
       Hp = take("Hop"), Hm = take("Hom"), Lp = if (hasL) take("Hlp"), Lm = if (hasL) take("Hlm"))
}

# Everything make_pgs() needs: haplotypes at all causal variants of the people
# whose PGS are reported and of their parents; the IDs and phenotypes of the
# index generation (for r2 calibration); base frequencies; true effects; the
# model (for expected values of PGS-specific parameters).
.bundle <- function(people, calib_ids, calib_Y, score_ids, eff, model) {
  hasL <- eff$lat$M > 0
  dup <- duplicated(people$id)
  if (any(dup)) people <- lapply(people, function(x) if (is.null(x)) NULL else if (is.matrix(x)) x[!dup, , drop = FALSE] else x[!dup])
  list(people = people, calib_ids = calib_ids, calib_Y = calib_Y, score_ids = score_ids,
       freq = eff$obs$freq, w = eff$w, alpha = eff$obs$alpha, traits = model$traits,
       freq_l = if (hasL) eff$lat$freq, alpha_l = if (hasL) eff$lat$alpha,
       alpha_l2 = if (hasL) eff$lat$alpha2,
       alpha_a = eff$obs$alpha_a, alpha_la = if (hasL) eff$lat$alpha_a, alpha_l2a = if (hasL) eff$lat$alpha2_a,
       pos = eff$obs$pos, pos_l = if (hasL) eff$lat$pos,
       # sex-averaged paths (equal to the specified paths without sex differences)
       delta = model$gavg$delta, a = model$gavg$a, a2 = model$gavg$a2, model = model, strat = model$strat,
       packed = TRUE)   # haplotypes bit-packed (see src/core.cpp)
}

# Explains, in the log, why the last generations are larger than 'population: size'.
.enlarge_note <- function(spec, plan) {
  if (!isTRUE(plan$expanded)) return(character(0))
  G <- plan$G
  nominal <- round(plan$N * plan$growth^(0:G))
  big <- which(plan$sizes > nominal) - 1          # generation numbers
  big <- big[big < G]
  if (!length(big)) return(character(0))
  prev <- min(big) - 1
  kids <- 2 * plan$sizes[min(big) + 1] / plan$sizes[prev + 1]
  c(sprintf("NOTE: generation%s %s %s enlarged from %s to %s people so that the target generation (%d) can supply %s sampled families plus %s unrelated held-out GWAS individuals (one per sibship).",
            if (length(big) > 1) "s" else "",
            if (length(big) > 1) paste(paste(big[-length(big)], collapse = ", "), "and", big[length(big)]) else big, if (length(big) > 1) "were" else "was",
            format(nominal[min(big) + 1], big.mark = ","), format(plan$sizes[min(big) + 1], big.mark = ","), G,
            format(spec$n_families, big.mark = ","), format(spec$gwas$n_heldout, big.mark = ",")),
    sprintf("      Couples in generation %d therefore had about %.1f children each. Those sibships are not in the sample, and people related through them are third cousins. Enlarging does not change expected variances or covariances.",
            prev, kids),
    "      To avoid it, raise 'population: size' or lower 'n_families' or 'gwas: n_heldout'.")
}
