# nanunanu: <ins>na</ins>ture and <ins>nu</ins>rture, generation after generation

**nanunanu** (*NAH-noo-NAH-noo*)

1. *interjection.* Traditional Orkan greeting, typically accompanied by a
   distinctive hand gesture of four fingers separated into two pairs, forming
   a V. (From the television series *Mork & Mindy*, 1978–1982.)
2. *noun.* An R package for forward-time simulation of family and
   polygenic-score data: **na**ture and **nu**rture in one generation give rise
   to **na**ture and **nu**rture in the next.


<img width="350" height="296" alt="nanu-nanu png" src="https://github.com/user-attachments/assets/3d1dcedc-280b-4524-b6cf-113f49a7ae84" />


nanunanu simulates family data with polygenic scores, under multivariate
assortative mating (AM), vertical transmission (VT) and optional population
stratification, with the exact expected value of every relative covariance and
SEM-PGS parameter. It succeeds two tools of the Keller lab: GeneEvolve, a
forward-time simulator of genomes in extended families (Tahmasbi & Keller,
2017), and the multivariate SEM-PGS simulations (a PGS part and a latent part of
the genetic value; transmitted and non-transmitted haplotypic PGS).

**Status (version 0.5.0: all four build stages are complete, with a user guide).**
- **Stage 1:** the core engine, `preview()`, the held-out GWAS and `make_pgs()`.
- **Stage 2:** the sampling designs, which are nuclear families, extended twin
  families (ETFD), extended families without twins (EFD) and adoption
  families. Which relatives are sampled is set by `design_relatives`: `core`,
  `extended`, or a list of groups. The stage also added sibling, twin and MZ
  environments, ages, IBD and pihat from crossovers with interference on a real
  genetic map, expected and realized covariances between all kinds of
  relatives, and whole-generation output files.
- **Stage 3:** binary traits, constant-mu assortative mating, birth-parent
  family environment and selective placement for adoptions, dominance and
  additive-by-additive epistasis, sex differences (means, scalar and
  qualitative) and age moderation.
- **Stage 4:** 22 ready-made settings files (`list_presets()`,
  `use_preset()`), helpers for analysis (`build_pedigree()`, `add_pgs()`,
  `add_pihat()`, `check_sim()`), plots (`plot(sim, type = ...)`,
  `preview(..., plot = TRUE)`), and trio/quad sampling
  (`index_sibship: {min: 1, max: 2}`).

Runs of 100,000 extended twin families (core relatives, 500 + 500 causal
variants) need about 8 GB of memory (see `?nanunanu`, section "Computational
efficiency"). See `DESIGN.md`.

## Install

nanunanu contains C++ code, so installing it needs a compiler: on a Mac the
command-line tools (`xcode-select --install` in the Terminal), on Windows
Rtools. From GitHub, with the user guide:

```r
install.packages(c("remotes", "knitr", "rmarkdown"))   # once
remotes::install_github("CUBoulder-IBG/nanunanu", build_vignettes = TRUE)
```

or from a copy of the package folder:

```r
install.packages(c("Rcpp", "yaml", "data.table"))     # once
install.packages("path/to/nanunanu", repos = NULL, type = "source")
```

New to R? The first section of the user guide (`doc/nanunanu-guide.pdf`, or
`vignette("nanunanu", package = "nanunanu")`) explains every step, from
installing R and RStudio to running the examples.

## Use

```r
library(nanunanu)
write_template("my_sim.yml")      # fully commented; edit it
preview("my_sim.yml")             # instant: checks + what the inputs imply
sim <- simulate("my_sim.yml")     # runs (validates first); data.csv includes the
                                  #   specified PGS, pgs_truth.csv its true parameters
gwas <- make_pgs(sim, weights = "population", r2 = c(0.05, 0.03), label = "gwas")
gwas                              # summary, true delta/a for THIS PGS, assumption checks
```

How good the study's PGS is, is set in the settings file: `A_pgs` is the
variance it captures in generation 0 (its R-squared there) and `A_latent` the
genetic variance it misses. This "specified PGS" stands for whatever PGS a
study has, not for a PGS from a perfect GWAS. `make_pgs()` is only needed for
PGS with noisy or GWAS-based weights (see `?make_pgs`).

Extended designs (`design: etfd`, `efd` or `adoption`) sample families of
about 45 people each, built around an index sibship (see `?simulate`):

```r
sim <- simulate("etfd.yml")
w <- to_wide(sim)                 # one row per family, columns index1_Y_a, father_Y_a, ...
expected_relatives("etfd.yml")    # expected covariance of every relative type, no simulation
```

Ready-made settings files cover common questions (classical designs, SEM-PGS
scenarios, kinds of assortative mating, twin, adoption and trio designs, sex
and age effects, non-additive effects, binary traits):

```r
list_presets()                                 # names and titles
use_preset("trio_quad", "trio.yml")            # copy one, with a description of what it shows
sim <- simulate("trio.yml", nsim = 5)
plot(sim)                                      # expected (lines) and realized (points) trajectories
plot(sim, type = "relatives")                  # realized vs expected relatives' correlations
check_sim(sim)                                 # the same as numbers, with z-scores over replicates
```

Helpers for analysis: `to_wide()` (one row per family), `add_pgs()` (attach a
`make_pgs()` PGS to long or wide data), `add_pihat()` (each pair's realized
relatedness as wide columns), `build_pedigree()` (extend the sampled families
with ancestors and collateral relatives from the whole-generation files) and
`merge_designs()` (stack runs).

Help pages are written for people new to these models: start with `?nanunanu`
(overview, glossary, output files), then `?simulate`, `?preview` and
`?make_pgs`. The user guide is five vignettes (`browseVignettes("nanunanu")`):
getting started (with a complete example of extended twin families, adoption
families, measured relatedness and PGS), a reference of every setting, the
presets, how the package works and was checked, and limitations, pitfalls and
FAQ. `doc/nanunanu-guide.pdf` has all five in one PDF to hand out; rebuild it
with `Rscript vignettes/handout/build_guide.R`.

* All problems in a spec file are reported together, with line numbers and
  suggested fixes, before anything runs.
* `simulate()` is a method of `stats::simulate`, so `simulate()` on model
  objects still works.
* `simulate(..., override = list(mating = list(r = 0.3)))` changes settings
  without editing the file (parameter sweeps); `nsim =` sets replicates.

## Key terms

nanunanu reports the true values of the parameters of SEM-PGS, a structural
equation model for parents, children and their polygenic scores (Balbona et
al., 2021; multivariate version and notation: Lyu et al., 2026). The terms
used throughout:

| Term | Meaning |
|---|---|
| PGS | Polygenic score: a weighted sum of a person's alleles |
| Haplotypic PGS, transmitted (T) / non-transmitted (NT) | PGS computed on one genome copy of a parent: the copy the child received (T) or the one it did not (NT); `p` = father, `m` = mother. NT scores can relate to the child's trait only through the family environment ("genetic nurture", Kong et al., 2018) or assortative mating |
| Specified PGS, `A_pgs`, `A_latent` | The study's PGS, built by `simulate()`. `A_pgs` is the variance it captures in generation 0 (its R-squared there); `A_latent` is the genetic variance it misses. It is not a perfect-GWAS PGS: imperfect weights are represented by `A_latent` |
| Latent genetic score (LGS) | The part of the additive genetic value the PGS misses |
| F, vertical transmission (VT), `f` | The part of a child's trait caused by the parents' traits, and the paths `f` that create it |
| E | Unique environment: everything not shared with relatives (the remainder) |
| AM, `mating: r`, copath `mu` | Assortative mating: target correlations between spouses' mating phenotypes; the copath matrix `mu` links spouses' traits so that their covariance is VY·mu·VY (Cloninger, 1980) |
| Base population, generation 0 | The starting population, before AM or VT have had any effect; every trait has variance 1 there |
| `delta`, `a` | Direct effects of the PGS and of the latent score on the trait |
| `k`, `j` | Base-population variance of one haplotypic PGS / latent score (k = 1/2 when the full PGS has variance 1 in generation 0; j = k by convention) |
| `w`, `v` | Covariance of the child's family environment F with the PGS / latent score (gene-environment covariance) |
| `thetaT`, `thetaNT` | Covariance of the child's trait with the transmitted / non-transmitted haplotypic PGS |
| `Omega`, `Gamma` | Covariance of a parent's trait with one of that parent's haplotypic PGS / latent scores |
| `gc`, `gt` (`hc`, `ht`, `ic`) | AM-induced covariances between haplotypic PGS within a person (cis) and between spouses (trans); the same for latent scores, and latent-with-PGS |

Every output table of parameters has a `description` column that explains each
row in words, and `?nanunanu` in R has a fuller glossary.

## Output (one folder per run, or per replicate)

| File | Contents |
|---|---|
| `data.csv` | One row per person: IDs (`Famid`, `ID`, `Father_ID`, `Mother_ID`, `Spouse_ID`; `Cotwin_ID`/`zygosity` and rearing parents where relevant), role, side, generation, age, sex, (population, ancestry), `Y_<trait>`, every true component (`Apgs_`, `Alat_`, `F_`, `S_`, `TW_`, `MZ_`, `E_`, `P_`), mating (`MP_`) and parenting (`PP_`) phenotypes, and the specified PGS (`dPGS_`, `PGS_Tp_`, `PGS_Tm_`, `PGS_NTp_`, `PGS_NTm_`) |
| `pihat.csv` | Extended designs: each pair of genetic relatives in a family, with expected relatedness and realized IBD0, IBD1, `pihat_D` (= IBD2, the dominance relationship) and `pihat` |
| `relatives_cov.csv` | Expected (algebra) and realized covariance of the traits for every kind of relative pair; the same rows for every design |
| `generation_0.csv`, `generation_minus1.csv`, ... | Optional (`output: generations_back`): the whole population of the index generation and of earlier generations, linked to the family data by ID |
| `pgs_truth.csv` | True SEM-PGS parameters of the specified PGS: expected (analytic) and realized in the sampled families, input values and assumption checks, with a plain-language `description` of each row |
| `generation_summary.csv` | Means, variances and covariances of all components each generation; target and realized cross-mate correlations |
| `gwas_sumstats.csv` | Held-out GWAS of each trait on each PGS causal variant (and ancestry-adjusted, with stratification) |
| `cv_effects.csv` | Allele frequencies and true effects of every CV |
| `haplotypes.rds` | Phased haplotypes at all causal variants (sample, parents, grandparents) used by `make_pgs()` |
| `resolved_spec.yml` | The full specification actually run, with the seed; re-running it reproduces the run |
| `log.txt` | What happened each generation, with notes |
| `pgs_<label>.csv` | Written by `make_pgs()` for an additional PGS: `dPGS`, `PGS_Tp`, `PGS_Tm`, `PGS_NTp`, `PGS_NTm` per trait; merge by `ID` |
| `pgs_<label>_truth.csv` | Written by `make_pgs()`: true SEM-PGS parameters for that PGS (expected and realized in the sample) and assumption checks |

## Validation

`tests/` holds the unit tests (run by `R CMD check`). `dev/` holds the
Monte Carlo checks of simulated against expected SEM-PGS quantities and the
comparison with the 2024 multivariate SEM-PGS expectation recursion.

## References

- Aitken, A. C. (1934). Note on selection from a multivariate normal population. *Proceedings of the Edinburgh Mathematical Society*, 4, 106–110. https://doi.org/10.1017/S0013091500008063
- Balbona, J. V., Kim, Y., & Keller, M. C. (2021). Estimation of parental effects using polygenic scores. *Behavior Genetics*, 51, 264–278. https://doi.org/10.1007/s10519-020-10032-w
- Balding, D. J., & Nichols, R. A. (1995). A method for quantifying differentiation between populations at multi-allelic loci and its implications for investigating identity and paternity. *Genetica*, 96, 3–12. https://doi.org/10.1007/BF01441146
- Border, R., et al. (2022). Cross-trait assortative mating is widespread and inflates genetic correlation estimates. *Science*, 378, 754–761. https://doi.org/10.1126/science.abo2059
- Cloninger, C. R. (1980). Interpretation of intrinsic and extrinsic structural relations by path analysis: theory and applications to assortative mating. *Genetical Research*, 36, 133–145. https://doi.org/10.1017/S0016672300019765
- Caballero, M., et al. (2019). Crossover interference and sex-specific genetic maps shape identical by descent sharing in close relatives. *PLoS Genetics*, 15, e1007979. https://doi.org/10.1371/journal.pgen.1007979
- Campbell, C. L., et al. (2015). Escape from crossover interference increases with maternal age. *Nature Communications*, 6, 6260. https://doi.org/10.1038/ncomms7260
- Eaves, L. J., et al. (1999). Comparing the biological and cultural inheritance of personality and social attitudes in the Virginia 30,000 study of twins and their relatives. *Twin Research*, 2, 62–80. https://doi.org/10.1375/twin.2.2.62
- Fisher, R. A. (1918). The correlation between relatives on the supposition of Mendelian inheritance. *Transactions of the Royal Society of Edinburgh*, 52, 399–433. https://doi.org/10.1017/S0080456800012163
- Halldorsson, B. V., et al. (2019). Characterizing mutagenic effects of recombination through a sequence-level genetic map. *Science*, 363, eaau1043. https://doi.org/10.1126/science.aau1043
- Housworth, E. A., & Stahl, F. W. (2003). Crossover interference in humans. *American Journal of Human Genetics*, 73, 188–197. https://doi.org/10.1086/376610
- Keller, M. C., et al. (2009). Modeling extended twin family data I: description of the Cascade model. *Twin Research and Human Genetics*, 12, 8–18. https://doi.org/10.1375/twin.12.1.8
- Kim, Y., Balbona, J. V., & Keller, M. C. (2021). Bias and precision of parameter estimates from models using polygenic scores to estimate environmental and genetic parental influences. *Behavior Genetics*, 51, 279–288. https://doi.org/10.1007/s10519-020-10033-9
- Kong, A., et al. (2018). The nature of nurture: effects of parental genotypes. *Science*, 359, 424–428. https://doi.org/10.1126/science.aan6877
- Lyu, X., Balbona, J., Chen, T., & Keller, M. C. (2026). The multivariate SEM-PGS model: using polygenic scores to investigate cross-trait genetic nurture and assortative mating. *eLife*, 15, RP109470 (reviewed preprint). https://doi.org/10.7554/eLife.109470.1
- Tahmasbi, R., & Keller, M. C. (2017). GeneEvolve: a fast and memory efficient forward-time simulator of realistic whole-genome sequence and SNP data. *Bioinformatics*, 33, 294–296. https://doi.org/10.1093/bioinformatics/btw606
- Visscher, P. M., et al. (2006). Assumption-free estimation of heritability from genome-wide identity-by-descent sharing between full siblings. *PLoS Genetics*, 2, e41. https://doi.org/10.1371/journal.pgen.0020041
