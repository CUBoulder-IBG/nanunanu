# ETFD.PGS

Forward-time simulation of family data with polygenic scores, under
multivariate assortative mating (AM), vertical transmission (VT) and optional
population stratification. It combines GeneEvolve-ETFD (extended twin-family
pedigrees) with the multivariate SEM-PGS simulation (observed and latent causal
variants; transmitted and non-transmitted haplotypic PGS).

**Status (version 0.1.0, stage 1 of 4).** The core engine, `preview()`,
the held-out GWAS and `make_pgs()` are implemented and validated, with nuclear
families (parents plus all their children) as the sampled design. Extended
twin-family (ETFD), family (EFD) and adoption designs, pihat, ages, moderation,
D/AA/S/MZ/TW, binary traits and plots follow in stages 2 to 4. See `DESIGN.md`.

## Install

From the package folder (needs the Xcode command-line tools on a Mac):

```r
install.packages(c("Rcpp", "yaml", "data.table"))   # once
install.packages("path/to/ETFD.PGS", repos = NULL, type = "source")
```

## Use

```r
library(ETFD.PGS)
write_template("my_sim.yml")      # fully commented; edit it
preview("my_sim.yml")             # instant: checks + what the inputs imply
sim <- simulate("my_sim.yml")     # runs (validates first)
pgs  <- make_pgs(sim)             # perfect PGS: the SEM-PGS model as simulated
gwas <- make_pgs(sim, weights = "population", r2 = c(0.05, 0.03), label = "gwas")
gwas                              # summary, true delta/a for THIS PGS, assumption checks
```

Help pages are written for people new to these models: start with `?ETFD.PGS`
(overview, glossary, output files), then `?simulate`, `?preview` and
`?make_pgs`.

* All problems in a spec file are reported together, with line numbers and
  suggested fixes, before anything runs.
* `simulate()` is a method of `stats::simulate`, so `simulate()` on model
  objects still works.
* `simulate(..., override = list(mating = list(r = 0.3)))` changes settings
  without editing the file (parameter sweeps); `nsim =` sets replicates.

## Output (one folder per run, or per replicate)

| File | Contents |
|---|---|
| `data.csv` | One row per person: IDs, family, role, sex, (population, ancestry), `Y_<trait>`, every true component (`Aobs_`, `Alat_`, `F_`, `E_`, `P_`), mating (`MP_`) and parenting (`PP_`) phenotypes |
| `sempgs_parameters.csv` | Expected (analytic) and realized SEM-PGS quantities in the target generation, plus the input parameters |
| `generation_summary.csv` | Means, variances and covariances of all components each generation; target and realized cross-mate correlations |
| `gwas_sumstats.csv` | Held-out GWAS of each trait on each observed CV (and ancestry-adjusted, with stratification) |
| `cv_effects.csv` | Allele frequencies and true effects of every CV |
| `haplotypes.rds` | Phased observed- and latent-CV haplotypes (sample, parents, grandparents) used by `make_pgs()` |
| `resolved_spec.yml` | The full specification actually run, with the seed; re-running it reproduces the run |
| `log.txt` | What happened each generation, with notes |
| `pgs_<label>.csv` | Written by `make_pgs()`: `dPGS`, `PGS_Tp`, `PGS_Tm`, `PGS_NTp`, `PGS_NTm` per trait; merge by `ID` |
| `pgs_<label>_truth.csv` | Written by `make_pgs()`: true SEM-PGS parameters for that PGS (expected and realized in the sample) and assumption checks |

## Validation

`tests/` holds the unit tests (run by `R CMD check`). `dev/` holds the
Monte Carlo checks of simulated against expected SEM-PGS quantities and the
comparison with the 2024 multivariate SEM-PGS expectation recursion.
