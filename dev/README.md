# Development checks (not part of the installed package)

These scripts check that the simulation does what the algebra says it should.
"SEM-PGS quantities" are the parameters of the SEM-PGS model (Balbona et al.,
2021; Lyu et al., 2026), such as `thetaNT` or `gc`; see the "Key terms" table
in the main README.md, or `?ETFD.PGS`, for what each one means. "Expected"
values come from the package's exact recursion; "realized" values are measured
in the sampled families of each simulated population (`pgs_truth.csv`). A z-score is (mean realized - expected) / (standard
error across replicates); with no bias, about 1 in 370 should exceed 3 in
absolute value by chance.

* `check_recursion.R`: compares the package's expectation recursion with the
  recursion in `Simulate.Multivariate.NOLD.AM_Aug20.2024_SIMPLIFIED.R`.
* `mc_check.R spec.yml nreps`: runs replicates and compares realized SEM-PGS
  quantities with their expectations (z-scores across replicates).
  Results at release of 0.1.0 (40 replicates, N = 20,000, 12 generations):
  - `mc_bivariate_am_vt.yml` (100 + 100 CVs): 84 quantities, 1 with |z| > 3;
    haplotypic variances run about 0.5% below expectation (finite-locus effect).
  - `mc_bivariate_am_vt_1000cv.yml` (500 + 500 CVs): 0 with |z| > 3; all
    within 0.25%.
  - `mc_custom_phenotypes.yml` (custom mating phenotypes, environmental parenting
    phenotype, different maternal and paternal f): 0 with |z| > 2.5.
  After realized values moved to the sampled families (1,000 families per
  replicate): `mc_bivariate_am_vt.yml`, 40 replicates, 84 quantities, largest
  |z| = 2.34.
