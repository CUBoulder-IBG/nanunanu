# Development checks (not part of the installed package)

* `check_recursion.R`: compares the package's expectation recursion with the
  recursion in `Simulate.Multivariate.NOLD.AM_Aug20.2024_SIMPLIFIED.R`.
* `mc_check.R spec.yml nreps`: runs replicates and compares realized SEM-PGS
  quantities with their expectations (z-scores across replicates).
  Results at release of 0.1.0 (40 replicates, N = 20,000, 12 generations):
  - `mc_bivariate_am_vt.yml` (100 + 100 CVs): 84 quantities, 1 with |z| > 3;
    haplotypic variances run about 0.5% below expectation (finite-locus effect).
  - `mc_bivariate_am_vt_1000cv.yml` (500 + 500 CVs): 0 with |z| > 3; all
    within 0.25%.
  - `mc_custom_phenotypes.yml` (custom mating phenotypes, social parenting
    phenotype, different maternal and paternal f): 0 with |z| > 2.5.
