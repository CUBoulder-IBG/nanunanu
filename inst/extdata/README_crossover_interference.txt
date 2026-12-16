crossover_interference_campbell2015.tsv
---------------------------------------
Parameters of the Housworth-Stahl model of crossover interference, per
autosome and sex, used for meiosis in the pedigree generations (and so for
IBD and pihat) when genetics: crossover_interference is true (the default).

Columns: chr; male_nu, male_p; female_nu, female_p.
  nu: shape of the gamma distribution of distances between chiasmata of the
      interfering pathway (larger = stronger interference)
  p:  proportion of chiasmata that escape interference (Poisson pathway)

Source: the file interfere/nu_p_campbell.tsv distributed with Ped-sim
(Williams lab, https://github.com/williamslab/ped-sim), which gives the
estimates of

  Campbell, C. L., Furlotte, N. A., Eriksson, N., Hinds, D., & Auton, A.
  (2015). Escape from crossover interference increases with maternal age.
  Nature Communications, 6, 6260. https://doi.org/10.1038/ncomms7260

Values are unchanged. The model is that of

  Housworth, E. A., & Stahl, F. W. (2003). Crossover interference in humans.
  American Journal of Human Genetics, 73, 188-197.
  https://doi.org/10.1086/376610

as implemented in Ped-sim (Caballero et al. 2019, PLoS Genetics, 15,
e1007979, https://doi.org/10.1371/journal.pgen.1007979). Please cite Campbell
et al. (2015) when results depend on these parameters.
