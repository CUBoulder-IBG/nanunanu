genetic_map_decode2019.rds
--------------------------
Sex-specific human recombination map for autosomes 1-22 (genome build GRCh38),
used for meiosis in the pedigree generations and for pihat.

Columns: chrom, Mb (physical position, megabases), cM_male, cM_female
(cumulative genetic position, centiMorgans). 13,496 points; positions between
points are interpolated linearly. Total length: about 2,602 cM (male) and
4,180 cM (female).

Source: the "decode19" map of the R package ibdsim2 (Magnus Dehli Vigeland,
GPL-3; https://github.com/magnusdv/ibdsim2), a thinned version of the map in

  Halldorsson, B. V., et al. (2019). Characterizing mutagenic effects of
  recombination through a sequence-level genetic map. Science, 363, eaau1043.
  https://doi.org/10.1126/science.aau1043

Exported with ibdsim2::loadMap("decode19") and reshaped to one table; values
are unchanged. Please cite Halldorsson et al. (2019) when results depend on the map.
