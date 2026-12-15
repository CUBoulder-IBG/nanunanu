# Plain-language descriptions of every parameter name that appears in output
# files and printouts. Used to add a 'description' column to
# sempgs_parameters.csv and pgs_<label>_truth.csv, so that the files explain
# themselves. Notation follows Balbona et al. (2021) and Lyu et al. (2026);
# see ?ETFD.PGS for full references.

.param_descriptions <- c(
  VY = paste("Phenotypic variance of each trait (diagonal) and covariance between traits (off-diagonal) in the",
             "offspring of the target generation. Symbol V_Y. Equals 1 in generation 0."),
  VY_parents = "As VY, in the parents' generation (average of fathers and mothers).",
  VF = paste("Variance/covariance of the offspring's family environment F: the part of the offspring's trait",
             "caused by the parents' traits (vertical transmission)."),
  w = paste("Gene-environment covariance: covariance between the offspring's family environment F (row trait) and",
            "the haplotypic PGS (column trait), summed over the paternal and maternal haplotypes. Lyu et al. (2026)",
            "define it with the parents' non-transmitted haplotypes; transmitted and non-transmitted give the same",
            "value. Created by vertical transmission and increased by assortative mating."),
  v = "As w, for the latent genetic score (the additive genetic value the PGS misses) instead of the PGS.",
  Omega = paste("Covariance between a parent's trait (row) and one of that parent's own haplotypic PGS (column),",
                "averaged over fathers and mothers. Symbol Omega in Lyu et al. (2026), a 'shortcut' used to",
                "derive other quantities."),
  Gamma = "As Omega, for the latent genetic score. Symbol Gamma in Lyu et al. (2026).",
  thetaT = paste("Covariance between the offspring's trait (row) and the transmitted haplotypic PGS (column), summed",
                 "over the paternal and maternal haplotypes. Includes the direct genetic effect.",
                 "Symbol theta_T in Lyu et al. (2026)."),
  thetaNT = paste("Covariance between the offspring's trait (row) and the parents' NON-transmitted haplotypic PGS",
                  "(column), summed over father and mother. Non-transmitted alleles cannot act through the child's",
                  "own genes, so this covariance comes from vertical transmission ('genetic nurture', Kong et al.",
                  "2018) and from correlations between transmitted and non-transmitted alleles created by",
                  "assortative mating. Symbol theta_NT in Lyu et al. (2026)."),
  thetaLT = "As thetaT, for the latent genetic score.",
  thetaLNT = "As thetaNT, for the latent genetic score.",
  hapvar_obs = paste("Variance/covariance of one haplotypic PGS in the offspring generation (k + gc in the notation",
                     "of Lyu et al. 2026). Larger than its base-population value k under assortative mating."),
  gc = paste("Increase, caused by assortative mating in earlier generations, in the covariance between the two",
             "haplotypic PGS carried by one person (equivalently, in a haplotypic PGS's variance). Zero under random",
             "mating. Symbol g_c ('cis') in Lyu et al. (2026)."),
  gt = paste("Covariance between the father's (row) and the mother's (column) haplotypic PGS, created by assortative",
             "mating between them. Symbol g_t ('trans') in Lyu et al. (2026)."),
  hapvar_lat = "As hapvar_obs, for the latent genetic score (j + hc).",
  hc = "As gc, for the latent genetic score. Symbol h_c in Lyu et al. (2026).",
  ht = "As gt, for the latent genetic score. Symbol h_t in Lyu et al. (2026).",
  ic = paste("Covariance, within one person, between a haplotypic latent genetic score (row trait) and a haplotypic",
             "PGS (column trait), created by assortative mating. Symbol i_c in Lyu et al. (2026)."),
  mate_cov = "Covariance between husbands' traits (rows) and wives' traits (columns).",
  mate_cor = "Correlation between husbands' traits (rows) and wives' traits (columns).",
  mu = paste("Copath coefficient matrix (mu), rows husband's trait, columns wife's trait: the spousal covariance",
             "equals VY_male x mu x VY_female (Cloninger 1980; Lyu et al. 2026)."),
  delta = paste("Direct effect of a person's PGS on their own trait (delta). For make_pgs() output: the base-population",
                "regression of the trait's direct additive genetic value on THIS PGS."),
  a = paste("Direct effect of the latent genetic score on the trait (a). The latent score is the part of the direct",
            "additive genetic value that the PGS does not capture."),
  k = paste("Variance (diagonal) and cross-trait covariance (off-diagonal) of one haplotypic PGS in the base",
            "population (generation 0). 1/2 on the default scale, where the full PGS has variance 1 in generation 0."),
  j = "As k, for the latent genetic score. Set equal to k on the diagonal by convention (Lyu et al. 2026).",
  f_paternal = paste("Vertical-transmission path from the father's parenting phenotype (column) to the child's family",
                     "environment F (row). Input value."),
  f_maternal = "As f_paternal, from the mother. Input value.",
  r_mate_target = "Target correlation between husbands' (rows) and wives' (columns) mating phenotypes. Input value.",
  check_cor_latent_pgs = paste("ASSUMPTION CHECK: base-population correlation between the latent genetic score of",
                               "the row trait and the PGS of the column trait. Multivariate SEM-PGS assumes 0 for",
                               "different traits (it is 0 for the same trait by construction)."),
  check_rg_pgs_minus_latent = paste("ASSUMPTION CHECK: base-population genetic correlation between traits computed",
                                    "from the PGS (k) minus that computed from the latent scores (j). Multivariate",
                                    "SEM-PGS assumes 0.")
)

.describe_params <- function(d) {
  d$description <- unname(.param_descriptions[d$parameter])
  d$description[is.na(d$description)] <- ""
  d
}
