Before running the scripts, install 'moire', 'dcifer', 'readxl', 'ggnetwork', 'ape':

pkgs <- character()
for (package in c("moire", "dcifer", "readxl", "ggnetwork", "ape")) {
  if (!requireNamespace(package, quietly = TRUE)) {
    pkgs <- c(pkgs, package)
  }
}
install.packages(pkgs, repos = c("https://eppicenter.r-universe.dev", "https://cloud.r-project.org"))

This might take around 15 minutes to install everything :)

Steps:
1. prepare_data.R
2. plot_naive_COI.R
3. run_MOIRE.R
4. run_Dcifer.R
5. plot_MOIRE.R
6. plot_Dcifer.R
7. plot_PCoA_NJ.R

After each step, please restart R.

As an alternative to MOIRE, use plot_mean_nallele.R instead, which estimates infection complexity using the mean number of alleles.
Expected heterozygosity per sample can also be calculated using plot_expected_heterozygosity.R.


To evaluate the performance of a genetic marker panel in inferring relatedness, install 'paneljudge':

install.packages("devtools")
devtools::install_github("aimeertaylor/paneljudge", build_vignettes = TRUE)

After prepare_data.R, do run_paneljudge.R then plot_paneljudge.R.


If interested to visualise the alleles present in a sample, use the plot_rainbow.R script (https://doi.org/10.1093/infdis/jiaa527 Figure 6 panel D). Run prepare_data.R before executing this script.
