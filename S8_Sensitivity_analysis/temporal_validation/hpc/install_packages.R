###############################################################################
# install_packages.R
# Run ONCE on Puhti (interactive session or batch) to install all packages
# needed by the BBGDM pipeline into your personal R library.
#
# Usage (on Puhti login node):
#   module load r-env-singularity
#   singularity_wrapper exec Rscript install_packages.R
###############################################################################

.libPaths(c("/projappl/project_2004932/project_rpackages_4.4.0", .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))

pkgs <- c(
  "tidyverse",   # dplyr, tidyr, purrr, readr, ggplot2, etc.
  "vegan",       # community ecology
  "gdm",         # Generalised Dissimilarity Modelling
  "gtools",      # rdirichlet
  "Hmisc",       # hdquantile
  "glue"         # string interpolation
)

to_install <- pkgs[!pkgs %in% rownames(installed.packages())]

if (length(to_install) == 0) {
  message("All packages already installed.")
} else {
  message("Installing: ", paste(to_install, collapse = ", "))
  install.packages(to_install)
}

message("Done. Checking availability:")
invisible(lapply(pkgs, function(p) {
  ok <- requireNamespace(p, quietly = TRUE)
  message(sprintf("  %-15s %s", p, if (ok) "OK" else "MISSING"))
}))
