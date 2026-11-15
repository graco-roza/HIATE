# Run step S2 on a local computer (no HPC needed).
# Run from the HIATE/ project root:  Rscript S2_get_beta_diversity/Scripts/run_all_local.R
# Step 1 builds the functional dissimilarity inputs for every dataset.
# Step 2 computes beta diversity once per dataset (each run is a separate R session).
# This is slow (hypervolumes, parallel over local cores). Dataset indices can also be run one by one:
#   Rscript S2_get_beta_diversity/Scripts/2-get_beta_diversity.R 12

stopifnot(file.exists("S2_get_beta_diversity/Scripts/2-get_beta_diversity.R"))
system2("Rscript", "S2_get_beta_diversity/Scripts/1-get_functional_dissimilarities.R")
n <- length(list.files("S2_get_beta_diversity/betadiv_input", pattern = "_beta_Input\\.rds$"))
for (k in seq_len(n)) {
  message("Beta diversity, dataset ", k, " of ", n)
  system2("Rscript", c("S2_get_beta_diversity/Scripts/2-get_beta_diversity.R", k))
}
