###############################################################################
# SCRIPT NAME: SA4_BBGDM.R
#
# DESCRIPTION:
#   Runs Bayesian Bootstrap Generalised Dissimilarity Models (BBGDM) on
#   temporal bird community data from BioTime, using the best predictors
#   identified in SA3. Results are saved in the same format as S4 outputs
#   so they can be fed directly into the S6 synthesis model.
#
#   By design this script is a near-direct copy of S4/main_script_S4.R with
#   adapted paths. Any change to the BBGDM fitting logic should be mirrored
#   in both S4 and SA4 to ensure comparability.
#
# INPUTS:
#   SA2_beta_diversity/betadiv_output/<method>/*_beta_Output.rds
#   SA3_best_predictors/best_predictors/<method>/*_pred.rds
#
# OUTPUTS:
#   SA4_BBGDM/bbgdm_output/<method>/<study_id>_bbgdm.rds
#     Each file: list(Taxonomic = <bbgdm>, Functional = <bbgdm>)
#
# AUTHOR: Caio Graco-Roza
# LAST UPDATED: 2026-05-15
###############################################################################

# ── Packages ──────────────────────────────────────────────────────────────────
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, gdm, surveillance, plotrix, glue, magrittr)

# ── Reuse BBGDM helper functions from S4 ─────────────────────────────────────
source("S4_run_BBGDM/functions/helper_functions_S4.R")

# ── Paths ─────────────────────────────────────────────────────────────────────
betadiv_dir <- "Sensitivity_analysis/SA2_beta_diversity/betadiv_output"
pred_dir    <- "Sensitivity_analysis/SA3_best_predictors/best_predictors"
out_dir     <- "Sensitivity_analysis/SA4_BBGDM/bbgdm_output"

beta_methods <- c("Podani_pa", "Podani_abun", "Baselga_abun", "Baselga_pa")
for (m in beta_methods) dir.create(file.path(out_dir, m), showWarnings = FALSE, recursive = TRUE)

# ── SLURM / local control ─────────────────────────────────────────────────────
slurm_id  <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
files     <- tools::file_path_sans_ext(
  list.files(file.path(pred_dir, beta_methods[1]), pattern = "_pred\\.rds$")
)
study_ids <- gsub("_pred$", "", files)
n_studies <- length(study_ids)

if (slurm_id != "") {
  combined_id  <- as.numeric(slurm_id)
  ii           <- ((combined_id - 1) %% n_studies) + 1
  beta_index   <- ((combined_id - 1) %/% n_studies) + 1
  focal_beta   <- beta_methods[beta_index]
  focal_studies <- study_ids[ii]
} else {
  focal_studies <- study_ids
  focal_beta    <- beta_methods
}

# ── Main loop ─────────────────────────────────────────────────────────────────
run_bbgdm_for_beta <- function(beta_type) {
  message(glue("\n── Beta type: {beta_type} ────────────────────────────"))

  for (study_id in focal_studies) {

    out_path <- file.path(out_dir, beta_type, glue("{study_id}_bbgdm.rds"))
    if (file.exists(out_path)) {
      message(glue("  Skipping {study_id} (output already exists)."))
      next
    }

    betadiv_path <- file.path(betadiv_dir, beta_type, glue("{study_id}_beta_Output.rds"))
    pred_path    <- file.path(pred_dir,    beta_type, glue("{study_id}_pred.rds"))

    if (!file.exists(betadiv_path) || !file.exists(pred_path)) {
      message(glue("  Missing input for {study_id}, skipping."))
      next
    }

    tryCatch({
      dissim_data <- readRDS(betadiv_path)
      predictors  <- readRDS(pred_path)

      # Extract the replacement component (same as S4)
      metrics <- dissim_data %>% purrr::map(~ .x %>% pluck(2) %>% round(3))

      message(glue("  Fitting BBGDM for {study_id}..."))
      tax_bbgdm <- run_bbgdm(metrics$Taxonomic,  predictors$Taxonomic)
      fun_bbgdm <- run_bbgdm(metrics$Functional, predictors$Functional)

      results <- list(Taxonomic = tax_bbgdm, Functional = fun_bbgdm)
      saveRDS(results, out_path)
      message(glue("  Saved: {out_path}"))

    }, error = function(e) {
      message(glue("  ERROR in {study_id} ({beta_type}): {conditionMessage(e)}"))
    })
  }
}

if (length(focal_beta) == 1) {
  run_bbgdm_for_beta(focal_beta)
} else {
  for (bt in focal_beta) run_bbgdm_for_beta(bt)
}

message("\nSA4 complete.")
