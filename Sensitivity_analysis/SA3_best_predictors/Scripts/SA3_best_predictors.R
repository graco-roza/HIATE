###############################################################################
# SCRIPT NAME: SA3_best_predictors.R
#
# DESCRIPTION:
#   Identifies the best spatial/temporal predictors for taxonomic and
#   functional beta diversity in BioTime bird studies, following the same
#   approach as S3_get_best_predictors.
#
#   Predictor candidate groups (analogous to S3):
#     - HFP buffers   (hfp_1000, hfp_1500, hfp_2000)
#     - MODIS buffers (modis_500, modis_1000, modis_1500, modis_2000)
#     - Heterogeneity (het_500, het_1000, het_1500, het_2000)
#     - Climate       (Temp, Prec)
#     - YEAR          (temporal position — new predictor vs. S3)
#
#   For each beta diversity partition and dataset, the script iterates over all
#   HFP × MODIS × heterogeneity combinations (plus Temp, Prec, YEAR) and
#   selects the combination that maximises GDM R². Outputs are stored in the
#   same structure as S3 to allow direct use by SA4_BBGDM.
#
# INPUTS:
#   Sensitivity_analysis/SA2_beta_diversity/betadiv_output/<method>/*.rds
#   Sensitivity_analysis/SA1_get_data/processed/*_clean.rds
#
# OUTPUTS:
#   Sensitivity_analysis/SA3_best_predictors/best_predictors/<method>/<study>_pred.rds
#   Sensitivity_analysis/SA3_best_predictors/relationship_direction/<method>/<study>_dir.rds
#
# AUTHOR: Caio Graco-Roza
# LAST UPDATED: 2026-05-15
###############################################################################

# ── Packages ──────────────────────────────────────────────────────────────────
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, gdm, surveillance, plotrix, glue, magrittr)

# ── Reuse predictor-selection functions from S3 ───────────────────────────────
source("S3_get_best_predictors/Functions/functions_get_best_predictors.R")

# ── Paths ─────────────────────────────────────────────────────────────────────
proc_dir    <- "Sensitivity_analysis/SA1_get_data/processed"
betadiv_dir <- "Sensitivity_analysis/SA2_beta_diversity/betadiv_output"
pred_dir    <- "Sensitivity_analysis/SA3_best_predictors/best_predictors"
dir_dir     <- "Sensitivity_analysis/SA3_best_predictors/relationship_direction"

beta_methods <- c("Baselga_abun", "Baselga_pa", "Podani_abun", "Podani_pa")
for (m in beta_methods) {
  dir.create(file.path(pred_dir, m), showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(dir_dir,  m), showWarnings = FALSE, recursive = TRUE)
}

# ── SLURM / local control ─────────────────────────────────────────────────────
beta_types    <- beta_methods
slurm_id      <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
files         <- tools::file_path_sans_ext(
  list.files(file.path(betadiv_dir, beta_types[1]), pattern = "_beta_Output\\.rds$")
)
study_ids     <- gsub("_beta_Output$", "", files)
n_studies     <- length(study_ids)

if (slurm_id != "") {
  combined_id  <- as.numeric(slurm_id)
  ii           <- ((combined_id - 1) %% n_studies) + 1
  beta_index   <- ((combined_id - 1) %/% n_studies) + 1
  focal_beta   <- beta_types[beta_index]
  focal_studies <- study_ids[ii]
} else {
  # Local: run all combinations
  focal_studies <- study_ids
  focal_beta    <- beta_types  # iterate internally below
}

# ── Helper: add YEAR to predictor frame ───────────────────────────────────────
# YEAR is treated as a continuous environmental variable in GDM, encoding
# the temporal position of each site-year. GDM will then estimate how much
# of the dissimilarity between site-years is attributable to temporal distance.
add_year_predictor <- function(predictors, env) {
  if ("YEAR" %in% colnames(env) && !"YEAR" %in% colnames(predictors)) {
    predictors <- predictors %>%
      left_join(env %>% select(site, YEAR), by = "site")
  }
  predictors
}

# ── Main loop ─────────────────────────────────────────────────────────────────
run_for_beta <- function(beta_type) {
  message(glue("\n── Beta type: {beta_type} ────────────────────────────"))

  for (study_id in focal_studies) {

    out_pred <- file.path(pred_dir, beta_type, glue("{study_id}_pred.rds"))
    out_dir  <- file.path(dir_dir,  beta_type, glue("{study_id}_dir.rds"))
    if (file.exists(out_pred)) {
      message(glue("  Skipping {study_id} (already done)."))
      next
    }

    betadiv_path <- file.path(betadiv_dir, beta_type, glue("{study_id}_beta_Output.rds"))
    clean_path   <- file.path(proc_dir, glue("{study_id}_clean.rds"))
    if (!file.exists(betadiv_path) || !file.exists(clean_path)) {
      message(glue("  Missing input for {study_id}, skipping."))
      next
    }

    tryCatch({
      dissim_data <- readRDS(betadiv_path)
      clean_data  <- readRDS(clean_path)
      predictors  <- clean_data$predictors

      # Add YEAR if available
      predictors <- add_year_predictor(predictors, clean_data$env)

      metrics <- dissim_data %>% purrr::map(~ .x %>% pluck(2) %>% round(3))

      # Define predictor candidate groups (same as S3, plus YEAR)
      hfp_var   <- predictors %>% dplyr::select(contains("hfp"))   %>% names()
      modis_var <- predictors %>% dplyr::select(contains("modis"))  %>% names()
      het_var   <- predictors %>% dplyr::select(contains("het"))    %>% names()

      if (length(hfp_var) == 0) {
        message(glue("  No HFP predictors for {study_id}, skipping."))
        next
      }

      comb <- t(expand.grid(hfp_var, modis_var, het_var)) %>% data.frame()

      # Base predictors always included: coordinates, Temp, Prec, YEAR (if present)
      base_preds <- c("site", "x", "y", "Temp", "Prec")
      if ("YEAR" %in% colnames(predictors)) base_preds <- c(base_preds, "YEAR")

      # Variable selection — Taxonomic
      message(glue("  Selecting predictors for {study_id}..."))
      var_select_tax <- lapply(seq_len(ncol(comb)), function(j) {
        jj  <- comb %>% pull(j)
        get_bbgdm_predictors(
          metrics$Taxonomic,
          pred = predictors %>% dplyr::select(all_of(base_preds), all_of(jj))
        )
      })

      var_select_fun <- lapply(seq_len(ncol(comb)), function(j) {
        jj  <- comb %>% pull(j)
        get_bbgdm_predictors(
          metrics$Functional,
          pred = predictors %>% dplyr::select(all_of(base_preds), all_of(jj))
        )
      })

      # Select best combination (max R²)
      pick_best <- function(var_select) {
        r2s  <- vapply(var_select, function(v) mean(c(v$r2$differentiation, v$r2$homogenization), na.rm = TRUE), numeric(1))
        var_select[[which.max(r2s)]]
      }

      best_tax <- pick_best(var_select_tax)
      best_fun <- pick_best(var_select_fun)

      # Package results in S3-compatible format
      pred_out <- list(
        Taxonomic  = best_tax$pred,
        Functional = best_fun$pred
      )
      dir_out <- list(
        Taxonomic  = list(
          differentiation = best_tax$coefficient$differentiation,
          homogenization  = best_tax$coefficient$homogenization
        ),
        Functional = list(
          differentiation = best_fun$coefficient$differentiation,
          homogenization  = best_fun$coefficient$homogenization
        )
      )

      saveRDS(pred_out, out_pred)
      saveRDS(dir_out,  out_dir)
      message(glue("  Saved predictors for {study_id}."))

    }, error = function(e) {
      message(glue("  ERROR in {study_id} ({beta_type}): {conditionMessage(e)}"))
    })
  }
}

# Run for all (or selected) beta types
if (exists("focal_beta") && length(focal_beta) == 1) {
  run_for_beta(focal_beta)
} else {
  for (bt in beta_types) run_for_beta(bt)
}

message("\nSA3 complete.")
