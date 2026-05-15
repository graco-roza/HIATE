###############################################################################
# SCRIPT NAME: SA1_download_format.R
#
# DESCRIPTION:
#   Downloads (or loads) BioTime bird assemblage data and AVONET functional
#   trait data, then formats each qualifying BioTime study into the standard
#   *_clean.rds format expected by SA2–SA4 (identical to S1_Preprocessing
#   output).
#
#   Temporal design:
#     Each unique (SAMPLE_DESC × YEAR) combination within a BioTime study is
#     treated as a "site". Pairwise beta diversity across these site-years is
#     then used in BBGDM alongside predictors that include spatial distance,
#     temporal distance (YEAR), and human-pressure indices. This lets the
#     BBGDM decompose how much of community turnover — across both space and
#     time — is explained by human pressure.
#
# DATA SOURCES:
#   BioTime v2:
#     Dornelas M et al. (2018) Science 359:339-343.
#     Download: https://biotime.st-andrews.ac.uk/  (CSV files)
#     Zenodo archive: 10.5281/zenodo.8073772
#     Expected files in  Sensitivity_analysis/SA1_get_data/raw/:
#       - BioTIME_assemblages.csv   (main assemblage table)
#       - BioTIME_metadata.csv      (study-level metadata)
#
#   AVONET (BirdLife taxonomy version):
#     Tobias JA et al. (2022) Functional Ecology 36:1329-1344.
#     Download supplementary Table S1 from the journal or:
#     Zenodo archive: 10.6084/m9.figshare.16586228
#     Expected file in  Sensitivity_analysis/SA1_get_data/raw/:
#       - AVONET1_BirdLife.csv
#
# OUTPUTS:
#   Sensitivity_analysis/SA1_get_data/processed/<study_id>_clean.rds
#     Each file is a named list: comm, trait, coord, env, predictors.
#
# USAGE:
#   Run interactively or as a batch job. Set SLURM_ARRAY_TASK_ID to process
#   one study at a time on HPC.
#
# AUTHOR: Caio Graco-Roza
# LAST UPDATED: 2026-05-15
###############################################################################

# ── Packages ──────────────────────────────────────────────────────────────────
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  tidyverse,
  vegan,
  glue,
  readxl,
  gawdis,
  terra,
  geodata,
  MODISTools
)

# Optional: fuzzy species-name matching
if (!requireNamespace("stringdist", quietly = TRUE)) {
  message("Install 'stringdist' for fuzzy species name matching: install.packages('stringdist')")
}

# ── Source dependencies ───────────────────────────────────────────────────────
source("Sensitivity_analysis/SA1_get_data/Functions/SA1_functions.R")
# Reuse HFP, MODIS, and climate extractor functions from S1
source("S1_Preprocessing/Functions/auxiliary_functions.R")

# ── Paths ─────────────────────────────────────────────────────────────────────
raw_dir  <- "Sensitivity_analysis/SA1_get_data/raw"
proc_dir <- "Sensitivity_analysis/SA1_get_data/processed"
dir.create(raw_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(proc_dir, showWarnings = FALSE, recursive = TRUE)

# ── 1. Load BioTime data ──────────────────────────────────────────────────────
# Option A: load from manually downloaded CSVs (recommended; see header above)
bt_assemblages_path <- file.path(raw_dir, "BioTIME_assemblages.csv")
bt_metadata_path    <- file.path(raw_dir, "BioTIME_metadata.csv")

if (!file.exists(bt_assemblages_path) || !file.exists(bt_metadata_path)) {
  stop(
    "BioTime CSV files not found in ", raw_dir, "\n",
    "Please download them from https://biotime.st-andrews.ac.uk/ ",
    "or Zenodo (DOI: 10.5281/zenodo.8073772) and save as:\n",
    "  BioTIME_assemblages.csv\n",
    "  BioTIME_metadata.csv"
  )
}

message("Loading BioTime assemblage data...")
biotime_raw <- read_csv(bt_assemblages_path, show_col_types = FALSE)
metadata    <- read_csv(bt_metadata_path,    show_col_types = FALSE)

# ── 2. Filter to bird studies ─────────────────────────────────────────────────
# Minimum thresholds: 5 years of monitoring, 10 plots (SAMPLE_DESC)
message("Filtering bird studies...")
birds_data <- filter_bird_studies(
  biotime_data = biotime_raw,
  metadata     = metadata,
  min_years    = 5,
  min_plots    = 10
)

study_ids <- unique(birds_data$STUDY_ID)
message(glue("{length(study_ids)} bird studies passed coverage filters."))

# ── 3. Load AVONET traits ─────────────────────────────────────────────────────
avonet_path <- file.path(raw_dir, "AVONET1_BirdLife.csv")

if (!file.exists(avonet_path)) {
  stop(
    "AVONET file not found at ", avonet_path, "\n",
    "Download Table S1 from Tobias et al. (2022) Functional Ecology or ",
    "Zenodo (DOI: 10.6084/m9.figshare.16586228) and save as AVONET1_BirdLife.csv"
  )
}

message("Loading AVONET traits...")
avonet_raw <- read_csv(avonet_path, show_col_types = FALSE)
avonet     <- prepare_avonet_traits(avonet_raw)

message(glue("{nrow(avonet)} bird species with complete AVONET traits loaded."))

# ── 4. SLURM / local execution control ───────────────────────────────────────
slurm_arrayid <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")

if (slurm_arrayid != "") {
  ii <- as.numeric(slurm_arrayid)
  if (is.na(ii) || ii < 1 || ii > length(study_ids)) {
    stop(glue("Invalid SLURM_ARRAY_TASK_ID: {slurm_arrayid}. Valid range: 1-{length(study_ids)}"))
  }
  focal_studies <- study_ids[ii]
} else {
  focal_studies <- study_ids  # process all locally
}

# ── 5. Process each study ─────────────────────────────────────────────────────
for (study_id in focal_studies) {

  out_path <- file.path(proc_dir, glue("{study_id}_clean.rds"))
  if (file.exists(out_path)) {
    message(glue("Skipping {study_id} (output already exists)."))
    next
  }

  message(glue("\n── Processing study {study_id} ──────────────────────"))

  tryCatch({
    study_data <- birds_data %>% filter(STUDY_ID == study_id)

    # 5a. Community matrix (site = SAMPLE_DESC × YEAR)
    comm_raw <- build_community_matrix(study_data)
    message(glue("  Community matrix: {nrow(comm_raw)} site-years × {ncol(comm_raw)} species"))

    # 5b. Match species names to AVONET
    name_map <- match_species_names(
      bt_species = colnames(comm_raw),
      av_species = rownames(avonet)
    )
    matched <- name_map[!is.na(name_map)]
    message(glue("  Species matched to AVONET: {length(matched)} / {ncol(comm_raw)}"))

    if (length(matched) < 3) {
      message(glue("  Skipping {study_id}: too few species matched to AVONET (<3)."))
      next
    }

    # Rename community columns to AVONET names
    colnames(comm_raw) <- name_map[colnames(comm_raw)]
    comm_raw <- comm_raw %>% dplyr::select(where(~ !is.na(cur_column())))

    # 5c. Coordinates per site-year (plot-level coordinates)
    coord <- extract_coordinates(study_data)

    # 5d. Environment table (YEAR as temporal predictor)
    env <- build_environment_table(study_data)

    # 5e. Extract spatial predictors (reuse S1 functions)
    # hfp_get(), modis_get(), climate_get() from auxiliary_functions.R
    message("  Extracting spatial predictors (HFP, MODIS, climate)...")
    coord_unique <- coord %>%
      distinct(site, x, y)  # one coordinate per site

    hfp_data <- hfp_get(coord_unique)

    # For MODIS we need year info — pass study start/end from metadata
    study_meta  <- metadata %>% filter(STUDY_ID == study_id)
    modis_data  <- tryCatch(
      modis_get(coord_unique, dataset = as.character(study_id)),
      error = function(e) {
        message("  MODIS extraction failed: ", conditionMessage(e))
        NULL
      }
    )

    clim_data <- climate_get(coord_unique)

    predictors <- list(hfp_data, modis_data, clim_data) %>%
      compact() %>%
      reduce(full_join, by = "site") %>%
      # Add YEAR as an explicit temporal predictor for GDM
      left_join(env %>% select(site, YEAR), by = "site")

    # 5f. Assemble and quality-filter
    clean_data <- assemble_clean_data(
      comm_raw   = comm_raw,
      traits     = avonet,
      coord      = coord,
      env        = env,
      predictors = predictors
    )

    if (is.null(clean_data)) {
      message(glue("  Skipping {study_id}: data too sparse after quality filtering."))
      next
    }

    message(glue(
      "  Final: {nrow(clean_data$comm)} sites, ",
      "{ncol(clean_data$comm)} species, ",
      "{ncol(clean_data$trait)} traits"
    ))

    # 5g. Save
    saveRDS(clean_data, out_path)
    message(glue("  Saved: {out_path}"))

  }, error = function(e) {
    message(glue("  ERROR in study {study_id}: {conditionMessage(e)}"))
  })
}

message("\nSA1 complete. Processed files saved to: ", proc_dir)
