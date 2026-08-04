###############################################################################
# 04_rarefy.R
# Sample-based rarefaction of gridded community matrices
#
# For each study, rarefaction target = minimum number of distinct SAMPLE_DESC
# records across all gridded site×years (= 1 for 11/12 studies; 4 for study 768).
#
# Fast vectorized approach (no R loop over resamples):
#   1. Pre-aggregate raw records to (siteID, YEAR, SAMPLE_DESC, species) level
#   2. Generate ALL N_RESAMP random sample choices at once using sapply()
#      → one matrix of integers, no dplyr inside a loop
#   3. Single left_join to look up species abundances for chosen samples
#   4. One group_by/summarise to average across resamples
#   Processing is done in chunks of CHUNK_SIZE resamples to cap RAM usage.
#
# Fractional abundances are correct: downstream analyses use Hellinger
# transformation which normalises row totals, making absolute scale irrelevant.
#
# Studies where every site×year already has exactly 1 sample skip resampling
# and go straight to aggregation.
#
# Run from the HIATE root directory (Analysis/HIATE).
#
# INPUT : S8_Sensitivity_analysis/temporal_validation/data/intermediate/{STUDY_ID}/community.csv
#         S8_Sensitivity_analysis/environmental_predictors/biotime_v2_rawdata_2025.rds
# OUTPUT: S8_Sensitivity_analysis/temporal_validation/data/intermediate/{STUDY_ID}/community.csv
#         S8_Sensitivity_analysis/temporal_validation/data/metadata/rarefy_log.csv
###############################################################################

suppressPackageStartupMessages(library(tidyverse))

set.seed(42)

sensitivity_dir <- "S8_Sensitivity_analysis"
predictor_dir   <- file.path(sensitivity_dir, "environmental_predictors")
temporal_dir    <- file.path(sensitivity_dir, "temporal_validation")
data_dir        <- file.path(temporal_dir, "data", "intermediate")
metadata_dir    <- file.path(temporal_dir, "data", "metadata")
dir.create(metadata_dir, showWarnings = FALSE, recursive = TRUE)
N_RESAMP   <- 999
CHUNK_SIZE <- 100          # resamples per chunk — tunes RAM vs speed
CELL_SIZE  <- 1 / 24

study_ids <- list.dirs(data_dir, full.names = FALSE, recursive = FALSE) %>%
  setdiff("predictors_by_year") %>% as.integer() %>% sort()

# ── Load and grid raw data once ───────────────────────────────────────────────
message("Loading raw BioTIME data...")
raw <- readRDS(file.path(predictor_dir, "biotime_v2_rawdata_2025.rds")) %>%
  filter(STUDY_ID %in% study_ids,
         resolution %in% c("species", "genus/sp"),
         YEAR %in% 2000:2018) %>%
  mutate(
    cell_lat = floor(LATITUDE  / CELL_SIZE) * CELL_SIZE,
    cell_lon = floor(LONGITUDE / CELL_SIZE) * CELL_SIZE,
    siteID   = paste(round(cell_lat, 6), round(cell_lon, 6), sep = "_")
  ) %>%
  select(STUDY_ID, siteID, YEAR, SAMPLE_DESC, valid_name, ABUNDANCE)
message("Done.")

# ── Per-study rarefaction ─────────────────────────────────────────────────────
report <- map_dfr(study_ids, function(sid) {

  t0 <- proc.time()[3]
  message(glue::glue("\n── Study {sid} ──"))

  env_path  <- file.path(data_dir, sid, "environment.csv")
  comm_path <- file.path(data_dir, sid, "community.csv")

  qual_sy <- read_csv(env_path, show_col_types = FALSE) %>%
    select(siteID, YEAR)

  raw_s <- raw %>%
    filter(STUDY_ID == sid) %>%
    semi_join(qual_sy, by = c("siteID", "YEAR"))

  # ── Pre-aggregate to (siteID, YEAR, SAMPLE_DESC, species) ──────────────────
  samp_sp <- raw_s %>%
    group_by(siteID, YEAR, SAMPLE_DESC, valid_name) %>%
    summarise(ABUNDANCE = sum(ABUNDANCE, na.rm = TRUE), .groups = "drop")

  # Integer key per SAMPLE_DESC within site×year
  samp_key <- samp_sp %>%
    distinct(siteID, YEAR, SAMPLE_DESC) %>%
    group_by(siteID, YEAR) %>%
    mutate(samp_int = row_number()) %>%
    ungroup()

  samp_sp2 <- samp_sp %>%
    left_join(samp_key, by = c("siteID", "YEAR", "SAMPLE_DESC")) %>%
    select(siteID, YEAR, samp_int, valid_name, ABUNDANCE)

  sy_info <- samp_key %>%
    count(siteID, YEAR, name = "n_samp")

  n_min <- min(sy_info$n_samp)
  n_sy  <- nrow(sy_info)
  message(glue::glue("  n_min={n_min}  site×years={n_sy}"))

  # ── Skip resampling if every site×year has exactly 1 sample ────────────────
  if (max(sy_info$n_samp) == 1) {
    message("  All site×years have 1 sample — no resampling needed")
    comm_rarefied <- samp_sp2 %>%
      select(siteID, YEAR, valid_name, ABUNDANCE) %>%
      filter(!is.na(valid_name), ABUNDANCE > 0) %>%
      pivot_wider(names_from  = valid_name,
                  values_from = ABUNDANCE,
                  values_fill = 0)
    write_csv(comm_rarefied, comm_path)
    message(glue::glue("  → {round(proc.time()[3]-t0)}s"))
    return(tibble(STUDY_ID=sid, n_min_samples=1L, skipped=TRUE,
                  siteyears_out=nrow(comm_rarefied),
                  species_out=ncol(comm_rarefied)-2L))
  }

  # ── Chunked vectorized resampling ───────────────────────────────────────────
  n_chunks   <- ceiling(N_RESAMP / CHUNK_SIZE)
  chunks     <- split(seq_len(N_RESAMP),
                      ceiling(seq_len(N_RESAMP) / CHUNK_SIZE))
  running    <- NULL   # accumulates (siteID, YEAR, valid_name, total_abund)

  for (ch in seq_along(chunks)) {
    n_r <- length(chunks[[ch]])

    if (n_min == 1) {
      # One random samp_int per (site×year, resample) — pure vectorized
      # sapply returns matrix: n_r rows × n_sy cols (column = one site×year)
      choices_mat <- sapply(sy_info$n_samp,
                            function(ns) sample.int(ns, n_r, replace = TRUE))
      choices_long <- tibble(
        siteID   = rep(sy_info$siteID, each = n_r),
        YEAR     = rep(sy_info$YEAR,   each = n_r),
        samp_int = as.integer(choices_mat)   # column-major matches rep(...each)
      )
    } else {
      # n_min > 1: still vectorized per site×year, n_min draws each
      choices_long <- map_dfr(seq_len(n_sy), function(i) {
        ns <- sy_info$n_samp[i]
        tibble(
          siteID   = sy_info$siteID[i],
          YEAR     = sy_info$YEAR[i],
          samp_int = as.integer(
            replicate(n_r, sample.int(ns, n_min, replace = FALSE)))
        )
      })
    }

    chunk_sums <- choices_long %>%
      left_join(samp_sp2, by = c("siteID", "YEAR", "samp_int"),
                relationship = "many-to-many") %>%
      filter(!is.na(valid_name)) %>%
      group_by(siteID, YEAR, valid_name) %>%
      summarise(total = sum(ABUNDANCE, na.rm = TRUE), .groups = "drop")

    running <- if (is.null(running)) {
      chunk_sums
    } else {
      bind_rows(running, chunk_sums) %>%
        group_by(siteID, YEAR, valid_name) %>%
        summarise(total = sum(total), .groups = "drop")
    }

    message(glue::glue("  chunk {ch}/{n_chunks} done"), appendLF = FALSE)
  }

  comm_rarefied <- running %>%
    mutate(ABUNDANCE = total / N_RESAMP) %>%
    filter(ABUNDANCE > 0) %>%
    select(-total) %>%
    pivot_wider(names_from  = valid_name,
                values_from = ABUNDANCE,
                values_fill = 0)

  write_csv(comm_rarefied, comm_path)

  message(glue::glue(
    "\n  Done: {n_distinct(comm_rarefied$siteID)} sites, ",
    "{n_distinct(comm_rarefied$YEAR)} years, ",
    "{ncol(comm_rarefied)-2} species — {round(proc.time()[3]-t0)}s"
  ))

  tibble(STUDY_ID=sid, n_min_samples=n_min, skipped=FALSE,
         siteyears_out=nrow(comm_rarefied),
         species_out=ncol(comm_rarefied)-2L)
})

# ── Save log ──────────────────────────────────────────────────────────────────
write_csv(report, file.path(metadata_dir, "rarefy_log.csv"))
cat("\n── Rarefaction summary ──\n")
print(report, n = Inf)
message("Done.")
