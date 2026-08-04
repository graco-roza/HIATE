###############################################################################
# 01_select_studies.R
# Select qualifying BioTIME bird studies and export community + coordinate files
#
# Criteria:
#   - Terrestrial birds (TAXA == "Birds", REALM != "Marine")
#   - Species/genus resolution
#   - At least MIN_YEARS years within 2000–2018 where the number of distinct
#     sites in that year is >= MIN_SITES_PER_YEAR (gaps between years allowed)
#
# Data exported covers only the years meeting the site threshold.
# No rarefaction, no gridding. Sites defined by unique lat/lon per study.
#
# Run from the HIATE root directory (Analysis/HIATE).
#
# OUTPUT (one subfolder per study under
# S8_Sensitivity_analysis/temporal_validation/data/intermediate/):
#   community.csv   - wide format: rows=site x year, columns=species
#   environment.csv - site x year skeleton (siteID, YEAR, LATITUDE, LONGITUDE)
#                     for later raster extraction
###############################################################################

library(tidyverse)

sensitivity_dir <- "S8_Sensitivity_analysis"
predictor_dir   <- file.path(sensitivity_dir, "environmental_predictors")
out_dir         <- file.path(sensitivity_dir, "temporal_validation", "data", "intermediate")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

HFP_YEARS <- 2000:2018
MIN_YEARS <- 5
MIN_SITES_PER_YEAR <- 10

# ── Load ----------------------------------------------------------------------
biotime_raw <- readRDS(file.path(predictor_dir, "biotime_v2_rawdata_2025.rds"))
metadata    <- read_csv(file.path(predictor_dir, "biotime_v2_metadata_2025.csv"),
                        show_col_types = FALSE)

# ── Filter metadata -----------------------------------------------------------
meta_birds <- metadata %>%
  filter(TAXA == "Birds", REALM != "Marine")

# ── Filter raw data -----------------------------------------------------------
raw_birds <- biotime_raw %>%
  filter(
    STUDY_ID   %in% meta_birds$STUDY_ID,
    resolution %in% c("species", "genus/sp"),
    YEAR       %in% HFP_YEARS
  )

# ── Apply study-level criteria ------------------------------------------------
# Step 1: per study×year site counts; keep years that meet the site threshold
qualifying_years <- raw_birds %>%
  mutate(siteID = paste(round(LATITUDE, 4), round(LONGITUDE, 4), sep = "_")) %>%
  group_by(STUDY_ID, YEAR) %>%
  summarise(n_sites = n_distinct(siteID), .groups = "drop") %>%
  filter(n_sites >= MIN_SITES_PER_YEAR) %>%
  group_by(STUDY_ID) %>%
  filter(n() >= MIN_YEARS) %>%                       # ≥5 such years (gaps allowed)
  ungroup() %>%
  select(STUDY_ID, YEAR)

# Step 2: exclude studies with grain/extraction mismatch
# Study 195 (BBS NA): each site is a 25-mile transect stored as a single point;
# a 2km buffer around that point is not representative of the surveyed area.
EXCLUDE_IDS <- c(195L)

qualifying_years <- qualifying_years %>%
  filter(!STUDY_ID %in% EXCLUDE_IDS)

# Step 3: restrict raw data to qualifying study×year combinations
qualifying <- raw_birds %>%
  mutate(siteID = paste(round(LATITUDE, 4), round(LONGITUDE, 4), sep = "_")) %>%
  semi_join(qualifying_years, by = c("STUDY_ID", "YEAR"))

study_ids <- unique(qualifying$STUDY_ID)
message(glue::glue("{length(study_ids)} studies qualify: {paste(sort(study_ids), collapse=', ')}"))

# ── Export per study ----------------------------------------------------------
for (sid in study_ids) {

  d <- qualifying %>% filter(STUDY_ID == sid)  # siteID already present

  # Community matrix: aggregate to siteID × YEAR × species, then widen
  comm_wide <- d %>%
    group_by(siteID, YEAR, valid_name) %>%
    summarise(ABUNDANCE = sum(ABUNDANCE, na.rm = TRUE), .groups = "drop") %>%
    filter(!is.na(ABUNDANCE), ABUNDANCE > 0) %>%
    pivot_wider(names_from = valid_name, values_from = ABUNDANCE, values_fill = 0)

  # Environmental matrix: site×year skeleton for raster extraction
  env <- d %>%
    group_by(siteID, YEAR) %>%
    summarise(LATITUDE  = mean(LATITUDE,  na.rm = TRUE),
              LONGITUDE = mean(LONGITUDE, na.rm = TRUE),
              .groups = "drop") %>%
    arrange(siteID, YEAR)

  # Save
  study_dir <- file.path(out_dir, as.character(sid))
  dir.create(study_dir, showWarnings = FALSE)

  write_csv(comm_wide, file.path(study_dir, "community.csv"))
  write_csv(env,       file.path(study_dir, "environment.csv"))

  message(glue::glue("  Study {sid}: {n_distinct(d$siteID)} sites, {n_distinct(d$YEAR)} years ({min(d$YEAR)}-{max(d$YEAR)}), {n_distinct(d$valid_name)} species"))
}

message("Done.")
