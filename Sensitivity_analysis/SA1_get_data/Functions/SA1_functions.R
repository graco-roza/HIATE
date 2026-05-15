###############################################################################
# SCRIPT NAME: SA1_functions.R
#
# DESCRIPTION:
#   Helper functions for downloading, cleaning, and formatting BioTime bird
#   data and AVONET trait data into the pipeline's standard clean RDS format.
#
# AUTHOR: Caio Graco-Roza
# LAST UPDATED: 2026-05-15
###############################################################################

# ── 1. BioTime utilities ──────────────────────────────────────────────────────

#' Filter BioTime assemblage data to bird studies with sufficient coverage
#'
#' @param biotime_data  Data frame: raw BioTime assemblage table.
#' @param metadata      Data frame: BioTime metadata table.
#' @param min_years     Minimum number of distinct years required per study.
#' @param min_plots     Minimum number of distinct plots required per study.
#' @return Filtered data frame (birds only, meeting coverage thresholds).
filter_bird_studies <- function(biotime_data, metadata,
                                min_years = 5, min_plots = 10) {
  bird_ids <- metadata %>%
    filter(TAXA == "Birds") %>%
    pull(STUDY_ID)

  biotime_data %>%
    filter(STUDY_ID %in% bird_ids) %>%
    group_by(STUDY_ID) %>%
    filter(
      n_distinct(YEAR)        >= min_years,
      n_distinct(SAMPLE_DESC) >= min_plots
    ) %>%
    ungroup()
}

#' Build a site × species abundance matrix from long-format BioTime records.
#'
#' Sites are defined as unique SAMPLE_DESC × YEAR combinations.
#' Abundances are summed when multiple records exist for the same site–species.
#'
#' @param study_data  Data frame: BioTime records for a single study.
#' @return Wide data frame with rownames = site_id and columns = species.
build_community_matrix <- function(study_data) {
  study_data %>%
    mutate(
      site_id = paste(STUDY_ID, SAMPLE_DESC, YEAR, sep = "_"),
      # Use abundance when available, otherwise biomass
      value = if_else(!is.na(ABUNDANCE) & ABUNDANCE > 0,
                      ABUNDANCE, coalesce(BIOMASS, 1))
    ) %>%
    group_by(site_id, ID_SPECIES) %>%
    summarise(value = sum(value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = ID_SPECIES, values_from = value, values_fill = 0) %>%
    column_to_rownames("site_id")
}

#' Extract plot-level coordinates for each site (SAMPLE_DESC × YEAR).
#'
#' @param study_data  Data frame: BioTime records for a single study.
#' @return Tibble with columns: site, x (lon), y (lat).
extract_coordinates <- function(study_data) {
  study_data %>%
    mutate(site_id = paste(STUDY_ID, SAMPLE_DESC, YEAR, sep = "_")) %>%
    group_by(site_id) %>%
    summarise(
      x = mean(LONGITUDE, na.rm = TRUE),
      y = mean(LATITUDE,  na.rm = TRUE),
      .groups = "drop"
    ) %>%
    rename(site = site_id) %>%
    drop_na(x, y)
}

#' Build a minimal environment table (YEAR as temporal predictor).
#'
#' @param study_data  Data frame: BioTime records for a single study.
#' @return Tibble with columns: site, YEAR.
build_environment_table <- function(study_data) {
  study_data %>%
    mutate(site_id = paste(STUDY_ID, SAMPLE_DESC, YEAR, sep = "_")) %>%
    distinct(site_id, YEAR) %>%
    rename(site = site_id)
}

# ── 2. AVONET utilities ───────────────────────────────────────────────────────

#' Select and scale the AVONET morphological traits used in this analysis.
#'
#' Traits follow Tobias et al. (2022, Functional Ecology):
#' foraging (beak), locomotion (tarsus, wing), body size (mass).
#'
#' @param avonet  Data frame: raw AVONET table (BirdLife taxonomy version).
#' @return Data frame with rownames = species and numeric trait columns.
prepare_avonet_traits <- function(avonet) {
  trait_cols <- c(
    "Beak.Length_Culmen",   # foraging depth
    "Beak.Width",           # foraging width
    "Beak.Depth",           # foraging depth
    "Tarsus.Length",        # locomotion / perching
    "Wing.Length",          # flight performance
    "Kipps.Distance",       # migration index
    "Secondary1",           # primary flight feathers
    "Hand.Wing.Index",      # aerial performance (Ks / Kc)
    "Tail.Length",          # manoeuvrability
    "Mass"                  # body size (log-transformed below)
  )

  avonet %>%
    select(Species1, all_of(trait_cols)) %>%
    filter(if_all(everything(), ~ !is.na(.))) %>%
    mutate(Mass = log1p(Mass)) %>%             # log-transform mass
    rename(species = Species1) %>%
    column_to_rownames("species") %>%
    data.frame()
}

#' Harmonise BioTime species names against the AVONET species list.
#'
#' Attempts exact match first; falls back to fuzzy matching via
#' stringdist (if available) for minor spelling differences.
#'
#' @param bt_species   Character vector of species names from BioTime.
#' @param av_species   Character vector of species names from AVONET.
#' @param max_dist     Maximum edit distance allowed in fuzzy matching.
#' @return Named character vector: BioTime name → AVONET name (NA if unmatched).
match_species_names <- function(bt_species, av_species, max_dist = 2) {
  # Exact match
  exact <- bt_species[bt_species %in% av_species]
  result <- setNames(
    ifelse(bt_species %in% av_species, bt_species, NA_character_),
    bt_species
  )

  # Fuzzy match for unmatched names (requires stringdist)
  unmatched <- bt_species[is.na(result)]
  if (length(unmatched) > 0 && requireNamespace("stringdist", quietly = TRUE)) {
    for (sp in unmatched) {
      dists <- stringdist::stringdist(sp, av_species, method = "lv")
      best  <- which.min(dists)
      if (dists[best] <= max_dist) result[sp] <- av_species[best]
    }
  }

  result
}

# ── 3. Predictor extraction (reuses S1 logic) ─────────────────────────────────

#' Extract Human Footprint, MODIS land cover, and climate for a set of sites.
#'
#' Thin wrapper that reuses the hfp_get(), modis_get(), and climate_get()
#' functions from S1_Preprocessing/Functions/auxiliary_functions.R.
#' Source that file before calling this function.
#'
#' @param coord       Tibble with columns: site, x, y.
#' @param study_id    Character: BioTime STUDY_ID (used for MODIS year range).
#' @param metadata    BioTime metadata data frame (provides START_YEAR, END_YEAR).
#' @return Tibble with columns: site, hfp_*, modis_*, het_*, Temp, Prec.
get_biotime_predictors <- function(coord, study_id, metadata) {
  study_meta <- metadata %>% filter(STUDY_ID == study_id)
  start_yr   <- study_meta$START_YEAR
  end_yr     <- study_meta$END_YEAR

  hfp   <- hfp_get(coord)
  modis <- modis_get(coord, dataset = study_id)
  clim  <- climate_get(coord)

  list(hfp, modis, clim) %>%
    reduce(full_join, by = "site")
}

# ── 4. Clean-data builder ─────────────────────────────────────────────────────

#' Assemble a single study's data into the pipeline's standard clean list.
#'
#' Applies the same quality filters as S1 clean_data():
#'   - keeps only sites with coordinates
#'   - keeps only species with AVONET traits
#'   - removes sites with < 3 species
#'   - removes species absent from all sites
#'
#' @param comm_raw  Wide community matrix (rownames = site_id).
#' @param traits    AVONET trait data frame (rownames = species).
#' @param coord     Tibble with columns: site, x, y.
#' @param env       Tibble with columns: site, YEAR (+ any other env vars).
#' @param predictors Tibble returned by get_biotime_predictors().
#' @return Named list: comm, trait, coord, env, predictors.
assemble_clean_data <- function(comm_raw, traits, coord, env, predictors) {
  # Keep only sites with coordinates and at least 3 species with trait data
  comm <- comm_raw %>%
    .[rownames(.) %in% coord$site, ] %>%
    dplyr::select(any_of(rownames(traits))) %>%
    .[vegan::specnumber(.) > 2, ] %>%
    dplyr::select(which(colSums(., na.rm = TRUE) > 0))

  if (nrow(comm) < 5 || ncol(comm) < 3) return(NULL)  # too sparse to be useful

  trait <- traits[rownames(traits) %in% colnames(comm), , drop = FALSE]
  coord <- coord %>% filter(site %in% rownames(comm))
  env   <- env   %>% filter(site %in% rownames(comm))
  pred  <- predictors %>% filter(site %in% rownames(comm))

  list(comm = comm, trait = trait, coord = coord, env = env, predictors = pred)
}
