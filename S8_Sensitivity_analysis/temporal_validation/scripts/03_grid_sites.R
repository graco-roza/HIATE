###############################################################################
# 03_grid_sites.R
# Snap sites to a 1/24° grid (~4.6 km, matching TerraClimate resolution)
#
# Logic per study:
#   1. Assign every siteID to a grid cell by flooring lat/lon to 1/24°
#   2. Within each cell×year: sum species abundances, average coordinates
#      and all extracted predictor values
#   3. Overwrite community.csv and environment.csv with the gridded versions
#   4. Report sites before/after per study
#
# The new siteID is "cellLat_cellLon" (the south-west corner of the 1/24° cell).
# Original siteIDs are NOT preserved — run this before rarefaction.
# Run from the HIATE root directory (Analysis/HIATE).
###############################################################################

suppressPackageStartupMessages(library(tidyverse))

sensitivity_dir <- "S8_Sensitivity_analysis"
data_dir        <- file.path(sensitivity_dir, "temporal_validation", "data", "intermediate")
CELL_SIZE <- 1 / 24   # degrees

study_ids <- list.dirs(data_dir, full.names = FALSE, recursive = FALSE) %>%
  setdiff("predictors_by_year") %>% as.integer() %>% sort()

pred_cols <- c("mean_temp", "total_prec", "hfp", "hab_het", "human_lc_prop")

report <- map_dfr(study_ids, function(sid) {

  comm_path <- file.path(data_dir, sid, "community.csv")
  env_path  <- file.path(data_dir, sid, "environment.csv")

  comm <- read_csv(comm_path, show_col_types = FALSE)
  env  <- read_csv(env_path,  show_col_types = FALSE)

  sites_before <- n_distinct(env$siteID)
  siteyears_before <- nrow(env)

  # ── Assign grid cell IDs ───────────────────────────────────────────────────
  assign_cell <- function(df) {
    df %>% mutate(
      cell_lat  = floor(LATITUDE  / CELL_SIZE) * CELL_SIZE,
      cell_lon  = floor(LONGITUDE / CELL_SIZE) * CELL_SIZE,
      siteID_new = paste(round(cell_lat, 6), round(cell_lon, 6), sep = "_")
    )
  }

  # ── Grid environment ───────────────────────────────────────────────────────
  env_grid <- env %>%
    assign_cell() %>%
    group_by(siteID_new, YEAR) %>%
    summarise(
      LATITUDE  = mean(LATITUDE,  na.rm = TRUE),
      LONGITUDE = mean(LONGITUDE, na.rm = TRUE),
      across(any_of(pred_cols), \(x) mean(x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    rename(siteID = siteID_new)

  # ── Grid community matrix ──────────────────────────────────────────────────
  # community.csv has no coordinates — pull new siteID from the gridded env
  spp_cols <- setdiff(names(comm), c("siteID", "YEAR"))

  # Map old siteID → new gridded siteID via env (before gridding)
  site_map <- env %>%
    assign_cell() %>%
    distinct(siteID_old = siteID, YEAR,
             cell_lat, cell_lon,
             siteID_new = paste(round(cell_lat, 6), round(cell_lon, 6), sep = "_"))

  comm_grid <- comm %>%
    left_join(site_map %>% select(siteID_old, YEAR, siteID_new),
              by = c("siteID" = "siteID_old", "YEAR")) %>%
    select(-siteID) %>%
    rename(siteID = siteID_new) %>%
    pivot_longer(cols = all_of(spp_cols),
                 names_to  = "species",
                 values_to = "abundance") %>%
    group_by(siteID, YEAR, species) %>%
    summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
    filter(abundance > 0) %>%
    pivot_wider(names_from  = species,
                values_from = abundance,
                values_fill = 0)

  # ── Overwrite files ────────────────────────────────────────────────────────
  write_csv(comm_grid, comm_path)
  write_csv(env_grid,  env_path)

  sites_after     <- n_distinct(env_grid$siteID)
  siteyears_after <- nrow(env_grid)

  tibble(
    STUDY_ID          = sid,
    sites_before      = sites_before,
    sites_after       = sites_after,
    sites_lost        = sites_before - sites_after,
    pct_lost          = round((1 - sites_after / sites_before) * 100, 1),
    siteyears_before  = siteyears_before,
    siteyears_after   = siteyears_after
  )
})

cat("\n── Gridding summary (1/24° ≈ 4.6 km) ──\n")
print(report, n = Inf)
message("\nDone.")
