###############################################################################
# 02_extract_predictors.R
# Extract environmental predictors for each qualifying single-study site×year
#
# Predictors (all with 2 km radial buffer):
#   mean_temp     — annual mean temperature  (TerraClimate tmax+tmin, °C × 0.1)
#   total_prec    — annual total precipitation (TerraClimate ppt, mm)
#   hfp           — Human Footprint index
#   hab_het       — habitat heterogeneity (Shannon entropy, ESA CCI LC)
#   human_lc_prop — proportion of human LC pixels (ESA CCI)
#
# Structure: outer loop over studies, inner loop over years within each study.
# Run from the HIATE root directory (Analysis/HIATE).
#
# Checkpoints: S8_Sensitivity_analysis/temporal_validation/data/intermediate/predictors_by_year/{STUDY_ID}_{year}.rds
# Output: predictor columns appended to each study's environment.csv
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(terra)
  library(sf)
  library(glue)
})

# ── Paths ---------------------------------------------------------------------
sensitivity_dir <- "S8_Sensitivity_analysis"
temporal_dir    <- file.path(sensitivity_dir, "temporal_validation")
predictor_dir   <- file.path(sensitivity_dir, "environmental_predictors")
data_dir        <- file.path(temporal_dir, "data", "intermediate")
tc_dir          <- file.path(predictor_dir, "terraclimate_data")
lc_dir          <- file.path(predictor_dir, "esacci_landcover")
hfp_dir         <- file.path(predictor_dir, "16571064")
ckpt_dir  <- file.path(data_dir,  "predictors_by_year")
dir.create(ckpt_dir, showWarnings = FALSE, recursive = TRUE)

# ── Constants -----------------------------------------------------------------
BUFFER_M         <- 2000L
TILE_DEG         <- 10
HUMAN_LC_CODES   <- c(10L, 11L, 12L, 20L, 30L, 190L)
LC_EXCLUDE_CODES <- c(210L)

lc_path <- function(yr) {
  if (yr <= 2015)
    file.path(lc_dir, glue("ESACCI-LC-L4-LCCS-Map-300m-P1Y-{yr}-v2.0.7.tif"))
  else
    file.path(lc_dir, glue("C3S-LC-L4-LCCS-Map-300m-P1Y-{yr}-v2.1.1.tif"))
}

# ── Helper: extract pixel values from a buffer set ---------------------------
# Returns a list of length nrow(sites): numeric vector of pixel values per site
extract_pixels <- function(rast_lyr, bufs_vect) {
  ex <- as.data.frame(terra::extract(rast_lyr, bufs_vect))
  id_col  <- ex[[1]]
  val_col <- ex[[2]]
  lapply(seq_len(max(id_col)), function(i) val_col[id_col == i])
}

# ── Study list ----------------------------------------------------------------
study_ids <- list.dirs(data_dir, full.names = FALSE, recursive = FALSE) %>%
  setdiff("predictors_by_year") %>%
  as.integer() %>%
  sort()

message(glue("Processing {length(study_ids)} studies: {paste(study_ids, collapse=', ')}"))

# ── Outer loop: studies -------------------------------------------------------
for (sid in study_ids) {

  env_path <- file.path(data_dir, sid, "environment.csv")
  env      <- read_csv(env_path, show_col_types = FALSE)

  # Skip if already fully extracted
  pred_cols <- c("mean_temp", "total_prec", "hfp", "hab_het", "human_lc_prop")
  if (all(pred_cols %in% names(env))) {
    message(glue("\nStudy {sid}: predictors already present — skipping"))
    next
  }

  years <- sort(unique(env$YEAR))
  message(glue("\n── Study {sid} ({nrow(env)} site×years, {length(years)} years) ──"))

  pred_rows <- vector("list", length(years))

  # ── Inner loop: years -------------------------------------------------------
  for (yi in seq_along(years)) {
    yr       <- years[yi]
    sites_yr <- env %>% filter(YEAR == yr)
    ckpt     <- file.path(ckpt_dir, glue("{sid}_{yr}.rds"))

    if (file.exists(ckpt)) {
      pred_rows[[yi]] <- readRDS(ckpt)
      message(glue("  [{yi}/{length(years)}] {yr}: checkpoint ({nrow(sites_yr)} sites)"))
      next
    }

    t0 <- proc.time()[3]
    message(glue("  [{yi}/{length(years)}] {yr}: {nrow(sites_yr)} sites"), appendLF = FALSE)

    pad_deg <- (BUFFER_M / 111000) * 2

    # 2km buffers
    bufs_wgs <- sites_yr %>%
      st_as_sf(coords = c("LONGITUDE", "LATITUDE"), crs = 4326) %>%
      st_transform(3857) %>%
      st_buffer(BUFFER_M) %>%
      st_transform(4326)
    bufs_v <- vect(bufs_wgs)

    row_out <- sites_yr %>% select(siteID, YEAR, LONGITUDE, LATITUDE)

    # ── TerraClimate -----------------------------------------------------------
    message("  TC", appendLF = FALSE)
    tc_lyr <- tryCatch(
      c(rast(file.path(tc_dir, "tmax", glue("TerraClimate_tmax_{yr}.nc"))),
        rast(file.path(tc_dir, "tmin", glue("TerraClimate_tmin_{yr}.nc"))),
        rast(file.path(tc_dir, "ppt",  glue("TerraClimate_ppt_{yr}.nc")))),
      error = function(e) { message(" MISSING"); NULL }
    )

    if (!is.null(tc_lyr)) {
      ex_tc    <- as.data.frame(terra::extract(tc_lyr, bufs_v))
      tc_id    <- ex_tc[[1]]
      tc_vals  <- ex_tc[, -1, drop = FALSE]
      tc_means <- map_dfr(seq_len(nrow(sites_yr)), function(i)
        as.data.frame(t(colMeans(tc_vals[tc_id == i, , drop = FALSE], na.rm = TRUE))))
      tmax_m <- as.matrix(tc_means[, 1:12])
      tmin_m <- as.matrix(tc_means[, 13:24])
      ppt_m  <- as.matrix(tc_means[, 25:36])
      row_out <- row_out %>% mutate(
        mean_temp  = rowMeans((tmax_m + tmin_m) / 2, na.rm = TRUE),
        total_prec = rowSums(ppt_m, na.rm = TRUE)
      )
      row_out$mean_temp[is.nan(row_out$mean_temp)]   <- NA_real_
      row_out$total_prec[is.nan(row_out$total_prec)] <- NA_real_
    } else {
      row_out <- row_out %>% mutate(mean_temp = NA_real_, total_prec = NA_real_)
    }

    # ── HFP -------------------------------------------------------------------
    message("  HFP", appendLF = FALSE)
    hfp_lyr <- tryCatch(
      rast(glue("/vsizip/{hfp_dir}/hfp{yr}.zip/hfp{yr}.tif")),
      error = function(e) { message(" MISSING"); NULL }
    )

    if (!is.null(hfp_lyr)) {
      bufs_hfp <- vect(st_transform(bufs_wgs, st_crs(crs(hfp_lyr))))
      hfp_crop <- tryCatch(
        crop(hfp_lyr, ext(bufs_hfp)),
        error = function(e) { message(" crop-fail"); NULL }
      )
      if (!is.null(hfp_crop)) {
        v <- values(hfp_crop); v[is.infinite(v)] <- NA; values(hfp_crop) <- v
        ex_hfp  <- as.data.frame(terra::extract(hfp_crop, bufs_hfp))
        hfp_id  <- ex_hfp[[1]]; hfp_val <- ex_hfp[[2]]
        hfp_val[is.infinite(hfp_val)] <- NA_real_
        row_out <- row_out %>% mutate(
          hfp = vapply(seq_len(nrow(sites_yr)), function(i) {
            px <- hfp_val[hfp_id == i]; px <- px[!is.na(px)]
            if (length(px) == 0) NA_real_ else mean(px)
          }, numeric(1))
        )
      } else { row_out <- row_out %>% mutate(hfp = NA_real_) }
    } else   { row_out <- row_out %>% mutate(hfp = NA_real_) }

    # ── ESA CCI Land Cover ----------------------------------------------------
    message("  LC", appendLF = FALSE)
    lc_lyr <- tryCatch(rast(lc_path(yr)), error = function(e) { message(" MISSING"); NULL })

    if (!is.null(lc_lyr)) {
      sites_yr_idx <- sites_yr %>%
        mutate(.i   = seq_len(n()),
               tile = paste(floor(LONGITUDE / TILE_DEG),
                            floor(LATITUDE  / TILE_DEG), sep = "_"))
      tiles           <- split(sites_yr_idx, sites_yr_idx$tile)
      lc_metrics_list <- vector("list", nrow(sites_yr))

      for (tile in tiles) {
        tile_bb <- ext(
          min(tile$LONGITUDE) - pad_deg, max(tile$LONGITUDE) + pad_deg,
          min(tile$LATITUDE)  - pad_deg, max(tile$LATITUDE)  + pad_deg
        )
        lc_crop <- tryCatch(crop(lc_lyr, tile_bb), error = function(e) NULL)
        if (is.null(lc_crop)) {
          for (i in tile$.i)
            lc_metrics_list[[i]] <- tibble(hab_het = NA_real_, human_lc_prop = NA_real_)
          next
        }
        tile_bufs <- bufs_v[tile$.i]
        ex_tile   <- as.data.frame(terra::extract(lc_crop, tile_bufs))
        tile_id   <- ex_tile[[1]]; tile_val <- ex_tile[[2]]

        for (j in seq_len(nrow(tile))) {
          px <- tile_val[tile_id == j]
          px <- px[!is.na(px) & !px %in% LC_EXCLUDE_CODES]
          lc_metrics_list[[tile$.i[j]]] <- if (length(px) == 0) {
            tibble(hab_het = NA_real_, human_lc_prop = NA_real_)
          } else {
            freq    <- table(px) / length(px)
            tibble(hab_het       = if (length(freq) == 1) 0 else -sum(freq * log(freq)),
                   human_lc_prop = mean(px %in% HUMAN_LC_CODES))
          }
        }
        rm(lc_crop, ex_tile); gc()
      }
      row_out <- bind_cols(row_out, bind_rows(lc_metrics_list))
    } else {
      row_out <- row_out %>% mutate(hab_het = NA_real_, human_lc_prop = NA_real_)
    }

    saveRDS(row_out, ckpt)
    pred_rows[[yi]] <- row_out
    message(glue("  → {round(proc.time()[3] - t0)}s"))
  }  # end year loop

  # ── Write predictor columns back to environment.csv -----------------------
  preds <- bind_rows(compact(pred_rows)) %>%
    select(siteID, YEAR, mean_temp, total_prec, hfp, hab_het, human_lc_prop)

  env_out <- env %>%
    select(-any_of(pred_cols)) %>%       # drop if partially present from a prior run
    left_join(preds, by = c("siteID", "YEAR"))

  write_csv(env_out, env_path)

  na_pct <- function(x) round(mean(is.na(x)) * 100, 1)
  message(glue(
    "  Study {sid} done. NA%: ",
    "temp={na_pct(env_out$mean_temp)} ",
    "prec={na_pct(env_out$total_prec)} ",
    "hfp={na_pct(env_out$hfp)} ",
    "lc={na_pct(env_out$hab_het)}"
  ))

}  # end study loop

message("\nAll studies done.")
