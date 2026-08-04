###############################################################################
# 05_run_bbgdm.R
# Compute Podani abundance beta diversity and fit BBGDM — per study
#
# Three models per study:
#   Model A — Annual SFT   : one Brepl matrix per year → one BBGDM per year
#   Model B — Spatio-temporal : every site×year is its own row; all pairwise
#                             comparisons retained (between- and within-site,
#                             same- and cross-year); YEAR enters as a predictor
#   Model C — Temporal      : site×year rows, within-site pairs only
#                             (within_site = TRUE), YEAR as additional predictor
#
# All models use 999 Bayesian bootstrap replicates.
# No site×year subsampling — run on Puhti for large studies if needed.
# Checkpoints written per study × model so the script is safely resumable.
#
# Run from the HIATE root directory (Analysis/HIATE) for local execution.
# Puhti array jobs can still provide PROJ_ROOT and DATA_DIR explicitly.
#
# INPUT : S8_Sensitivity_analysis/temporal_validation/data/intermediate/{STUDY_ID}/community.csv
#         S8_Sensitivity_analysis/temporal_validation/data/intermediate/{STUDY_ID}/environment.csv
# OUTPUT: S8_Sensitivity_analysis/temporal_validation/outputs/models/{STUDY_ID}/
#           model_a_{year}.rds            (one per year)
#           model_b_sft.rds
#           model_c_temporal.rds
#           summary_a.csv                 (tidy per-year summaries, all years)
#           summary_bc.csv                (tidy summary for models B and C)
###############################################################################

puhti_library <- "/projappl/project_2004932/project_rpackages_4.4.0"
if (dir.exists(puhti_library)) {
  .libPaths(c(puhti_library, .libPaths()))
}

# ── Install missing packages (runs once, skips if already present) -------------
pkgs <- c("tidyverse", "vegan", "gdm", "gtools", "Hmisc", "glue")
missing <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(missing) > 0) {
  message("Installing missing packages: ", paste(missing, collapse = ", "))
  install_library <- if (dir.exists(puhti_library)) puhti_library else .libPaths()[1]
  install.packages(missing, repos = "https://cloud.r-project.org",
                   lib = install_library)
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(gdm)
  library(gtools)
  library(Hmisc)
  library(glue)
})

# ── Command-line arguments (used when submitted as a Puhti array job) ──────────
# Usage: Rscript 05_run_bbgdm.R <STUDY_ID>
# Local defaults assume the script is launched from the HIATE root.
cli_args  <- commandArgs(trailingOnly = TRUE)

# project_root: HIATE root when run locally, Puhti root when submitted on HPC.
proj_root <- Sys.getenv(
  "PROJ_ROOT",
  unset = "."
)

# If a specific study ID is supplied run only that study; otherwise run all.
cli_study_id <- if (length(cli_args) >= 1) as.integer(cli_args[1]) else NULL

# The same repository-relative layout is used locally and on Puhti.
helpers_path <- file.path(
  proj_root, "S8_Sensitivity_analysis", "temporal_validation",
  "functions", "helper_functions.R"
)
stopifnot("Cannot find temporal-validation helper functions" = file.exists(helpers_path))
source(helpers_path)

get_predictor_ranges <- function(pred_df) {
  mkr <- function(x) c(min = min(x, na.rm = TRUE),
                        med = median(x, na.rm = TRUE),
                        max = max(x, na.rm = TRUE))
  rng <- list(
    hfp           = mkr(pred_df$hfp),
    mean_temp     = mkr(pred_df$mean_temp),
    total_prec    = mkr(pred_df$total_prec),
    hab_het       = mkr(pred_df$hab_het),
    human_lc_prop = mkr(pred_df$human_lc_prop)
  )
  if ("YEAR" %in% names(pred_df)) rng[["YEAR"]] <- mkr(pred_df$YEAR)
  rng
}

data_dir <- Sys.getenv(
  "DATA_DIR",
  unset = file.path(proj_root, "S8_Sensitivity_analysis", "temporal_validation", "data", "intermediate")
)
model_dir <- Sys.getenv(
  "MODEL_DIR",
  unset = file.path(proj_root, "S8_Sensitivity_analysis", "temporal_validation", "outputs", "models")
)
dir.create(model_dir, showWarnings = FALSE, recursive = TRUE)
N_BOOT         <- 999    # bootstraps for all models
MIN_SITES      <- 10     # minimum sites to fit a model
MIN_TEMP_YEARS <- 2      # minimum years per site for Model C

pred_cols <- c("mean_temp", "total_prec", "hfp", "hab_het", "human_lc_prop")

all_study_ids <- list.dirs(data_dir, full.names = FALSE, recursive = FALSE) %>%
  setdiff("predictors_by_year") %>% as.integer() %>% sort()

# When a single study ID is passed on the command line (HPC array job),
# run only that study; otherwise run all.
study_ids <- if (!is.null(cli_study_id)) {
  stopifnot("Requested study ID not found in data/" =
              cli_study_id %in% all_study_ids)
  cli_study_id
} else {
  all_study_ids
}

# ── Helpers ───────────────────────────────────────────────────────────────────

# make_tab() uses "-" as the site-pair separator and strips "-" from site names
# via gsub("-","_",...). Our coordinate-based siteIDs contain "-" for negative
# values (e.g. "-22.25_29.25"), which breaks the match against the pred table.
# Fix: replace "-" with "m" in siteIDs before any BBGDM call, consistently in
# both the community matrix rownames and the pred table site column.
sanitize_id <- function(x) gsub("-", "m", x)

# Drop sites with incomplete predictors; drop species absent from survivors.
# Also sanitizes siteIDs in both matrix rownames and env data frame so that
# "-" (negative coordinate sign) never conflicts with make_tab()'s separator.
align <- function(comm_mat, env_df, site_col = "siteID") {
  env_ok   <- env_df %>%
    mutate(across(all_of(site_col), sanitize_id)) %>%
    filter(if_all(all_of(pred_cols), ~ !is.na(.x)))
  rownames(comm_mat) <- sanitize_id(rownames(comm_mat))
  sites_ok <- intersect(rownames(comm_mat), env_ok[[site_col]])
  if (length(sites_ok) < MIN_SITES) return(NULL)
  comm_ok  <- comm_mat[sites_ok, colSums(comm_mat[sites_ok, ] > 0) > 0, drop = FALSE]
  list(comm = comm_ok,
       env  = env_ok %>% filter(.data[[site_col]] %in% sites_ok))
}

# Build make_tab()-ready predictor table (optionally include YEAR).
# site IDs are already sanitized by align(); this just renames columns.
pred_table <- function(env_df, site_col = "siteID", with_year = FALSE) {
  df <- env_df %>%
    rename(site = !!site_col, x = LONGITUDE, y = LATITUDE) %>%
    select(site, x, y, all_of(pred_cols))
  if (with_year) df <- df %>% mutate(YEAR = env_df$YEAR)
  as.data.frame(df)
}

# ── Main loop ─────────────────────────────────────────────────────────────────
for (sid in study_ids) {

  message(glue("\n{strrep('=',60)}\nStudy {sid}\n{strrep('=',60)}"))

  comm_path  <- file.path(data_dir, sid, "community.csv")
  env_path   <- file.path(data_dir, sid, "environment.csv")
  bbgdm_dir  <- file.path(model_dir, sid)
  dir.create(bbgdm_dir, showWarnings = FALSE)

  comm_all <- read_csv(comm_path, show_col_types = FALSE)
  env_all  <- read_csv(env_path,  show_col_types = FALSE)

  spp_cols <- setdiff(names(comm_all), c("siteID", "YEAR"))

  # ── MODEL A: Annual SFT ─────────────────────────────────────────────────────
  message("  Model A — annual SFT")
  years     <- sort(unique(comm_all$YEAR))
  summaries_a <- vector("list", length(years))

  for (yi in seq_along(years)) {
    yr   <- years[yi]
    ckpt <- file.path(bbgdm_dir, glue("model_a_{yr}.rds"))

    if (file.exists(ckpt)) {
      message(glue("    {yr}: checkpoint"))
      res <- readRDS(ckpt)
      summaries_a[[yi]] <- res$summary
      next
    }

    comm_yr <- comm_all %>%
      filter(YEAR == yr) %>%
      select(-YEAR) %>%
      column_to_rownames("siteID") %>%
      as.matrix()

    env_yr <- env_all %>% filter(YEAR == yr)

    dat <- align(comm_yr, env_yr)
    if (is.null(dat)) {
      message(glue("    {yr}: skipped (<{MIN_SITES} complete sites)"))
      next
    }

    message(glue("    {yr}: {nrow(dat$comm)} sites, {ncol(dat$comm)} spp"),
            appendLF = FALSE)
    t0 <- proc.time()[3]

    beta_yr <- podani_abun_beta(dat$comm)
    pred_yr <- pred_table(dat$env)
    ranges  <- get_predictor_ranges(dat$env)

    fit <- tryCatch(
      run_bbgdm(beta_yr$Brepl, pred_yr, bootstraps = N_BOOT),
      error = function(e) { message(glue(" ERROR: {e$message}")); NULL }
    )
    if (is.null(fit)) next

    summ <- extract_bbgdm_summary(fit, label = glue("A_{yr}"),
                                  predictor_ranges = ranges) %>%
      mutate(STUDY_ID = sid, model = "A", YEAR = yr)

    res <- list(bbgdm = fit, summary = summ, year = yr,
                n_sites = nrow(dat$comm))
    saveRDS(res, ckpt)
    summaries_a[[yi]] <- summ
    message(glue("  → {round(proc.time()[3]-t0)}s"))
  }

  summary_a <- bind_rows(compact(summaries_a))
  if (nrow(summary_a) > 0)
    write_csv(summary_a, file.path(bbgdm_dir, "summary_a.csv"))


  # ── MODEL B: Full spatio-temporal (all site×year pairs, YEAR as predictor) ──
  message("  Model B — full spatio-temporal")
  ckpt_b <- file.path(bbgdm_dir, "model_b_sft.rds")

  if (file.exists(ckpt_b)) {
    message("    checkpoint found")
    res_b <- readRDS(ckpt_b)
  } else {
    # Each site×year is a row — no averaging across years.
    # All pairwise comparisons are retained (between-site, within-site,
    # same-year, cross-year). YEAR enters as an additional predictor so
    # GDM can partition how much of the pairwise dissimilarity is explained
    # by temporal distance vs spatial/environmental distance.
    comm_b <- comm_all %>%
      mutate(siteID = paste(siteID, YEAR, sep = "__")) %>%
      select(-YEAR) %>%
      column_to_rownames("siteID") %>%
      as.matrix()

    env_b <- env_all %>%
      mutate(siteID = paste(siteID, YEAR, sep = "__"))

    dat_b <- align(comm_b, env_b)

    if (is.null(dat_b)) {
      message(glue("    skipped (<{MIN_SITES} complete site×years)"))
      res_b <- NULL
    } else {
      message(glue("    {nrow(dat_b$comm)} site×years, {ncol(dat_b$comm)} spp"),
              appendLF = FALSE)
      t0 <- proc.time()[3]

      beta_b  <- podani_abun_beta(dat_b$comm)
      pred_b  <- pred_table(dat_b$env, with_year = TRUE)
      ranges_b <- get_predictor_ranges(dat_b$env)

      fit_b <- tryCatch(
        run_bbgdm(beta_b$Brepl, pred_b, bootstraps = N_BOOT),
        error = function(e) { message(glue(" ERROR: {e$message}")); NULL }
      )
      if (!is.null(fit_b)) {
        summ_b <- extract_bbgdm_summary(fit_b, label = "B_spatiotemporal",
                                        predictor_ranges = ranges_b) %>%
          mutate(STUDY_ID = sid, model = "B")
        res_b <- list(bbgdm = fit_b, summary = summ_b,
                      n_siteyears = nrow(dat_b$comm))
        saveRDS(res_b, ckpt_b)
        message(glue("  → {round(proc.time()[3]-t0)}s"))
      } else { res_b <- NULL }
    }
  }


  # ── MODEL C: Within-site temporal ───────────────────────────────────────────
  message("  Model C — within-site temporal")
  ckpt_c <- file.path(bbgdm_dir, "model_c_temporal.rds")

  if (file.exists(ckpt_c)) {
    message("    checkpoint found")
    res_c <- readRDS(ckpt_c)
  } else {
    # Sites with >= MIN_TEMP_YEARS years in both comm and env
    sites_multi <- comm_all %>%
      group_by(siteID) %>%
      filter(n_distinct(YEAR) >= MIN_TEMP_YEARS) %>%
      pull(siteID) %>% unique()

    sites_env_ok <- env_all %>%
      filter(if_all(all_of(pred_cols), ~ !is.na(.x))) %>%
      group_by(siteID) %>%
      filter(n_distinct(YEAR) >= MIN_TEMP_YEARS) %>%
      pull(siteID) %>% unique()

    sites_c <- intersect(sites_multi, sites_env_ok)
    message(glue("    {length(sites_c)} sites with >= {MIN_TEMP_YEARS} years"))

    if (length(sites_c) < MIN_SITES) {
      message("    skipped (too few sites)")
      res_c <- NULL
    } else {
      # Build site×year community matrix
      comm_temp <- comm_all %>%
        filter(siteID %in% sites_c) %>%
        mutate(site_year = paste(siteID, YEAR, sep = "__")) %>%
        select(-siteID, -YEAR) %>%
        column_to_rownames("site_year") %>%
        as.matrix()

      env_temp <- env_all %>%
        filter(siteID %in% sites_c,
               if_all(all_of(pred_cols), ~ !is.na(.x))) %>%
        mutate(site_year = paste(siteID, YEAR, sep = "__"))

      ok_sy <- intersect(rownames(comm_temp), env_temp$site_year)

      comm_ok <- comm_temp[ok_sy,
                           colSums(comm_temp[ok_sy, ] > 0) > 0, drop = FALSE]

      env_ok  <- env_temp %>%
        filter(site_year %in% ok_sy) %>%
        select(-siteID) %>%
        rename(siteID = site_year)    # site_year becomes the site key

      # Sanitize site×year IDs: replace "-" with "m" so make_tab()'s
      # "-"-based site-pair separator doesn't collide with negative coordinates.
      rownames(comm_ok) <- sanitize_id(rownames(comm_ok))
      env_ok            <- env_ok %>% mutate(siteID = sanitize_id(siteID))

      message(glue("    {nrow(comm_ok)} site×years, {ncol(comm_ok)} spp"),
              appendLF = FALSE)
      t0 <- proc.time()[3]

      beta_c  <- podani_abun_beta(comm_ok)
      pred_c  <- pred_table(env_ok, site_col = "siteID", with_year = TRUE)
      ranges_c <- get_predictor_ranges(env_ok %>% rename(siteID_key = siteID))

      fit_c <- tryCatch(
        run_bbgdm(beta_c$Brepl, pred_c, bootstraps = N_BOOT,
                  within_site = TRUE),
        error = function(e) { message(glue(" ERROR: {e$message}")); NULL }
      )
      if (!is.null(fit_c)) {
        summ_c <- extract_bbgdm_summary(fit_c, label = "C_temporal",
                                        predictor_ranges = ranges_c) %>%
          mutate(STUDY_ID = sid, model = "C")
        res_c <- list(bbgdm = fit_c, summary = summ_c,
                      n_siteyears = nrow(comm_ok))
       saveRDS(res_c, ckpt_c)
        message(glue("  → {round(proc.time()[3]-t0)}s"))
      } else { res_c <- NULL }
    }
  }

  # ── Combined summary for B and C ────────────────────────────────────────────
  summary_bc <- bind_rows(
    if (!is.null(res_b)) res_b$summary else NULL,
    if (!is.null(res_c)) res_c$summary else NULL
  )
  if (nrow(summary_bc) > 0)
    write_csv(summary_bc, file.path(bbgdm_dir, "summary_bc.csv"))

  message(glue("Study {sid} complete."))
}

message("\nAll studies done.")
