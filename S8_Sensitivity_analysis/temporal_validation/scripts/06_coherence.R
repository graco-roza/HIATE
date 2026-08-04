###############################################################################
# 06_coherence.R
# Coherence of BBGDM results across 12 studies and 3 model types
#
# For each predictor the three models are compared on:
#   Direction  — does the predictor drive homogenisation or differentiation?
#                harrel_davis is model-level (same across all predictors in one
#                run), so direction is summarised at the model × study level.
#   Magnitude  — absolute importance of the predictor (sum of I-spline
#                coefficients from the differentiation model: mag_diff).
#   Shape      — dominant I-spline shape class per predictor × study.
#
# Model A has one estimate per year → aggregated to the study level before
# cross-model comparisons (median harrel_davis / mag_diff, mean shape
# proportions, majority-vote direction).
#
# Cross-study coherence  : % studies agreeing on the dominant outcome for a
#                          given predictor × model type.
# Cross-model coherence  : pairwise agreement (sign / rank / shape) between
#                          Models A, B, and C within each study.
#
# Run from the HIATE root directory (Analysis/HIATE).
#
# INPUT : S8_Sensitivity_analysis/temporal_validation/outputs/models/{STUDY_ID}/summary_a.csv
#         S8_Sensitivity_analysis/temporal_validation/outputs/models/{STUDY_ID}/summary_bc.csv
# OUTPUT: S8_Sensitivity_analysis/temporal_validation/outputs/tables/*.csv
###############################################################################

suppressPackageStartupMessages(library(tidyverse))

sensitivity_dir <- "S8_Sensitivity_analysis"
temporal_dir    <- file.path(sensitivity_dir, "temporal_validation")
model_dir       <- file.path(temporal_dir, "outputs", "models")
out_dir         <- file.path(temporal_dir, "outputs", "tables")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

study_ids  <- list.dirs(model_dir, full.names = FALSE, recursive = FALSE) %>%
  as.integer() %>% sort()

PRED_COLS_ENV  <- c("mean_temp", "total_prec", "hfp", "hab_het", "human_lc_prop")
# YEAR is only present in Models B and C (spatio-temporal designs); it is added
# to combined_summaries so that figures 6/7 can include it without a separate join.
PRED_COLS_BC   <- c(PRED_COLS_ENV, "YEAR")
PRED_COLS      <- PRED_COLS_ENV   # keep old name for Model-A only sections
SHAPE_COLS <- c("shape_absent", "shape_linear", "shape_exponential",
                "shape_saturating", "shape_revlog", "shape_uncertain")


# ══════════════════════════════════════════════════════════════════════════════
# 1. LOAD AND COMBINE ALL SUMMARIES
# ══════════════════════════════════════════════════════════════════════════════

message("Loading summaries...")

load_study <- function(sid) {
  a_path  <- file.path(model_dir, sid, "summary_a.csv")
  bc_path <- file.path(model_dir, sid, "summary_bc.csv")

  a  <- if (file.exists(a_path))  read_csv(a_path,  show_col_types = FALSE) else NULL
  bc <- if (file.exists(bc_path)) read_csv(bc_path, show_col_types = FALSE) else NULL

  list(a = a, bc = bc)
}

all_raw <- map(study_ids, load_study) %>% set_names(study_ids)

# Keep full annual Model A table for temporal-consistency plots
model_a_annual <- map_dfr(all_raw, "a") %>%
  filter(!is.na(YEAR), predictor %in% PRED_COLS)

write_csv(model_a_annual, file.path(out_dir, "model_a_annual.csv"))
message(glue::glue("  Model A: {nrow(model_a_annual)} predictor×year rows from ",
                   "{n_distinct(model_a_annual$STUDY_ID)} studies"))


# ── Aggregate Model A to study level ─────────────────────────────────────────
#   harrel_davis is repeated across predictors within a year (model-level metric)
#   → take median across years for each study (one value per study).
#   mag_diff/mag_homog are predictor-specific → median across years per predictor.
#   Shape proportions are predictor-specific → mean across years.
#   Direction (string) → majority vote across years.

majority_vote <- function(x) {
  tbl <- sort(table(x), decreasing = TRUE)
  names(tbl)[1]
}

model_a_study <- model_a_annual %>%
  group_by(STUDY_ID, predictor) %>%
  summarise(
    # model-level (harrel_davis is identical across predictors within one year,
    # but varies across years — take median)
    harrel_davis   = median(harrel_davis,   na.rm = TRUE),
    median_overlap = median(median_overlap, na.rm = TRUE),
    r2_diff_med    = median(r2_diff_med,    na.rm = TRUE),
    r2_homog_med   = median(r2_homog_med,   na.rm = TRUE),
    # predictor-level
    mag_diff       = median(mag_diff,       na.rm = TRUE),
    mag_homog      = median(mag_homog,      na.rm = TRUE),
    across(all_of(SHAPE_COLS), ~ mean(.x, na.rm = TRUE)),
    direction      = majority_vote(direction),
    n_years        = n_distinct(YEAR),
    .groups        = "drop"
  ) %>%
  mutate(model = "A")

# ── Combine A (aggregated) + B + C ───────────────────────────────────────────
model_bc <- map_dfr(all_raw, "bc") %>%
  filter(predictor %in% PRED_COLS_BC) %>%
  mutate(n_years = NA_integer_)

combined <- bind_rows(model_a_study, model_bc) %>%
  filter(!is.na(harrel_davis)) %>%
  arrange(STUDY_ID, model, predictor)

write_csv(combined, file.path(out_dir, "combined_summaries.csv"))
message(glue::glue("  Combined: {nrow(combined)} rows ",
                   "({n_distinct(combined$STUDY_ID)} studies, ",
                   "{n_distinct(combined$model)} models)"))


# ══════════════════════════════════════════════════════════════════════════════
# 2. DIRECTION COHERENCE
# ══════════════════════════════════════════════════════════════════════════════
# harrel_davis is model-level, so direction characterises the whole model run,
# not individual predictors. We therefore compute direction coherence at the
# model × study level, then report it once (the same value applies to all
# predictors within a model run).
#
# Metrics
#   prop_homog         : proportion of studies calling the model "homogenisation"
#   cross_study_agree  : max(prop_homog, 1-prop_homog) — how consistently do
#                        studies agree on one direction?
#   pairwise_AB/AC/BC  : % studies (with both models) where A & B share direction

message("Direction coherence...")

# Study-level direction per model (deduplicate across predictors)
dir_study <- combined %>%
  distinct(STUDY_ID, model, harrel_davis, direction)

# ── Cross-study coherence per model ──────────────────────────────────────────
dir_cross_study <- dir_study %>%
  group_by(model) %>%
  summarise(
    n_studies       = n(),
    n_homog         = sum(direction == "homogenization"),
    prop_homog      = mean(direction == "homogenization"),
    cross_study_agree = max(prop_homog, 1 - prop_homog),
    median_hd       = median(harrel_davis),
    iqr_hd          = IQR(harrel_davis),
    .groups = "drop"
  )

# ── Cross-model pairwise direction agreement per study ────────────────────────
dir_wide <- dir_study %>%
  select(STUDY_ID, model, direction) %>%
  pivot_wider(names_from = model, values_from = direction)

pairwise_dir <- dir_wide %>%
  summarise(
    n_AB  = sum(!is.na(A) & !is.na(B)),
    agree_AB = mean(A == B, na.rm = TRUE),
    n_AC  = sum(!is.na(A) & !is.na(C)),
    agree_AC = mean(A == C, na.rm = TRUE),
    n_BC  = sum(!is.na(B) & !is.na(C)),
    agree_BC = mean(B == C, na.rm = TRUE),
    agree_all3 = mean(A == B & B == C, na.rm = TRUE)
  )

coherence_direction <- bind_rows(
  dir_cross_study %>% mutate(metric = "cross_study"),
  pairwise_dir %>%
    pivot_longer(everything(), names_to = "stat", values_to = "value") %>%
    mutate(metric = "cross_model")
)

write_csv(dir_cross_study, file.path(out_dir, "coherence_direction.csv"))
message("  Direction coherence written.")
print(dir_cross_study)
cat("\nCross-model pairwise agreement:\n")
print(pairwise_dir)


# ══════════════════════════════════════════════════════════════════════════════
# 3. MAGNITUDE / RANK COHERENCE
# ══════════════════════════════════════════════════════════════════════════════
# Mirrors the rank-deviation logic used in 07_coherence_plots.R rather than a
# raw cross-study Spearman correlation: for each study, predictors are ranked
# by their effect size (using mag_diff when harrel_davis < 0, i.e. net
# differentiation, and mag_homog otherwise — "mag_driver"). Model A produces
# one rank per year; we take its mean and range per predictor × study. Models
# B and C each produce a single rank per predictor × study, which is then
# compared to Model A's annual rank distribution via delta_rank
# (= rank_B/C − mean_rank_A).
#
#   delta_rank ≈ 0   : B/C ranks the predictor the same as the typical
#                      Model A year
#   delta_rank < 0   : B/C ranks the predictor as MORE important than the
#                      typical Model A year
#   delta_rank > 0   : B/C ranks the predictor as LESS important
#
# Metrics (per predictor × model pair, summarised across studies)
#   prop_within_envelope : proportion of studies where the B/C rank falls
#                          inside Model A's annual [min_rank, max_rank] range
#                          — i.e. indistinguishable from year-to-year noise
#   median_abs_delta     : median |delta_rank| across studies — typical rank
#                          displacement of B/C relative to mean Model A rank
#   prop_same_rank       : proportion of studies where delta_rank == 0 exactly

message("\nMagnitude / rank coherence...")

mag_long <- combined %>%
  mutate(mag_driver = if_else(harrel_davis < 0, mag_diff, mag_homog)) %>%
  select(STUDY_ID, model, predictor, mag_driver)

# ── Model A: annual ranks, then per-study mean/min/max envelope ──────────────
rank_A <- model_a_annual %>%
  mutate(mag_driver = if_else(harrel_davis < 0, mag_diff, mag_homog)) %>%
  select(STUDY_ID, YEAR, predictor, mag_driver) %>%
  group_by(STUDY_ID, YEAR) %>%
  mutate(rank_A = as.integer(rank(-mag_driver, ties.method = "first"))) %>%
  ungroup()

rank_A_summary <- rank_A %>%
  group_by(STUDY_ID, predictor) %>%
  summarise(
    mean_rank_A = mean(rank_A, na.rm = TRUE),
    min_rank_A  = min(rank_A,  na.rm = TRUE),
    max_rank_A  = max(rank_A,  na.rm = TRUE),
    .groups = "drop"
  )

# ── Models B and C: single rank per predictor × study ────────────────────────
rank_BC <- mag_long %>%
  filter(model %in% c("B", "C")) %>%
  group_by(STUDY_ID, model) %>%
  mutate(rank_BC = as.integer(rank(-mag_driver, ties.method = "first"))) %>%
  ungroup()

# ── Deviation of B/C rank from Model A's annual rank distribution ────────────
rank_dev <- rank_BC %>%
  left_join(rank_A_summary, by = c("STUDY_ID", "predictor")) %>%
  mutate(
    delta_rank        = rank_BC - mean_rank_A,
    within_envelope   = rank_BC >= min_rank_A & rank_BC <= max_rank_A
  )

# ── Cross-study summary per predictor × model pair ───────────────────────────
coherence_magnitude <- rank_dev %>%
  group_by(model, predictor) %>%
  summarise(
    n_studies            = sum(!is.na(delta_rank)),
    prop_within_envelope = mean(within_envelope, na.rm = TRUE),
    prop_same_rank       = mean(delta_rank == 0, na.rm = TRUE),
    median_abs_delta     = median(abs(delta_rank), na.rm = TRUE),
    mean_delta           = mean(delta_rank, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(model_pair = if_else(model == "B", "A_vs_B", "A_vs_C")) %>%
  select(model_pair, predictor, n_studies, prop_within_envelope,
         prop_same_rank, median_abs_delta, mean_delta)

write_csv(coherence_magnitude, file.path(out_dir, "coherence_magnitude.csv"))
write_csv(rank_dev, file.path(out_dir, "rank_deviation_detail.csv"))
message("  Magnitude / rank coherence written.")
print(coherence_magnitude, n = Inf)


# ══════════════════════════════════════════════════════════════════════════════
# 4. SHAPE COHERENCE
# ══════════════════════════════════════════════════════════════════════════════
# The dominant I-spline shape is the shape class with the highest proportion
# of bootstrap replicates for a given predictor × study × model.
# "Absent" (all coefficients zero) is treated as a valid shape class.
#
# Metrics
#   dominant_shape          : most common shape class across studies
#   prop_dominant           : proportion of studies showing the dominant shape
#   cross_study_agree       : same as prop_dominant
#   pairwise_shape_agree_AB : % studies where A & B share the dominant shape

message("\nShape coherence...")

shape_long <- combined %>%
  select(STUDY_ID, model, predictor, all_of(SHAPE_COLS)) %>%
  pivot_longer(all_of(SHAPE_COLS),
               names_to  = "shape",
               values_to = "prop") %>%
  mutate(shape = sub("shape_", "", shape))

# Dominant shape per study × model × predictor
dominant_shape <- shape_long %>%
  group_by(STUDY_ID, model, predictor) %>%
  slice_max(prop, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  rename(dominant = shape, dominant_prop = prop)

# ── Cross-study coherence per model × predictor ───────────────────────────────
shape_cross_study <- dominant_shape %>%
  group_by(model, predictor) %>%
  summarise(
    n_studies       = n(),
    top_shape       = majority_vote(dominant),
    prop_top_shape  = mean(dominant == top_shape),
    mean_dom_prop   = mean(dominant_prop, na.rm = TRUE),  # avg bootstrap certainty
    .groups = "drop"
  )

# ── Pairwise shape agreement across studies ───────────────────────────────────
shape_wide <- dominant_shape %>%
  select(STUDY_ID, model, predictor, dominant) %>%
  pivot_wider(names_from = model, values_from = dominant)

pairwise_shape <- shape_wide %>%
  group_by(predictor) %>%
  summarise(
    n_AB        = sum(!is.na(A) & !is.na(B)),
    agree_AB    = mean(A == B, na.rm = TRUE),
    n_AC        = sum(!is.na(A) & !is.na(C)),
    agree_AC    = mean(A == C, na.rm = TRUE),
    n_BC        = sum(!is.na(B) & !is.na(C)),
    agree_BC    = mean(B == C, na.rm = TRUE),
    agree_all3  = mean(A == B & B == C, na.rm = TRUE),
    .groups = "drop"
  )

coherence_shape <- left_join(shape_cross_study, pairwise_shape, by = "predictor")

write_csv(coherence_shape, file.path(out_dir, "coherence_shape.csv"))
message("  Shape coherence written.")
print(coherence_shape %>% select(model, predictor, top_shape, prop_top_shape,
                                  agree_AB, agree_AC, agree_BC), n = Inf)


# ══════════════════════════════════════════════════════════════════════════════
# 5. TEMPORAL CONSISTENCY OF MODEL A (year-to-year stability within studies)
# ══════════════════════════════════════════════════════════════════════════════
# Within each study, does Model A give consistent results across years?
# High year-to-year variability would indicate that the annual SFT approach
# is sensitive to the particular year sampled.
#
# Metrics per study × predictor:
#   cv_mag_within   : CV of mag_diff across years within a study
#   prop_consistent_dir : proportion of years agreeing with the study-majority direction

message("\nModel A temporal consistency...")

temp_consistency <- model_a_annual %>%
  filter(predictor %in% PRED_COLS) %>%
  group_by(STUDY_ID, predictor) %>%
  mutate(majority_dir = majority_vote(direction)) %>%
  summarise(
    n_years              = n_distinct(YEAR),
    cv_mag_within        = sd(mag_diff, na.rm = TRUE) /
                           (mean(mag_diff, na.rm = TRUE) + 1e-9),
    prop_consistent_dir  = mean(direction == majority_dir, na.rm = TRUE),
    range_hd             = diff(range(harrel_davis, na.rm = TRUE)),
    .groups = "drop"
  )

write_csv(temp_consistency,
          file.path(out_dir, "model_a_temporal_consistency.csv"))

message("  Temporal consistency written.")
cat("\nMedian within-study CV of mag_diff (Model A) per predictor:\n")
temp_consistency %>%
  group_by(predictor) %>%
  summarise(med_cv = round(median(cv_mag_within, na.rm = TRUE), 3),
            med_prop_dir = round(median(prop_consistent_dir, na.rm = TRUE), 3)) %>%
  print()

message("\nAll done. Results in: ", out_dir)
