###############################################################################
# 07_supplementary_figures.R
# Five supplementary figures for the SFT sensitivity analysis
#
# Figures produced:
#   S1  biotime_study_locations_sampling_extent.pdf
#       Study locations, survey years, and spatial extent
#   S2  environmental_gradients_spatial_temporal_comparisons.pdf
#       Raw predictor values and pairwise differences across validation designs
#   S3  directional_coherence_temporal_validation_models.pdf
#       Turnover-direction coherence across annual space-for-time, full spatio-temporal,
#       and temporal-only models
#   S4  predictor_rank_coherence_temporal_validation_models.pdf
#       Average annual space-for-time predictor ranks and validation-model deviations
#   S5  turnover_shape_coherence_temporal_validation_models.pdf
#       Turnover-shape coherence across validation designs
#
# Run from the HIATE root directory (Analysis/HIATE) after 06_coherence.R.
#
# INPUT : S8_Sensitivity_analysis/temporal_validation/outputs/tables/combined_summaries.csv
#         S8_Sensitivity_analysis/temporal_validation/outputs/tables/model_a_annual.csv
#         S8_Sensitivity_analysis/temporal_validation/data/intermediate/{STUDY_ID}/environment.csv
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(patchwork)
  library(ggridges)
  library(colorspace)
  library(fossil)     # earth.dist()
})

source("S8_Sensitivity_analysis/supplementary_figure_scripts/supplementary_figure_helpers.R")

sensitivity_dir <- "S8_Sensitivity_analysis"
temporal_dir    <- file.path(sensitivity_dir, "temporal_validation")
data_dir        <- file.path(temporal_dir, "data", "intermediate")
results_dir     <- file.path(temporal_dir, "outputs", "tables")
fig_dir         <- file.path(temporal_dir, "outputs", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# ── Predictor labels ──────────────────────────────────────────────────────────
PRED_LABELS <- c(
  hfp           = "Human Footprint",
  mean_temp     = "Temperature",
  total_prec    = "Precipitation",
  hab_het       = "Habitat Heterogeneity",
  human_lc_prop = "Human land cover",
  YEAR          = "Year"
)

MODEL_LABELS <- c(
  A = "Annual space-for-time",
  B = "Full spatio-temporal",
  C = "Temporal-only"
)
ENV_PRED_VARS <- c("mean_temp", "total_prec", "hfp", "hab_het", "human_lc_prop")

# ── Theme ─────────────────────────────────────────────────────────────────────
theme_set(theme_supplementary(base_size = 11))

validation_model_colors <- c(
  "Annual space-for-time" = "#595959",
  "Full spatio-temporal"  = "#2C7FB8",
  "Temporal-only"         = "#F16913"
)

save_temporal_validation_plot <- function(filename, plot, width, height, dpi = 600) {
  ggsave(
    filename = file.path(fig_dir, filename),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    device = grDevices::cairo_pdf
  )
  message("Saved: ", filename)
}

# ══════════════════════════════════════════════════════════════════════════════
# STUDY METADATA
# ══════════════════════════════════════════════════════════════════════════════

study_ids <- list.dirs(data_dir, full.names = FALSE, recursive = FALSE) %>%
  setdiff("predictors_by_year") |>  as.integer() %>% sort() 

meta <- map_dfr(study_ids, function(sid) {
  env <- tryCatch(
    read_csv(file.path(data_dir, sid, "environment.csv"), show_col_types = FALSE),
    error = function(e) NULL
  )
  if (is.null(env)) return(NULL)

  coords <- env %>%
    distinct(siteID, LATITUDE, LONGITUDE) %>%
    filter(!is.na(LATITUDE), !is.na(LONGITUDE))

  extent_km <- if (nrow(coords) >= 2) {
    max(fossil::earth.dist(as.matrix(coords[, c("LONGITUDE", "LATITUDE")])))
  } else { 0 }

  tibble(
    STUDY_ID       = as.double(sid),
    n_years        = n_distinct(env$YEAR),
    n_sites        = n_distinct(env$siteID),
    mean_lat       = mean(env$LATITUDE,        na.rm = TRUE),
    mean_lon       = mean(env$LONGITUDE,       na.rm = TRUE),
    hfp_range      = diff(range(env$hfp,            na.rm = TRUE)),
    temp_range     = diff(range(env$mean_temp,       na.rm = TRUE)),
    prec_range     = diff(range(env$total_prec,      na.rm = TRUE)),
    hab_het_range  = diff(range(env$hab_het,         na.rm = TRUE)),
    human_lc_range = diff(range(env$human_lc_prop,   na.rm = TRUE)),
    year_range     = diff(range(env$YEAR,            na.rm = TRUE)),
    extent_km      = extent_km
  )
})

# Study order (ascending spatial extent) — used throughout
study_order <- meta %>% arrange(extent_km) %>% pull(STUDY_ID) %>% as.character()

# ── Load results ──────────────────────────────────────────────────────────────
combined       <- read_csv(file.path(results_dir, "combined_summaries.csv"),  show_col_types = FALSE) |>  filter(STUDY_ID != 676)
model_a_annual <- read_csv(file.path(results_dir, "model_a_annual.csv"),      show_col_types = FALSE) |>  filter(STUDY_ID != 676)

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S1 — MAP OF STUDY LOCATIONS
# ══════════════════════════════════════════════════════════════════════════════

world <- map_data("world")

fig_S1 <- ggplot() +
  geom_polygon(data = world,
               aes(long, lat, group = group),
               fill = "grey88", colour = "white", linewidth = .2) +
  geom_label_repel(data = meta,
                  aes(mean_lon, mean_lat, label = STUDY_ID),
                  size = 2.8, max.overlaps = 20, seed = 42) +
  geom_point(data = meta,
             aes(mean_lon, mean_lat,
                 size  = extent_km,
                 fill  = n_years),
             shape = 21, colour = "grey20", stroke = .6, alpha = .7) +
  scale_size_continuous(name   = "Spatial extent (km)",
                        range  = c(3, 10),
                        breaks = c(50, 500, 1500, 3000)) +
  scale_fill_viridis_c(name = "Survey years", option = "plasma") +
  coord_fixed(1.3) +
  labs(x = NULL, y = NULL) +
  theme_supplementary_void(base_size = 11) +
  theme(
    panel.background = element_rect(fill = "aliceblue"),
    legend.position  = "bottom",
    legend.box       = "vertical",
    axis.text        = element_blank(),
    axis.ticks       = element_blank()
  )

save_temporal_validation_plot(
  "biotime_study_locations_sampling_extent.pdf",
  fig_S1,
  width = 7,
  height = 5
)



# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S2 — RAW PREDICTOR VALUES + PAIRWISE DIFFERENCES
# ══════════════════════════════════════════════════════════════════════════════
# Upper panel: raw value distributions (ridges per study, faceted by predictor).
# Lower panel: pairwise |Δ| by pair type (Spatial / Temporal / Combined).
#   YEAR column added: temporal pair type = |YEAR_i - YEAR_j| within-site,
#   spatial = |YEAR_i - YEAR_j| within-year (always 0, so omitted for YEAR).
#   For environmental predictors all three pair types are shown as before.
# ── helper ────────────────────────────────────────────────────────────────────
sample_pairs <- function(df, max_pairs = Inf)
  if (nrow(df) > max_pairs) df[sample.int(nrow(df), max_pairs), ] else df

message("Computing pairwise differences...")
pair_summary <- map_dfr(study_ids, function(sid) {
  env <- tryCatch(
    read_csv(file.path(data_dir, sid, "environment.csv"), show_col_types = FALSE),
    error = function(e) NULL
  )
  if (is.null(env)) return(NULL)
  
  env <- env %>%
    select(siteID, YEAR, all_of(intersect(ENV_PRED_VARS, names(.)))) %>%
    filter(if_all(everything(), ~ !is.na(.)))
  
  summarise_diffs <- function(x, pair_type, predictor) {
    tibble(
      STUDY_ID = sid,
      predictor = predictor,
      pair_type = pair_type,
      mean_diff = mean(x, na.rm = TRUE),
      sd_diff = sd(x, na.rm = TRUE)
    )
  }
  
  env_preds <- map_dfr(ENV_PRED_VARS, function(pv) {
    vals <- env %>% select(siteID, YEAR, value = !!sym(pv))
    
    sp <- vals %>%
      inner_join(vals, by = "YEAR", suffix = c("_i", "_j"),
                 relationship = "many-to-many") %>%
      filter(siteID_i < siteID_j) %>%
      transmute(diff = abs(value_i - value_j)) %>%
      pull(diff) %>%
      summarise_diffs("Annual space-for-time", pv)
    
    tp <- vals %>%
      inner_join(vals, by = "siteID", suffix = c("_i", "_j"),
                 relationship = "many-to-many") %>%
      filter(YEAR_i < YEAR_j) %>%
      transmute(diff = abs(value_i - value_j)) %>%
      pull(diff) %>%
      summarise_diffs("Temporal-only", pv)
    
    cp <- vals %>%
      mutate(rid = row_number()) %>%
      inner_join(vals %>% mutate(rid = row_number()),
                 by = character(), suffix = c("_i", "_j"),
                 relationship = "many-to-many") %>%
      filter(rid_i < rid_j) %>%
      transmute(diff = abs(value_i - value_j)) %>%
      pull(diff) %>%
      summarise_diffs("Full spatio-temporal", pv)
    
    bind_rows(sp, tp, cp)
    
  })
  
  yr_vals <- env %>% select(siteID, YEAR) %>% mutate(value = YEAR)
  
  yr_tp <- yr_vals %>%
    inner_join(yr_vals, by = "siteID", suffix = c("_i", "_j"),
               relationship = "many-to-many") %>%
    filter(YEAR_i < YEAR_j) %>%
    transmute(diff = abs(value_i - value_j)) %>%
    pull(diff) %>%
    summarise_diffs("Temporal-only", "YEAR")
  
  yr_cp <- yr_vals %>%
    mutate(rid = row_number()) %>%
    inner_join(yr_vals %>% mutate(rid = row_number()),
               by = character(), suffix = c("_i", "_j"),
               relationship = "many-to-many") %>%
    filter(rid_i < rid_j) %>%
    transmute(diff = abs(value_i - value_j)) %>%
    pull(diff) %>%
    summarise_diffs("Full spatio-temporal", "YEAR")
  
  bind_rows(env_preds, yr_tp, yr_cp)
})

raw_data <- map_dfr(study_ids, function(sid) {
  env <- tryCatch(
    read_csv(file.path(data_dir, sid, "environment.csv"), show_col_types = FALSE),
    error = function(e) NULL
  )
  if (is.null(env)) return(NULL)
  
  env %>%
    select(siteID, YEAR, all_of(ENV_PRED_VARS)) %>%
    pivot_longer(
      cols = all_of(ENV_PRED_VARS),
      names_to = "predictor",
      values_to = "value"
    ) %>%
    mutate(STUDY_ID = sid)
})


pair_plot_df <- pair_summary %>%
  mutate(
    predictor_lab = recode(predictor, !!!PRED_LABELS),
    pair_type = factor(
      pair_type,
      levels = c("Full spatio-temporal", "Annual space-for-time", "Temporal-only")
    ),
    sid_ord = factor(as.character(STUDY_ID), levels = rev(study_order))
  )


pair_plot_df <- pair_summary %>%
  mutate(
    predictor_lab = recode(predictor, !!!PRED_LABELS),
    pair_type = factor(
      pair_type,
      levels = c("Full spatio-temporal", "Annual space-for-time", "Temporal-only")
    ),
    sid_ord = factor(as.character(STUDY_ID), levels = rev(study_order))
  )

raw_plot_df <- raw_data %>%
  mutate(
    predictor_lab = recode(predictor, !!!PRED_LABELS),
    sid_ord = factor(as.character(STUDY_ID), levels = rev(study_order))
  )

p_raw <- ggplot(raw_plot_df,
                aes(x = value, y = sid_ord)) +
  geom_density_ridges(alpha = .8, scale = 1.1,
                      rel_min_height = 0.01, colour = NA, fill="black") +
  facet_wrap(~ predictor_lab, ncol = 5, scales = "free_x") +
  labs(y = "Study ID", x = "Predictor value") +
  theme_supplementary()+
  theme(axis.text.y = element_text(size = 8),panel.spacing.x = unit(1.2, "lines"))

p_pairs <- ggplot(pair_plot_df,
                  aes(x = mean_diff, y = sid_ord,
                      colour = pair_type, fill = pair_type)) +
  ggstats::geom_stripped_rows(odd = "grey90", even = "white", colour=NA) +
  geom_pointrange(
    aes(xmin = mean_diff - sd_diff,
        xmax = mean_diff + sd_diff),
    position = position_dodge(width=1),
    linewidth = 0.6,
    size = .2
  ) +
  scale_colour_manual(
    values = validation_model_colors,
    name = "Comparison type"
  ) +
  scale_fill_manual(values = validation_model_colors, guide = "none") +
  facet_wrap(~ predictor_lab, ncol = 6, scales = "free_x") +
  labs(y = "Study ID", x = "Mean pairwise difference in predictor value") +
  theme_supplementary()+
  theme(axis.text.y = element_text(size = 8), legend.position = "bottom",  panel.spacing.x = unit(1.2, "lines"))

fig_S2 <- p_raw / p_pairs +
  plot_annotation(tag_levels = "a") +
  plot_layout(heights = c(.4, .6))

save_temporal_validation_plot(
  "environmental_gradients_spatial_temporal_comparisons.pdf",
  fig_S2,
  width = 11,
  height = 7
)


# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S3 — TURNOVER-DIRECTION COHERENCE
# ══════════════════════════════════════════════════════════════════════════════
# Model A: annual turnover-direction estimates as jittered points.
# Models B and C: single points connected by a segment.
# Studies ordered by ascending spatial extent (top = smallest).

hd_A <- model_a_annual %>%
  distinct(STUDY_ID, YEAR, harrel_davis) %>%
  mutate(sid_ord   = factor(as.character(STUDY_ID), levels = study_order),
         model_lab = "Annual space-for-time")

hd_BC <- combined %>%
  filter(model %in% c("B", "C"), predictor %in% c("mean_temp")) %>%  # one row/model/study
  distinct(STUDY_ID, model, harrel_davis) %>%
  mutate(
    sid_ord   = factor(as.character(STUDY_ID), levels = study_order),
    model_lab = recode(model, B = "Full spatio-temporal", C = "Temporal-only")
  )

hd_BC_wide <- hd_BC %>%
  select(STUDY_ID, sid_ord, model, harrel_davis) %>%
  pivot_wider(names_from = model, values_from = harrel_davis)

fig_S3 <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_segment(data = hd_BC_wide,
               aes(y = sid_ord, yend = sid_ord, x = B, xend = C),
               colour = "black", linewidth = 0.5, alpha = .3) +
  geom_jitter(data = hd_A,
              aes(y = sid_ord, x = harrel_davis,
                  fill = model_lab, shape = model_lab),
              width = 0, height = .25, alpha = .5, size = 2, stroke = .7) +
  geom_point(data = hd_BC,
             aes(y = sid_ord, x = harrel_davis,
                 fill = model_lab, shape = model_lab),
             size = 3, stroke = .7) +
  scale_fill_manual(values = validation_model_colors, name = NULL) +
  scale_shape_manual(
    values = c("Annual space-for-time" = 23, "Full spatio-temporal" = 21, "Temporal-only" = 22),
    name = NULL
  ) +
  labs(
    y = "Study ID",
    x = expression(
      paste("Standardised difference in model fit (", Delta, R[std]^2, ")"))
  )+
  theme_supplementary()+
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 30, hjust = 1))

save_temporal_validation_plot(
  "directional_coherence_temporal_validation_models.pdf",
  fig_S3,
  width = 6,
  height = 4
)


# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S4 — PREDICTOR RANK COHERENCE
# ══════════════════════════════════════════════════════════════════════════════

rank_predictors <- function(x) {
  out    <- rep(NA_integer_, length(x))
  nonzero <- x > 0 & !is.na(x)
  if (any(nonzero))
    out[nonzero] <- as.integer(rank(-x[nonzero], ties.method = "min"))
  out[!nonzero] <- length(x)
  out
}

# Model A: annual ranks
rank_A <- model_a_annual %>%
  mutate(mag_driver = if_else(harrel_davis < 0, mag_diff, mag_homog)) %>%
  select(STUDY_ID, YEAR, predictor, mag_driver) %>%
  group_by(STUDY_ID, YEAR) %>%
  mutate(rank_A = rank_predictors(mag_driver)) %>%
  ungroup()

rank_A_summary <- rank_A %>%
  group_by(STUDY_ID, predictor) %>%
  summarise(
    mean_rank_A = mean(rank_A, na.rm = TRUE),
    min_rank_A  = min(rank_A,  na.rm = TRUE),
    max_rank_A  = max(rank_A,  na.rm = TRUE),
    sd_rank_A   = sd(rank_A,   na.rm = TRUE),
    n_years     = n_distinct(YEAR),
    .groups = "drop"
  ) %>%
  mutate(predictor_lab = recode(predictor, !!!PRED_LABELS),
         sid_ord       = factor(as.character(STUDY_ID), levels = study_order))

# Models B and C ranks (env predictors only — YEAR rank not compared to A)
rank_BC <- combined %>%
  filter(model %in% c("B", "C"),
         predictor %in% names(PRED_LABELS[PRED_LABELS != "Year"])) %>%
  mutate(mag_driver = if_else(harrel_davis < 0, mag_diff, mag_homog)) %>%
  select(STUDY_ID, model, predictor, mag_driver) %>%
  group_by(STUDY_ID, model) %>%
  mutate(rank_BC = rank_predictors(mag_driver)) %>%
  ungroup() %>%
  mutate(model_lab = recode(model, B = "Full spatio-temporal", C = "Temporal-only"))

rank_dev <- rank_BC %>%
  left_join(rank_A_summary %>%
              select(STUDY_ID, predictor, mean_rank_A, min_rank_A, max_rank_A),
            by = c("STUDY_ID", "predictor")) %>%
  mutate(
    delta_rank  = mean_rank_A - rank_BC,
    ribbon_low  = mean_rank_A - max_rank_A,
    ribbon_high = mean_rank_A - min_rank_A,
    predictor_lab = recode(predictor, !!!PRED_LABELS),
    sid_ord       = factor(as.character(STUDY_ID), levels = study_order)
  )

p_A_mean <- ggplot(rank_A_summary,
                   aes(x = mean_rank_A, y = sid_ord)) +
  geom_errorbarh(aes(xmin = min_rank_A, xmax = max_rank_A),
                 height = 0.25, colour = "grey55", linewidth = 0.7) +
  geom_point(size = 3, colour = "grey15") +
  scale_x_reverse(breaks = 1:5, limits = c(5.2, 0.8)) +
  facet_wrap(~ predictor_lab, ncol = 5) +
  labs(
    x = "Average annual space-for-time rank",
    y = "Study ID"
  ) +
  theme_supplementary()+
  theme(legend.position = "none", panel.grid.minor = element_blank())

p_dev <- ggplot() +
  geom_tile(
    data = rank_dev %>%
      distinct(predictor_lab, sid_ord, ribbon_low, ribbon_high) %>%
      mutate(
        ribbon_midpoint = (ribbon_low + ribbon_high) / 2,
        ribbon_width = ribbon_high - ribbon_low
      ),
    aes(
      x = ribbon_midpoint,
      y = sid_ord,
      width = ribbon_width,
      height = 0.75
    ),
    fill = "#595959",
    alpha = 0.55
  ) +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey35") +
  geom_point(data = rank_dev,
             aes(x = delta_rank, y = sid_ord,
                 colour = model_lab, shape = model_lab),
             position = position_dodge(width = 0.45),
             size = 3, stroke = 1.1) +
  scale_colour_manual(
    values = validation_model_colors[c("Full spatio-temporal", "Temporal-only")],
    name = "Model type"
  ) +
  scale_shape_manual(
    values = c("Full spatio-temporal" = 17, "Temporal-only" = 15),
    name = "Model type"
  ) +
  scale_x_continuous(breaks = seq(-4, 4, by = 1)) +
  facet_wrap(~ predictor_lab, ncol = 5) +
  labs(
    x = "Change in predictor rank relative to annual space-for-time average",
    y = "Study ID"
  ) +
  theme_supplementary()+
  theme(legend.position = "bottom", legend.direction = "horizontal",
        panel.grid.minor = element_blank())



fig_S4 <- p_A_mean / p_dev +
  plot_annotation(tag_levels = "A") +
  plot_layout(heights = c(1, 1.15))

save_temporal_validation_plot(
  "predictor_rank_coherence_temporal_validation_models.pdf",
  fig_S4,
  width = 9,
  height = 7
)


# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S5 — SHAPE COHERENCE
# ══════════════════════════════════════════════════════════════════════════════

SHAPE_COLS  <- c("shape_absent", "shape_linear", "shape_exponential",
                 "shape_saturating", "shape_revlog", "shape_uncertain")
shape_order  <- c("saturating", "revlog", "exponential", "absent")
shape_labels <- c("Saturating", "Reverse logistic", "Exponential", "Absent")

shape_A_freq <- model_a_annual %>%
  select(STUDY_ID, YEAR, predictor, all_of(SHAPE_COLS)) %>%
  pivot_longer(all_of(SHAPE_COLS), names_to = "shape", values_to = "prop") %>%
  mutate(shape = sub("shape_", "", shape)) %>%
  group_by(STUDY_ID, YEAR, predictor) %>%
  slice_max(prop, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  group_by(STUDY_ID, predictor) %>%
  mutate(total_years = n_distinct(YEAR)) %>%
  group_by(STUDY_ID, predictor, shape, total_years) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(prop_years = n / total_years)

shape_BC <- combined %>%
  filter(model %in% c("B", "C"),
         predictor %in% ENV_PRED_VARS) %>%
  select(STUDY_ID, model, predictor, all_of(SHAPE_COLS)) %>%
  pivot_longer(all_of(SHAPE_COLS), names_to = "shape", values_to = "prop") %>%
  mutate(shape = sub("shape_", "", shape)) %>%
  group_by(STUDY_ID, model, predictor) %>%
  slice_max(prop, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(model_lab = recode(model, B = "Full spatio-temporal", C = "Temporal-only"))

shape_A_plot <- shape_A_freq %>%
  filter(shape %in% shape_order) %>%
  mutate(predictor_lab = recode(predictor, !!!PRED_LABELS),
         shape         = factor(shape, levels = shape_order),
         sid_ord       = factor(as.character(STUDY_ID), levels = study_order))

shape_BC_plot <- shape_BC %>%
  filter(shape %in% shape_order) %>%
  mutate(predictor_lab = recode(predictor, !!!PRED_LABELS),
         shape         = factor(shape, levels = shape_order),
         sid_ord       = factor(as.character(STUDY_ID), levels = study_order))

fig_S5 <- ggplot() +
  geom_tile(data = shape_A_plot,
            aes(y = sid_ord, x = shape, alpha = prop_years),
            fill = "#595959", colour = "white", linewidth = .3) +
  geom_point(data = shape_BC_plot,
             aes(y = sid_ord, x = shape,
                 colour = model_lab, shape = model_lab),
             size = 3, stroke = 1.1) +
  scale_alpha_continuous(range = c(0.05, 0.9),
                         name  = "Proportion of annual space-for-time years") +
  scale_colour_manual(values = validation_model_colors[c("Full spatio-temporal", "Temporal-only")],
                      name = "Model type") +
  scale_shape_manual(values = c("Full spatio-temporal" = 1, "Temporal-only" = 2),
                     name = "Model type") +
  scale_x_discrete(labels = setNames(shape_labels, shape_order)) +
  facet_wrap(~ predictor_lab, ncol = 5) +
  labs(x = "Turnover shape", y = "Study ID") +
  theme_supplementary()+
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.box = "vertical")

save_temporal_validation_plot(
  "turnover_shape_coherence_temporal_validation_models.pdf",
  fig_S5,
  width = 8,
  height = 5
)
