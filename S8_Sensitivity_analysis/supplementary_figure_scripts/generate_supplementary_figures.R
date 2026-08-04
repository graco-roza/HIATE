###############################################################################
# SCRIPT NAME: generate_supplementary_figures.R
#
# DESCRIPTION:
#   Generates the supplementary figures for the HIATE manuscript:
#   "Human pressures drive widespread decoupling of taxonomic and functional
#   turnover".
#
#   The script is organised in the same order as the figures appear in the
#   Supplementary Information. Each section loads the model outputs or summary
#   data needed for one figure, prepares the plotting data, builds the ggplot
#   object, and saves the figure with a descriptive filename.
#
#   Supplementary tables are not generated here. They are maintained in the
#   manuscript source, so this script contains only code required to reproduce
#   figure PDFs.
#
# USAGE:
#   Run from the HIATE project root:
#
#     Rscript S8_Sensitivity_analysis/supplementary_figure_scripts/generate_supplementary_figures.R
#
# INPUTS:
#   - Beta-diversity objects from `S2_get_beta_diversity/betadiv_output/`
#   - Synthesis data from `S6_Synthesis_model/data/synthesis_data.xlsx`
#   - Fitted Bayesian model objects from
#     `S7_Model_outputs_figures_and_tables/model/`
#   - Helper plotting functions from `S6_Synthesis_model/functions/`
#   - Supplementary plotting utilities from
#     `S8_Sensitivity_analysis/supplementary_figure_scripts/supplementary_figure_helpers.R`
#
# OUTPUTS:
#   - Supplementary figure PDFs saved to
#     `S7_Model_outputs_figures_and_tables/supplementary_figures/`
#
# NOTES:
#   - Figure filenames are descriptive rather than numbered, so they remain
#     traceable if figure order changes in the Supplementary Information.
#   - Object names include framework, data type, biodiversity facet, and
#     response type where needed to avoid accidental overwriting between
#     repeated model/plot blocks.
#   - Shared utilities, themes, and saving functions are kept in
#     `supplementary_figure_helpers.R` to keep this script focused on figure
#     construction.
#
# AUTHOR: Caio Graco-Roza
# LAST UPDATED: 2026-06-18
###############################################################################

# Load project-specific setup, plotting themes, and save helpers.

source("S8_Sensitivity_analysis/supplementary_figure_scripts/supplementary_figure_helpers.R")
project_root <- initialise_supplementary_figure_environment()
load_supplementary_figure_packages()

# Load helper functions used to extract posterior summaries and assemble
# coefficient plots from the synthesis models.
source(here::here("S6_Synthesis_model/functions/helper_functions_S6.R"))
source(here::here("S6_Synthesis_model/functions/helper_functions_plot_extended.R"))
ggplot2::theme_set(theme_supplementary())

# Register output filenames. Names are grouped by figure topic and follow the
# order of `supplementary_information.tex`.
figure_file_names <- c(
  "fig-raw-diss" = "turnover_distribution_dataset_medians_by_framework_and_facet.pdf",
  "fig-hfp-mag-mean-diss" = "turnover_distribution_mean_vs_human_footprint_effect_magnitude.pdf",
  "fig-hh-mag-mean-diss" = "turnover_distribution_mean_vs_habitat_heterogeneity_effect_magnitude.pdf",
  "pod-pa-posterior-pred-fig" = "direction_predictions_podani_presence_absence_ecosystem_land_use.pdf",
  "fig-pred-bas-abun-dir" = "direction_predictions_baselga_abundance_ecosystem_land_use.pdf",
  "fig-pred-bas-pa-dir" = "direction_predictions_baselga_presence_absence_ecosystem_land_use.pdf",
  "fig-pod-abun-contr-dir" = "direction_land_use_contrasts_podani_abundance.pdf",
  "fig-pod-pa-contrast" = "direction_land_use_contrasts_podani_presence_absence.pdf",
  "fig-bas-abun-contr-dir" = "direction_land_use_contrasts_baselga_abundance.pdf",
  "fig-bas-pa-contr-dir" = "direction_land_use_contrasts_baselga_presence_absence.pdf",
  "fig-posterior-draws-pod-pa" = "direction_dataset_predictor_effects_podani_presence_absence.pdf",
  "fig-posterior-draws-bas-abun" = "direction_dataset_predictor_effects_baselga_abundance.pdf",
  "fig-posterior-draws-bas-pa" = "direction_dataset_predictor_effects_baselga_presence_absence.pdf",
  "fig-podani-abun-dir-rf" = "direction_taxon_random_effects_podani_abundance.pdf",
  "fig-pod-pa-dir-rf" = "direction_taxon_random_effects_podani_presence_absence.pdf",
  "fig-bas-abun-dir-rf" = "direction_taxon_random_effects_baselga_abundance.pdf",
  "fig-bas-pa-dir-rf" = "direction_taxon_random_effects_baselga_presence_absence.pdf",
  "fig-hfp-magnitude" = "magnitude_by_turnover_direction_human_footprint.pdf",
  "fig-hh-magnitude" = "magnitude_by_turnover_direction_habitat_heterogeneity.pdf",
  "fig-pred-pod-pa-mag" = "magnitude_predictions_podani_presence_absence_ecosystem_land_use.pdf",
  "fig-pred-bas-abun-mag" = "magnitude_predictions_baselga_abundance_ecosystem_land_use.pdf",
  "fig-pred-bas-pa-mag" = "magnitude_predictions_baselga_presence_absence_ecosystem_land_use.pdf",
  "fig-pod-abun-mag-rf" = "magnitude_taxon_random_effects_podani_abundance.pdf",
  "fig-pod-pa-mag-rf" = "magnitude_taxon_random_effects_podani_presence_absence.pdf",
  "fig-bas-abun-mag-rf" = "magnitude_taxon_random_effects_baselga_abundance.pdf",
  "fig-bas-pa-mag-rf" = "magnitude_taxon_random_effects_baselga_presence_absence.pdf",
  "fig-hfp-shape" = "response_shape_framework_concordance_human_footprint.pdf",
  "fig-hh-shape" = "response_shape_framework_concordance_habitat_heterogeneity.pdf",
  "fig-pred-pod-abun-shp" = "response_shape_predictions_podani_abundance.pdf",
  "fig-pred-pod-pa-shp" = "response_shape_predictions_podani_presence_absence.pdf",
  "fig-pred-bas-abun-shp" = "response_shape_predictions_baselga_abundance.pdf",
  "fig-pred-bas-pa-shp" = "response_shape_predictions_baselga_presence_absence.pdf",
  "fig-pod-abun-rf-shp" = "response_shape_taxon_random_effects_podani_abundance.pdf",
  "fig-pod-pa-rf-shp" = "response_shape_taxon_random_effects_podani_presence_absence.pdf",
  "fig-bas-abun-rf-shp" = "response_shape_taxon_random_effects_baselga_abundance.pdf",
  "fig-bas-pa-rf-shp" = "response_shape_taxon_random_effects_baselga_presence_absence.pdf",
  "fig-posterior-draws-pod-pa-shp" = "response_shape_dataset_predictor_effects_podani_presence_absence.pdf",
  "fig-posterior-draws-bas-abun-shp" = "response_shape_dataset_predictor_effects_baselga_abundance.pdf",
  "fig-posterior-draws-bas-pa-shp" = "response_shape_dataset_predictor_effects_baselga_presence_absence.pdf",
  "fig-corr-dist" = "framework_sensitivity_beta_diversity_abundance_presence_absence_correlations.pdf",
  "fig-quantile-corr" = "framework_sensitivity_directional_support_framework_correlations.pdf",
  "fig-fun-qual" = "functional_space_quality_histogram.pdf"
)


# ----------------------------------------------------------------------
# Shared synthesis data used by several framework-level figures
# ----------------------------------------------------------------------
# Load synthesis metadata once and derive focused tables used by the
# framework-sensitivity, magnitude, and response-shape concordance figures.
synthesis_metadata<- readxl::read_excel("S6_Synthesis_model/data/synthesis_data.xlsx") |> 
  dplyr::filter(!dataset %in% c("N67TTP", "N78TTP", "S47TTP")) |> 
  rename(framework = "beta_type",
         feature = "metric_type")

r2_comparison <- synthesis_metadata |> 
  select(dataset,facet,direction,harrel_davis,median_diff,framework,facet,feature,)

magnitude_hh_comparison <- synthesis_metadata |> 
  select(dataset,facet,direction,framework,facet,feature,het_magnitude,direction)

magnitude_hfp_comparison <- synthesis_metadata |> 
  select(dataset,facet,direction,framework,facet,feature,hfp_magnitude,direction)

shape_hh_comparison <- synthesis_metadata |> 
  select(dataset,facet,direction,framework,facet,feature,het_modal_shape)

shape_hfp_comparison <- synthesis_metadata |> 
  select(dataset,facet,direction,framework,facet,feature,hfp_modal_shape)


# ----------------------------------------------------------------------
# Beta-diversity outputs shared by turnover and framework figures
# ----------------------------------------------------------------------
# Loads pairwise turnover objects once. The first turnover-distribution figure
# and the later framework-sensitivity histogram both use these objects.
# Locate the saved pairwise beta-diversity outputs for all framework/data-type combinations.
beta_dissimilarity_files <- list.files(
  "S2_get_beta_diversity/betadiv_output",
  recursive = TRUE, full.names = TRUE
)

# Index the beta-diversity files and keep the loaded objects with their framework metadata.
beta_file_index <- tibble(file = beta_dissimilarity_files) |>
  mutate(
    # Extract dataset name from the file basename
    dataset = basename(file) |> str_remove("_beta_Output\\.rds"),
    # Get the directory part to extract more info (e.g., "Baselga_abun", "Podani_pa", etc.)
    dir_info = dirname(file) |> basename(),
    # Extract framework: assume it is either "Baselga" or "Podani"
    framework = str_extract(dir_info, "Baselga|Podani"),
    # Extract feature: assume it is either "abun" or "pa"
    feature = str_extract(dir_info, "abun|pa"),
    # Load the RDS object; each object is assumed to be a list with facets ("taxonomic", "functional")
    obj = map(file, readRDS)
  )

# Unnest taxonomic and functional turnover objects from each loaded file.
beta_framework_long <- beta_file_index |>
  mutate(
    facet_data = map(obj, ~ enframe(.x, name = "facet", value = "beta"))
  ) |>
  unnest(facet_data) |>
  select(dataset, feature, framework, facet, beta)

beta_framework_wide <- beta_framework_long |>
  pivot_wider(
    names_from = framework,
    values_from = beta
  ) |>
  arrange(dataset, facet, feature) |> 
  mutate(
    Baselga = map(Baselga, ~ .x[[2]]),
    Podani  = map(Podani,  ~ .x[[2]])
  )  |> 
  rowwise() |> 
  mutate(cor = cor(Baselga,Podani)) |> 
  mutate(feature = ifelse(feature == "pa","Presence-absence","Abundance")) |> 
  mutate(facet = ifelse(facet == "Taxonomic","Taxonomic turnover","Functional turnover")) |> 
  dplyr::filter(!dataset %in% c("N67TTP", "N78TTP", "S47TTP"))

# Compute summary statistics per group
beta_correlation_summary <- beta_framework_wide |>
  mutate(facet = factor(facet, levels=c("Taxonomic turnover","Functional turnover"))) |> 
    mutate(feature = factor(feature, levels=c("Presence-absence","Abundance"))) |> 
  group_by(facet, feature) |>
  summarise(
    mean_cor = median(cor, na.rm = TRUE),
    lower_ci = quantile(cor, 0.025, na.rm = TRUE),
    upper_ci = quantile(cor, 0.975, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    label = paste0(" Median = ", format(round(mean_cor, 3),digits=3),
                   "\n95% CI [", format(round(lower_ci, 3),digits=3),
                   ", ", format(round(upper_ci, 3),digits=3), "]")
  ) 

# ----------------------------------------------------------------------
# Taxonomic and functional turnover across datasets
# ----------------------------------------------------------------------
# Recreates the dataset-level turnover distribution figure.
# Process the nested beta_framework_wide object to extract summary statistics for each beta framework
beta_distribution_summary <- beta_framework_wide |>
  ungroup() |> 
  # Convert the dist objects to numeric vectors
  mutate(
    Baselga_values = map(Baselga, ~ as.numeric(.x)),
    Podani_values = map(Podani, ~ as.numeric(.x)),
  ) |>
  # Pivot the two columns into a long format
  pivot_longer(cols = c("Baselga_values", "Podani_values"),
               names_to = "beta_type", values_to = "values") |>
  # Clean up beta_type names (remove _values suffix)
  mutate(beta_type = sub("_values", "", beta_type)) |>
  # Calculate median and quantiles for each row
  mutate(
    median = map_dbl(values, ~ Hmisc::smedian.hilow(.x, na.rm = TRUE)[1]),
    lower  = map_dbl(values, ~ Hmisc::smedian.hilow(.x, na.rm = TRUE)[2]),
    upper  = map_dbl(values, ~ Hmisc::smedian.hilow(.x, na.rm = TRUE)[3])
  ) |> 
  select(dataset,feature,facet,median,lower,upper,beta_type) 

make_plot <- function(
    data,
    framework_val,
    feature_val,
    dodge_width = 0.5,
    show_x_axis = TRUE,
    show_legend = FALSE
) {
  
  # 1. Filter to the desired combination
  d <- data |>
    filter(beta_type == framework_val, feature == feature_val)
  
  # 2. Compute ordering based on taxonomic turnover within this panel
  order_df <- d |>
    filter(facet == "Taxonomic turnover") |>
    mutate(order_val = as.numeric(fct_reorder(dataset, median, .desc = FALSE))) |>
    select(dataset, order_val)
  
  d <- d |>
    left_join(order_df, by = "dataset") |>
    mutate(dataset_order_local = fct_reorder(dataset, order_val, .desc = FALSE)) |>
    ungroup()
  
  # 3. Compute summary for both facets
  stats <- d |>
    group_by(facet) |>
    summarise(
      mean_med = mean(median),
      lower_ci = mean(lower),
      upper_ci = mean(upper),
      .groups = "drop"
    )
  
  # assemble single label text
  label_text <- paste0(
    "Species = ", sprintf("%.2f [%.2f, %.2f]",
                          stats$mean_med[stats$facet=="Taxonomic turnover"],
                          stats$lower_ci[stats$facet=="Taxonomic turnover"],
                          stats$upper_ci[stats$facet=="Taxonomic turnover"]
    ),
    "\nTraits  = ", sprintf("%.2f [%.2f, %.2f]",
                            stats$mean_med[stats$facet=="Functional turnover"],
                            stats$lower_ci[stats$facet=="Functional turnover"],
                            stats$upper_ci[stats$facet=="Functional turnover"]
    )
  )
  
  pos_dodge <- position_dodge(width = dodge_width)
  
  # 4. Build the plot with geom_label
  ggplot(d, aes(x = dataset_order_local, y = median)) +
    geom_errorbar(aes(ymin = lower, ymax = upper, color = facet),
                  width = 0.1, position = pos_dodge, alpha = 0.5) +
    geom_point(position = pos_dodge, shape = 21, aes(fill = facet)) +
    
    # white‐filled label so text is readable
    geom_label(
      x = 25,
      y = 0.5, 
      label = label_text,
      fill     = "white",
      label.size = .2,
      hjust    = 0,
      vjust    = 0.5,
      size     = convert_size(8),
      fontface = "bold",
      inherit.aes = FALSE
    ) +
    
    coord_flip() +
    labs(x     = NULL,
         y     = NULL,
         color = "Facet",
         fill  = "Facet") +
    theme_supplementary(base_size = 10) +
    theme(
      axis.text.y     = element_blank(),
      axis.ticks.y    = element_blank(),
      legend.position = if (show_legend) "bottom" else "none",
      strip.text      = element_text(face = "bold"),
      panel.grid      = element_blank(),
      plot.margin     = margin(3, 3, 3, 3),
      axis.text.x     = if (show_x_axis) element_text() else element_blank(),
      axis.ticks.x    = if (show_x_axis) element_line() else element_blank(),
    ) +
scale_colour_manual(
  breaks = c("Taxonomic turnover", "Functional turnover"),
  values = c("Taxonomic turnover" = "#0072B2",
             "Functional turnover" = "#D55E00")
) +
scale_fill_manual(
  breaks = c("Taxonomic turnover", "Functional turnover"),
  values = c("Taxonomic turnover" = "#0072B2",
             "Functional turnover" = "#D55E00")
)
    
}


# Create the four separate plots:
raw_diss_legend <- cowplot::get_legend(
  make_plot(beta_distribution_summary, "Baselga", "Presence-absence", show_legend = TRUE)
)

baselga_presence_absence_turnover_distribution_plot <- make_plot(beta_distribution_summary, "Baselga", "Presence-absence", show_x_axis = FALSE)
baselga_abundance_turnover_distribution_plot <- make_plot(beta_distribution_summary, "Baselga", "Abundance", show_x_axis = FALSE)
podani_presence_absence_turnover_distribution_plot <- make_plot(beta_distribution_summary, "Podani",  "Presence-absence") 
podani_abundance_turnover_distribution_plot <- make_plot(beta_distribution_summary, "Podani",  "Abundance")

raw_diss_column_strips <- cowplot::plot_grid(
  NULL,
  cowplot::ggdraw() + cowplot::draw_label("Presence-absence", fontface = "bold", size = 10),
  cowplot::ggdraw() + cowplot::draw_label("Abundance", fontface = "bold", size = 10),
  NULL,
  nrow = 1,
  rel_widths = c(0.04, 1, 1, 0.08)
)

raw_diss_row_baselga <- cowplot::plot_grid(
  NULL,
  baselga_presence_absence_turnover_distribution_plot,
  baselga_abundance_turnover_distribution_plot,
  cowplot::ggdraw() + cowplot::draw_label("Baselga", angle = -90, fontface = "bold", size = 10),
  nrow = 1,
  rel_widths = c(0.04, 1, 1, 0.08),
  align = "hv",
  axis = "tblr"
)

raw_diss_row_podani <- cowplot::plot_grid(
  NULL,
  podani_presence_absence_turnover_distribution_plot,
  podani_abundance_turnover_distribution_plot,
  cowplot::ggdraw() + cowplot::draw_label("Podani", angle = -90, fontface = "bold", size = 10),
  nrow = 1,
  rel_widths = c(0.04, 1, 1, 0.08),
  align = "hv",
  axis = "tblr"
)

raw_diss_panel_grid <- cowplot::plot_grid(
  raw_diss_column_strips,
  raw_diss_row_baselga,
  raw_diss_row_podani,
  ncol = 1,
  rel_heights = c(0.07, 1, 1)
)

raw_diss_with_x_label <- cowplot::plot_grid(
  raw_diss_panel_grid,
  cowplot::ggdraw() + cowplot::draw_label("Turnover (median ± 95% CI)", fontface = "bold", size = 10),
  ncol = 1,
  rel_heights = c(1, 0.06)
)

raw_diss_with_axis_labels <- cowplot::plot_grid(
  cowplot::ggdraw() + cowplot::draw_label("Dataset ordered by median taxonomic dissimilarity", angle = 90, fontface = "bold", size = 10),
  raw_diss_with_x_label,
  nrow = 1,
  rel_widths = c(0.04, 1)
)

raw_diss_plot <- cowplot::plot_grid(
  raw_diss_with_axis_labels,
  raw_diss_legend,
  ncol = 1,
  rel_heights = c(1, 0.08)
)

save_supplementary_plot("fig-raw-diss", width = 7, height = 7, dpi = 600)

# ----------------------------------------------------------------------
# Observed turnover versus fitted turnover along Human Footprint
# ----------------------------------------------------------------------
# Recreates the relationship between mean observed turnover and cumulative fitted turnover along Human Footprint.


magnitude_by_range <- beta_distribution_summary |>
  select(dataset, feature, facet, beta_type, median, lower, upper) |>
  rename(framework = beta_type) |>
  left_join(
    synthesis_metadata |>
      select(dataset, feature, facet, framework,
             hfp_magnitude, het_magnitude, direction) |>
      mutate(
        feature = ifelse(feature == "pa", "Presence-absence", "Abundance"),
        facet   = ifelse(facet == "Taxonomic",
                         "Taxonomic turnover",
                         "Functional turnover"),
        direction = ifelse(direction == "differentiation",
                           "Increasing turnover",
                           "Decreasing turnover")
      )
  ) |>
  mutate(
    facet   = factor(facet,
                     levels = c("Taxonomic turnover",
                                "Functional turnover")),
    feature = factor(feature,
                     levels = c("Presence-absence","Abundance")),
    direction = factor(direction,
                       levels = c("Increasing turnover",
                                  "Decreasing turnover"))
  )

magnitude_by_range |>
  drop_na() |>
  ggplot(aes(x = hfp_magnitude + 0.001, y = median)) +

  # uncertainty (lighter & cleaner)
  geom_linerange(aes(ymin = lower, ymax = upper),
                 alpha = 0.15, linewidth = 0.3) +

  # points
  geom_point(shape = 21, fill = "grey30",
             size = 1.2, stroke = 0) +

  # trend
  geom_smooth(method = "lm",
              colour = "red",
              linewidth = 0.6,
              se = TRUE,
              alpha = 0.15) +

  scale_x_log10() +

  labs(
    x = "Cumulative fitted turnover along Human Footprint",
    y = "Median pairwise turnover"
  )+

  ggh4x::facet_nested(
    facet + framework ~ feature + direction,
    scales = "free_y",
    independent = "y"
  ) +

  theme_supplementary(base_size = 9) +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_text(face = "bold")
  )

save_supplementary_plot("fig-hfp-mag-mean-diss", width = 7, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Observed turnover versus fitted turnover along Habitat Heterogeneity
# ----------------------------------------------------------------------
# Recreates the relationship between mean observed turnover and cumulative fitted turnover along Habitat Heterogeneity.
 
magnitude_by_range |>
  drop_na() |>
  ggplot(aes(x = het_magnitude + 0.001, y = median)) +

  # uncertainty (lighter & cleaner)
  geom_linerange(aes(ymin = lower, ymax = upper),
                 alpha = 0.15, linewidth = 0.3) +

  # points
  geom_point(shape = 21, fill = "grey30",
             size = 1.2, stroke = 0) +

  # trend
  geom_smooth(method = "lm",
              colour = "red",
              linewidth = 0.6,
              se = TRUE,
              alpha = 0.15) +

  scale_x_log10() +

  labs(
    x = "Cumulative fitted turnover along Human Footprint",
    y = "Median pairwise turnover"
  ) +

  ggh4x::facet_nested(
    facet + framework ~ feature + direction,
    scales = "free_y",
    independent = "y"
  ) +

  theme_supplementary(base_size = 9) +
  theme(
    panel.grid.minor = element_blank(),

    axis.title = element_text(face = "bold")
  )

save_supplementary_plot("fig-hh-mag-mean-diss", width = 7, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction predictions: Podani presence-absence
# ----------------------------------------------------------------------
# Compiles posterior predictions of increasing versus decreasing turnover by ecosystem and land-use category.
direction_species_pod_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Presence_absence/direction/direction_species_base.rds"))
direction_traits_pod_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Presence_absence/direction/direction_traits_base.rds"))

podani_presence_absence_direction_taxonomic_model <- direction_species_pod_pa
podani_presence_absence_direction_functional_model <- direction_traits_pod_pa

podani_presence_absence_direction_metadata<- readxl::read_excel("S6_Synthesis_model/data/synthesis_data.xlsx") |> 
  dplyr::filter(!dataset %in% c("N67TTP", "N78TTP", "S47TTP")) |> 
  rename(framework = "beta_type",
         feature = "metric_type") |> 
  filter(framework == "Podani", feature == "pa") |> 
  mutate(facet = ifelse(facet == "Taxonomic","Species","Traits")) |> 
  rename(direction_harrel_davis = harrel_davis)

podani_presence_absence_direction_taxonomic_ecosystem_draws <- predictions(
  podani_presence_absence_direction_taxonomic_model,
  newdata = datagrid(ecosystem_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Taxonomic turnover")

podani_presence_absence_direction_functional_ecosystem_draws <- predictions(
  podani_presence_absence_direction_functional_model,
  newdata = datagrid(ecosystem_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Functional turnover")

podani_presence_absence_direction_ecosystem_prediction_data <- bind_rows(podani_presence_absence_direction_taxonomic_ecosystem_draws, podani_presence_absence_direction_functional_ecosystem_draws) |>
  select(draw, ecosystem_type, facet) |>
  mutate(
    facet = factor(facet,
                   levels = c("Taxonomic turnover",
                              "Functional turnover")),
    ecosystem_type = factor(ecosystem_type, levels = c("Freshwater","Terrestrial"))
  )|> 
  mutate(level="Ecosystem type")


#Land use values 


podani_presence_absence_direction_taxonomic_land_use_draws <- predictions(
  podani_presence_absence_direction_taxonomic_model,
  newdata = datagrid(main_land_use_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Taxonomic turnover")

podani_presence_absence_direction_functional_land_use_draws <- predictions(
  podani_presence_absence_direction_functional_model,
  newdata = datagrid(main_land_use_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Functional turnover")

podani_presence_absence_direction_land_use_prediction_data <- bind_rows(podani_presence_absence_direction_taxonomic_land_use_draws, podani_presence_absence_direction_functional_land_use_draws) |>
  select(draw, main_land_use_type, facet) |>
  mutate(
    facet = factor(facet,
                   levels = c("Taxonomic turnover",
                              "Functional turnover")),
    main_land_use_type = factor(main_land_use_type, levels = rev(c("Agriculture", "Forest", "Urban", "Multiple")))
  ) |> 
  mutate(level="Main land use")


# Define colors outside the individual figures
podani_presence_absence_direction_ecosystem_colors <- c(Freshwater = "#118ab2", Terrestrial = "#06d6a0")
podani_presence_absence_direction_land_use_colors <- c(Agriculture = "#a36627", Forest = "#848c04", Urban = "#1c1c0c", Multiple = "#dc7c5c")


podani_presence_absence_direction_quadrant_axis_annotations <- data.frame(
  label = c(
    "<span>&larr; Increasing<br>turnover</span>",
    "<span>Decreasing<br>turnover &rarr;</span>",
    "<span>&larr; Increasing<br>turnover</span>",
    "<span>Decreasing<br>turnover &rarr;</span>"
  ),
  x = c(-0.10, 0.10, -7, -7),
  y = c(6.5, 6.5, -0.35, 0.35),
  angle = c(0, 0, 90, 90),
  hjust = c(1, 0, 1, 0)
)


podani_presence_absence_direction_quadrant_data <- podani_presence_absence_direction_metadata |>
  select(dataset, facet, direction_harrel_davis) |>
  pivot_wider(names_from = facet, values_from = direction_harrel_davis)

podani_presence_absence_direction_quadrant_counts <- make_direction_quadrant_counts(podani_presence_absence_direction_quadrant_data)

podani_presence_absence_direction_quadrant_plot <- ggplot(podani_presence_absence_direction_quadrant_data, aes(y = Species, x = Traits)) +
  geom_richtext(
    data = podani_presence_absence_direction_quadrant_axis_annotations,
    aes(x = x, y = y, label = label, angle = angle, hjust = hjust),
    size = convert_size(12),
    label.color = NA,
    fill = NA,
    label.padding = grid::unit(rep(0, 4), "pt"),
    label.margin = grid::unit(rep(0, 4), "pt"),
    inherit.aes = FALSE
  )+
  geom_point(size = 2, alpha = .7) +
  geom_label(
    data = podani_presence_absence_direction_quadrant_counts,
    aes(x = Traits, y = Species, label = label),
    inherit.aes = FALSE,
    label.size = 0.15,
    fill = "white",
    alpha = 0.85,
    size = convert_size(9),
    fontface = "bold"
  ) +
  coord_cartesian(xlim = c(-7, NA), ylim = c(-10, 7),clip="on") +
  geom_hline(yintercept = 0,
             linetype = 3,
             linewidth = .1) +
  geom_vline(xintercept = 0,
             linetype = 3,
             linewidth = .1) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(
      face = "bold",
      margin = margin(b = 5)
    ),
    axis.title.x = ggtext::element_markdown(
      family = "sans",
      hjust = 0.5,
      margin = margin(t = 5)
    ),
    axis.title.y = ggtext::element_markdown(
      family = "sans",
      angle = 90,
      margin = margin(r = 4)
    ),
    axis.text.x = element_markdown(
      family = "sans",
      color = "grey30",
      margin = margin(t = 5)
    ),
    axis.text.y = element_markdown(
      family = "sans",
      color = "grey30",
    ),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.length.x = unit(0.1, "lines"),
    axis.line.y = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.length.y = unit(0.1, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  labs(
    x   = "Standardised difference in model fit<br><br><b>Functional turnover</b>",
    y   = "<b>Taxonomic turnover</b><br><br>Standardised difference in model fit",
    tag = "a"
  ) +
  scale_x_continuous(breaks=c(-6.5, -4.5, -2.5, 0, 2.5))+
  guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

podani_presence_absence_direction_prediction_axis_annotations <- data.frame(
  label = c(
    "<span>&larr; Increasing<br>turnover</span>",
    "<span>Decreasing<br>turnover &rarr;</span>"
  ),
  x      = rep(c(-0.03,  0.03),2),   # tweak these to your actual x‐limits
  y      = c( 2.5,     2.5,2.5,2.5),   # y position above your points
  angle  = c( 0,     0,0,0   ),
  hjust  = c( 1,     0,1,0   ),
  facet  = c("Taxonomic turnover", "Taxonomic turnover", "Functional turnover","Functional turnover")  # or repeat for "Trait replacement"
) |>  mutate(facet = factor(facet,levels=c("Taxonomic turnover","Functional turnover")))


podani_presence_absence_direction_ecosystem_prediction_plot <- ggplot(podani_presence_absence_direction_ecosystem_prediction_data, aes(y = ecosystem_type, x = draw, colour = ecosystem_type)) +
  stat_pointinterval(.width = c(.8, .9, .95)) +
  geom_richtext(
    data = podani_presence_absence_direction_prediction_axis_annotations,
    aes(x = x, y = y, label = label, angle = angle, hjust = hjust), 
    size=convert_size(10),
    label.color = NA,
    fill=NA,
    inherit.aes=FALSE
  ) +
  geom_vline(xintercept = 0, linetype = 3) +
  facet_grid(~facet)+
  scale_colour_manual(values = c(podani_presence_absence_direction_ecosystem_colors, podani_presence_absence_direction_land_use_colors)) +
  theme_supplementary_void(base_family = "sans", base_size = 14) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggtext::element_markdown(family = "sans", face = "bold", hjust = 0.5, size = 12, margin=margin(t=2)),
    axis.title.x = ggtext::element_markdown(family = "sans", hjust = 0.5, size = 12, margin=margin(t=2)),
    axis.text.y = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=5),hjust=1),
    axis.title.y = element_blank(),
    axis.text.x = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=5)),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.length.x = unit(0.3, "lines"),
    plot.margin = margin(3, 0, 3, 0, unit="mm"),
    legend.position="none",
    plot.tag = element_text(face="bold",size=14)
  )+
  scale_y_discrete(expand=c(.1,1), labels=c("Freshwater (n=30)","Terrestrial (n=131)"))+
  labs(x="",tag="b")+
  guides(
    x = guide_axis(cap = TRUE)
  )+
  coord_cartesian(xlim=c(-3,3),clip="off")

podani_presence_absence_direction_land_use_prediction_plot <- ggplot(podani_presence_absence_direction_land_use_prediction_data, aes(y = main_land_use_type, x = draw, colour = main_land_use_type)) +
  stat_pointinterval(.width = c(.8, .9, .95)) +
  geom_vline(xintercept = 0, linetype = 3) +
  facet_grid(~facet)+
  scale_colour_manual(values = c(podani_presence_absence_direction_ecosystem_colors, podani_presence_absence_direction_land_use_colors)) +
  theme_supplementary_void(base_family = "sans", base_size = 14) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = element_blank(),
    axis.title.x = ggtext::element_markdown(family = "sans", hjust = 0.5, size = 12, margin=margin(t=5)),
    axis.text.y = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=2),hjust=1),
    axis.title.y = element_blank(),
    axis.text.x = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=5)),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.length.x = unit(0.3, "lines"),
    plot.margin = margin(3, 0, 3, 0, unit="mm"),
    legend.position="none",
    plot.tag = element_text(face="bold",size=14)
  )+
  scale_y_discrete(labels=rev(c("Agriculture (n=38)","Forest (n=56)", "Urban (n=15)","Multiple (n=52)")))+
  labs(x="Standardised difference in model fit<br><br><b>Posterior predictions</b>",tag="c")+
  guides(
    x = guide_axis(cap = TRUE)
  )+
  coord_cartesian(xlim=c(-5,8),clip="off")

podani_presence_absence_direction_quadrant_plot | (podani_presence_absence_direction_ecosystem_prediction_plot / podani_presence_absence_direction_land_use_prediction_plot)


save_supplementary_plot("pod-pa-posterior-pred-fig", width = 12, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction predictions: Baselga abundance
# ----------------------------------------------------------------------
# Compiles posterior predictions of increasing versus decreasing turnover by ecosystem and land-use category.
direction_species_bas_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Abundance/direction/direction_species_base.rds"))
direction_traits_bas_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Abundance/direction/direction_traits_base.rds"))

baselga_abundance_direction_taxonomic_model <- direction_species_bas_abun
baselga_abundance_direction_functional_model <- direction_traits_bas_abun

baselga_abundance_direction_metadata<- readxl::read_excel("S6_Synthesis_model/data/synthesis_data.xlsx") |> 
  dplyr::filter(!dataset %in% c("N67TTP", "N78TTP", "S47TTP")) |> 
  rename(framework = "beta_type",
         feature = "metric_type") |> 
  filter(framework == "Baselga", feature == "abun") |> 
  mutate(facet = ifelse(facet == "Taxonomic","Species","Traits")) |> 
  rename(direction_harrel_davis = harrel_davis)

baselga_abundance_direction_taxonomic_ecosystem_draws <- predictions(
  baselga_abundance_direction_taxonomic_model,
  newdata = datagrid(ecosystem_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Taxonomic turnover")

baselga_abundance_direction_functional_ecosystem_draws <- predictions(
  baselga_abundance_direction_functional_model,
  newdata = datagrid(ecosystem_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Functional turnover")

baselga_abundance_direction_ecosystem_prediction_data <- bind_rows(baselga_abundance_direction_taxonomic_ecosystem_draws, baselga_abundance_direction_functional_ecosystem_draws) |>
  select(draw, ecosystem_type, facet) |>
  mutate(
    facet = factor(facet,
                   levels = c("Taxonomic turnover",
                              "Functional turnover")),
    ecosystem_type = factor(ecosystem_type, levels = c("Freshwater","Terrestrial"))
  )|> 
  mutate(level="Ecosystem type")


#Land use values 


baselga_abundance_direction_taxonomic_land_use_draws <- predictions(
  baselga_abundance_direction_taxonomic_model,
  newdata = datagrid(main_land_use_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Taxonomic turnover")

baselga_abundance_direction_functional_land_use_draws <- predictions(
  baselga_abundance_direction_functional_model,
  newdata = datagrid(main_land_use_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Functional turnover")

baselga_abundance_direction_land_use_prediction_data <- bind_rows(baselga_abundance_direction_taxonomic_land_use_draws, baselga_abundance_direction_functional_land_use_draws) |>
  select(draw, main_land_use_type, facet) |>
  mutate(
    facet = factor(facet,
                   levels = c("Taxonomic turnover",
                              "Functional turnover")),
    main_land_use_type = factor(main_land_use_type, levels = rev(c("Agriculture", "Forest", "Urban", "Multiple")))
  ) |> 
  mutate(level="Main land use")


# Define colors outside the individual figures
baselga_abundance_direction_ecosystem_colors <- c(Freshwater = "#118ab2", Terrestrial = "#06d6a0")
baselga_abundance_direction_land_use_colors <- c(Agriculture = "#a36627", Forest = "#848c04", Urban = "#1c1c0c", Multiple = "#dc7c5c")


baselga_abundance_direction_quadrant_axis_annotations <- data.frame(
  label = c(
    "<span>&larr; Increasing<br>turnover</span>",
    "<span>Decreasing<br>turnover &rarr;</span>",
    "<span>&larr; Increasing<br>turnover</span>",
    "<span>Decreasing<br>turnover &rarr;</span>"
  ),
  x = c(-0.10, 0.10, -7, -7),
  y = c(6.5, 6.5, -0.35, 0.35),
  angle = c(0, 0, 90, 90),
  hjust = c(1, 0, 1, 0)
)



baselga_abundance_direction_quadrant_data <- baselga_abundance_direction_metadata |>
  select(dataset, facet, direction_harrel_davis) |>
  pivot_wider(names_from = facet, values_from = direction_harrel_davis)

baselga_abundance_direction_quadrant_counts <- make_direction_quadrant_counts(baselga_abundance_direction_quadrant_data)

baselga_abundance_direction_quadrant_plot <- ggplot(baselga_abundance_direction_quadrant_data, aes(y = Species, x = Traits)) +
  geom_richtext(
    data = baselga_abundance_direction_quadrant_axis_annotations,
    aes(x = x, y = y, label = label, angle = angle, hjust = hjust), 
    size = convert_size(12),
    label.color = NA,
    fill = NA,
    label.padding = grid::unit(rep(0, 4), "pt"),
    label.margin = grid::unit(rep(0, 4), "pt"),
    inherit.aes = FALSE
  )+
  geom_point(size = 2, alpha = .7) +
  geom_label(
    data = baselga_abundance_direction_quadrant_counts,
    aes(x = Traits, y = Species, label = label),
    inherit.aes = FALSE,
    label.size = 0.15,
    fill = "white",
    alpha = 0.85,
    size = convert_size(9),
    fontface = "bold"
  ) +
  coord_cartesian(xlim = c(-7, NA), ylim = c(-10, 7),clip="on") +
  geom_hline(yintercept = 0,
             linetype = 3,
             linewidth = .1) +
  geom_vline(xintercept = 0,
             linetype = 3,
             linewidth = .1) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(
      face = "bold",
      margin = margin(b = 5)
    ),
    axis.title.x = ggtext::element_markdown(
      family = "sans",
      hjust = 0.5,
      margin = margin(t = 5)
    ),
    axis.title.y = ggtext::element_markdown(
      family = "sans",
      angle = 90,
      margin = margin(r = 4)
    ),
    axis.text.x = element_markdown(
      family = "sans",
      color = "grey30",
      margin = margin(t = 5)
    ),
    axis.text.y = element_markdown(
      family = "sans",
      color = "grey30",
    ),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.length.x = unit(0.1, "lines"),
    axis.line.y = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.length.y = unit(0.1, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  labs(
    x   = "Standardised difference in model fit<br><br><b>Functional turnover</b>",
    y   = "<b>Taxonomic turnover</b><br><br>Standardised difference in model fit",
    tag = "a"
  ) +
  scale_x_continuous(breaks=c(-6.5, -4.5, -2.5, 0, 2.5))+
  guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_abundance_direction_prediction_axis_annotations <- data.frame(
  label = c(
    "<span>&larr; Increasing<br>turnover</span>",
    "<span>Decreasing<br>turnover &rarr;</span>"
  ),
  x      = rep(c(-0.03,  0.03),2),   # tweak these to your actual x‐limits
  y      = c( 2.5,     2.5,2.5,2.5),   # y position above your points
  angle  = c( 0,     0,0,0   ),
  hjust  = c( 1,     0,1,0   ),
  facet  = c("Taxonomic turnover", "Taxonomic turnover", "Functional turnover","Functional turnover")  # or repeat for "Trait replacement"
) |>  mutate(facet = factor(facet,levels=c("Taxonomic turnover","Functional turnover")))


baselga_abundance_direction_ecosystem_prediction_plot <- ggplot(baselga_abundance_direction_ecosystem_prediction_data, aes(y = ecosystem_type, x = draw, colour = ecosystem_type)) +
  stat_pointinterval(.width = c(.8, .9, .95)) +
  geom_richtext(
    data = baselga_abundance_direction_prediction_axis_annotations,
    aes(x = x, y = y, label = label, angle = angle, hjust = hjust), 
    size=convert_size(10),
    label.color = NA,
    inherit.aes=FALSE
  ) +
  geom_vline(xintercept = 0, linetype = 3) +
  facet_grid(~facet)+
  scale_colour_manual(values = c(baselga_abundance_direction_ecosystem_colors, baselga_abundance_direction_land_use_colors)) +
  theme_supplementary_void(base_family = "sans", base_size = 14) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggtext::element_markdown(family = "sans", face = "bold", hjust = 0.5, size = 12, margin=margin(t=2)),
    axis.title.x = ggtext::element_markdown(family = "sans", hjust = 0.5, size = 12, margin=margin(t=2)),
    axis.text.y = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=5),hjust=1),
    axis.title.y = element_blank(),
    axis.text.x = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=5)),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.length.x = unit(0.3, "lines"),
    plot.margin = margin(3, 0, 3, 0, unit="mm"),
    legend.position="none",
    plot.tag = element_text(face="bold",size=14)
  )+
  scale_y_discrete(expand=c(.1,1), labels=c("Freshwater (n=30)","Terrestrial (n=131)"))+
  labs(x="",tag="b")+
  guides(
    x = guide_axis(cap = TRUE)
  )+
  coord_cartesian(xlim=c(-3,3),clip="off")

baselga_abundance_direction_land_use_prediction_plot <- ggplot(baselga_abundance_direction_land_use_prediction_data, aes(y = main_land_use_type, x = draw, colour = main_land_use_type)) +
  stat_pointinterval(.width = c(.8, .9, .95)) +
  geom_vline(xintercept = 0, linetype = 3) +
  facet_grid(~facet)+
  scale_colour_manual(values = c(baselga_abundance_direction_ecosystem_colors, baselga_abundance_direction_land_use_colors)) +
  theme_supplementary_void(base_family = "sans", base_size = 14) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = element_blank(),
    axis.title.x = ggtext::element_markdown(family = "sans", hjust = 0.5, size = 12, margin=margin(t=5)),
    axis.text.y = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=2),hjust=1),
    axis.title.y = element_blank(),
    axis.text.x = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=5)),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.length.x = unit(0.3, "lines"),
    plot.margin = margin(3, 0, 3, 0, unit="mm"),
    legend.position="none",
    plot.tag = element_text(face="bold",size=14)
  )+
  scale_y_discrete(labels=rev(c("Agriculture (n=38)","Forest (n=56)", "Urban (n=15)","Multiple (n=52)")))+
  labs(x="Standardised difference in model fit<br><br><b>Posterior predictions</b>",tag="c")+
  guides(
    x = guide_axis(cap = TRUE)
  )+
  coord_cartesian(xlim=c(-5,8),clip="off")

baselga_abundance_direction_quadrant_plot | (baselga_abundance_direction_ecosystem_prediction_plot / baselga_abundance_direction_land_use_prediction_plot)

save_supplementary_plot("fig-pred-bas-abun-dir", width = 14, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction predictions: Baselga presence-absence
# ----------------------------------------------------------------------
# Compiles posterior predictions of increasing versus decreasing turnover by ecosystem and land-use category.
direction_species_bas_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Presence_absence/direction/direction_species_base.rds"))
direction_traits_bas_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Presence_absence/direction/direction_traits_base.rds"))

baselga_presence_absence_direction_taxonomic_model <- direction_species_bas_pa
baselga_presence_absence_direction_functional_model <- direction_traits_bas_pa

baselga_presence_absence_direction_metadata<- readxl::read_excel("S6_Synthesis_model/data/synthesis_data.xlsx") |> 
  dplyr::filter(!dataset %in% c("N67TTP", "N78TTP", "S47TTP")) |> 
  rename(framework = "beta_type",
         feature = "metric_type") |> 
  filter(framework == "Baselga", feature == "pa") |> 
  mutate(facet = ifelse(facet == "Taxonomic","Species","Traits")) |> 
    rename(direction_harrel_davis = harrel_davis)

baselga_presence_absence_direction_taxonomic_ecosystem_draws <- predictions(
  baselga_presence_absence_direction_taxonomic_model,
  newdata = datagrid(ecosystem_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Taxonomic turnover")

baselga_presence_absence_direction_functional_ecosystem_draws <- predictions(
  baselga_presence_absence_direction_functional_model,
  newdata = datagrid(ecosystem_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Functional turnover")

baselga_presence_absence_direction_ecosystem_prediction_data <- bind_rows(baselga_presence_absence_direction_taxonomic_ecosystem_draws, baselga_presence_absence_direction_functional_ecosystem_draws) |>
  select(draw, ecosystem_type, facet) |>
  mutate(
    facet = factor(facet,
                   levels = c("Taxonomic turnover",
                              "Functional turnover")),
    ecosystem_type = factor(ecosystem_type, levels = c("Freshwater","Terrestrial"))
  )|> 
  mutate(level="Ecosystem type")


#Land use values 


baselga_presence_absence_direction_taxonomic_land_use_draws <- predictions(
  baselga_presence_absence_direction_taxonomic_model,
  newdata = datagrid(main_land_use_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Taxonomic turnover")

baselga_presence_absence_direction_functional_land_use_draws <- predictions(
  baselga_presence_absence_direction_functional_model,
  newdata = datagrid(main_land_use_type=unique),
  re_formula = NA,
  type = "response"
) |>
  posterior_draws() |>
  mutate(facet = "Functional turnover")

baselga_presence_absence_direction_land_use_prediction_data <- bind_rows(baselga_presence_absence_direction_taxonomic_land_use_draws, baselga_presence_absence_direction_functional_land_use_draws) |>
  select(draw, main_land_use_type, facet) |>
  mutate(
    facet = factor(facet,
                   levels = c("Taxonomic turnover",
                              "Functional turnover")),
    main_land_use_type = factor(main_land_use_type, levels = rev(c("Agriculture", "Forest", "Urban", "Multiple")))
  ) |> 
  mutate(level="Main land use")


# Define colors outside the individual figures
baselga_presence_absence_direction_ecosystem_colors <- c(Freshwater = "#118ab2", Terrestrial = "#06d6a0")
baselga_presence_absence_direction_land_use_colors <- c(Agriculture = "#a36627", Forest = "#848c04", Urban = "#1c1c0c", Multiple = "#dc7c5c")


baselga_presence_absence_direction_quadrant_axis_annotations <- data.frame(
  label = c(
    "<span>&larr; Increasing<br>turnover</span>",
    "<span>Decreasing<br>turnover &rarr;</span>",
    "<span>&larr; Increasing<br>turnover</span>",
    "<span>Decreasing<br>turnover &rarr;</span>"
  ),
  x = c(-0.10, 0.10, -7, -7),
  y = c(6.5, 6.5, -0.35, 0.35),
  angle = c(0, 0, 90, 90),
  hjust = c(1, 0, 1, 0)
)



baselga_presence_absence_direction_quadrant_data <- baselga_presence_absence_direction_metadata |>
  select(dataset, facet, direction_harrel_davis) |>
  pivot_wider(names_from = facet, values_from = direction_harrel_davis)

baselga_presence_absence_direction_quadrant_counts <- make_direction_quadrant_counts(baselga_presence_absence_direction_quadrant_data)

baselga_presence_absence_direction_quadrant_plot <- ggplot(baselga_presence_absence_direction_quadrant_data, aes(y = Species, x = Traits)) +
  geom_richtext(
    data = baselga_presence_absence_direction_quadrant_axis_annotations,
    aes(x = x, y = y, label = label, angle = angle, hjust = hjust), 
    size = convert_size(12),
    label.color = NA,
    fill = NA,
    label.padding = grid::unit(rep(0, 4), "pt"),
    label.margin = grid::unit(rep(0, 4), "pt"),
    inherit.aes = FALSE
  )+
  geom_point(size = 2, alpha = .7) +
  geom_label(
    data = baselga_presence_absence_direction_quadrant_counts,
    aes(x = Traits, y = Species, label = label),
    inherit.aes = FALSE,
    label.size = 0.15,
    fill = "white",
    alpha = 0.85,
    size = convert_size(9),
    fontface = "bold"
  ) +
  coord_cartesian(xlim = c(-7, NA), ylim = c(-10, 7),clip="on") +
  geom_hline(yintercept = 0,
             linetype = 3,
             linewidth = .1) +
  geom_vline(xintercept = 0,
             linetype = 3,
             linewidth = .1) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(
      face = "bold",
      margin = margin(b = 5)
    ),
    axis.title.x = ggtext::element_markdown(
      family = "sans",
      hjust = 0.5,
      margin = margin(t = 5)
    ),
    axis.title.y = ggtext::element_markdown(
      family = "sans",
      angle = 90,
      margin = margin(r = 4)
    ),
    axis.text.x = element_markdown(
      family = "sans",
      color = "grey30",
      margin = margin(t = 5)
    ),
    axis.text.y = element_markdown(
      family = "sans",
      color = "grey30",
    ),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.length.x = unit(0.1, "lines"),
    axis.line.y = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey70", linewidth = 0.1),
    axis.ticks.length.y = unit(0.1, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  labs(
    x   = "Standardised difference in model fit<br><br><b>Functional turnover</b>",
    y   = "<b>Taxonomic turnover</b><br><br>Standardised difference in model fit",
    tag = "a"
  ) +
  scale_x_continuous(breaks=c(-6.5, -4.5, -2.5, 0, 2.5))+
  guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_presence_absence_direction_prediction_axis_annotations <- data.frame(
  label = c(
    "<span>&larr; Increasing<br>turnover</span>",
    "<span>Decreasing<br>turnover &rarr;</span>"
  ),
  x      = rep(c(-0.03,  0.03),2),   # tweak these to your actual x‐limits
  y      = c( 2.5,     2.5,2.5,2.5),   # y position above your points
  angle  = c( 0,     0,0,0   ),
  hjust  = c( 1,     0,1,0   ),
  facet  = c("Taxonomic turnover", "Taxonomic turnover", "Functional turnover","Functional turnover")  # or repeat for "Trait replacement"
) |>  mutate(facet = factor(facet,levels=c("Taxonomic turnover","Functional turnover")))


baselga_presence_absence_direction_ecosystem_prediction_plot <- ggplot(baselga_presence_absence_direction_ecosystem_prediction_data, aes(y = ecosystem_type, x = draw, colour = ecosystem_type)) +
  stat_pointinterval(.width = c(.8, .9, .95)) +
  geom_richtext(
    data = baselga_presence_absence_direction_prediction_axis_annotations,
    aes(x = x, y = y, label = label, angle = angle, hjust = hjust), 
    size=convert_size(10),
    label.color = NA,
    inherit.aes=FALSE
  ) +
  geom_vline(xintercept = 0, linetype = 3) +
  facet_grid(~facet)+
  scale_colour_manual(values = c(baselga_presence_absence_direction_ecosystem_colors, baselga_presence_absence_direction_land_use_colors)) +
  theme_supplementary_void(base_family = "sans", base_size = 14) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggtext::element_markdown(family = "sans", face = "bold", hjust = 0.5, size = 12, margin=margin(t=2)),
    axis.title.x = ggtext::element_markdown(family = "sans", hjust = 0.5, size = 12, margin=margin(t=2)),
    axis.text.y = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=5),hjust=1),
    axis.title.y = element_blank(),
    axis.text.x = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=5)),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.length.x = unit(0.3, "lines"),
    plot.margin = margin(3, 0, 3, 0, unit="mm"),
    legend.position="none",
    plot.tag = element_text(face="bold",size=14)
  )+
  scale_y_discrete(expand=c(.1,1), labels=c("Freshwater (n=30)","Terrestrial (n=131)"))+
  labs(x="",tag="b")+
  guides(
    x = guide_axis(cap = TRUE)
  )+
  coord_cartesian(xlim=c(-3,3),clip="off")

baselga_presence_absence_direction_land_use_prediction_plot <- ggplot(baselga_presence_absence_direction_land_use_prediction_data, aes(y = main_land_use_type, x = draw, colour = main_land_use_type)) +
  stat_pointinterval(.width = c(.8, .9, .95)) +
  geom_vline(xintercept = 0, linetype = 3) +
  facet_grid(~facet)+
  scale_colour_manual(values = c(baselga_presence_absence_direction_ecosystem_colors, baselga_presence_absence_direction_land_use_colors)) +
  theme_supplementary_void(base_family = "sans", base_size = 14) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = element_blank(),
    axis.title.x = ggtext::element_markdown(family = "sans", hjust = 0.5, size = 12, margin=margin(t=5)),
    axis.text.y = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=2),hjust=1),
    axis.title.y = element_blank(),
    axis.text.x = ggtext::element_markdown(family = "sans", size = 12, margin=margin(t=5)),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.x = element_line(color = "grey20", linewidth=0.1),
    axis.ticks.length.x = unit(0.3, "lines"),
    plot.margin = margin(3, 0, 3, 0, unit="mm"),
    legend.position="none",
    plot.tag = element_text(face="bold",size=14)
  )+
  scale_y_discrete(labels=rev(c("Agriculture (n=38)","Forest (n=56)", "Urban (n=15)","Multiple (n=52)")))+
  labs(x="Standardised difference in model fit<br><br><b>Posterior predictions</b>",tag="c")+
  guides(
    x = guide_axis(cap = TRUE)
  )+
  coord_cartesian(xlim=c(-5,8),clip="off")

baselga_presence_absence_direction_quadrant_plot | (baselga_presence_absence_direction_ecosystem_prediction_plot / baselga_presence_absence_direction_land_use_prediction_plot)

save_supplementary_plot("fig-pred-bas-pa-dir", width = 14, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction land-use contrasts: Podani abundance
# ----------------------------------------------------------------------
# Compares posterior support for turnover direction between land-use categories.

direction_species_pod_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/direction/direction_species_base.rds"))
direction_traits_pod_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/direction/direction_traits_base.rds"))

#pairwise contrasts 

species_contrast_pod_abun<- avg_comparisons(
  direction_species_pod_abun,
  variables = list(main_land_use_type = "pairwise"),
  re_formula = NA,
  type       = "response",
  conf_level = .95
)  |> 
  posterior_draws() |> 
  mutate(label = glue::glue("{round(estimate,2)} [{round(conf.low,2)},{round(conf.high,2)}]")) |> 
  separate_wider_delim(contrast,delim="-",names=c("var1","var2")) |> 
  mutate(across(var1:var2, ~ gsub("^\\s*mean\\((.*?)\\)\\s*$", "\\1", .x))) |>
  mutate(facet="Taxonomic turnover") |> 
  mutate(comparison = paste0(var1,"-",var2))  |> 
  mutate(comparison = fct_reorder(comparison,estimate)) |> 
  arrange(comparison)

trait_contrast_pod_abun<- avg_comparisons(
  direction_traits_pod_abun,
  variables = list(main_land_use_type = "pairwise"),
  re_formula = NA,
  type       = "response",
  conf_level = .95
)  |> 
  posterior_draws() |> 
  mutate(label = glue::glue("{round(estimate,2)} [{round(conf.low,2)},{round(conf.high,2)}]")) |> 
  separate_wider_delim(contrast,delim="-",names=c("var1","var2")) |> 
  mutate(across(var1:var2, ~ gsub("^\\s*mean\\((.*?)\\)\\s*$", "\\1", .x))) |>
  mutate(facet="Functional turnover") |> 
  mutate(comparison = paste0(var1,"-",var2))  |> 
  mutate(comparison = fct_reorder(comparison,estimate)) |> 
  arrange(comparison)

podani_abundance_hfp_land_use_contrast_plot<-
  species_contrast_pod_abun |> 
  ggplot(aes(y=comparison,x=draw))+
  geom_vline(xintercept=0,linetype=3)+
  stat_pointinterval(.width=c(.8,.89,.95))+
  facet_wrap(~facet, ncol=1) +
  scale_y_discrete(labels = distinct(species_contrast_pod_abun, comparison,.keep_all=TRUE) |>  pull(var1)) +
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison,x=conf.high, label=label),hjust=-.1)+
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison, label=var2),x=12,hjust=0, colour = "gray30", size=convert_size(12))+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  scale_x_continuous(breaks=c(-2,0,2,4,6,8,10))+
   coord_cartesian(xlim = c(NA, 15), clip = 'off') +
    guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )+
  labs(x="Posterior draws",y="")
  
# Create the plot

podani_abundance_habitat_heterogeneity_land_use_contrast_plot <- trait_contrast_pod_abun |> 
  ggplot(aes(y=comparison,x=draw))+
  geom_vline(xintercept=0,linetype=3)+
  stat_pointinterval(.width=c(.8,.89,.95))+
  facet_wrap(~facet, ncol=1) +
  scale_y_discrete(labels = distinct(trait_contrast_pod_abun, comparison,.keep_all=TRUE) |>  pull(var1)) +
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison,x=conf.high, label=label),hjust=-.1)+
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison, label=var2),x=12,hjust=0, colour = "gray30", size=convert_size(12))+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  scale_x_continuous(breaks=c(-2,0,2,4,6,8,10))+
   coord_cartesian(xlim = c(NA, 15), clip = 'off') +
    guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )+
  labs(x="Posterior draws",y="")
  
podani_abundance_hfp_land_use_contrast_plot/podani_abundance_habitat_heterogeneity_land_use_contrast_plot

save_supplementary_plot("fig-pod-abun-contr-dir", width = 7, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction land-use contrasts: Podani presence-absence
# ----------------------------------------------------------------------
# Compares posterior support for turnover direction between land-use categories.
species_contrast_pod_pa<- avg_comparisons(
  direction_species_pod_pa,
  variables = list(main_land_use_type = "pairwise"),
  re_formula = NA,
  type       = "response",
  conf_level = .95
)  |> 
  posterior_draws() |> 
  mutate(label = glue::glue("{round(estimate,2)} [{round(conf.low,2)},{round(conf.high,2)}]")) |> 
  separate_wider_delim(contrast,delim="-",names=c("var1","var2")) |> 
  mutate(across(var1:var2, ~ gsub("^\\s*mean\\((.*?)\\)\\s*$", "\\1", .x))) |>
  mutate(facet="Taxonomic turnover") |> 
  mutate(comparison = paste0(var1,"-",var2))  |> 
  mutate(comparison = fct_reorder(comparison,estimate)) |> 
  arrange(comparison)

trait_contrast_pod_pa<- avg_comparisons(
  direction_traits_pod_pa,
  variables = list(main_land_use_type = "pairwise"),
  re_formula = NA,
  type       = "response",
  conf_level = .95
)  |> 
  posterior_draws() |> 
  mutate(label = glue::glue("{round(estimate,2)} [{round(conf.low,2)},{round(conf.high,2)}]")) |> 
  separate_wider_delim(contrast,delim="-",names=c("var1","var2")) |> 
  mutate(across(var1:var2, ~ gsub("^\\s*mean\\((.*?)\\)\\s*$", "\\1", .x))) |>
  mutate(facet="Taxonomic turnover") |> 
  mutate(comparison = paste0(var1,"-",var2))  |> 
  mutate(comparison = fct_reorder(comparison,estimate)) |> 
  arrange(comparison)

podani_presence_absence_hfp_land_use_contrast_plot<-
  species_contrast_pod_pa |> 
  ggplot(aes(y=comparison,x=draw))+
  geom_vline(xintercept=0,linetype=3)+
  stat_pointinterval(.width=c(.8,.89,.95))+
  facet_wrap(~facet, ncol=1) +
  scale_y_discrete(labels = distinct(species_contrast_pod_pa, comparison,.keep_all=TRUE) |>  pull(var1)) +
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison,x=conf.high, label=label),hjust=-.1)+
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison, label=var2),x=12,hjust=0, colour = "gray30", size=convert_size(12))+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  scale_x_continuous(breaks=c(-2,0,2,4,6,8,10))+
   coord_cartesian(xlim = c(NA, 15), clip = 'off') +
    guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )+
  labs(x="Posterior draws",y="")
  
# Create the plot

podani_presence_absence_habitat_heterogeneity_land_use_contrast_plot <- trait_contrast_pod_pa |> 
  ggplot(aes(y=comparison,x=draw))+
  geom_vline(xintercept=0,linetype=3)+
  stat_pointinterval(.width=c(.8,.89,.95))+
  facet_wrap(~facet, ncol=1) +
  scale_y_discrete(labels = distinct(trait_contrast_pod_pa, comparison,.keep_all=TRUE) |>  pull(var1)) +
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison,x=conf.high, label=label),hjust=-.1)+
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison, label=var2),x=12,hjust=0, colour = "gray30", size=convert_size(12))+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  scale_x_continuous(breaks=c(-2,0,2,4,6,8,10))+
   coord_cartesian(xlim = c(NA, 15), clip = 'off') +
    guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )+
  labs(x="Posterior draws",y="")
  
podani_presence_absence_hfp_land_use_contrast_plot/podani_presence_absence_habitat_heterogeneity_land_use_contrast_plot

save_supplementary_plot("fig-pod-pa-contrast", width = 8, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction land-use contrasts: Baselga abundance
# ----------------------------------------------------------------------
# Compares posterior support for turnover direction between land-use categories.
species_contrast_bas_abun<- avg_comparisons(
  direction_species_bas_abun,
  variables = list(main_land_use_type = "pairwise"),
  re_formula = NA,
  type       = "response",
  conf_level = .95
)  |> 
  posterior_draws() |> 
  mutate(label = glue::glue("{round(estimate,2)} [{round(conf.low,2)},{round(conf.high,2)}]")) |> 
  separate_wider_delim(contrast,delim="-",names=c("var1","var2")) |> 
  mutate(across(var1:var2, ~ gsub("^\\s*mean\\((.*?)\\)\\s*$", "\\1", .x))) |>
  mutate(facet="Taxonomic turnover") |> 
  mutate(comparison = paste0(var1,"-",var2))  |> 
  mutate(comparison = fct_reorder(comparison,estimate)) |> 
  arrange(comparison)

trait_contrast_bas_abun<- avg_comparisons(
  direction_traits_bas_abun,
  variables = list(main_land_use_type = "pairwise"),
  re_formula = NA,
  type       = "response",
  conf_level = .95
)  |> 
  posterior_draws() |> 
  mutate(label = glue::glue("{round(estimate,2)} [{round(conf.low,2)},{round(conf.high,2)}]")) |> 
  separate_wider_delim(contrast,delim="-",names=c("var1","var2")) |> 
  mutate(across(var1:var2, ~ gsub("^\\s*mean\\((.*?)\\)\\s*$", "\\1", .x))) |>
  mutate(facet="Taxonomic turnover") |> 
  mutate(comparison = paste0(var1,"-",var2))  |> 
  mutate(comparison = fct_reorder(comparison,estimate)) |> 
  arrange(comparison)

baselga_abundance_hfp_land_use_contrast_plot<-
  species_contrast_bas_abun |> 
  ggplot(aes(y=comparison,x=draw))+
  geom_vline(xintercept=0,linetype=3)+
  stat_pointinterval(.width=c(.8,.89,.95))+
  facet_wrap(~facet, ncol=1) +
  scale_y_discrete(labels = distinct(species_contrast_bas_abun, comparison,.keep_all=TRUE) |>  pull(var1)) +
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison,x=conf.high, label=label),hjust=-.1)+
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison, label=var2),x=12,hjust=0, colour = "gray30", size=convert_size(12))+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  scale_x_continuous(breaks=c(-2,0,2,4,6,8,10))+
   coord_cartesian(xlim = c(NA, 15), clip = 'off') +
    guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )+
  labs(x="Posterior draws",y="")
  
# Create the plot

baselga_abundance_habitat_heterogeneity_land_use_contrast_plot <- trait_contrast_bas_abun |> 
  ggplot(aes(y=comparison,x=draw))+
  geom_vline(xintercept=0,linetype=3)+
  stat_pointinterval(.width=c(.8,.89,.95))+
  facet_wrap(~facet, ncol=1) +
  scale_y_discrete(labels = distinct(trait_contrast_bas_abun, comparison,.keep_all=TRUE) |>  pull(var1)) +
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison,x=conf.high, label=label),hjust=-.1)+
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison, label=var2),x=12,hjust=0, colour = "gray30", size=convert_size(12))+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  scale_x_continuous(breaks=c(-2,0,2,4,6,8,10))+
   coord_cartesian(xlim = c(NA, 15), clip = 'off') +
    guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )+
  labs(x="Posterior draws",y="")

baselga_abundance_hfp_land_use_contrast_plot/baselga_abundance_habitat_heterogeneity_land_use_contrast_plot

save_supplementary_plot("fig-bas-abun-contr-dir", width = 7, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction land-use contrasts: Baselga presence-absence
# ----------------------------------------------------------------------
# Compares posterior support for turnover direction between land-use categories.
species_contrast_bas_pa<- avg_comparisons(
  direction_species_bas_pa,
  variables = list(main_land_use_type = "pairwise"),
  re_formula = NA,
  type       = "response",
  conf_level = .95
)  |> 
  posterior_draws() |> 
  mutate(label = glue::glue("{round(estimate,2)} [{round(conf.low,2)},{round(conf.high,2)}]")) |> 
  separate_wider_delim(contrast,delim="-",names=c("var1","var2")) |> 
  mutate(across(var1:var2, ~ gsub("^\\s*mean\\((.*?)\\)\\s*$", "\\1", .x))) |>
  mutate(facet="Taxonomic turnover") |> 
  mutate(comparison = paste0(var1,"-",var2))  |> 
  mutate(comparison = fct_reorder(comparison,estimate)) |> 
  arrange(comparison)

trait_contrast_bas_pa<- avg_comparisons(
  direction_traits_bas_pa,
  variables = list(main_land_use_type = "pairwise"),
  re_formula = NA,
  type       = "response",
  conf_level = .95
)  |> 
  posterior_draws() |> 
  mutate(label = glue::glue("{round(estimate,2)} [{round(conf.low,2)},{round(conf.high,2)}]")) |> 
  separate_wider_delim(contrast,delim="-",names=c("var1","var2")) |> 
  mutate(across(var1:var2, ~ gsub("^\\s*mean\\((.*?)\\)\\s*$", "\\1", .x))) |>
  mutate(facet="Taxonomic turnover") |> 
  mutate(comparison = paste0(var1,"-",var2))  |> 
  mutate(comparison = fct_reorder(comparison,estimate)) |> 
  arrange(comparison)

baselga_presence_absence_hfp_land_use_contrast_plot<-
  species_contrast_bas_pa |> 
  ggplot(aes(y=comparison,x=draw))+
  geom_vline(xintercept=0,linetype=3)+
  stat_pointinterval(.width=c(.8,.89,.95))+
  facet_wrap(~facet, ncol=1) +
  scale_y_discrete(labels = distinct(species_contrast_bas_pa, comparison,.keep_all=TRUE) |>  pull(var1)) +
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison,x=conf.high, label=label),hjust=-.1)+
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison, label=var2),x=12,hjust=0, colour = "gray30", size=convert_size(12))+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  scale_x_continuous(breaks=c(-2,0,2,4,6,8,10))+
   coord_cartesian(xlim = c(NA, 15), clip = 'off') +
    guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )+
  labs(x="Posterior draws",y="")
  
# Create the plot

baselga_presence_absence_habitat_heterogeneity_land_use_contrast_plot <- trait_contrast_bas_pa |> 
  ggplot(aes(y=comparison,x=draw))+
  geom_vline(xintercept=0,linetype=3)+
  stat_pointinterval(.width=c(.8,.89,.95))+
  facet_wrap(~facet, ncol=1) +
  scale_y_discrete(labels = distinct(trait_contrast_bas_pa, comparison,.keep_all=TRUE) |>  pull(var1)) +
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison,x=conf.high, label=label),hjust=-.1)+
  geom_text(data=~.x |> distinct(comparison,.keep_all=TRUE),
            aes(y=comparison, label=var2),x=12,hjust=0, colour = "gray30", size=convert_size(12))+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +
  scale_x_continuous(breaks=c(-2,0,2,4,6,8,10))+
   coord_cartesian(xlim = c(NA, 15), clip = 'off') +
    guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )+
  labs(x="Posterior draws",y="")
  
baselga_presence_absence_hfp_land_use_contrast_plot/baselga_presence_absence_habitat_heterogeneity_land_use_contrast_plot

save_supplementary_plot("fig-bas-pa-contr-dir", width = 7, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction model coefficients: Podani presence-absence
# ----------------------------------------------------------------------
# Shows posterior coefficients for dataset-level predictors of turnover direction.

direction_figure_data_pod_pa <- generate_figure_data(direction_species_pod_pa, direction_traits_pod_pa, "direction", draw_min = -3, draw_max =8 )

# 1. Tag each row as either a draw or a text annotation
podani_presence_absence_direction_coefficient_draws <- direction_figure_data_pod_pa |>
  mutate(layer = " ")

podani_presence_absence_direction_coefficient_labels <- direction_figure_data_pod_pa |>
  distinct(parameter, facet, text, draw_min, draw_max) |>
  # position text slightly beyond the max draw
  mutate(posterior = draw_max * 1.05,
         layer     = "  ")

podani_presence_absence_direction_coefficient_plot_data <- bind_rows(podani_presence_absence_direction_coefficient_draws, podani_presence_absence_direction_coefficient_labels) |>
  mutate(layer = factor(layer, levels = c(" ", "  ")))

# 2. Compute x‐limits
podani_presence_absence_direction_coefficient_draw_limits <- range(podani_presence_absence_direction_coefficient_plot_data$draw_min, podani_presence_absence_direction_coefficient_plot_data$draw_max, na.rm = TRUE)
# give the text panel a bit of extra room to the right
podani_presence_absence_direction_coefficient_text_limits <- c(podani_presence_absence_direction_coefficient_draw_limits[1], podani_presence_absence_direction_coefficient_draw_limits[2] * 1.15)
# 3. Build the plot

ggplot(podani_presence_absence_direction_coefficient_plot_data) +
  facet_nested(
    ~facet+layer,
    scales      = "free_x",
    space       = "free_x",
    strip       = strip_nested(by_layer_y = TRUE)    # ← drop the Posterior/Text strip
  ) +
  # posterior draws + intervals
  stat_pointinterval(
    data    = ~ .x |>  filter(layer == " "),
    aes(x = posterior, y = parameter, colour = significant),
    .width = c(.8, .89, .95)
  ) +
  # text labels
  geom_text(
    data    =~ .x |> filter(layer == "  "),
    aes(x = posterior, y = parameter, label = text),
    hjust   = 0,
    size    = 3
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  # nested facets: rows = Posterior/Text, cols = your facet (Species vs Trait)
  # per‐strip x scales
  facetted_pos_scales(
    x = list(
      # for the Posterior strip
      layer == " " ~ scale_x_continuous(
        name   = "Posterior draws",
        expand = expansion(mult = 0.1)
      ),
      # for the Text strip
      layer == "  " ~ scale_x_continuous(
        limits = c(8,13),
        breaks=NULL,
        name   = NULL,
        expand = expansion(mult = c(0, 0.02))
      )
    )
  ) +
  scale_colour_manual(values = c("gray60", "black")) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.y = element_text(face="bold",angle=90,size=12),
    strip.text.x = element_text(face="bold",size=12),,
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12),
    axis.text.y        = ggtext::element_markdown(size = 10, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 12, margin=margin(t=5)),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.3, "lines"),
    legend.position    = "none",
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(0,"lines"),
    plot.margin = margin(2,2,2,2, unit="mm"),
    plot.title= element_text(face="bold",size=12)
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) 


save_supplementary_plot("fig-posterior-draws-pod-pa", width = 10.5, height = 5.5, dpi = 300)

# ----------------------------------------------------------------------
# Direction model coefficients: Baselga abundance
# ----------------------------------------------------------------------
# Shows posterior coefficients for dataset-level predictors of turnover direction.

direction_figure_data_bas_abun <- generate_figure_data(direction_species_bas_abun, direction_traits_bas_abun, "direction", draw_min = -3, draw_max =8 )

# 1. Tag each row as either a draw or a text annotation
baselga_abundance_direction_coefficient_draws <- direction_figure_data_bas_abun |>
  mutate(layer = " ")

baselga_abundance_direction_coefficient_labels <- direction_figure_data_bas_abun |>
  distinct(parameter, facet, text, draw_min, draw_max) |>
  # position text slightly beyond the max draw
  mutate(posterior = draw_max * 1.05,
         layer     = "  ")

baselga_abundance_direction_coefficient_plot_data <- bind_rows(baselga_abundance_direction_coefficient_draws, baselga_abundance_direction_coefficient_labels) |>
  mutate(layer = factor(layer, levels = c(" ", "  ")))

# 2. Compute x‐limits
baselga_abundance_direction_coefficient_draw_limits <- range(baselga_abundance_direction_coefficient_plot_data$draw_min, baselga_abundance_direction_coefficient_plot_data$draw_max, na.rm = TRUE)
# give the text panel a bit of extra room to the right
baselga_abundance_direction_coefficient_text_limits <- c(baselga_abundance_direction_coefficient_draw_limits[1], baselga_abundance_direction_coefficient_draw_limits[2] * 1.15)
# 3. Build the plot
baselga_abundance_direction_coefficient_plot <- ggplot(baselga_abundance_direction_coefficient_plot_data) +
  facet_nested(
    ~facet+layer,
    scales      = "free_x",
    space       = "free_x",
    strip       = strip_nested(by_layer_y = TRUE)    # ← drop the Posterior/Text strip
  ) +
  # posterior draws + intervals
  stat_pointinterval(
    data    = ~ .x |>  filter(layer == " "),
    aes(x = posterior, y = parameter, colour = significant),
    .width = c(.8, .89, .95)
  ) +
  # text labels
  geom_text(
    data    =~ .x |> filter(layer == "  "),
    aes(x = posterior, y = parameter, label = text),
    hjust   = 0,
    size    = 3
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  # nested facets: rows = Posterior/Text, cols = your facet (Species vs Trait)
  # per‐strip x scales
  facetted_pos_scales(
    x = list(
      # for the Posterior strip
      layer == " " ~ scale_x_continuous(
        name   = "Posterior draws",
        expand = expansion(mult = 0.02)
      ),
      # for the Text strip
      layer == "  " ~ scale_x_continuous(
        limits = c(8,13),
        breaks=NULL,
        name   = NULL,
        expand = expansion(mult = c(0, 0.02))
      )
    )
  ) +
  scale_colour_manual(values = c("gray60", "black")) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.y = element_text(face="bold",angle=90,size=12),
    strip.text.x = element_text(face="bold",size=12),,
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12),
    axis.text.y        = ggtext::element_markdown(size = 10, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 12),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.1, "lines"),
    legend.position    = "none",
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(0,"lines"),
    plot.margin = margin(2,2,2,2, unit="mm"),
    plot.title= element_text(face="bold",size=12)
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) +
  scale_x_continuous(breaks=seq(-2.5,7.5,by=2.5))

baselga_abundance_direction_coefficient_plot

save_supplementary_plot("fig-posterior-draws-bas-abun", width = 10.5, height = 5.5, dpi = 300)

# ----------------------------------------------------------------------
# Direction model coefficients: Baselga presence-absence
# ----------------------------------------------------------------------
# Shows posterior coefficients for dataset-level predictors of turnover direction.

direction_figure_data_bas_pa <- generate_figure_data(direction_species_bas_pa, direction_traits_bas_pa, "direction", draw_min = -3, draw_max =8 )

# 1. Tag each row as either a draw or a text annotation
baselga_presence_absence_direction_coefficient_draws <- direction_figure_data_bas_pa |>
  mutate(layer = " ")

baselga_presence_absence_direction_coefficient_labels <- direction_figure_data_bas_pa |>
  distinct(parameter, facet, text, draw_min, draw_max) |>
  # position text slightly beyond the max draw
  mutate(posterior = draw_max * 1.05,
         layer     = "  ")

baselga_presence_absence_direction_coefficient_plot_data <- bind_rows(baselga_presence_absence_direction_coefficient_draws, baselga_presence_absence_direction_coefficient_labels) |>
  mutate(layer = factor(layer, levels = c(" ", "  ")))

# 2. Compute x‐limits
baselga_presence_absence_direction_coefficient_draw_limits <- range(baselga_presence_absence_direction_coefficient_plot_data$draw_min, baselga_presence_absence_direction_coefficient_plot_data$draw_max, na.rm = TRUE)
# give the text panel a bit of extra room to the right
baselga_presence_absence_direction_coefficient_text_limits <- c(baselga_presence_absence_direction_coefficient_draw_limits[1], baselga_presence_absence_direction_coefficient_draw_limits[2] * 1.15)
# 3. Build the plot
baselga_presence_absence_direction_coefficient_plot <- ggplot(baselga_presence_absence_direction_coefficient_plot_data) +
  facet_nested(
    ~facet+layer,
    scales      = "free_x",
    space       = "free_x",
    strip       = strip_nested(by_layer_y = TRUE)    # ← drop the Posterior/Text strip
  ) +
  # posterior draws + intervals
  stat_pointinterval(
    data    = ~ .x |>  filter(layer == " "),
    aes(x = posterior, y = parameter, colour = significant),
    .width = c(.8, .89, .95)
  ) +
  # text labels
  geom_text(
    data    =~ .x |> filter(layer == "  "),
    aes(x = posterior, y = parameter, label = text),
    hjust   = 0,
    size    = 3
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  # nested facets: rows = Posterior/Text, cols = your facet (Species vs Trait)
  # per‐strip x scales
  facetted_pos_scales(
    x = list(
      # for the Posterior strip
      layer == " " ~ scale_x_continuous(
        name   = "Posterior draws",
        expand = expansion(mult = 0.02)
      ),
      # for the Text strip
      layer == "  " ~ scale_x_continuous(
        limits = c(8,13),
        breaks=NULL,
        name   = NULL,
        expand = expansion(mult = c(0, 0.02))
      )
    )
  ) +
  scale_colour_manual(values = c("gray60", "black")) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.y = element_text(face="bold",angle=90,size=12),
    strip.text.x = element_text(face="bold",size=12),,
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12),
    axis.text.y        = ggtext::element_markdown(size = 10, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 12),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.1, "lines"),
    legend.position    = "none",
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(0,"lines"),
    plot.margin = margin(2,2,2,2, unit="mm"),
    plot.title= element_text(face="bold",size=12)
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) +
  scale_x_continuous(breaks=seq(-2.5,7.5,by=2.5))

baselga_presence_absence_direction_coefficient_plot

save_supplementary_plot("fig-posterior-draws-bas-pa", width = 10.5, height = 5.5, dpi = 300)

# ----------------------------------------------------------------------
# Direction taxon random effects: Podani abundance
# ----------------------------------------------------------------------
# Shows taxon-level deviations from the directional model mean.

# Prepare and summarize data
direction_species_re_pod_abun <- direction_species_pod_abun |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  group_by(taxa_coarse) |>
  median_qi(r_taxa_coarse, .width = 0.95) |>
  mutate(label = glue::glue("{round(r_taxa_coarse, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate")))

direction_traits_re_pod_abun <- direction_traits_pod_abun |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  group_by(taxa_coarse) |>
  median_qi(r_taxa_coarse, .width = 0.95) |>
  mutate(label = glue::glue("{round(r_taxa_coarse, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]"))  |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate")))

# Plot
podani_abundance_direction_taxonomic_random_effect_plot <- direction_species_pod_abun |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Taxonomic turnover") |> 
  ggplot(aes(x = r_taxa_coarse, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = direction_species_re_pod_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_wrap(~facet)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-5, 5), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) 


podani_abundance_direction_functional_random_effect_plot <- direction_traits_pod_abun |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Functional turnover") |> 
  ggplot(aes(x = r_taxa_coarse, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = direction_traits_re_pod_abun |> mutate(taxa_coarse =   str_to_title(taxa_coarse)),
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_wrap(~facet)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-5, 5), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) 

podani_abundance_direction_taxonomic_random_effect_plot / podani_abundance_direction_functional_random_effect_plot

save_supplementary_plot("fig-podani-abun-dir-rf", width = 7, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction taxon random effects: Podani presence-absence
# ----------------------------------------------------------------------
# Shows taxon-level deviations from the directional model mean.

# Prepare and summarize data
direction_species_re_pod_pa <- direction_species_pod_pa |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  group_by(taxa_coarse) |>
  median_qi(r_taxa_coarse, .width = 0.95) |>
  mutate(label = glue::glue("{round(r_taxa_coarse, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate")))

direction_traits_re_pod_pa <- direction_traits_pod_pa |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  group_by(taxa_coarse) |>
  median_qi(r_taxa_coarse, .width = 0.95) |>
  mutate(label = glue::glue("{round(r_taxa_coarse, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]"))  |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate")))

# Plot
podani_presence_absence_direction_taxonomic_random_effect_plot <- direction_species_pod_pa |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Taxonomic turnover") |> 
  ggplot(aes(x = r_taxa_coarse, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = direction_species_re_pod_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_wrap(~facet)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-5, 5), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) 


podani_presence_absence_direction_functional_random_effect_plot <- direction_traits_pod_pa |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Functional turnover") |> 
  ggplot(aes(x = r_taxa_coarse, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = direction_traits_re_pod_pa |> mutate(taxa_coarse =   str_to_title(taxa_coarse)),
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_wrap(~facet)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-5, 5), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) 

podani_presence_absence_direction_taxonomic_random_effect_plot / podani_presence_absence_direction_functional_random_effect_plot

save_supplementary_plot("fig-pod-pa-dir-rf", width = 7, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction taxon random effects: Baselga abundance
# ----------------------------------------------------------------------
# Shows taxon-level deviations from the directional model mean.
# Prepare and summarize data
direction_species_re_bas_abun <- direction_species_bas_abun |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  group_by(taxa_coarse) |>
  median_qi(r_taxa_coarse, .width = 0.95) |>
  mutate(label = glue::glue("{round(r_taxa_coarse, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate")))

direction_traits_re_bas_abun <- direction_traits_bas_abun |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  group_by(taxa_coarse) |>
  median_qi(r_taxa_coarse, .width = 0.95) |>
  mutate(label = glue::glue("{round(r_taxa_coarse, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]"))  |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate")))

# Plot
baselga_abundance_direction_taxonomic_random_effect_plot <- direction_species_bas_abun |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Taxonomic turnover") |> 
  ggplot(aes(x = r_taxa_coarse, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = direction_species_re_bas_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_wrap(~facet)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-5, 5), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) 


baselga_abundance_direction_functional_random_effect_plot <- direction_traits_bas_abun |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Functional turnover") |> 
  ggplot(aes(x = r_taxa_coarse, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = direction_traits_re_bas_abun |> mutate(taxa_coarse =   str_to_title(taxa_coarse)),
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_wrap(~facet)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-5, 5), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) 

baselga_abundance_direction_taxonomic_random_effect_plot / baselga_abundance_direction_functional_random_effect_plot

save_supplementary_plot("fig-bas-abun-dir-rf", width = 7, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Direction taxon random effects: Baselga presence-absence
# ----------------------------------------------------------------------
# Shows taxon-level deviations from the directional model mean.


# Prepare and summarize data
direction_species_re_bas_pa <- direction_species_bas_pa |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  group_by(taxa_coarse) |>
  median_qi(r_taxa_coarse, .width = 0.95) |>
  mutate(label = glue::glue("{round(r_taxa_coarse, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate")))

direction_traits_re_bas_pa <- direction_traits_bas_pa |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  group_by(taxa_coarse) |>
  median_qi(r_taxa_coarse, .width = 0.95) |>
  mutate(label = glue::glue("{round(r_taxa_coarse, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]"))  |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate")))

# Plot
baselga_presence_absence_direction_taxonomic_random_effect_plot <- direction_species_bas_pa |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Taxonomic turnover") |> 
  ggplot(aes(x = r_taxa_coarse, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = direction_species_re_bas_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_wrap(~facet)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-5, 5), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) 


baselga_presence_absence_direction_functional_random_effect_plot <- direction_traits_bas_pa |>
  spread_draws(r_taxa_coarse[taxa_coarse, Intercept]) |>
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Functional turnover") |>
  
  ggplot(aes(x = r_taxa_coarse, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = direction_traits_re_bas_pa |> mutate(taxa_coarse =   str_to_title(taxa_coarse)),
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_wrap(~facet)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-5, 5), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) 

baselga_presence_absence_direction_taxonomic_random_effect_plot / baselga_presence_absence_direction_functional_random_effect_plot

save_supplementary_plot("fig-bas-pa-dir-rf", width = 7, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Magnitude summary along Human Footprint
# ----------------------------------------------------------------------
# Summarises cumulative fitted turnover by turnover direction across frameworks and data types.

hfp_magnitude_summary_direction_colors = c("Increasing turnover" = "#ff7f32","Decreasing turnover" = "#9f5cc0")  

# 1. Summarise medians and 95% CIs
hfp_magnitude_by_direction_summary <- magnitude_hfp_comparison |>
  mutate(
    facet     = recode(facet, Functional = "Functional turnover", Taxonomic = "Taxonomic turnover"),
    feature   = recode(feature, pa = "Presence-absence", abun = "Abundance"),
    framework = factor(framework, c("Baselga", "Podani")),
    direction = factor(direction, c("differentiation", "homogenisation"),
                       labels = c("Increasing turnover", "Decreasing turnover"))
  ) |>
  group_by(facet, feature, framework, direction) |>
  summarise(
    median = Hmisc::smean.cl.boot(hfp_magnitude)[1],
    lower  = Hmisc::smean.cl.boot(hfp_magnitude)[2],
    upper  = Hmisc::smean.cl.boot(hfp_magnitude)[3],
    label  = sprintf("%.2f (%.2f–%.2f)", median, lower, upper),
    .groups = "drop"
  ) |> 
  mutate(facet = factor(facet, levels = c("Taxonomic turnover", "Functional turnover"))) |> 
   mutate(feature = factor(feature, levels=c("Presence-absence","Abundance")))
  


ggplot(hfp_magnitude_by_direction_summary, aes(y = direction, x = median, color = direction)) +
  geom_pointrange(
    aes(xmin = lower, xmax = upper),
    position = position_dodge(width = .7),
    size = 0.7
  ) +
  geom_text(
    aes(label = label),
    colour="black",
    position = position_dodge(width = .3),
    vjust = -1.2,
    hjust=0,
    size = 3
  ) +
  ggh4x::facet_nested(facet+framework~feature , scales = "free_y") +
  labs(
    y = NULL,
    x = "Cumulative fitted turnover (along Human Footprint)"
  ) +
  theme_supplementary(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )+
  scale_colour_manual(values=hfp_magnitude_summary_direction_colors)

save_supplementary_plot("fig-hfp-magnitude", width = 7, height = 6, dpi = 300)

# ----------------------------------------------------------------------
# Magnitude summary along Habitat Heterogeneity
# ----------------------------------------------------------------------
# Summarises cumulative fitted turnover by turnover direction across frameworks and data types.

habitat_heterogeneity_magnitude_summary_direction_colors = c("Increasing turnover" = "#ff7f32", "Decreasing turnover" = "#9f5cc0")  

# 1. Summarise medians and 95% CIs
habitat_heterogeneity_magnitude_by_direction_summary <- magnitude_hh_comparison |>
  mutate(
    facet     = recode(facet, Functional = "Functional turnover", Taxonomic = "Taxonomic turnover"),
    feature   = recode(feature, pa = "Presence-absence", abun = "Abundance"),
    framework = factor(framework, c("Baselga", "Podani")),
    direction = factor(direction, c("differentiation", "homogenisation"),
                       labels = c("Increasing turnover", "Decreasing turnover"))
  ) |>
  group_by(facet, feature, framework, direction) |>
  summarise(
    median = Hmisc::smean.cl.boot(het_magnitude)[1],
    lower  = Hmisc::smean.cl.boot(het_magnitude)[2],
    upper  = Hmisc::smean.cl.boot(het_magnitude)[3],
    label  = sprintf("%.2f (%.2f–%.2f)", median, lower, upper),
    .groups = "drop"
  ) |> 
    mutate(facet = factor(facet, levels = c("Taxonomic turnover", "Functional turnover"))) |> 
   mutate(feature = factor(feature, levels=c("Presence-absence","Abundance")))


# 2. Plot
ggplot(habitat_heterogeneity_magnitude_by_direction_summary, aes(y = direction, x = median, color = direction)) +
  geom_pointrange(
    aes(xmin = lower, xmax = upper),
    position = position_dodge(width = .7),
    size = 0.7
  ) +
  geom_text(
    aes(label = label),
    colour="black",
    position = position_dodge(width = .3),
    vjust = -1.2,
    hjust=0.2,
    size = 3
  ) +
  ggh4x::facet_nested(framework+feature ~ facet, scales = "free_y") +
  labs(
    y = NULL,
    x = "Cumulative fitted turnover (along Habitat Heterogeneity)"
  ) +
  theme_supplementary(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )+
  scale_colour_manual(values=habitat_heterogeneity_magnitude_summary_direction_colors) 

save_supplementary_plot("fig-hh-magnitude", width = 7, height = 6, dpi = 300)

# ----------------------------------------------------------------------
# Magnitude predictions: Podani presence-absence
# ----------------------------------------------------------------------
# Compiles posterior predictions of cumulative fitted turnover by ecosystem and land-use category.

magnitude_species_pod_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Presence_absence/magnitude/magnitude_species_base.rds"))

magnitude_traits_pod_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Presence_absence/magnitude/magnitude_trait_base.rds"))

podani_presence_absence_magnitude_taxonomic_model<- magnitude_species_pod_pa
podani_presence_absence_magnitude_functional_model<-magnitude_traits_pod_pa

metadata_pod_pa<- readxl::read_excel("S6_Synthesis_model/data/synthesis_data.xlsx") |> 
  dplyr::filter(!dataset %in% c("N67TTP", "N78TTP", "S47TTP")) |> 
  rename(framework = "beta_type",
         feature = "metric_type") |> 
  filter(framework == "Podani", feature == "pa") |> 
  mutate(facet = ifelse(facet == "Taxonomic","Taxonomic turnover","Functional turnover")) |> 
  mutate(facet = factor(facet, c("Taxonomic turnover","Functional turnover")))

podani_presence_absence_magnitude_direction_colors = rev(c("Increasing turnover" = "#ff7f32", "Decreasing turnover" = "#9f5cc0") ) 

podani_presence_absence_magnitude_prediction_data<-predictions(podani_presence_absence_magnitude_taxonomic_model,  by = c("ecosystem_type","direction"),
                                 newdata = datagrid(newdata=podani_presence_absence_magnitude_taxonomic_model$data,
                                                    direction = unique,
                                                    ecosystem_type = unique,
                                                    main_land_use_type=unique), re_formula=NA) |> 
  posterior_draws() |> 
  mutate(facet="Taxonomic turnover") |> 
  bind_rows(
    predictions(podani_presence_absence_magnitude_functional_model,  by = c("ecosystem_type","direction"),
                newdata = datagrid(newdata=podani_presence_absence_magnitude_functional_model$data,
                                   direction = unique,
                                   ecosystem_type = unique,
                                   main_land_use_type=unique), re_formula=NA) |> 
      posterior_draws() |> mutate(facet="Functional turnover")) |> 
  mutate(class = "Ecosystem type") |> 
  rename(Predictor = "ecosystem_type") |> 
  select(draw,group,facet,class,Predictor,direction) |> 
  bind_rows(
    predictions(podani_presence_absence_magnitude_taxonomic_model,  by = c("main_land_use_type","direction"),
                newdata = datagrid(newdata=podani_presence_absence_magnitude_taxonomic_model$data,
                                   direction = unique,
                                   ecosystem_type = unique,
                                   main_land_use_type=unique), re_formula=NA) |> 
      posterior_draws() |> 
      mutate(facet="Taxonomic turnover") |> 
      bind_rows(predictions(podani_presence_absence_magnitude_functional_model,  by = c("main_land_use_type","direction"),
                            newdata = datagrid(newdata=podani_presence_absence_magnitude_functional_model$data,
                                               direction = unique,
                                               ecosystem_type = unique,
                                               main_land_use_type=unique), re_formula=NA) |> 
                  posterior_draws() |> mutate(facet="Functional turnover")) |> 
      mutate(class = "Main land use type") |>
      rename(Predictor = "main_land_use_type") |> 
      select(draw,group,facet,class,Predictor,direction)
  )


  podani_presence_absence_magnitude_prediction_data |> 
  mutate(
    Predictor = case_when(
      Predictor == "Freshwater"  ~ "Freshwater (n=30)",
      Predictor == "Terrestrial" ~ "Terrestrial (n=131)",
      Predictor == "Agriculture" ~ "Agriculture (n=38)",
      Predictor == "Forest"      ~ "Forest (n=56)",
      Predictor == "Urban"       ~ "Urban (n=15)",
      Predictor == "Multiple"    ~ "Multiple (n=52)",
      TRUE                        ~ Predictor
    ),
    Predictor = factor(
      Predictor,
      levels = c(
        "Freshwater (n=30)",
        "Terrestrial (n=131)",
        rev(c(
          "Agriculture (n=38)",
          "Forest (n=56)",
          "Urban (n=15)",
          "Multiple (n=52)"
        ))
      )
    )
  ) |>
  mutate(
    direction = recode(
      direction,
      "Differentiation" = "Increasing turnover",
      "Homogenisation"  = "Decreasing turnover"
    ),
    direction = factor(
      direction,
      levels = rev(c("Increasing turnover", "Decreasing turnover"))
    )
  ) |> 
  mutate(
    group = case_when(
      str_detect(group, "^hfpmagnitude") ~ "Human Footprint",
      str_detect(group, "^hetmagnitude") ~ "Habitat Heterogeneity"
    )) |> 
  mutate(group = factor(group,levels=c("Human Footprint","Habitat Heterogeneity"))) |> 
    mutate(facet = factor(facet, levels=c("Taxonomic turnover","Functional turnover"))) |> 
  ggplot(aes(y=Predictor,x=draw,colour=direction))+
    ggstats::geom_stripped_rows(
      aes(y = Predictor),
      colour=NA,
      odd  = "white",
      even = "grey90",
      xfrom = -Inf, xto = Inf
    ) +
  stat_pointinterval(position="dodge", .width=c(.8,.89,.95))+
  ggh4x::facet_nested(class~facet+group, scales="free_y",space="free_y")+
  scale_colour_manual(values=podani_presence_absence_magnitude_direction_colors)+
  theme_supplementary_void(base_family = "sans", base_size = 14) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.x =  element_text(face="bold",margin=margin(t=5)),
    strip.text.y = element_text(face="bold",angle=270, margin=margin(l=5)),
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12, margin=margin(t=5)),
    axis.text.y        = element_text(size = 12, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 10, margin=margin(t=3)),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.2, "lines"),
    legend.position    = "bottom",
    legend.title = element_text(face = "bold", size = 11),
    legend.text  = element_text(size = 10),
    legend.key.width  = unit(1.2, "lines"),
    legend.key.height = unit(0.8, "lines"),
    legend.spacing.x  = unit(0.5, "lines"),
    legend.spacing.y  = unit(0.2, "lines"),
    legend.margin     = margin(t = 5, b = 3),
    legend.box.margin = margin(t = -5),
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(2,"lines"),
    plot.margin = margin(0,0,0,0)
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) + labs(x = "<b>Cumulative fitted turnover</b>",
           colour="Turnover direction",
           )+
  scale_x_continuous(limits=c(0,NA),
                     labels = scales::label_number(accuracy = 0.01)
  ) +
    coord_cartesian(xlim=c(0,3), clip="on")


save_supplementary_plot("fig-pred-pod-pa-mag", width = 14, height = 5.5, dpi = 300)

# ----------------------------------------------------------------------
# Magnitude predictions: Baselga abundance
# ----------------------------------------------------------------------
# Compiles posterior predictions of cumulative fitted turnover by ecosystem and land-use category.

magnitude_species_bas_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Abundance/magnitude/magnitude_species_base.rds"))

magnitude_traits_bas_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Abundance/magnitude/magnitude_trait_base.rds"))

baselga_abundance_magnitude_taxonomic_model<- magnitude_species_bas_abun
baselga_abundance_magnitude_functional_model<-magnitude_traits_bas_abun

metadata_bas_abun<- readxl::read_excel("S6_Synthesis_model/data/synthesis_data.xlsx") |> 
  dplyr::filter(!dataset %in% c("N67TTP", "N78TTP", "S47TTP")) |> 
  rename(framework = "beta_type",
         feature = "metric_type") |> 
  filter(framework == "Baselga", feature == "abun") |> 
  mutate(facet = ifelse(facet == "Taxonomic","Species","Traits"))

baselga_abundance_magnitude_direction_colors = rev(c("Increasing turnover" = "#ff7f32", "Decreasing turnover" = "#9f5cc0") ) 

baselga_abundance_magnitude_prediction_data<-predictions(baselga_abundance_magnitude_taxonomic_model,  by = c("ecosystem_type","direction"),
                                 newdata = datagrid(newdata=baselga_abundance_magnitude_taxonomic_model$data,
                                                    direction = unique,
                                                    ecosystem_type = unique,
                                                    main_land_use_type=unique), re_formula=NA) |> 
  posterior_draws() |> 
  mutate(facet="Taxonomic turnover") |> 
  bind_rows(
    predictions(baselga_abundance_magnitude_functional_model,  by = c("ecosystem_type","direction"),
                newdata = datagrid(newdata=baselga_abundance_magnitude_functional_model$data,
                                   direction = unique,
                                   ecosystem_type = unique,
                                   main_land_use_type=unique), re_formula=NA) |> 
      posterior_draws() |> mutate(facet="Functional turnover")) |> 
  mutate(class = "Ecosystem type") |> 
  rename(Predictor = "ecosystem_type") |> 
  select(draw,group,facet,class,Predictor,direction) |> 
  bind_rows(
    predictions(baselga_abundance_magnitude_taxonomic_model,  by = c("main_land_use_type","direction"),
                newdata = datagrid(newdata=baselga_abundance_magnitude_taxonomic_model$data,
                                   direction = unique,
                                   ecosystem_type = unique,
                                   main_land_use_type=unique), re_formula=NA) |> 
      posterior_draws() |> 
      mutate(facet="Taxonomic turnover") |> 
      bind_rows(predictions(baselga_abundance_magnitude_functional_model,  by = c("main_land_use_type","direction"),
                            newdata = datagrid(newdata=baselga_abundance_magnitude_functional_model$data,
                                               direction = unique,
                                               ecosystem_type = unique,
                                               main_land_use_type=unique), re_formula=NA) |> 
                  posterior_draws() |> mutate(facet="Functional turnover")) |> 
      mutate(class = "Main land use type") |>
      rename(Predictor = "main_land_use_type") |> 
      select(draw,group,facet,class,Predictor,direction)
  )


  baselga_abundance_magnitude_prediction_data |> 
  mutate(
    Predictor = case_when(
      Predictor == "Freshwater"  ~ "Freshwater (n=30)",
      Predictor == "Terrestrial" ~ "Terrestrial (n=131)",
      Predictor == "Agriculture" ~ "Agriculture (n=38)",
      Predictor == "Forest"      ~ "Forest (n=56)",
      Predictor == "Urban"       ~ "Urban (n=15)",
      Predictor == "Multiple"    ~ "Multiple (n=52)",
      TRUE                        ~ Predictor
    ),
    Predictor = factor(
      Predictor,
      levels = c(
        "Freshwater (n=30)",
        "Terrestrial (n=131)",
        rev(c(
          "Agriculture (n=38)",
          "Forest (n=56)",
          "Urban (n=15)",
          "Multiple (n=52)"
        ))
      )
    )
  ) |>
  mutate(
    direction = recode(
      direction,
      "Differentiation" = "Increasing turnover",
      "Homogenisation"  = "Decreasing turnover"
    ),
    direction = factor(
      direction,
      levels = rev(c("Increasing turnover", "Decreasing turnover"))
    )
  ) |> 
  mutate(
    group = case_when(
      str_detect(group, "^hfpmagnitude") ~ "Human Footprint",
      str_detect(group, "^hetmagnitude") ~ "Habitat Heterogeneity"
    )) |> 
  mutate(group = factor(group,levels=c("Human Footprint","Habitat Heterogeneity"))) |> 
    mutate(facet = factor(facet, levels=c("Taxonomic turnover","Functional turnover"))) |> 
  ggplot(aes(y=Predictor,x=draw,colour=direction))+
    ggstats::geom_stripped_rows(
      aes(y = Predictor),
      colour=NA,
      odd  = "white",
      even = "grey90",
      xfrom = -Inf, xto = Inf
    ) +
  stat_pointinterval(position="dodge", .width=c(.8,.89,.95))+
  ggh4x::facet_nested(class~facet+group, scales="free_y",space="free_y")+
  scale_colour_manual(values=baselga_abundance_magnitude_direction_colors)+
  theme_supplementary_void(base_family = "sans", base_size = 14) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.x =  element_text(face="bold",margin=margin(t=5)),
    strip.text.y = element_text(face="bold",angle=270, margin=margin(l=5)),
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12, margin=margin(t=5)),
    axis.text.y        = element_text(size = 12, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 10, margin=margin(t=3)),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.2, "lines"),
    legend.position    = "bottom",
    legend.title = element_text(face = "bold", size = 11),
    legend.text  = element_text(size = 10),
    legend.key.width  = unit(1.2, "lines"),
    legend.key.height = unit(0.8, "lines"),
    legend.spacing.x  = unit(0.5, "lines"),
    legend.spacing.y  = unit(0.2, "lines"),
    legend.margin     = margin(t = 5, b = 3),
    legend.box.margin = margin(t = -5),
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(2,"lines"),
    plot.margin = margin(0,0,0,0)
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) + labs(x = "<b>Cumulative fitted turnover</b>",
           colour="Turnover direction",
           )+
  scale_x_continuous(limits=c(0,NA),
                     labels = scales::label_number(accuracy = 0.01)
  ) +
    coord_cartesian(xlim=c(0,3), clip="on")


save_supplementary_plot("fig-pred-bas-abun-mag", width = 14, height = 5.5, dpi = 300)

# ----------------------------------------------------------------------
# Magnitude predictions: Baselga presence-absence
# ----------------------------------------------------------------------
# Compiles posterior predictions of cumulative fitted turnover by ecosystem and land-use category.

magnitude_species_bas_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Presence_absence/magnitude/magnitude_species_base.rds"))

magnitude_traits_bas_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Presence_absence/magnitude/magnitude_trait_base.rds"))

baselga_presence_absence_magnitude_taxonomic_model<- magnitude_species_bas_pa
baselga_presence_absence_magnitude_functional_model<-magnitude_traits_bas_pa

metadata_bas_pa<- readxl::read_excel("S6_Synthesis_model/data/synthesis_data.xlsx") |> 
  dplyr::filter(!dataset %in% c("N67TTP", "N78TTP", "S47TTP")) |> 
  rename(framework = "beta_type",
         feature = "metric_type") |> 
  filter(framework == "Podani", feature == "pa") |> 
  mutate(facet = ifelse(facet == "Taxonomic","Species","Traits"))


baselga_presence_absence_magnitude_direction_colors = rev(c("Increasing turnover" = "#ff7f32", "Decreasing turnover" = "#9f5cc0") ) 

baselga_presence_absence_magnitude_prediction_data<-predictions(baselga_presence_absence_magnitude_taxonomic_model,  by = c("ecosystem_type","direction"),
                                 newdata = datagrid(newdata=baselga_presence_absence_magnitude_taxonomic_model$data,
                                                    direction = unique,
                                                    ecosystem_type = unique,
                                                    main_land_use_type=unique), re_formula=NA) |> 
  posterior_draws() |> 
  mutate(facet="Taxonomic turnover") |> 
  bind_rows(
    predictions(baselga_presence_absence_magnitude_functional_model,  by = c("ecosystem_type","direction"),
                newdata = datagrid(newdata=baselga_presence_absence_magnitude_functional_model$data,
                                   direction = unique,
                                   ecosystem_type = unique,
                                   main_land_use_type=unique), re_formula=NA) |> 
      posterior_draws() |> mutate(facet="Functional turnover")) |> 
  mutate(class = "Ecosystem type") |> 
  rename(Predictor = "ecosystem_type") |> 
  select(draw,group,facet,class,Predictor,direction) |> 
  bind_rows(
    predictions(baselga_presence_absence_magnitude_taxonomic_model,  by = c("main_land_use_type","direction"),
                newdata = datagrid(newdata=baselga_presence_absence_magnitude_taxonomic_model$data,
                                   direction = unique,
                                   ecosystem_type = unique,
                                   main_land_use_type=unique), re_formula=NA) |> 
      posterior_draws() |> 
      mutate(facet="Taxonomic turnover") |> 
      bind_rows(predictions(baselga_presence_absence_magnitude_functional_model,  by = c("main_land_use_type","direction"),
                            newdata = datagrid(newdata=baselga_presence_absence_magnitude_functional_model$data,
                                               direction = unique,
                                               ecosystem_type = unique,
                                               main_land_use_type=unique), re_formula=NA) |> 
                  posterior_draws() |> mutate(facet="Functional turnover")) |> 
      mutate(class = "Main land use type") |>
      rename(Predictor = "main_land_use_type") |> 
      select(draw,group,facet,class,Predictor,direction)
  )


  baselga_presence_absence_magnitude_prediction_data |> 
  mutate(
    Predictor = case_when(
      Predictor == "Freshwater"  ~ "Freshwater (n=30)",
      Predictor == "Terrestrial" ~ "Terrestrial (n=131)",
      Predictor == "Agriculture" ~ "Agriculture (n=38)",
      Predictor == "Forest"      ~ "Forest (n=56)",
      Predictor == "Urban"       ~ "Urban (n=15)",
      Predictor == "Multiple"    ~ "Multiple (n=52)",
      TRUE                        ~ Predictor
    ),
    Predictor = factor(
      Predictor,
      levels = c(
        "Freshwater (n=30)",
        "Terrestrial (n=131)",
        rev(c(
          "Agriculture (n=38)",
          "Forest (n=56)",
          "Urban (n=15)",
          "Multiple (n=52)"
        ))
      )
    )
  ) |>
  mutate(
    direction = recode(
      direction,
      "Differentiation" = "Increasing turnover",
      "Homogenisation"  = "Decreasing turnover"
    ),
    direction = factor(
      direction,
      levels = rev(c("Increasing turnover", "Decreasing turnover"))
    )
  ) |> 
  mutate(
    group = case_when(
      str_detect(group, "^hfpmagnitude") ~ "Human Footprint",
      str_detect(group, "^hetmagnitude") ~ "Habitat Heterogeneity"
    )) |> 
  mutate(group = factor(group,levels=c("Human Footprint","Habitat Heterogeneity"))) |> 
    mutate(facet = factor(facet, levels=c("Taxonomic turnover","Functional turnover"))) |> 
  ggplot(aes(y=Predictor,x=draw,colour=direction))+
    ggstats::geom_stripped_rows(
      aes(y = Predictor),
      colour=NA,
      odd  = "white",
      even = "grey90",
      xfrom = -Inf, xto = Inf
    ) +
  stat_pointinterval(position="dodge", .width=c(.8,.89,.95))+
  ggh4x::facet_nested(class~facet+group, scales="free_y",space="free_y")+
  scale_colour_manual(values=baselga_presence_absence_magnitude_direction_colors)+
  theme_supplementary_void(base_family = "sans", base_size = 14) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.x =  element_text(face="bold",margin=margin(t=5)),
    strip.text.y = element_text(face="bold",angle=270, margin=margin(l=5)),
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12, margin=margin(t=5)),
    axis.text.y        = element_text(size = 12, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 10, margin=margin(t=3)),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.2, "lines"),
    legend.position    = "bottom",
    legend.title = element_text(face = "bold", size = 11),
    legend.text  = element_text(size = 10),
    legend.key.width  = unit(1.2, "lines"),
    legend.key.height = unit(0.8, "lines"),
    legend.spacing.x  = unit(0.5, "lines"),
    legend.spacing.y  = unit(0.2, "lines"),
    legend.margin     = margin(t = 5, b = 3),
    legend.box.margin = margin(t = -5),
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(2,"lines"),
    plot.margin = margin(0,0,0,0)
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) + labs(x = "<b>Cumulative fitted turnover</b>",
           colour="Turnover direction",
           )+
  scale_x_continuous(limits=c(0,NA),
                     labels = scales::label_number(accuracy = 0.01)
  ) +
    coord_cartesian(xlim=c(0,3), clip="on")


save_supplementary_plot("fig-pred-bas-pa-mag", width = 14, height = 5.5, dpi = 300)

# ----------------------------------------------------------------------
# Magnitude taxon random effects: Podani abundance
# ----------------------------------------------------------------------
# Shows taxon-level deviations in cumulative fitted turnover.

magnitude_species_pod_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/magnitude/magnitude_species_base.rds"))

magnitude_traits_pod_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/magnitude/magnitude_trait_base.rds"))


# Prepare and summarize data

magnitude_species_re_pod_abun <-
magnitude_species_pod_abun |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
    mutate(predictor = gsub("_", " ", predictor)) |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover")

magnitude_traits_re_pod_abun <- 
  magnitude_traits_pod_abun |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
    mutate(predictor = gsub("_", " ", predictor)) |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover")

# Plot
podani_abundance_magnitude_taxonomic_random_effect_plot <- magnitude_species_pod_abun |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover") |> 
    mutate(predictor = gsub("_", " ", predictor)) |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = magnitude_species_re_pod_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) 


podani_abundance_magnitude_functional_random_effect_plot <- magnitude_traits_pod_abun |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Functional turnover") |> 
    mutate(predictor = gsub("_", " ", predictor)) |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = magnitude_traits_re_pod_abun |> mutate(taxa_coarse =   str_to_title(taxa_coarse)),
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) 

podani_abundance_magnitude_taxonomic_random_effect_plot / podani_abundance_magnitude_functional_random_effect_plot

save_supplementary_plot("fig-pod-abun-mag-rf", width = 8, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Magnitude taxon random effects: Podani presence-absence
# ----------------------------------------------------------------------
# Shows taxon-level deviations in cumulative fitted turnover.

# Prepare and summarize data
magnitude_species_re_pod_pa <-
magnitude_species_pod_pa |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover") |> 
    mutate(predictor = gsub("_", " ", predictor)) 

magnitude_traits_re_pod_pa <- 
  magnitude_traits_pod_pa |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover") |> 
    mutate(predictor = gsub("_", " ", predictor)) 

# Plot
podani_presence_absence_magnitude_taxonomic_random_effect_plot <- magnitude_species_pod_pa |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover") |> 
    mutate(predictor = gsub("_", " ", predictor)) |>  
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = magnitude_species_re_pod_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-.7, 1), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )


podani_presence_absence_magnitude_functional_random_effect_plot <- magnitude_traits_pod_pa |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Functional turnover") |> 
      mutate(predictor = gsub("_", " ", predictor)) |>  
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = magnitude_traits_re_pod_pa |> mutate(taxa_coarse =   str_to_title(taxa_coarse)),
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-.5, 1), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )   +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

podani_presence_absence_magnitude_taxonomic_random_effect_plot / podani_presence_absence_magnitude_functional_random_effect_plot

save_supplementary_plot("fig-pod-pa-mag-rf", width = 8, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Magnitude taxon random effects: Baselga abundance
# ----------------------------------------------------------------------
# Shows taxon-level deviations in cumulative fitted turnover.


# Prepare and summarize data
magnitude_species_re_bas_abun <-
magnitude_species_bas_abun |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover") |> 
      mutate(predictor = gsub("_", " ", predictor)) 

magnitude_traits_re_bas_abun <- 
  magnitude_traits_bas_abun |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover") |> 
      mutate(predictor = gsub("_", " ", predictor)) 

# Plot
baselga_abundance_magnitude_taxonomic_random_effect_plot <- magnitude_species_bas_abun |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover") |> 
      mutate(predictor = gsub("_", " ", predictor)) |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = magnitude_species_re_bas_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-2, 3), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )   +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )


baselga_abundance_magnitude_functional_random_effect_plot <- magnitude_traits_bas_abun |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Functional turnover") |> 
      mutate(predictor = gsub("_", " ", predictor)) |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = magnitude_traits_re_bas_abun |> mutate(taxa_coarse =   str_to_title(taxa_coarse)),
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  coord_cartesian(xlim = c(-2, 3), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )   +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_abundance_magnitude_taxonomic_random_effect_plot / baselga_abundance_magnitude_functional_random_effect_plot 

save_supplementary_plot("fig-bas-abun-mag-rf", width = 8, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Magnitude taxon random effects: Baselga presence-absence
# ----------------------------------------------------------------------
# Shows taxon-level deviations in cumulative fitted turnover.

magnitude_species_re_bas_pa <-
magnitude_species_bas_pa |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
mutate(label = glue::glue("{formatC(value, format = 'f', digits = 2)} [{formatC(.lower, format = 'f', digits = 2)}, {formatC(.upper, format = 'f', digits = 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover") |> 
      mutate(predictor = gsub("_", " ", predictor)) 

magnitude_traits_re_bas_pa <- 
  magnitude_traits_bas_pa |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
mutate(label = glue::glue("{formatC(value, format = 'f', digits = 2)} [{formatC(.lower, format = 'f', digits = 2)}, {formatC(.upper, format = 'f', digits = 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |>
  mutate(facet = "Functional turnover") |> 
      mutate(predictor = gsub("_", " ", predictor)) 

# Plot
baselga_presence_absence_magnitude_taxonomic_random_effect_plot <- magnitude_species_bas_pa |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover") |> 
      mutate(predictor = gsub("_", " ", predictor)) |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = magnitude_species_re_bas_pa,
            aes(label = label, x = .upper + .02),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
#  coord_cartesian(xlim = c(-.7, 1), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )   +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )


baselga_presence_absence_magnitude_functional_random_effect_plot <- magnitude_traits_bas_pa |>
  spread_draws(
    r_taxa_coarse__hfpmagnitude[taxa_coarse, Intercept],
     r_taxa_coarse__hetmagnitude[taxa_coarse, Intercept],
  ) |> 
  rename(Human_Footprint = r_taxa_coarse__hfpmagnitude,
         Habitat_Heterogeneity = r_taxa_coarse__hetmagnitude) |> 
  pivot_longer(cols = c("Human_Footprint","Habitat_Heterogeneity"), names_to = "predictor",values_to = "value") |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet="Functional turnover") |> 
      mutate(predictor = gsub("_", " ", predictor))  |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = magnitude_traits_re_bas_pa |> mutate(taxa_coarse =   str_to_title(taxa_coarse)),
            aes(label = label, x = .upper + .02),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
 # coord_cartesian(xlim = c(-.5, 1), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )   +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_presence_absence_magnitude_taxonomic_random_effect_plot / baselga_presence_absence_magnitude_functional_random_effect_plot

save_supplementary_plot("fig-bas-pa-mag-rf", width = 8, height = 5, dpi = 300)

# ----------------------------------------------------------------------
# Response-shape framework concordance: Human Footprint
# ----------------------------------------------------------------------
# Summarises the dominant fitted response shape along Human Footprint across frameworks and data types.

# 1. Prepare cross-tab counts (ignore direction)
cross_hfp <- shape_hfp_comparison |>
  select(dataset, facet, framework, feature, hfp_modal_shape) |>
  distinct() |>
  mutate(
    facet   = recode(facet, Functional = "Functional turnover", Taxonomic = "Taxonomic turnover"),
    feature = recode(feature, pa = "Presence-absence", abun = "Abundance"),
    hfp_modal_shape = recode(
      hfp_modal_shape,
      revlog = "Reverse logistic",
      Revlog = "Reverse logistic",
      Reverse_logistic = "Reverse logistic"
    )
  ) |>
  pivot_wider(
    id_cols     = c(dataset, facet, feature),
    names_from  = framework,
    values_from = hfp_modal_shape
  ) |>
  group_by(facet, feature) |>
  count(Baselga, Podani) |>
  ungroup() |> 
  mutate(
    facet = factor(facet, levels = c("Taxonomic turnover", "Functional turnover")),
    feature = factor(feature, levels = c("Presence-absence", "Abundance")),
    Baselga = factor(Baselga, levels = c("Saturating", "Reverse logistic", "Exponential", "Absent")),
    Podani = factor(Podani, levels = c("Saturating", "Reverse logistic", "Exponential", "Absent"))
  )

# Plot heatmap with counts and white-to-grey fill
ggplot(cross_hfp, aes(x = Baselga, y = Podani, fill = n)) +
  geom_tile(color = "white") +
  geom_text(aes(label = n), size = 3) +
  facet_grid(feature ~ facet) +
  scale_fill_gradient(
    low  = "white",
    high = "gray50",
    name = "Count"
  ) +
  labs(
    x     = "Baselga",
    y     = "Podani",
  ) +
  theme_supplementary(base_size = 12) +
  theme(
    strip.text.x     = element_text(face = "bold"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    panel.grid       = element_blank(),
    legend.position  = "bottom"
  )

save_supplementary_plot("fig-hfp-shape", width = 7, height = 5, dpi = 600)

# ----------------------------------------------------------------------
# Response-shape framework concordance: Habitat Heterogeneity
# ----------------------------------------------------------------------
# Summarises the dominant fitted response shape along Habitat Heterogeneity across frameworks and data types.


# 1. Prepare cross-tab counts (ignore direction)
cross_het <- shape_hh_comparison |>
  select(dataset, facet, framework, feature, het_modal_shape) |>
  distinct() |>
  mutate(
    facet   = recode(facet, Functional = "Functional turnover", Taxonomic = "Taxonomic turnover"),
    feature = recode(feature, pa = "Presence-absence", abun = "Abundance"),
    het_modal_shape = recode(
      het_modal_shape,
      revlog = "Reverse logistic",
      Revlog = "Reverse logistic",
      Reverse_logistic = "Reverse logistic"
    )
  ) |>
  pivot_wider(
    id_cols     = c(dataset, facet, feature),
    names_from  = framework,
    values_from = het_modal_shape
  ) |>
  group_by(facet, feature) |>
  count(Baselga, Podani) |>
  ungroup() |> 
  mutate(
    facet = factor(facet, levels = c("Taxonomic turnover", "Functional turnover")),
    feature = factor(feature, levels = c("Presence-absence", "Abundance")),
    Baselga = factor(Baselga, levels = c("Saturating", "Reverse logistic", "Exponential", "Absent")),
    Podani = factor(Podani, levels = c("Saturating", "Reverse logistic", "Exponential", "Absent"))
  )

# Plot heatmap with counts and white-to-grey fill
ggplot(cross_het, aes(x = Baselga, y = Podani, fill = n)) +
  geom_tile(color = "white") +
  geom_text(aes(label = n), size = 3) +
  facet_grid(feature ~ facet) +
  scale_fill_gradient(
    low  = "white",
    high = "gray50",
    name = "Count"
  ) +
  labs(
    x     = "Baselga",
    y     = "Podani",
  ) +
  theme_supplementary(base_size = 12) +
  theme(
    strip.text.x     = element_text(face = "bold"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    panel.grid       = element_blank(),
    legend.position  = "bottom"
  )

save_supplementary_plot("fig-hh-shape", width = 7, height = 5, dpi = 600)

# ----------------------------------------------------------------------
# Shape probabilities: Podani abundance
# ----------------------------------------------------------------------
# Compiles multinomial brms posterior probabilities for saturating, exponential, reverse-logistic, and absent shapes.

shape_hfp_species_pod_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/shape/model_base_hfp_species.rds"))
shape_hfp_traits_pod_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/shape/model_base_hfp_traits.rds"))

shape_het_species_pod_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/shape/model_base_het_species.rds"))
shape_het_traits_pod_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/shape/model_base_het_traits.rds"))

podani_abundance_shape_probability_direction_colors = c("Increasing turnover" = "#ff7f32", "Decreasing turnover" = "#9f5cc0")  
contrasts_shape_hfp_pod_abun <- shape_hfp_species_pod_abun |>
  add_epred_draws(
    newdata = datagrid(
      newdata = shape_hfp_species_pod_abun$data,
      direction = unique,
      ecosystem_type = unique,
      main_land_use_type = unique,
      hfp_trials = 1
    ),
    re_formula = NA,
    ndraws = 1000
  ) |> 
  mutate(facet = "Taxonomic turnover") |>
  bind_rows(
    shape_hfp_traits_pod_abun |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_hfp_traits_pod_abun$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          hfp_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Functional turnover")
  ) |>
  mutate(class = "Ecosystem type") |>
  rename(
    Predictor = ecosystem_type,
    draw = .draw,
    estimate = .epred,
    group = .category
  ) |>
  select(draw, group, facet, class, Predictor, direction, estimate) |>
  bind_rows(
    shape_hfp_species_pod_abun |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_hfp_species_pod_abun$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          hfp_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Taxonomic turnover") |>
      bind_rows(
        shape_hfp_traits_pod_abun |>
          add_epred_draws(
            newdata = datagrid(
              newdata = shape_hfp_traits_pod_abun$data,
              direction = unique,
              ecosystem_type = unique,
              main_land_use_type = unique,
              hfp_trials = 1
            ),
            re_formula = NA,
            ndraws = 1000
          ) |>
          mutate(facet = "Functional turnover")
      ) |>
      mutate(class = "Main land use type") |>
      rename(
        Predictor = main_land_use_type,
        draw = .draw,
        estimate = .epred,
        group = .category
      ) |>
      select(draw, group, facet, class, Predictor, direction, estimate)
  ) |>
  mutate(response = "Human Footprint",
         direction = ifelse(direction == "Differentiation","Increasing turnover","Decreasing turnover"))


contrasts_shape_hh_pod_abun <- shape_het_species_pod_abun |>
  add_epred_draws(
    newdata = datagrid(
      newdata = shape_het_species_pod_abun$data,
      direction = unique,
      ecosystem_type = unique,
      main_land_use_type = unique,
      het_trials = 1
    ),
    re_formula = NA,
    ndraws = 1000
  ) |>
  mutate(facet = "Taxonomic turnover") |>
  bind_rows(
    shape_het_traits_pod_abun |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_het_traits_pod_abun$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          het_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Functional turnover")
  ) |>
  mutate(class = "Ecosystem type") |>
  rename(
    Predictor = ecosystem_type,
    draw = .draw,
    estimate = .epred,
    group = .category
  ) |>
  select(draw, group, facet, class, Predictor, direction, estimate) |>
  bind_rows(
    shape_het_species_pod_abun |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_het_species_pod_abun$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          het_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Taxonomic turnover") |>
      bind_rows(
        shape_het_traits_pod_abun |>
          add_epred_draws(
            newdata = datagrid(
              newdata = shape_het_traits_pod_abun$data,
              direction = unique,
              ecosystem_type = unique,
              main_land_use_type = unique,
              het_trials = 1
            ),
            re_formula = NA,
            ndraws = 1000
          ) |>
          mutate(facet = "Functional turnover")
      ) |>
      mutate(class = "Main land use type") |>
      rename(
        Predictor = main_land_use_type,
        draw = .draw,
        estimate = .epred,
        group = .category
      ) |>
      select(draw, group, facet, class, Predictor, direction, estimate)
  ) |>
  mutate(response = "Habitat Heterogeneity",
       direction = ifelse(direction == "Differentiation","Increasing turnover","Decreasing turnover"))



contrasts_shape_pod_abun <- bind_rows(contrasts_shape_hfp_pod_abun, contrasts_shape_hh_pod_abun) |>
  mutate(response = factor(response, levels = c("Human Footprint", "Habitat Heterogeneity")))


contrasts_shape_pod_abun |> 
  mutate(group = str_to_sentence(group)) |> 
  mutate(group = gsub("Revlog","Reverse logistic",group)) |> 
  mutate(
    Predictor = case_when(
      Predictor == "Freshwater"  ~ "Freshwater (n=30)",
      Predictor == "Terrestrial" ~ "Terrestrial (n=131)",
      Predictor == "Agriculture" ~ "Agriculture (n=38)",
      Predictor == "Forest"      ~ "Forest (n=56)",
      Predictor == "Urban"       ~ "Urban (n=15)",
      Predictor == "Multiple"    ~ "Multiple (n=52)",
      TRUE                        ~ Predictor
    ),
    Predictor = factor(
      Predictor,
      levels = c(
        "Freshwater (n=30)",
        "Terrestrial (n=131)",
        rev(c(
          "Agriculture (n=38)",
          "Forest (n=56)",
          "Urban (n=15)",
          "Multiple (n=52)"
        ))
      )
    )
  ) |> 
  mutate(response = factor(response,levels=c("Human Footprint","Habitat Heterogeneity"))) |> 
  mutate(facet = factor(facet,levels=c("Taxonomic turnover","Functional turnover"))) |>
  ggplot(aes(y=group,x=estimate,colour=direction, fill=direction))+
  geom_stripped_rows(
    aes(y = group),
    colour=NA,
    odd  = "white",
    even = "grey90",
    xfrom = -Inf, xto = Inf
  ) +
  stat_ccdfinterval(position="dodge", .width=c(.8,.89,.95), slab_alpha=.5) +
  ggh4x::facet_nested(class+Predictor~facet+response, scales="free_y",space="free_y",
                      # use strip_themed() instead of strip_nested()
                      strip = strip_nested(
                        # supply one size for the "class" layer, one for the "Predictor" layer
                        text_y      = elem_list_text(size = c(10, 8)),
                        by_layer_y = TRUE,
                        text_x      = elem_list_text(size = c(10, 8)),
                        by_layer_x = TRUE,
                      ))+
scale_colour_manual(
  values = podani_abundance_shape_probability_direction_colors,
  breaks = c("Decreasing turnover", "Increasing turnover"),
  labels = c("Decreasing turnover", "Increasing turnover")
) +
scale_fill_manual(
  values = podani_abundance_shape_probability_direction_colors,
  breaks = c("Decreasing turnover", "Increasing turnover"),
  labels = c("Decreasing turnover", "Increasing turnover")
)+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.x =  element_text(face="bold",margin=margin(t=5)),
    strip.text.y = element_text(size=10,face="bold",angle=270, margin=margin(l=5)),
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12, margin=margin(t=5)),
    axis.text.y        = element_text(size = 10, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 8, margin=margin(t=3)),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.2, "lines"),
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(2,"lines"),
    plot.margin = margin(0,0,0,0),
    legend.position="bottom",
    legend.title = element_text(face="bold")
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) + labs(x = "Posterior predictions (Probability of observing a shape)",
           colour="Relationship direction",
           fill="Relationship direction")+
  scale_x_continuous(limits=c(0,NA),
                     labels = scales::label_number(accuracy = 0.01)
  )


save_supplementary_plot("fig-pred-pod-abun-shp", width = 8, height = 7.7, dpi = 300)

# ----------------------------------------------------------------------
# Shape probabilities: Podani presence-absence
# ----------------------------------------------------------------------
# Compiles multinomial brms posterior probabilities for saturating, exponential, reverse-logistic, and absent shapes.
shape_hfp_species_pod_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Presence_absence/shape/model_base_hfp_species.rds"))
shape_hfp_traits_pod_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Presence_absence/shape/model_base_hfp_traits.rds"))

shape_het_species_pod_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Presence_absence/shape/model_base_het_species.rds"))
shape_het_traits_pod_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Presence_absence/shape/model_base_het_traits.rds"))


podani_presence_absence_shape_probability_direction_colors = c("Increasing turnover" = "#ff7f32", "Decreasing turnover" = "#9f5cc0")  


contrasts_shape_hfp_pod_pa <- shape_hfp_species_pod_pa |>
  add_epred_draws(
    newdata = datagrid(
      newdata = shape_hfp_species_pod_pa$data,
      direction = unique,
      ecosystem_type = unique,
      main_land_use_type = unique,
      hfp_trials = 1
    ),
    re_formula = NA,
    ndraws = 1000
  ) |>
  mutate(facet = "Taxonomic turnover") |>
  bind_rows(
    shape_hfp_traits_pod_pa |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_hfp_traits_pod_pa$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          hfp_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Functional turnover")
  ) |>
  mutate(class = "Ecosystem type") |>
  rename(
    Predictor = ecosystem_type,
    draw = .draw,
    estimate = .epred,
    group = .category
  ) |>
  select(draw, group, facet, class, Predictor, direction, estimate) |>
  bind_rows(
    shape_hfp_species_pod_pa |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_hfp_species_pod_pa$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          hfp_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Taxonomic turnover") |>
      bind_rows(
        shape_hfp_traits_pod_pa |>
          add_epred_draws(
            newdata = datagrid(
              newdata = shape_hfp_traits_pod_pa$data,
              direction = unique,
              ecosystem_type = unique,
              main_land_use_type = unique,
              hfp_trials = 1
            ),
            re_formula = NA,
            ndraws = 1000
          ) |>
          mutate(facet = "Functional turnover")
      ) |>
      mutate(class = "Main land use type") |>
      rename(
        Predictor = main_land_use_type,
        draw = .draw,
        estimate = .epred,
        group = .category
      ) |>
      select(draw, group, facet, class, Predictor, direction, estimate)
  ) |>
  mutate(
    response = "Human Footprint",
    direction = ifelse(direction == "Differentiation", "Increasing turnover", "Decreasing turnover")
  )

contrasts_shape_hh_pod_pa <- shape_het_species_pod_pa |>
  add_epred_draws(
    newdata = datagrid(
      newdata = shape_het_species_pod_pa$data,
      direction = unique,
      ecosystem_type = unique,
      main_land_use_type = unique,
      het_trials = 1
    ),
    re_formula = NA,
    ndraws = 1000
  ) |>
  mutate(facet = "Taxonomic turnover") |>
  bind_rows(
    shape_het_traits_pod_pa |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_het_traits_pod_pa$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          het_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Functional turnover")
  ) |>
  mutate(class = "Ecosystem type") |>
  rename(
    Predictor = ecosystem_type,
    draw = .draw,
    estimate = .epred,
    group = .category
  ) |>
  select(draw, group, facet, class, Predictor, direction, estimate) |>
  bind_rows(
    shape_het_species_pod_pa |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_het_species_pod_pa$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          het_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Taxonomic turnover") |>
      bind_rows(
        shape_het_traits_pod_pa |>
          add_epred_draws(
            newdata = datagrid(
              newdata = shape_het_traits_pod_pa$data,
              direction = unique,
              ecosystem_type = unique,
              main_land_use_type = unique,
              het_trials = 1
            ),
            re_formula = NA,
            ndraws = 1000
          ) |>
          mutate(facet = "Functional turnover")
      ) |>
      mutate(class = "Main land use type") |>
      rename(
        Predictor = main_land_use_type,
        draw = .draw,
        estimate = .epred,
        group = .category
      ) |>
      select(draw, group, facet, class, Predictor, direction, estimate)
  ) |>
  mutate(
    response = "Habitat Heterogeneity",
    direction = ifelse(direction == "Differentiation", "Increasing turnover", "Decreasing turnover")
  )


contrasts_shape_pod_pa <- bind_rows(contrasts_shape_hfp_pod_pa, contrasts_shape_hh_pod_pa) |>
  mutate(response = factor(response, levels = c(
    "Human Footprint", "Habitat Heterogeneity"
  )))


contrasts_shape_pod_pa |> 
  mutate(group = str_to_sentence(group)) |> 
  mutate(group = gsub("Revlog","Reverse logistic",group)) |> 
  mutate(
    Predictor = case_when(
      Predictor == "Freshwater"  ~ "Freshwater (n=30)",
      Predictor == "Terrestrial" ~ "Terrestrial (n=131)",
      Predictor == "Agriculture" ~ "Agriculture (n=38)",
      Predictor == "Forest"      ~ "Forest (n=56)",
      Predictor == "Urban"       ~ "Urban (n=15)",
      Predictor == "Multiple"    ~ "Multiple (n=52)",
      TRUE                        ~ Predictor
    ),
    Predictor = factor(
      Predictor,
      levels = c(
        "Freshwater (n=30)",
        "Terrestrial (n=131)",
        rev(c(
          "Agriculture (n=38)",
          "Forest (n=56)",
          "Urban (n=15)",
          "Multiple (n=52)"
        ))
      )
    )
  ) |> 
  mutate(response = factor(response,levels=c("Human Footprint","Habitat Heterogeneity"))) |> 
  ggplot(aes(y=group,x=estimate,colour=direction, fill=direction))+
  geom_stripped_rows(
    aes(y = group),
    colour=NA,
    odd  = "white",
    even = "grey90",
    xfrom = -Inf, xto = Inf
  ) +
  stat_ccdfinterval(position="dodge", .width=c(.8,.89,.95), slab_alpha=.5) +
  ggh4x::facet_nested(class+Predictor~facet+response, scales="free_y",space="free_y",
                      # use strip_themed() instead of strip_nested()
                      strip = strip_nested(
                        # supply one size for the "class" layer, one for the "Predictor" layer
                        text_y      = elem_list_text(size = c(10, 8)),
                        by_layer_y = TRUE,
                        text_x      = elem_list_text(size = c(10, 8)),
                        by_layer_x = TRUE,
                      ))+
scale_colour_manual(
  values = podani_presence_absence_shape_probability_direction_colors,
  breaks = c("Decreasing turnover", "Increasing turnover"),
  labels = c("Decreasing turnover", "Increasing turnover")
) +
scale_fill_manual(
  values = podani_presence_absence_shape_probability_direction_colors,
  breaks = c("Decreasing turnover", "Increasing turnover"),
  labels = c("Decreasing turnover", "Increasing turnover")
)+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.x =  element_text(face="bold",margin=margin(t=5)),
    strip.text.y = element_text(size=10,face="bold",angle=270, margin=margin(l=5)),
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12, margin=margin(t=5)),
    axis.text.y        = element_text(size = 10, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 8, margin=margin(t=3)),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.2, "lines"),
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(2,"lines"),
    plot.margin = margin(0,0,0,0),
    legend.position="bottom",
    legend.title = element_text(face="bold")
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) + labs(x = "Posterior predictions (Probability of observing a shape)",
           colour="Relationship direction",
           fill="Relationship direction")+
  scale_x_continuous(limits=c(0,NA),
                     labels = scales::label_number(accuracy = 0.01)
  )

save_supplementary_plot("fig-pred-pod-pa-shp", width = 8, height = 7.7, dpi = 300)

# ----------------------------------------------------------------------
# Shape probabilities: Baselga abundance
# ----------------------------------------------------------------------
# Compiles multinomial brms posterior probabilities for saturating, exponential, reverse-logistic, and absent shapes.
shape_hfp_species_bas_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Abundance/shape/model_base_hfp_species.rds"))
shape_hfp_traits_bas_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Abundance/shape/model_base_hfp_traits.rds"))

shape_het_species_bas_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Abundance/shape/model_base_het_species.rds"))
shape_het_traits_bas_abun<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Abundance/shape/model_base_het_traits.rds"))


baselga_abundance_shape_probability_ecosystem_colors<- c("Freshwater" = "#118ab2","Terrestrial"= "#06d6a0")
baselga_abundance_shape_probability_direction_colors = c("Increasing turnover" = "#ff7f32", "Decreasing turnover" = "#9f5cc0")  
baselga_abundance_shape_probability_land_use_colors<-c("Agriculture"="#a36627","Forest"="#848c04","Urban"="#1c1c0c","Multiple"="#dc7c5c")

contrasts_shape_hfp_bas_abun <- shape_hfp_species_bas_abun |>
  add_epred_draws(newdata=datagrid(newdata = shape_hfp_species_bas_abun$data,
                           direction = unique, ecosystem_type = unique,
                           main_land_use_type = unique, hfp_trials = 1),
                  re_formula = NA, ndraws = 1000) |>
  mutate(facet = "Taxonomic turnover") |>
  bind_rows(
    shape_hfp_traits_bas_abun |>
      add_epred_draws(newdata=datagrid(newdata = shape_hfp_traits_bas_abun$data,
                               direction = unique, ecosystem_type = unique,
                               main_land_use_type = unique, hfp_trials = 1),
                      re_formula = NA, ndraws = 1000) |>
      mutate(facet = "Functional turnover")
  ) |>
  mutate(class = "Ecosystem type") |>
  rename(Predictor = ecosystem_type, draw = .draw, estimate = .epred, group = .category) |>
  select(draw, group, facet, class, Predictor, direction, estimate) |>
  bind_rows(
    shape_hfp_species_bas_abun |>
      add_epred_draws(newdata=datagrid(newdata = shape_hfp_species_bas_abun$data,
                               direction = unique, ecosystem_type = unique,
                               main_land_use_type = unique, hfp_trials = 1),
                      re_formula = NA, ndraws = 1000) |>
      mutate(facet = "Taxonomic turnover") |>
      bind_rows(
        shape_hfp_traits_bas_abun |>
          add_epred_draws(newdata=datagrid(newdata = shape_hfp_traits_bas_abun$data,
                                   direction = unique, ecosystem_type = unique,
                                   main_land_use_type = unique, hfp_trials = 1),
                          re_formula = NA, ndraws = 1000) |>
          mutate(facet = "Functional turnover")
      ) |>
      mutate(class = "Main land use type") |>
      rename(Predictor = main_land_use_type, draw = .draw, estimate = .epred, group = .category) |>
      select(draw, group, facet, class, Predictor, direction, estimate)
  ) |>
  mutate(
    response = "Human Footprint",
    direction = ifelse(direction == "Differentiation", "Increasing turnover", "Decreasing turnover")
  )


contrasts_shape_hh_bas_abun <- shape_het_species_bas_abun |>
  add_epred_draws(newdata=datagrid(newdata = shape_het_species_bas_abun$data,
                           direction = unique, ecosystem_type = unique,
                           main_land_use_type = unique, het_trials = 1),
                  re_formula = NA, ndraws = 1000) |>
  mutate(facet = "Taxonomic turnover") |>
  bind_rows(
    shape_het_traits_bas_abun |>
      add_epred_draws(newdata=datagrid(newdata = shape_het_traits_bas_abun$data,
                               direction = unique, ecosystem_type = unique,
                               main_land_use_type = unique, het_trials = 1),
                      re_formula = NA, ndraws = 1000) |>
      mutate(facet = "Functional turnover")
  ) |>
  mutate(class = "Ecosystem type") |>
  rename(Predictor = ecosystem_type, draw = .draw, estimate = .epred, group = .category) |>
  select(draw, group, facet, class, Predictor, direction, estimate) |>
  bind_rows(
    shape_het_species_bas_abun |>
      add_epred_draws(newdata=datagrid(newdata = shape_het_species_bas_abun$data,
                               direction = unique, ecosystem_type = unique,
                               main_land_use_type = unique, het_trials = 1),
                      re_formula = NA, ndraws = 1000) |>
      mutate(facet = "Taxonomic turnover") |>
      bind_rows(
        shape_het_traits_bas_abun |>
          add_epred_draws(newdata=datagrid(newdata = shape_het_traits_bas_abun$data,
                                   direction = unique, ecosystem_type = unique,
                                   main_land_use_type = unique, het_trials = 1),
                          re_formula = NA, ndraws = 1000) |>
          mutate(facet = "Functional turnover")
      ) |>
      mutate(class = "Main land use type") |>
      rename(Predictor = main_land_use_type, draw = .draw, estimate = .epred, group = .category) |>
      select(draw, group, facet, class, Predictor, direction, estimate)
  ) |>
  mutate(
    response = "Habitat Heterogeneity",
    direction = ifelse(direction == "Differentiation", "Increasing turnover", "Decreasing turnover")
  )



contrasts_shape_bas_abun <- bind_rows(contrasts_shape_hfp_bas_abun,contrasts_shape_hh_bas_abun) |> 
  mutate(response = factor(response,levels=c("Human Footprint","Habitat Heterogeneity")))


contrasts_shape_bas_abun |> 
  mutate(group = str_to_sentence(group)) |> 
  mutate(group = gsub("Revlog","Reverse logistic",group)) |> 
  mutate(
    Predictor = case_when(
      Predictor == "Freshwater"  ~ "Freshwater (n=30)",
      Predictor == "Terrestrial" ~ "Terrestrial (n=131)",
      Predictor == "Agriculture" ~ "Agriculture (n=38)",
      Predictor == "Forest"      ~ "Forest (n=56)",
      Predictor == "Urban"       ~ "Urban (n=15)",
      Predictor == "Multiple"    ~ "Multiple (n=52)",
      TRUE                        ~ Predictor
    ),
    Predictor = factor(
      Predictor,
      levels = c(
        "Freshwater (n=30)",
        "Terrestrial (n=131)",
        rev(c(
          "Agriculture (n=38)",
          "Forest (n=56)",
          "Urban (n=15)",
          "Multiple (n=52)"
        ))
      )
    )
  ) |> 
  mutate(response = factor(response,levels=c("Human Footprint","Habitat Heterogeneity"))) |> 
    mutate(facet = factor(facet,levels=c("Taxonomic turnover","Functional turnover"))) |>
  ggplot(aes(y=group,x=estimate,colour=direction, fill=direction))+
  geom_stripped_rows(
    aes(y = group),
    colour=NA,
    odd  = "white",
    even = "grey90",
    xfrom = -Inf, xto = Inf
  ) +
  stat_ccdfinterval(position="dodge", .width=c(.8,.89,.95), slab_alpha=.5) +
  ggh4x::facet_nested(class+Predictor~facet+response, scales="free_y",space="free_y",
                      # use strip_themed() instead of strip_nested()
                      strip = strip_nested(
                        # supply one size for the "class" layer, one for the "Predictor" layer
                        text_y      = elem_list_text(size = c(10, 8)),
                        by_layer_y = TRUE,
                        text_x      = elem_list_text(size = c(10, 8)),
                        by_layer_x = TRUE,
                      ))+
scale_colour_manual(
  values = baselga_abundance_shape_probability_direction_colors,
  breaks = c("Decreasing turnover", "Increasing turnover"),
  labels = c("Decreasing turnover", "Increasing turnover")
) +
scale_fill_manual(
  values = baselga_abundance_shape_probability_direction_colors,
  breaks = c("Decreasing turnover", "Increasing turnover"),
  labels = c("Decreasing turnover", "Increasing turnover")
)+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.x =  element_text(face="bold",margin=margin(t=5)),
    strip.text.y = element_text(size=10,face="bold",angle=270, margin=margin(l=5)),
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12, margin=margin(t=5)),
    axis.text.y        = element_text(size = 10, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 8, margin=margin(t=3)),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.2, "lines"),
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(2,"lines"),
    plot.margin = margin(0,0,0,0),
    legend.position="bottom",
    legend.title = element_text(face="bold")
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) + labs(x = "Posterior predictions (Probability of observing a shape)",
           colour="Relationship direction",
           fill="Relationship direction")+
  scale_x_continuous(limits=c(0,NA),
                     labels = scales::label_number(accuracy = 0.01)
  )


save_supplementary_plot("fig-pred-bas-abun-shp", width = 8, height = 7.7, dpi = 300)

# ----------------------------------------------------------------------
# Shape probabilities: Baselga presence-absence
# ----------------------------------------------------------------------
# Compiles multinomial brms posterior probabilities for saturating, exponential, reverse-logistic, and absent shapes.

shape_hfp_species_bas_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Presence_absence/shape/model_base_hfp_species.rds"))
shape_hfp_traits_bas_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Presence_absence/shape/model_base_hfp_traits.rds"))

shape_het_species_bas_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Presence_absence/shape/model_base_het_species.rds"))
shape_het_traits_bas_pa<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Baselga/Presence_absence/shape/model_base_het_traits.rds"))


baselga_presence_absence_shape_probability_ecosystem_colors<- c("Freshwater" = "#118ab2","Terrestrial"= "#06d6a0")
baselga_presence_absence_shape_probability_direction_colors = c("Increasing turnover" = "#ff7f32", "Decreasing turnover" = "#9f5cc0")  
baselga_presence_absence_shape_probability_land_use_colors<-c("Agriculture"="#a36627","Forest"="#848c04","Urban"="#1c1c0c","Multiple"="#dc7c5c")

contrasts_shape_hfp_bas_pa <- shape_hfp_species_bas_pa |>
  add_epred_draws(
    newdata = datagrid(
      newdata = shape_hfp_species_bas_pa$data,
      direction = unique,
      ecosystem_type = unique,
      main_land_use_type = unique,
      hfp_trials = 1
    ),
    re_formula = NA,
    ndraws = 1000
  ) |>
  mutate(facet = "Taxonomic turnover") |>
  bind_rows(
    shape_hfp_traits_bas_pa |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_hfp_traits_bas_pa$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          hfp_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Functional turnover")
  ) |>
  mutate(class = "Ecosystem type") |>
  rename(
    Predictor = ecosystem_type,
    draw = .draw,
    estimate = .epred,
    group = .category
  ) |>
  select(draw, group, facet, class, Predictor, direction, estimate) |>
  bind_rows(
    shape_hfp_species_bas_pa |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_hfp_species_bas_pa$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          hfp_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Taxonomic turnover") |>
      bind_rows(
        shape_hfp_traits_bas_pa |>
          add_epred_draws(
            newdata = datagrid(
              newdata = shape_hfp_traits_bas_pa$data,
              direction = unique,
              ecosystem_type = unique,
              main_land_use_type = unique,
              hfp_trials = 1
            ),
            re_formula = NA,
            ndraws = 1000
          ) |>
          mutate(facet = "Functional turnover")
      ) |>
      mutate(class = "Main land use type") |>
      rename(
        Predictor = main_land_use_type,
        draw = .draw,
        estimate = .epred,
        group = .category
      ) |>
      select(draw, group, facet, class, Predictor, direction, estimate)
  ) |>
  mutate(
    response = "Human Footprint",
    direction = ifelse(direction == "Differentiation", "Increasing turnover", "Decreasing turnover")
  )


contrasts_shape_hh_bas_pa <- shape_het_species_bas_pa |>
  add_epred_draws(
    newdata = datagrid(
      newdata = shape_het_species_bas_pa$data,
      direction = unique,
      ecosystem_type = unique,
      main_land_use_type = unique,
      het_trials = 1
    ),
    re_formula = NA,
    ndraws = 1000
  ) |>
  mutate(facet = "Taxonomic turnover") |>
  bind_rows(
    shape_het_traits_bas_pa |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_het_traits_bas_pa$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          het_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Functional turnover")
  ) |>
  mutate(class = "Ecosystem type") |>
  rename(
    Predictor = ecosystem_type,
    draw = .draw,
    estimate = .epred,
    group = .category
  ) |>
  select(draw, group, facet, class, Predictor, direction, estimate) |>
  bind_rows(
    shape_het_species_bas_pa |>
      add_epred_draws(
        newdata = datagrid(
          newdata = shape_het_species_bas_pa$data,
          direction = unique,
          ecosystem_type = unique,
          main_land_use_type = unique,
          het_trials = 1
        ),
        re_formula = NA,
        ndraws = 1000
      ) |>
      mutate(facet = "Taxonomic turnover") |>
      bind_rows(
        shape_het_traits_bas_pa |>
          add_epred_draws(
            newdata = datagrid(
              newdata = shape_het_traits_bas_pa$data,
              direction = unique,
              ecosystem_type = unique,
              main_land_use_type = unique,
              het_trials = 1
            ),
            re_formula = NA,
            ndraws = 1000
          ) |>
          mutate(facet = "Functional turnover")
      ) |>
      mutate(class = "Main land use type") |>
      rename(
        Predictor = main_land_use_type,
        draw = .draw,
        estimate = .epred,
        group = .category
      ) |>
      select(draw, group, facet, class, Predictor, direction, estimate)
  ) |>
  mutate(
    response = "Habitat Heterogeneity",
    direction = ifelse(direction == "Differentiation", "Increasing turnover", "Decreasing turnover")
  )


contrasts_shape_bas_pa <- bind_rows(contrasts_shape_hfp_bas_pa, contrasts_shape_hh_bas_pa) |>
  mutate(response = factor(response, levels = c("Human Footprint", "Habitat Heterogeneity")))


contrasts_shape_bas_pa |> 
  mutate(group = str_to_sentence(group)) |> 
  mutate(group = gsub("Revlog","Reverse logistic",group)) |> 
  mutate(
    Predictor = case_when(
      Predictor == "Freshwater"  ~ "Freshwater (n=30)",
      Predictor == "Terrestrial" ~ "Terrestrial (n=131)",
      Predictor == "Agriculture" ~ "Agriculture (n=38)",
      Predictor == "Forest"      ~ "Forest (n=56)",
      Predictor == "Urban"       ~ "Urban (n=15)",
      Predictor == "Multiple"    ~ "Multiple (n=52)",
      TRUE                        ~ Predictor
    ),
    Predictor = factor(
      Predictor,
      levels = c(
        "Freshwater (n=30)",
        "Terrestrial (n=131)",
        rev(c(
          "Agriculture (n=38)",
          "Forest (n=56)",
          "Urban (n=15)",
          "Multiple (n=52)"
        ))
      )
    )
  ) |> 
  mutate(response = factor(response,levels=c("Human Footprint","Habitat Heterogeneity"))) |>
    mutate(facet = factor(facet,levels=c("Taxonomic turnover","Functional turnover"))) |>
  ggplot(aes(y=group,x=estimate,colour=direction, fill=direction))+
  geom_stripped_rows(
    aes(y = group),
    colour=NA,
    odd  = "white",
    even = "grey90",
    xfrom = -Inf, xto = Inf
  ) +
  stat_ccdfinterval(position="dodge", .width=c(.8,.89,.95), slab_alpha=.5) +
  ggh4x::facet_nested(class+Predictor~facet+response, scales="free_y",space="free_y",
                      # use strip_themed() instead of strip_nested()
                      strip = strip_nested(
                        # supply one size for the "class" layer, one for the "Predictor" layer
                        text_y      = elem_list_text(size = c(10, 8)),
                        by_layer_y = TRUE,
                        text_x      = elem_list_text(size = c(10, 8)),
                        by_layer_x = TRUE,
                      ))+
scale_colour_manual(
  values = baselga_presence_absence_shape_probability_direction_colors,
  breaks = c("Decreasing turnover", "Increasing turnover"),
  labels = c("Decreasing turnover", "Increasing turnover")
) +
scale_fill_manual(
  values = baselga_presence_absence_shape_probability_direction_colors,
  breaks = c("Decreasing turnover", "Increasing turnover"),
  labels = c("Decreasing turnover", "Increasing turnover")
)+
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.x =  element_text(face="bold",margin=margin(t=5)),
    strip.text.y = element_text(size=10,face="bold",angle=270, margin=margin(l=5)),
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12, margin=margin(t=5)),
    axis.text.y        = element_text(size = 10, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 8, margin=margin(t=3)),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.2, "lines"),
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(2,"lines"),
    plot.margin = margin(0,0,0,0),
    legend.position="bottom",
    legend.title = element_text(face="bold")
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) + labs(x = "Posterior predictions (Probability of observing a shape)",
           colour="Relationship direction",
           fill="Relationship direction")+
  scale_x_continuous(limits=c(0,NA),
                     labels = scales::label_number(accuracy = 0.01)
  )


save_supplementary_plot("fig-pred-bas-pa-shp", width = 8, height = 7.7, dpi = 300)

# ----------------------------------------------------------------------
# Shape taxon random effects: Podani abundance
# ----------------------------------------------------------------------
# Shows taxon-level deviations in multinomial response-shape probabilities.

podani_abundance_shape_hfp_taxonomic_random_effect_model<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/shape/model_base_hfp_species.rds"))
podani_abundance_shape_hfp_functional_random_effect_model<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/shape/model_base_hfp_traits.rds"))

podani_abundance_shape_habitat_heterogeneity_taxonomic_random_effect_model<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/shape/model_base_het_species.rds"))
podani_abundance_shape_habitat_heterogeneity_functional_random_effect_model<- read_rds(here::here("S7_Model_outputs_figures_and_tables/model/Podani/Abundance/shape/model_base_het_traits.rds"))

# Prepare and summarize data
shape_hfp_species_re_pod_abun<-
podani_abundance_shape_hfp_taxonomic_random_effect_model |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Human Footprint")

shape_hfp_traits_re_pod_abun<-
podani_abundance_shape_hfp_functional_random_effect_model |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Human Footprint")

shape_het_species_re_pod_abun<-
podani_abundance_shape_habitat_heterogeneity_taxonomic_random_effect_model |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Habitat Heterogeneity")

shape_het_traits_re_pod_abun<-
podani_abundance_shape_habitat_heterogeneity_functional_random_effect_model |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
    mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Habitat Heterogeneity")

# Plot
podani_abundance_shape_hfp_taxonomic_random_effect_plot <- 
podani_abundance_shape_hfp_taxonomic_random_effect_model |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Human Footprint") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_hfp_species_re_pod_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

podani_abundance_shape_habitat_heterogeneity_taxonomic_random_effect_plot <- 
podani_abundance_shape_habitat_heterogeneity_taxonomic_random_effect_model |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Habitat Heterogeneity") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_het_species_re_pod_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

podani_abundance_shape_hfp_functional_random_effect_plot <- 
podani_abundance_shape_hfp_functional_random_effect_model |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Human Footprint") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_hfp_traits_re_pod_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

podani_abundance_shape_habitat_heterogeneity_functional_random_effect_plot <- 
podani_abundance_shape_habitat_heterogeneity_functional_random_effect_model |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
    mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Habitat Heterogeneity") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_het_traits_re_pod_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

podani_abundance_shape_hfp_taxonomic_random_effect_plot / podani_abundance_shape_habitat_heterogeneity_taxonomic_random_effect_plot / podani_abundance_shape_hfp_functional_random_effect_plot / podani_abundance_shape_habitat_heterogeneity_functional_random_effect_plot

save_supplementary_plot("fig-pod-abun-rf-shp", width = 16, height = 12, dpi = 300)

# ----------------------------------------------------------------------
# Shape taxon random effects: Podani presence-absence
# ----------------------------------------------------------------------
# Shows taxon-level deviations in multinomial response-shape probabilities.

shape_hfp_species_re_pod_pa<-
  shape_hfp_species_pod_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Human Footprint")

shape_hfp_traits_re_pod_pa<-
  shape_hfp_traits_pod_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Human Footprint")

shape_het_species_re_pod_pa<-
  shape_het_species_pod_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Habitat Heterogeneity")

shape_het_traits_re_pod_pa<-
  shape_het_traits_pod_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Habitat Heterogeneity")

# Plot
podani_presence_absence_shape_hfp_taxonomic_random_effect_plot <- 
  shape_hfp_species_pod_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Human Footprint") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_hfp_species_re_pod_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

podani_presence_absence_shape_habitat_heterogeneity_taxonomic_random_effect_plot <- 
  shape_het_species_pod_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Habitat Heterogeneity") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_het_species_re_pod_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

podani_presence_absence_shape_hfp_functional_random_effect_plot <- 
  shape_hfp_traits_pod_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Human Footprint") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_hfp_traits_re_pod_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +

  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

podani_presence_absence_shape_habitat_heterogeneity_functional_random_effect_plot <- 
  shape_het_traits_pod_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Habitat Heterogeneity") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_het_traits_re_pod_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +

  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

podani_presence_absence_shape_hfp_taxonomic_random_effect_plot/podani_presence_absence_shape_habitat_heterogeneity_taxonomic_random_effect_plot/podani_presence_absence_shape_hfp_functional_random_effect_plot/podani_presence_absence_shape_habitat_heterogeneity_functional_random_effect_plot

save_supplementary_plot("fig-pod-pa-rf-shp", width = 16, height = 12, dpi = 300)

# ----------------------------------------------------------------------
# Shape taxon random effects: Baselga abundance
# ----------------------------------------------------------------------
# Shows taxon-level deviations in multinomial response-shape probabilities.

#Prepare and summarize data

shape_hfp_species_re_bas_abun<-
  shape_hfp_species_bas_abun |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Human Footprint")

shape_hfp_traits_re_bas_abun<-
  shape_hfp_traits_bas_abun |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Human Footprint")

shape_het_species_re_bas_abun<-
  shape_het_species_bas_abun |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Habitat Heterogeneity")

shape_het_traits_re_bas_abun<-
  shape_het_traits_bas_abun |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Habitat Heterogeneity")

# Plot
baselga_abundance_shape_hfp_taxonomic_random_effect_plot <- 
  shape_hfp_species_bas_abun |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Human Footprint") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_hfp_species_re_bas_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_abundance_shape_habitat_heterogeneity_taxonomic_random_effect_plot <- 
  shape_het_species_bas_abun |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Habitat Heterogeneity") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_het_species_re_bas_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_abundance_shape_hfp_functional_random_effect_plot <- 
  shape_hfp_traits_bas_abun |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Human Footprint") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_hfp_traits_re_bas_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_abundance_shape_habitat_heterogeneity_functional_random_effect_plot <- 
  shape_het_traits_bas_abun |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Habitat Heterogeneity") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_het_traits_re_bas_abun,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_abundance_shape_hfp_taxonomic_random_effect_plot/baselga_abundance_shape_habitat_heterogeneity_taxonomic_random_effect_plot/baselga_abundance_shape_hfp_functional_random_effect_plot/baselga_abundance_shape_habitat_heterogeneity_functional_random_effect_plot

save_supplementary_plot("fig-bas-abun-rf-shp", width = 16, height = 12, dpi = 300)

# ----------------------------------------------------------------------
# Shape taxon random effects: Baselga presence-absence
# ----------------------------------------------------------------------
# Shows taxon-level deviations in multinomial response-shape probabilities.

shape_hfp_species_re_bas_pa<-
  shape_hfp_species_bas_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Human Footprint")

shape_hfp_traits_re_bas_pa<-
  shape_hfp_traits_bas_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Human Footprint")

shape_het_species_re_bas_pa<-
  shape_het_species_bas_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Habitat Heterogeneity")

shape_het_traits_re_bas_pa<-
  shape_het_traits_bas_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  group_by(taxa_coarse,predictor) |>
  median_qi(value, .width = 0.95) |>
  mutate(label = glue::glue("{round(value, 2)} [{round(.lower, 2)}, {round(.upper, 2)}]")) |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Habitat Heterogeneity")

# Plot
baselga_presence_absence_shape_hfp_taxonomic_random_effect_plot <- 
  shape_hfp_species_bas_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Human Footprint") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_hfp_species_re_bas_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
#  coord_cartesian(xlim = c(-1.5, 3), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_presence_absence_shape_habitat_heterogeneity_taxonomic_random_effect_plot <- 
  shape_het_species_bas_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Taxonomic turnover", variable = "Habitat Heterogeneity") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_het_species_re_bas_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
#  coord_cartesian(xlim = c(-1.5, 3), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_presence_absence_shape_hfp_functional_random_effect_plot <- 
  shape_hfp_traits_bas_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Human Footprint") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_hfp_traits_re_bas_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
#  coord_cartesian(xlim = c(-1.5, 3), clip = "on") +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  ) +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_presence_absence_shape_habitat_heterogeneity_functional_random_effect_plot <- 
  shape_het_traits_bas_pa |>
  spread_draws(
    r_taxa_coarse__muexponential[taxa_coarse, Intercept],
    r_taxa_coarse__musaturating[taxa_coarse, Intercept],
    r_taxa_coarse__murevlog[taxa_coarse, Intercept],
  ) |> 
  rename(Exponential = r_taxa_coarse__muexponential,
         Saturating = r_taxa_coarse__musaturating,
         Reverse_logistic = r_taxa_coarse__murevlog) |> 
  pivot_longer(cols = c("Exponential","Saturating","Reverse_logistic"), names_to = "predictor",values_to = "value") |> 
  mutate(taxa_coarse = stringr::str_to_title(taxa_coarse)) |>
  mutate(taxa_coarse = factor(taxa_coarse, levels=c("Microorganism","Plant","Invertebrate","Vertebrate"))) |> 
  mutate(facet = "Functional turnover", variable = "Habitat Heterogeneity") |> 
  ggplot(aes(x = value, y = fct_rev(taxa_coarse))) +
  stat_halfeye(.width = c(.8, .89, .95), fill = "gray70", slab_color = NA) +
  geom_vline(xintercept=0,linetype=3)+
  geom_text(data = shape_het_traits_re_bas_pa,
            aes(label = label, x = .upper + .05),
            hjust = 0, vjust=-1, size = 3.5) +
  facet_nested(variable~facet+predictor)+
  labs(x = "Posterior random-effect deviation", y = NULL) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", color = NA),
    strip.background = ggplot2::element_rect(fill = NA, color = NA),
    strip.text = ggplot2::element_text(face = "bold",size=12,margin = margin(b=5)),
    strip.text.y = ggplot2::element_text(face = "bold",size=12,margin = margin(l=5), angle=270),
    axis.title.x = ggtext::element_markdown(family = "sans",face = "bold",hjust = 0.5,margin = margin(t = 5)),
    axis.title.y = ggtext::element_markdown(family = "sans",face = "bold",angle = 90,margin = margin(r = 4)),
    axis.text.x = element_markdown(family = "sans",color = "grey30",margin = margin(t = 5)),
    axis.text.y = element_markdown(family = "sans",color = "grey30"),
    panel.spacing.x = unit(0.2, "lines"),
    panel.spacing.y = unit(0.2, "lines"),
    axis.line.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.x = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.x = unit(0.4, "lines"),
    axis.line.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.y = element_line(color = "grey50", linewidth = 0.1),
    axis.ticks.length.y = unit(0.4, "lines"),
    plot.margin =  margin(3, 3, 3, 3),
    plot.tag = element_text(face="bold",size=14),
    legend.position = "none",
  )  +   guides(
    x = guide_axis(cap = TRUE),
    y = guide_axis(cap = TRUE)
  )

baselga_presence_absence_shape_hfp_taxonomic_random_effect_plot/baselga_presence_absence_shape_habitat_heterogeneity_taxonomic_random_effect_plot/baselga_presence_absence_shape_hfp_functional_random_effect_plot/baselga_presence_absence_shape_habitat_heterogeneity_functional_random_effect_plot

save_supplementary_plot("fig-bas-pa-rf-shp", width = 16, height = 12, dpi = 300)

# ----------------------------------------------------------------------
# Shape model coefficients: Podani presence-absence
# ----------------------------------------------------------------------
# Shows multinomial model coefficients for shape classes relative to the absent-shape baseline.

posterior_plot_data_HFP_pod_pa <- generate_figure_data(shape_hfp_species_pod_pa,shape_hfp_traits_pod_pa, type="shape",draw_min=-5,draw_max=5) |> 
  mutate(response = "Human Footprint")  

posterior_plot_data_HH_pod_pa <- generate_figure_data(shape_het_species_pod_pa,shape_het_traits_pod_pa, type="shape",draw_min=-5,draw_max=5) |> 
  mutate(response = "Habitat Heterogeneity") 

posterior_plot_data_pod_pa<- bind_rows(posterior_plot_data_HFP_pod_pa,posterior_plot_data_HH_pod_pa) |> 
  mutate(response = factor(response,levels=c("Human Footprint","Habitat Heterogeneity"))) |> 
  mutate(shape = str_to_sentence(shape))

# 1. Tag each row as either a draw or a text annotation
podani_presence_absence_shape_coefficient_draws <- posterior_plot_data_pod_pa |>
  mutate(layer = " ")

podani_presence_absence_shape_coefficient_labels <- posterior_plot_data_pod_pa |>
  distinct(shape,parameter, facet, response, text, draw_min, draw_max) |>
  # position text slightly beyond the max draw
  mutate(posterior = draw_max * 1.05,
         layer     = "  ")

podani_presence_absence_shape_coefficient_plot_data <- bind_rows(podani_presence_absence_shape_coefficient_draws, podani_presence_absence_shape_coefficient_labels) |>
  mutate(layer = factor(layer, levels = c(" ", "  "))) 

  ggplot(podani_presence_absence_shape_coefficient_plot_data) +
  facet_nested(
    facet+response~shape+layer,
    scales      = "free_x",
    space       = "free_x",
  )+
  stat_pointinterval(
    data    = ~ .x |>  filter(layer == " "),
    aes(x = posterior, y = parameter, colour = significant),
    .width = c(.8, .89, .95)
  ) +
  # text labels
  geom_text(
    data    =~ .x |> filter(layer == "  "),
    aes(x = posterior, y = parameter, label = text),
    hjust   = 0,
    size    = convert_size(5)
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  # nested facets: rows = Posterior/Text, cols = your facet (Species vs Trait)
  # per‐strip x scales
  facetted_pos_scales(
    x = list(
      # for the Posterior strip
      layer == " " ~ scale_x_continuous(
        name   = "Posterior draws",
        expand = expansion(mult = 0.02)
      ),
      # for the Text strip
      layer == "  " ~ scale_x_continuous(
        limits = c(5.2,7),
        breaks=NULL,
        name   = NULL,
        expand = expansion(mult = c(0, 0.02))
      )
    )
  ) +
  scale_colour_manual(values = c("gray60", "black")) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.y = element_text(face="bold",angle=270,size=12),
    strip.text.x = element_text(face="bold",size=12),,
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12),
    axis.text.y        = ggtext::element_markdown(size = 10, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 12),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.1, "lines"),
    legend.position    = "none",
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(0,"lines"),
    plot.margin = margin(2,2,2,2, unit="mm"),
    plot.title= element_text(face="bold",size=12)
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) 

save_supplementary_plot("fig-posterior-draws-pod-pa-shp", width = 15, height = 15, dpi = 300)

# ----------------------------------------------------------------------
# Shape model coefficients: Baselga abundance
# ----------------------------------------------------------------------
# Shows multinomial model coefficients for shape classes relative to the absent-shape baseline.
posterior_plot_data_HFP_bas_abun <- generate_figure_data(shape_hfp_species_bas_abun,shape_hfp_traits_bas_abun, type="shape",draw_min=-5,draw_max=5) |> 
  mutate(response = "Human Footprint")  

posterior_plot_data_HH_bas_abun <- generate_figure_data(shape_het_species_bas_abun,shape_het_traits_bas_abun, type="shape",draw_min=-5,draw_max=5) |> 
  mutate(response = "Habitat Heterogeneity") 

posterior_plot_data_bas_abun<- bind_rows(posterior_plot_data_HFP_bas_abun,posterior_plot_data_HH_bas_abun) |> 
  mutate(response = factor(response,levels=c("Human Footprint","Habitat Heterogeneity"))) |> 
  mutate(shape = str_to_sentence(shape))

# 1. Tag each row as either a draw or a text annotation
baselga_abundance_shape_coefficient_draws <- posterior_plot_data_bas_abun |>
  mutate(layer = " ")

baselga_abundance_shape_coefficient_labels <- posterior_plot_data_bas_abun |>
  distinct(shape,parameter, facet, response, text, draw_min, draw_max) |>
  # position text slightly beyond the max draw
  mutate(posterior = draw_max * 1.05,
         layer     = "  ")

baselga_abundance_shape_coefficient_plot_data <- bind_rows(baselga_abundance_shape_coefficient_draws, baselga_abundance_shape_coefficient_labels) |>
  mutate(layer = factor(layer, levels = c(" ", "  "))) 


  ggplot(baselga_abundance_shape_coefficient_plot_data) +
  facet_nested(
    facet+response~shape+layer,
    scales      = "free_x",
    space       = "free_x",
  )+
  stat_pointinterval(
    data    = ~ .x |>  filter(layer == " "),
    aes(x = posterior, y = parameter, colour = significant),
    .width = c(.8, .89, .95)
  ) +
  # text labels
  geom_text(
    data    =~ .x |> filter(layer == "  "),
    aes(x = posterior, y = parameter, label = text),
    hjust   = 0,
    size    = convert_size(5)
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  # nested facets: rows = Posterior/Text, cols = your facet (Species vs Trait)
  # per‐strip x scales
  facetted_pos_scales(
    x = list(
      # for the Posterior strip
      layer == " " ~ scale_x_continuous(
        name   = "Posterior draws",
        expand = expansion(mult = 0.02)
      ),
      # for the Text strip
      layer == "  " ~ scale_x_continuous(
        limits = c(5.2,7),
        breaks=NULL,
        name   = NULL,
        expand = expansion(mult = c(0, 0.02))
      )
    )
  ) +
  scale_colour_manual(values = c("gray60", "black")) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.y = element_text(face="bold",angle=270,size=12),
    strip.text.x = element_text(face="bold",size=12),,
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12),
    axis.text.y        = ggtext::element_markdown(size = 10, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 12),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.1, "lines"),
    legend.position    = "none",
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(0,"lines"),
    plot.margin = margin(2,2,2,2, unit="mm"),
    plot.title= element_text(face="bold",size=12)
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) 

save_supplementary_plot("fig-posterior-draws-bas-abun-shp", width = 15, height = 15, dpi = 300)

# ----------------------------------------------------------------------
# Shape model coefficients: Baselga presence-absence
# ----------------------------------------------------------------------
# Shows multinomial model coefficients for shape classes relative to the absent-shape baseline.


posterior_plot_data_HFP_bas_pa <- generate_figure_data(shape_hfp_species_bas_pa,shape_hfp_traits_bas_pa, type="shape",draw_min=-5,draw_max=5) |> 
  mutate(response = "Human Footprint")  

posterior_plot_data_HH_bas_pa <- generate_figure_data(shape_het_species_bas_pa,shape_het_traits_bas_pa, type="shape",draw_min=-5,draw_max=5) |> 
  mutate(response = "Habitat Heterogeneity") 

posterior_plot_data_bas_pa<- bind_rows(posterior_plot_data_HFP_bas_pa,posterior_plot_data_HH_bas_pa) |> 
  mutate(response = factor(response,levels=c("Human Footprint","Habitat Heterogeneity"))) |> 
  mutate(shape = str_to_sentence(shape))

# 1. Tag each row as either a draw or a text annotation
baselga_presence_absence_shape_coefficient_draws <- posterior_plot_data_bas_pa |>
  mutate(layer = " ")

baselga_presence_absence_shape_coefficient_labels <- posterior_plot_data_bas_pa |>
  distinct(shape,parameter, facet, response, text, draw_min, draw_max) |>
  # position text slightly beyond the max draw
  mutate(posterior = draw_max * 1.05,
         layer     = "  ")

baselga_presence_absence_shape_coefficient_plot_data <- bind_rows(baselga_presence_absence_shape_coefficient_draws, baselga_presence_absence_shape_coefficient_labels) |>
  mutate(layer = factor(layer, levels = c(" ", "  "))) 

  ggplot(baselga_presence_absence_shape_coefficient_plot_data) +
  facet_nested(
    facet+response~shape+layer,
    scales      = "free_x"
  )+
  stat_pointinterval(
    data    = ~ .x |>  filter(layer == " "),
    aes(x = posterior, y = parameter, colour = significant),
    .width = c(.8, .89, .95)
  ) +
  # text labels
  geom_text(
    data    =~ .x |> filter(layer == "  "),
    aes(x = posterior, y = parameter, label = text),
    hjust   = 0,
    size    = convert_size(8)
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  # nested facets: rows = Posterior/Text, cols = your facet (Species vs Trait)
  # per‐strip x scales
  facetted_pos_scales(
    x = list(
      # for the Posterior strip
      layer == " " ~ scale_x_continuous(
        name   = "Posterior draws"
      ),
      # for the Text strip
      layer == "  " ~ scale_x_continuous(
        limits = c(5.2,7),
        breaks=NULL,
        name   = NULL,
        expand = expansion(mult = c(0, 0.02))
      )
    )
  ) +
  scale_colour_manual(values = c("gray60", "black")) +
  theme_supplementary_void(base_family = "sans", base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    plot.background    = element_blank(),
    panel.background =  element_blank(),
    strip.text.y = element_text(face="bold",angle=270,size=12),
    strip.text.x = element_text(face="bold",size=12),,
    axis.title.x       = ggtext::element_markdown(face = "bold", size = 12),
    axis.text.y        = ggtext::element_markdown(size = 10, hjust = 1),
    axis.text.x        = ggtext::element_markdown(size = 12),
    axis.title.y       = element_blank(),
    axis.line.x        = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.x       = element_line(color = "grey20", linewidth = 0.1),
    axis.ticks.length  = unit(0.1, "lines"),
    legend.position    = "none",
    plot.tag           = element_text(face = "bold", size = 14),
    panel.spacing.x = unit(0,"lines"),
    plot.margin = margin(2,2,2,2, unit="mm"),
    plot.title= element_text(face="bold",size=12)
  ) +
  guides(
    x = guide_axis(cap = TRUE)
  ) 


save_supplementary_plot("fig-posterior-draws-bas-pa-shp", width = 15, height = 15, dpi = 300)

# ----------------------------------------------------------------------
# Framework sensitivity: beta-diversity estimates
# ----------------------------------------------------------------------
# Compares abundance- and presence-absence-based turnover estimates across frameworks.
# ---- fig-corr-dist ----

beta_framework_wide |> 
  select(cor,facet,feature) |> 
  drop_na(cor) |> #16 datasets did not produce beta diversity values in all frameworks and features
    mutate(facet = factor(facet, levels=c("Taxonomic turnover","Functional turnover"))) |> 
      mutate(feature = factor(feature, levels=c("Presence-absence","Abundance"))) |> 
  ggplot(aes(x = cor)) +
  geom_histogram() +
  facet_grid(facet ~ feature, scales="free") +
  geom_text(
    data = beta_correlation_summary,
    mapping = aes(x = -Inf, y = Inf, label = label),
    hjust = -0.1, vjust = 1.1,
    size=convert_size(10)
  )+
  theme_supplementary()+
  labs(x="Pearson correlation", y = "Number of datasets")+
  xlim(0,NA)

save_supplementary_plot("fig-corr-dist", width = 8, height = 6, dpi = 600)

# ----------------------------------------------------------------------
# Framework sensitivity: turnover-direction estimates
# ----------------------------------------------------------------------
# Compares directional-support estimates between Podani and Baselga frameworks.

# Recode levels for clearer facet labels
r2_wide <- r2_comparison |> 
  select(dataset, facet, feature, framework, harrel_davis) |> 
  pivot_wider(names_from = framework, values_from = harrel_davis) |> 
  drop_na(Baselga, Podani) |> 
  mutate(
    feature = recode(feature, pa = "Presence-absence", abun = "Abundance"),
    facet = recode(facet, Taxonomic = "Taxonomic turnover", Functional = "Functional turnover")
  ) |> 
        mutate(facet = factor(facet, levels=c("Taxonomic turnover","Functional turnover"))) |> 
      mutate(feature = factor(feature, levels=c("Presence-absence","Abundance")))

                                                                  
direction_framework_correlation_labels <- r2_wide |> 
  group_by(facet, feature) |> 
  summarise(
    cor_test = list(cor.test(Baselga, Podani, method = "pearson")),
    .groups = "drop"
  ) |> 
  mutate(
    r = map_dbl(cor_test, ~ .x$estimate),
    lwr = map_dbl(cor_test, ~ .x$conf.int[1]),
    upr = map_dbl(cor_test, ~ .x$conf.int[2]),
    label = paste0(
      "r = ", round(r, 2),
      "\n95% CI [", round(lwr, 2), ", ", round(upr, 2), "]"
    )
  )

# Plot
ggplot(r2_wide, aes(x = Baselga, y = Podani)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  geom_text(
    data = direction_framework_correlation_labels,
    aes(x = -50, y = 1, label = label),  # adjust position as needed
    inherit.aes = FALSE,
    size = 3,
    fontface = "bold",
    hjust=0
  ) +
  labs(
    x = "standardised difference in model fit (<b>&Delta;R<sup>2</sup><sub>std</sub></b>)<br>Baselga",
    y = "Podani<br>standardised difference in model fit (<b>&Delta;R<sup>2</sup><sub>std</sub></b>)"
  ) +
  facet_grid(facet ~ feature) +
  theme_supplementary(base_size = 12, base_family = "sans") +
  theme(
    axis.title.x = ggtext::element_markdown(),
    axis.title.y = ggtext::element_markdown(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
  )

save_supplementary_plot("fig-quantile-corr", width = 7, height = 5, dpi = 600)

# ----------------------------------------------------------------------
# Trait-space quality
# ----------------------------------------------------------------------
# Summarises functional trait-space reconstruction quality across datasets.

trait_space_quality_data <- readxl::read_excel("S6_Synthesis_model/data/synthesis_data.xlsx")

trait_space_quality_data |> 
   distinct(dataset,.keep_all=TRUE) |> 
  ggplot(aes(x=hyper_quality)) + 
  geom_histogram(fill="gray",alpha=.3, linewidth=.3, colour="black")+
  theme_supplementary()+
  labs(y= "Number of datasets", x = "Hypervolume quality (Mean Absolute Deviation)")


save_supplementary_plot("fig-fun-qual", width = 16, height = 12, dpi = 300)
