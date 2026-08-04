###############################################################################
# SCRIPT NAME: supplementary_figure_helpers.R
#
# DESCRIPTION:
#   Defines shared utilities used by `generate_supplementary_figures.R`.
#   These helpers handle project-root detection, package loading, common ggplot
#   themes, output-file saving, and small plotting summaries used across
#   multiple supplementary figures.
#
# INPUTS:
#   - No data files are read directly by this helper file.
#
# OUTPUTS:
#   - Functions and theme objects used by the supplementary figure script.
#
# NOTES:
#   - The helper file is intentionally kept separate from the main figure
#     script so that the figure script can follow the order and logic of the
#     Supplementary Information.
#   - `save_supplementary_plot()` expects the main script to define
#     `figure_file_names`, a named vector mapping figure labels to output
#     filenames.
#
# AUTHOR: Caio Graco-Roza
# LAST UPDATED: 2026-06-18
###############################################################################

find_project_root <- function(start_dir) {
  current <- normalizePath(start_dir, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(current, "HIATE.Rproj")) || dir.exists(file.path(current, ".git"))) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      stop("Could not find the HIATE project root from: ", start_dir, call. = FALSE)
    }
    current <- parent
  }
}

get_current_script_dir <- function() {
  script_file <- tryCatch(normalizePath(sys.frame(1)$ofile, mustWork = TRUE), error = function(e) NA_character_)
  if (is.na(script_file)) getwd() else dirname(script_file)
}

initialise_supplementary_figure_environment <- function(script_dir = get_current_script_dir()) {
  project_root <- find_project_root(script_dir)
  setwd(project_root)

  figure_output_dir <<- file.path(
    project_root,
    "S7_Model_outputs_figures_and_tables",
    "supplementary_figures"
  )
  dir.create(figure_output_dir, recursive = TRUE, showWarnings = FALSE)

  invisible(project_root)
}

load_supplementary_figure_packages <- function() {
  # Packages used across multiple supplementary figures. Model fitting is not
  # performed here, but brms/posterior/tidybayes are needed to read and
  # summarise fitted model objects.
  library(tidyverse)
  library(knitr)
  library(kableExtra)
  library(gt)
  library(here)
  library(patchwork)
  library(marginaleffects)
  library(ggdist)
  library(ggtext)
  library(tidybayes)
  library(brms)
  library(posterior)
  library(ggh4x)
  library(ggstats)
}

theme_supplementary <- function(base_size = 12, base_family = "sans") {
  # Common theme for figures with axes and grid lines.
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "grey88", linewidth = 0.25),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      strip.background = ggplot2::element_rect(fill = NA, color = NA),
      strip.text = ggplot2::element_text(face = "bold"),
      axis.title = ggplot2::element_text(face = "bold"),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.key = ggplot2::element_rect(fill = "white", color = NA)
    )
}

theme_supplementary_void <- function(base_size = 12, base_family = "sans") {
  # Common theme for forest plots and probability plots where panel grids would
  # distract from interval estimates.
  ggplot2::theme_void(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      strip.background = ggplot2::element_rect(fill = NA, color = NA),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.key = ggplot2::element_rect(fill = "white", color = NA)
    )
}

save_supplementary_plot <- function(label, width = 7, height = 5, dpi = 600, plot = ggplot2::last_plot()) {
  # Save the most recently created plot using the descriptive filename
  # registered in `figure_file_names`.
  filename <- unname(figure_file_names[[label]])
  if (is.null(filename) || is.na(filename)) {
    stop("No descriptive filename registered for figure label: ", label, call. = FALSE)
  }

  output_file <- file.path(figure_output_dir, filename)
  ggplot2::ggsave(
    filename = output_file,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    device = grDevices::cairo_pdf
  )
  message("Saved ", output_file)
  invisible(output_file)
}

make_direction_quadrant_counts <- function(data, x_limits = c(-7, NA), y_limits = c(-10, 7)) {
  # Count datasets in each quadrant of the taxonomic-vs-functional direction
  # plot and place labels near the corners of the plotting area.
  x_min <- x_limits[[1]]
  x_max <- if (is.na(x_limits[[2]])) max(c(data$Traits, 2.5), na.rm = TRUE) else x_limits[[2]]
  y_min <- y_limits[[1]]
  y_max <- y_limits[[2]]

  x_pad <- 0.12 * (x_max - x_min)
  y_pad <- 0.14 * (y_max - y_min)

  data |>
    dplyr::filter(!is.na(Traits), !is.na(Species)) |>
    dplyr::mutate(
      quadrant = dplyr::case_when(
        Traits < 0 & Species >= 0 ~ "functional_increasing_taxonomic_decreasing",
        Traits >= 0 & Species >= 0 ~ "functional_decreasing_taxonomic_decreasing",
        Traits < 0 & Species < 0 ~ "functional_increasing_taxonomic_increasing",
        Traits >= 0 & Species < 0 ~ "functional_decreasing_taxonomic_increasing"
      )
    ) |>
    dplyr::count(quadrant, name = "n") |>
    tidyr::complete(
      quadrant = c(
        "functional_increasing_taxonomic_decreasing",
        "functional_decreasing_taxonomic_decreasing",
        "functional_increasing_taxonomic_increasing",
        "functional_decreasing_taxonomic_increasing"
      ),
      fill = list(n = 0)
    ) |>
    dplyr::mutate(
      Traits = dplyr::case_when(
        stringr::str_detect(quadrant, "functional_increasing") ~ x_min + x_pad,
        TRUE ~ x_max - x_pad
      ),
      Species = dplyr::case_when(
        stringr::str_detect(quadrant, "taxonomic_decreasing") ~ y_max - y_pad,
        TRUE ~ y_min + y_pad
      ),
      label = paste0("n = ", n)
    )
}
