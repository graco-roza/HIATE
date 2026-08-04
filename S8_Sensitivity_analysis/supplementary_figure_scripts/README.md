# Supplementary Figure Scripts

This folder generates the supplementary figure PDFs for the HIATE manuscript.

## Contents

- `generate_supplementary_figures.R`: main figure-generation script, ordered to match the Supplementary Information.
- `supplementary_figure_helpers.R`: shared setup, plotting themes, figure-saving utilities, and small plotting helpers.

## Inputs

- `S2_get_beta_diversity/betadiv_output/`: pairwise taxonomic and functional beta-diversity objects.
- `S6_Synthesis_model/data/synthesis_data.xlsx`: synthesis table used by framework, direction, magnitude, and shape figures.
- `S7_Model_outputs_figures_and_tables/model/`: fitted Bayesian model objects used for posterior prediction, coefficient, and random-effect figures.
- `S6_Synthesis_model/functions/`: helper functions for posterior summaries and plotting.

## Outputs

- `S7_Model_outputs_figures_and_tables/supplementary_figures/`: supplementary figure PDFs with descriptive filenames.

## Reproducibility notes

1. Run the upstream S2 and S6 workflows before generating supplementary figures.
2. Fit or restore the S7 model objects before running figures based on posterior predictions and random effects.
3. Run the script from the HIATE project root:

```bash
Rscript S8_Sensitivity_analysis/supplementary_figure_scripts/generate_supplementary_figures.R
```

4. For interactive checking, source the full script once, then rerun individual sections from their header through the corresponding `save_supplementary_plot()` call.
