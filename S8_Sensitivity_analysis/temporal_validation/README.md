# Temporal validation

## Purpose

This pipeline tests whether patterns found along spatial human-pressure
gradients are recoverable from BioTIME bird assemblages sampled repeatedly at
the same sites. Each BioTIME study is analysed as an independent replicate.
The final step measures agreement in turnover direction, predictor importance,
and response shape across studies and validation designs.

All commands below must be run from the HIATE repository root
(`Analysis/HIATE`). Scripts use repository-relative paths and do not require
`setwd()` or the nested R project file.

## Folder structure

```text
temporal_validation/
├── README.md
├── scripts/                 # numbered scripts; run 01–07 in order
├── functions/               # shared BBGDM helper functions
├── hpc/                     # Puhti SLURM job and package installer
├── data/
│   ├── intermediate/        # per-study community/environment data and checkpoints
│   └── metadata/            # pipeline logs and audit tables
└── outputs/
    ├── models/              # fitted BBGDM objects and per-study summaries
    ├── tables/              # cross-study coherence tables
    └── figures/             # final supplementary figures
```

## External inputs

Place these inputs under `S8_Sensitivity_analysis/environmental_predictors/`
before starting. They are source data, not products of this pipeline.

| Input | Expected location | Source |
|---|---|---|
| BioTIME v2 assemblages | `biotime_v2_rawdata_2025.rds` | BioTIME portal |
| BioTIME v2 metadata | `biotime_v2_metadata_2025.csv` | BioTIME portal |
| Bird traits | `bird_traits.csv` | Trait source used in the manuscript |
| Human Footprint rasters | `16571064/` | Venter et al. data archive |
| ESA CCI land-cover rasters | `esacci_landcover/` | ESA CCI Land Cover |
| TerraClimate rasters | `terraclimate_data/{ppt,tmax,tmin}/` | TerraClimate |

The Figshare deposit should retain the supplied input files or clearly state
download instructions and version identifiers when redistribution is not
permitted.

## Execution order

| Step | Command | Main product |
|---|---|---|
| 1 | `Rscript S8_Sensitivity_analysis/temporal_validation/scripts/01_select_studies.R` | Per-study community and coordinate tables |
| 2 | `Rscript S8_Sensitivity_analysis/temporal_validation/scripts/02_extract_predictors.R` | Environmental predictors appended by site and year |
| 3 | `Rscript S8_Sensitivity_analysis/temporal_validation/scripts/03_grid_sites.R` | Communities standardized to a 1/24-degree grid |
| 4 | `Rscript S8_Sensitivity_analysis/temporal_validation/scripts/04_rarefy.R` | Rarefied communities and `data/metadata/rarefy_log.csv` |
| 5 | `Rscript S8_Sensitivity_analysis/temporal_validation/scripts/05_run_bbgdm.R` | Per-study models in `outputs/models/` |
| 6 | `Rscript S8_Sensitivity_analysis/temporal_validation/scripts/06_coherence.R` | Coherence summaries in `outputs/tables/` |
| 7 | `Rscript S8_Sensitivity_analysis/temporal_validation/scripts/07_supplementary_figures.R` | Five PDFs in `outputs/figures/` |

Steps 3 and 4 overwrite the per-study intermediate community and environment
tables created in Step 1. To reproduce from the beginning, rerun Step 1 and
then proceed in order. Step 2 uses resumable year-level checkpoints under
`data/intermediate/predictors_by_year/`; Step 5 uses resumable fitted-model
objects under `outputs/models/<STUDY_ID>/`.

## Step 5 on Puhti

Step 5 is computationally intensive. Edit the CSC account and scratch location
in `hpc/05_bbgdm_array.sh`, copy the repository with the same directory layout
to Puhti, and submit from the HPC directory:

```bash
cd "$PROJ_ROOT/S8_Sensitivity_analysis/temporal_validation/hpc"
mkdir -p logs
sbatch 05_bbgdm_array.sh
```

The array job exports `PROJ_ROOT`, `DATA_DIR`, and `MODEL_DIR` to the R script.
Local execution runs all studies sequentially; passing a study ID runs only
that study, for example:

```bash
Rscript S8_Sensitivity_analysis/temporal_validation/scripts/05_run_bbgdm.R 217
```

## Reproducibility notes

- The rarefaction seed is fixed at 42 and uses 999 resamples.
- BBGDM uses 999 Bayesian bootstrap replicates.
- Study 676 lacks complete outputs for all three validation models and is
  excluded explicitly in the supplementary-figure script.
- Existing model objects allow referees to reproduce summary tables and figures
  without refitting the computationally expensive BBGDM models.
- Software versions should be recorded from the environment used for the final
  deposit (for example with `sessionInfo()`).

## Expected final products

`outputs/tables/` contains seven CSV summaries. `outputs/figures/` contains five
supplementary PDFs describing study coverage, environmental gradients,
directional coherence, predictor-rank coherence, and response-shape coherence.
