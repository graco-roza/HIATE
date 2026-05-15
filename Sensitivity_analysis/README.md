# Sensitivity Analysis – Temporal Replication with BioTime Birds

This folder contains a self-contained pipeline that replicates the core
HIATE analysis (S1–S4) using **temporal** bird community data from BioTime,
paired with functional traits from AVONET. It was designed to address the
reviewer comment asking whether the decoupling of taxonomic and functional
turnover along human-pressure gradients can also be detected in temporal data.

## Rationale

The main analysis tests whether *spatial* gradients in human pressure
(HFP) explain spatial beta diversity across diverse taxonomic groups and
biomes. The sensitivity analysis asks the same question from a temporal
angle: do bird communities monitored at the **same sites over time** show
greater turnover — and decoupling of taxonomic vs. functional turnover —
in areas with higher human pressure?

## Temporal design

Each unique **(plot × year)** combination in a BioTime bird study is treated
as a "site". Pairwise beta diversity between all site-years is computed, and
BBGDM then partitions how much of that variation is explained by:

| Predictor | Source |
|-----------|--------|
| Human Footprint (HFP) | Venter et al. 2016 |
| YEAR (temporal distance) | BioTime assemblage table |
| Geographic distance | BioTime plot coordinates |
| Climate (Temp, Prec) | WorldClim v2 |
| Land cover (MODIS) | MCD12Q1 |

If HFP explains temporal beta diversity after controlling for time and
geography, the result directly parallels the main spatial finding.

## Pipeline steps

```
SA1_get_data/            ← Download & format BioTime + AVONET  (mirrors S1)
SA2_beta_diversity/      ← Taxonomic & functional beta diversity (mirrors S2)
SA3_best_predictors/     ← Best predictor selection via GDM R²  (mirrors S3)
SA4_BBGDM/               ← Bayesian Bootstrap GDM               (mirrors S4)
```

## Data requirements (download manually before running SA1)

| File | Where to get it | Save as |
|------|-----------------|---------|
| BioTime assemblage table | <https://biotime.st-andrews.ac.uk/> | `SA1_get_data/raw/BioTIME_assemblages.csv` |
| BioTime metadata | same portal | `SA1_get_data/raw/BioTIME_metadata.csv` |
| AVONET Table S1 | Tobias et al. 2022, *Functional Ecology* | `SA1_get_data/raw/AVONET1_BirdLife.csv` |

BioTime citation: Dornelas M et al. (2018) *Science* 359:339–343.
AVONET citation: Tobias JA et al. (2022) *Functional Ecology* 36:1329–1344.

## How to run

```r
# Step 1 — download and format data
source("Sensitivity_analysis/SA1_get_data/Scripts/SA1_download_format.R")

# Step 2 — compute beta diversity
source("Sensitivity_analysis/SA2_beta_diversity/Scripts/SA2_beta_diversity.R")

# Step 3 — select best predictors
source("Sensitivity_analysis/SA3_best_predictors/Scripts/SA3_best_predictors.R")

# Step 4 — run BBGDM
source("Sensitivity_analysis/SA4_BBGDM/Scripts/SA4_BBGDM.R")
```

All scripts support SLURM array execution (see individual READMEs).

## Outputs compatible with S6 synthesis

SA4 outputs use the same RDS format as S4 (`list(Taxonomic, Functional)`),
so they can be loaded alongside main-analysis BBGDM results in
`S6_Synthesis_model/scripts/1-compile_synthesis_data.R` for a direct
comparison of spatial vs. temporal effect sizes.

## Dependencies

Inherits all R package requirements from the main pipeline plus:
- `stringdist` (optional; improves species name matching in SA1)

All spatial predictor functions (HFP, MODIS, climate) are sourced directly
from `S1_Preprocessing/Functions/auxiliary_functions.R`. Run from the
project root (`HIATES.Rproj`).
