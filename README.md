# Forest GPP Resilience Analysis across China

## Overview

This repository contains R workflows for analysing forest gross primary productivity (GPP) resilience across China and its relationships with plant functional-trait composition, neighbourhood-scale trait heterogeneity, climate, forest type, and stand development.

The repository is organized into data preparation, statistical analysis, figure generation, and supplementary analysis modules. Monthly GPP anomaly and AC1 raster products, source satellite products, and several precomputed model-summary tables are external inputs and are not bundled with the code.

All file paths are project-relative and are defined through `config.R`. Run scripts from the repository root directory.

## Repository structure

```text
GPP_Resilience_Code/
|
|-- config.R
|-- data/
|   `-- input/
|       `-- cross_product_hp_sem_summary.csv
|
|-- 01_data_preparation/
|   |-- 01_prepare_analysis_data.R
|   `-- 02_export_spatial_samples.R
|
|-- 02_analysis/
|   |-- 01_hierarchical_partitioning_PML.R
|   `-- 02_accumulated_local_effects.R
|
|-- 03_figures/
|   |-- 01_spatial_temporal_patterns.R
|   |-- 02_hp_and_gradient_figures.R
|   `-- 03_rf_shap_ale_figures.R
|
|-- 04_supplementary/
|   |-- 01_stl_window_sensitivity.R
|   |-- 02_product_and_sem_sensitivity.R
|   `-- 03_spatial_sampling_maps.R
|
|-- results/
|-- figures/
`-- cache/
```

Output directories are created automatically when `config.R` is loaded.

## Configuration and directory conventions

`config.R` defines the project directories:

- `data/input/`: external input data and tabular inputs.
- `data/derived/`: analysis-ready data objects, including `sem_data.rds`.
- `data/intermediate/`: intermediate raster products.
- `results/`: model objects, tables, and exported samples.
- `figures/`: generated manuscript and supplementary figures.
- `cache/`: reusable intermediate calculations.

No machine-specific drive letters, home directories, or user-specific paths are required. If the input data are stored elsewhere, update the directory definitions in `config.R` rather than editing paths throughout individual scripts.

## Main input data

### Prepared analysis data

The main analysis scripts expect:

```text
data/derived/sem_data.rds
```

This RDS object should contain the response variable `PML_GPP_RES`, plant functional traits, Rao's Q variables, climate predictors, stand age, fragmentation, PFT, and spatial coordinates (`x`, `y`).

The data-preparation workflow also uses:

```text
data/input/baseline_aligned_sem_data.rds
```

and the raster inputs described below. It writes the prepared analysis object to `data/derived/sem_data.rds`.

### Raster inputs for data preparation and figures

Place the raster inputs under `data/input/`, retaining the following directory names:

```text
data/input/
|-- modis_stability/
|   `-- modis_LAI_resilience/
|-- traits_1000m_10/
|   |-- PCA/
|   |-- 90layers/
|   `-- new/
|       |-- FD/
|       |-- FD_Leaf_Economics_Spectrum/
|       |-- FD_LOS/
|       |-- FD_NDWI/
|       |-- FD_Photo/
|       `-- FD_Structure/
|-- CHINA_forest_plant_time/
|-- China_Forest_Dataset_v1.0/
|   |-- PFT/
|   |-- Forest_Cover/
|   `-- 2_PFT_Annual_1981-2023/
|-- CHINA_P&N_forest_1000m/
|-- final_balanced_20/
|-- Resilience_global/
|   |-- LAI/
|   |-- GPP/
|   |-- GPP_LAI/
|   `-- SMrz/
|-- CAFA_Forest_Age/
|-- AI/
|-- PML_v22_GPP/
|   |-- GPP_1000m_Monthly_Resilience/
|   |-- GPP_1000m_Monthly_Resilience_twindow61/
|   |-- GPP_1000m_Total_Resilience/
|   |-- GPP_1000m_Total_Resilience_twindow61/
|   |-- GPP_LAI_Monthly_Resilience/
|   |-- GOSIF_GPP_CHINA_Resilience/
|   |-- DualTrend_GPP_1000m_RES.tif
|   `-- DualTrend_GPP_1000m_RES_twindow61.tif
|-- CSIF_Resilience/
`-- climate/
    |-- precipitation/
    |-- temperature/
    `-- vpd/
```

The annual climate aggregation workflow writes annual climate stacks to `data/intermediate/climate/`.

The monthly AC1 raster products are treated as input datasets. The scripts in this repository do not regenerate the monthly STL anomalies or AC1 rasters from raw satellite observations.

## Cross-product HP and SEM summary input

The supplementary cross-product comparison reads one tabular input file:

```text
data/input/cross_product_hp_sem_summary.csv
```

The file separates numerical summaries from plotting code. It contains the block-level and predictor-level HP summaries for PML-V2, GOSIF, and CSIF. The plotting script reads the table, validates the required fields, generates the cross-product figure, and calculates the CWM-to-Rao's-Q ratios and predictor-ranking correlations.

The table uses the following columns:

| Column | Description |
|---|---|
| `record_type` | `hp_block`, `hp_predictor`, or `sem_path` |
| `product` | GPP product for HP records |
| `term` | Predictor block, predictor name, or SEM path term |
| `estimate` | Summary estimate |
| `lower` | Lower confidence limit, where applicable |
| `upper` | Upper confidence limit, where applicable |
| `design` | SEM design label |
| `climate` | SEM climate specification |
| `model` | SEM model/specification label |
| `group` | SEM grouping label, e.g. `global` |

The HP rows are populated. The file also contains blank `sem_path` template rows for six SEM specifications, with separate CWM and FD rows. Populate `design`, `climate`, `estimate`, `lower`, and `upper` from the corresponding SEM comparison results to generate the SEM sensitivity panel. If these fields remain blank, the script generates the HP comparison and skips the SEM panel without fabricating values.

## Script descriptions

### Data preparation

- `01_data_preparation/01_prepare_analysis_data.R`: assembles annual raster stacks, aligns five-year summaries of traits and environmental variables, attaches annual AC1 endpoints, and prepares the analysis-ready data object.
- `01_data_preparation/02_export_spatial_samples.R`: filters and scales the prepared analysis data, performs 15-km spatial thinning, and exports group-specific sample tables.

### Statistical analyses

- `02_analysis/01_hierarchical_partitioning_PML.R`: performs adjusted-R-squared hierarchical partitioning for the PML-V2 GPP resilience response and the associated trait-dimension, forest-type, and environmental-gradient comparisons.
- `02_analysis/02_accumulated_local_effects.R`: fits a random-forest model and calculates first-order accumulated local effects for the selected predictors.

### Main figures

- `03_figures/01_spatial_temporal_patterns.R`: generates the spatial and temporal summary of GPP AC1, including annual summaries and forest-type/stand-age comparisons.
- `03_figures/02_hp_and_gradient_figures.R`: generates hierarchical-partitioning, functional-dimension, forest-type, and environmental-gradient figures.
- `03_figures/03_rf_shap_ale_figures.R`: combines precomputed SEM, RF, SHAP, and ALE summaries into the corresponding figures.

### Supplementary analyses

- `04_supplementary/01_stl_window_sensitivity.R`: compares AC1 products generated using STL trend-smoothing windows of 23 and 61 months.
- `04_supplementary/02_product_and_sem_sensitivity.R`: generates cross-product HP and SEM specification sensitivity figures from `cross_product_hp_sem_summary.csv`.
- `04_supplementary/03_spatial_sampling_maps.R`: maps the exported spatial samples by forest type and stand-age group.

## Key analytical settings

The analysis scripts retain the following principal settings:

- Primary STL trend-smoothing window: 23 months.
- STL sensitivity window: 61 months.
- AC1 lag: one month.
- AC1 moving-window length: 60 months.
- Monthly AC1 moving-window increment: one month.
- Annual attribution endpoints: December AC1 estimates for 2005–2020.
- Primary HP response: `PML_GPP_RES`.
- Spatial thinning distance: 15 km.
- Main HP comparisons: 500 spatially thinned replicates.
- Corresponding balancing/fairness procedures: 200 replicates.

Methodological parameters are defined in the relevant analysis scripts or `config.R`. Empirical summary values used by the cross-product plotting workflow are stored in the CSV input table, not embedded in the plotting script.

## Software

The workflows are written in R. R 4.2.3 was used for the associated analyses. Package versions should be recorded when reproducing the results.

Packages used across the workflows include:

`cSEM`, `cowplot`, `data.table`, `DiagrammeR`, `DiagrammeRsvg`, `doParallel`, `dplyr`, `foreach`, `ggplot2`, `ggridges`, `ggspatial`, `gstat`, `mgcv`, `modifiedmk`, `patchwork`, `ranger`, `rdacca.hp`, `rsvg`, `scales`, `segmented`, `seminr`, `sf`, `sp`, `stringr`, `terra`, `tidyr`, `tidyterra`, `trend`, and `viridis`.

Not every script requires every package. Install the packages used by a workflow before running it.

## Suggested execution order

1. Place the required raster and tabular inputs in the directory structure described above.
2. Run `01_prepare_analysis_data.R` if `data/derived/sem_data.rds` has not already been prepared.
3. Run `02_export_spatial_samples.R` when group-specific spatial sample tables are required.
4. Run `01_hierarchical_partitioning_PML.R` for the main HP analysis.
5. Run `02_accumulated_local_effects.R` when the standalone RF/ALE analysis is required.
6. Run the relevant scripts in `03_figures/` to generate the main figures.
7. Run the relevant scripts in `04_supplementary/` to generate supplementary figures and tables.

Some figure workflows require precomputed result tables or model objects in `results/`. These inputs must be supplied before the corresponding figure script is run.

## Interpretation notes

- The `Individual` contribution reported by `rdacca.hp` includes the unique and average shared components. It should not be interpreted as the unique component alone.
- The standalone ALE workflow fits its own random-forest model. Its model specification should not automatically be assumed to be identical to the model underlying any separately prepared RF/SHAP summary tables.
- Figure scripts that read precomputed SEM, RF, SHAP, or ALE tables do not refit those models.
- The STL sensitivity workflow compares existing AC1 raster products; it does not calculate STL anomalies or AC1 from raw monthly GPP.
- AC1 is used as a proxy indicator of ecosystem resilience within the critical slowing down framework. It is not a direct measurement of disturbance resistance, recovery rate, or carbon loss.

## Outputs

Generated files are written to:

- `results/` for model objects, tables, and spatial sample exports.
- `figures/` for manuscript and supplementary figures.
- `cache/` for reusable intermediate calculations.
- `data/intermediate/` for intermediate raster products.

Large raster inputs, precomputed model summaries, and analysis-ready RDS objects are not included in this repository and must be supplied separately.
