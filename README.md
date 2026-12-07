# PipelineAnalysisACS

`PipelineAnalysisACS` provides the shared statistical modelling, mixed-effects regression (`glmmTMB` / `lme4`), validation, extraction, and plotting pipeline for the Adolescent Cohort Study (ACS) CyTOF T-cell analyses.

It sits on top of [`SATVILab/pipeline`](https://github.com/SATVILab/pipeline) and is used by both branches (`primary` and `flowsom`) of [`AnalysisACSCyTOFTCells`](https://github.com/SATVILab/AnalysisACSCyTOFTCells) within the [`CompACSCyTOFTCells`](https://github.com/SATVILab/CompACSCyTOFTCells) research compendium.

## Pipeline architecture

The package structures each ACS CyTOF analysis (FAUST subsets, cytokine-positive T-cell frequencies, HLA-DR expression, inflammatory markers) into a consistent multi-stage workflow:

| Stage | Key exported functions | Purpose |
|---|---|---|
| **Data preparation & iteration** | `prep_data_raw()`, `add_clinical_data_and_filter()`, `prep_bs_freq()`, `prep_iter()`, `get_iter_tbl()`, `order_iter()`, `print_iter()` | Join clinical metadata (`DataTidyACSClinical`), compute background-subtracted frequencies, filter subsets, and build parameter-iteration grids. |
| **Preprocessing & exploration** | `preprocess()`, `explore()`, `filter_using_list()`, `set_none_to_null()` | Prepare per-iteration modelling tables and generate exploratory summaries/plots. |
| **Model fitting & validation** | `fit()`, `validate()` | Fit longitudinal mixed-effects models (`glmmTMB`, `lme4`, natural splines) comparing TB progressors vs. matched controls and run model diagnostics. |
| **Extraction & visualisation** | `extract()`, `display()`, `plot_display_auto()` | Extract effect estimates, confidence intervals, and p-values, and produce publication-ready trajectory and summary figures. |
| **Utilities** | `calc_dir_proj()`, `cross_df_safe()` | Resolve project output directories and build safe Cartesian parameter grids. |

## Installation

Install from GitHub:

```r
# install.packages("remotes")
remotes::install_github("SATVILab/PipelineAnalysisACS")
```

Within the [`CompACSCyTOFTCells`](https://github.com/SATVILab/CompACSCyTOFTCells) compendium, this package is restored automatically via `renv::restore()` (or pre-installed in the shared container `ghcr.io/satvilab/compacscytoftcells:latest`).

## License & citation

Licensed under the MIT License (see [LICENSE.md](LICENSE.md)). See [CITATION.cff](CITATION.cff) for citation metadata.
