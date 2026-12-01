# Climate variability and severe child food poverty in Ghana, 2008–2022
### Complete analysis code (R)

This project builds the analytic dataset from the Ghana DHS, links each child to satellite rainfall (CHIRPS) and gridded temperature (TerraClimate by default, or ERA5-Land) timed to the interview month, fits the regression models, runs every sensitivity analysis, fits the Bayesian spatio-temporal model (INLA-SPDE), and writes every table and figure for the paper.

---

## 1. Folder structure

```
ghana_cfp_climate/
├── run_all.R                    <- runs everything in order
├── R/
│   ├── 00_config.R              <- THE ONLY FILE YOU NEED TO EDIT
│   ├── 00_functions.R           helpers (food-group mapping, SPI, tables, figure style)
│   ├── 01_build_children.R      sample, 8 food groups, outcomes, covariates (+2003)
│   ├── 02_clusters_districts.R  GPS clusters, displacement buffers, districts
│   ├── 03_chirps_spi.R          downloads CHIRPS, computes SPI-3/6/12 per cluster
│   ├── 04_temperature.R         temperature anomalies per cluster (TerraClimate or ERA5-Land)
│   ├── 05_link_analytic.R       exposure timed to each child's interview month
│   ├── 06_descriptives.R        Table 1, Figs 1–11
│   ├── 07_main_models.R         Tables 2–3, Figs 12–14
│   ├── 08_sensitivity.R         supplementary tables, Figs 15–17
│   ├── 09_inla_fit.R            spatial model (R-INLA), Fig 24
│   └── 10_inla_outputs.R        maps, hotspots, validation, Figs 18–23, Table 4
├── sim/simulate_test_data.R     makes fake inputs to test the pipeline
├── data/                        put your real inputs here (see section 3)
├── derived/                     intermediate files (created)
└── output/{figures,tables,qc}   results (created)
```

## 2. Software

R 4.3 or later. Install packages once:

```r
install.packages(c("haven","dplyr","tidyr","purrr","stringr","forcats","sf","terra",
  "exactextractr","lubridate","survey","fixest","ggplot2","patchwork","scales",
  "flextable","officer","lme4","R.utils","ncdf4","geodata","SPEI"))
# "ecmwfr" only if you switch to ERA5-Land
# R-INLA (not on CRAN) — needed only for scripts 09-10
install.packages("INLA", repos = c(getOption("repos"),
  INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
```
`fmesher` installs with INLA. `SPEI` is optional (used only to cross-check the SPI).

## 3. Data you need

| Input | Where to get it | Put it in |
|---|---|---|
| GDHS 2003, 2008, 2014, 2022: **KR** and **HR** files (Stata .DTA) | DHS Program, "Survey Datasets" | `data/dhs/` |
| GDHS 2003, 2008, 2014, 2022: **GE** shapefiles | DHS Program, "GPS Datasets" | `data/dhs/` |
| CHIRPS v2.0 monthly rainfall, 1981–2023 | **Downloaded automatically** by script 03 from the NOAA CoastWatch ERDDAP copy (one small Ghana file per year, a few minutes). To use the UCSB archive instead, run `Sys.setenv(CFP_CHIRPS = 'chc')` first | `data/climate/chirps/` |
| TerraClimate monthly tmax and tmin, 1991–2023 (default temperature source) | **Downloaded automatically** by script 04, Ghana subset only, no account needed. Manual fallback at the top of script 04 | `data/climate/terraclimate_tmax_ghana.nc`, `terraclimate_tmin_ghana.nc` |
| *Optional:* ERA5-Land monthly 2 m temperature | Copernicus Climate Data Store (free account). Set `TEMP_SOURCE <- "era5"` in the config to use it | `data/climate/era5land_t2m_monthly.nc` |
| District/region boundaries, travel time, population | **Downloaded automatically** with `geodata` (GADM 4.1, Nelson et al. travel time, GPWv4) | `data/geo/` |

Each DHS download can stay in its own folder inside `data/dhs/` (e.g. `data/dhs/GHKR72DT/GHKR72FL.DTA`); the config already points to that layout, and the scripts search all of `data/dhs/` if a file is not where the config says.

Then open **`R/00_config.R`** and:
1. Replace the file names in `DHS_FILES` with the exact names of your downloads.
2. (Recommended) fill `WOMEN_15_49` and `WOMEN_INTERVIEWED` to de-normalise weights for pooling. If left `NA`, normalised weights are used (round fixed effects are in every model).
3. Leave the other settings as they are unless you want to change the analysis.

To use the Ghana Statistical Service district map instead of GADM, save it as `data/geo/districts.gpkg` with columns `REGION` and `DISTRICT` (and `country.gpkg`, `regions.gpkg`).

## 4. Run

```r
setwd("C:/Users/iggyi/Desktop/Climate paper/ghana_cfp_climate_code_v2/ghana_cfp_climate")
source("run_all.R")          # or run the scripts 01 -> 10 one by one
```
Run time: under 10 minutes after the first CHIRPS download; the INLA cross-validation (10 refits) adds roughly 10–40 minutes depending on your computer.

**Test the pipeline first (optional, no real data needed):**
```r
Sys.setenv(CFP_TEST = "TRUE")
source("sim/simulate_test_data.R"); source("run_all.R")
```
The simulated data contain a built-in drought effect, so the models should show a clear positive association and a null placebo.

## 5. Check these quality-control files before trusting any result

| File (`output/qc/`) | What to check |
|---|---|
| `food_item_mapping_<year>.csv` | **Most important.** Every food item and the group it was assigned to, from its DHS label. Compare with each round's questionnaire. Items marked NA are excluded (liquids, sugary foods, "not asked"). Fix rules in `classify_food_items()` in `00_functions.R` if needed. |
| `sample_flow.csv` | Counts at each selection step (feeds Fig 1). |
| `clusters_per_round.csv` | Clusters with valid coordinates per round. |
| `spi_reference_period_check.csv` | SPI mean ≈ 0 and SD ≈ 1 over 1981–2010. |
| `missing_exposure.csv` | Children without an exposure value (should be 0). |
| `main_sample_n.csv` | Complete-case sample by round for the models. |

## 6. Outputs

### Main paper
| Output | Content |
|---|---|
| `table1_characteristics` | Sample characteristics by round (n, weighted %) |
| `table2_main_models` | SPI-6, drought/wet and temperature: unadjusted → fully adjusted; logistic ORs |
| `table3_effect_modification` | Slopes by age, wealth, livelihood, zone, residence, sex; p for interaction |
| `table4_hotspot_districts` | 20 districts with highest predicted prevalence |
| `fig01_flowchart` | STROBE flow of the analytic sample |
| `fig02_prevalence_trend` | Severe / moderate / any child food poverty by round |
| `fig07_observed_maps` | Observed cluster prevalence, 2008–2022 (as Burkina Faso Figs 2–4) |
| `figS07_observed_map_2003` | Same for 2003, harmonised seven-group score (supplement) |
| `fig12_dose_response` | Spline of SPI-6 vs severe child food poverty |
| `fig13_effect_modification` | Forest plot of subgroup slopes |
| `fig18_predicted_prevalence` | Predicted prevalence, 5 km grid (as Burkina Faso Fig 5a) |
| `fig19_uncertainty` | Posterior SD (as Burkina Faso Fig 5b) |
| `fig20_district_prevalence` | District-level predicted prevalence (as Burkina Faso Fig 5c) |
| `fig21_exceedance` | P(prevalence > 30%) by district |
| `fig22_hotspots` | Persistent / emerging / receding hotspots |
| `fig23_validation` | Cross-validated observed vs predicted (as Burkina Faso Fig 9), cluster and region level |
| `fig24_mesh` | SPDE triangulation mesh (as Burkina Faso Fig 1) |

### Supplement
`fig03_food_groups`, `fig04_dds_distribution`, `fig05_region_round`, `fig06_gradients`, `fig08_interview_months`, `fig09_spi_exposure`, `fig10_spi_timeseries`, `fig11_temp_anomaly`, `fig14_categorical`, `fig15_sensitivity_forest`, `fig16_lag_lead`, `fig17_food_groups_effect`; tables `tableS_sensitivity`, `tableS_secondary_outcomes`, `tableS_multilevel`, `tableS_lag_lead`, `tableS_prevalence_by_round`, `tableS_inla_posterior`, `tableS_model_comparison`, `tableS_cv_metrics`, `tableS_district_estimates`.

Every figure is saved as PNG (400 dpi) and PDF (vector, for journal submission); every table as .docx and .csv.

## 7. Analysis decisions built into the code (match the Methods)

- **Sample:** youngest living child aged 6–23 months living with the mother; children with no diet data excluded; partial "don't know"/missing items counted as not consumed (DHS convention).
- **Outcome:** 8 WHO–UNICEF food groups (breastmilk from `m4 == 95`); severe child food poverty = 0–2 groups. 2003 asked eggs together with flesh foods, so it enters only the harmonised 7-group analysis.
- **Exposure:** SPI-6 ending in the month before interview (gamma fit per calendar month, 1981–2010 reference), averaged over 2 km (urban) / 5 km (rural) buffers; 10 km rural buffer as sensitivity. Temperature = mean TerraClimate anomaly ((tmax + tmin)/2) over the 6 months before interview (vs 1991–2020); ERA5-Land available as an alternative.
- **Main model:** weighted linear probability model with district, survey-round and interview-month fixed effects; SEs clustered by survey cluster. Results are percentage points per 1-SD drier SPI-6.
- **Falsification:** SPI-6 for the 6 months after interview (should be null). The lag–lead plot (Fig 16) shows all windows; interpret windows ending at +6 or later as placebo.
- **Spatial model:** binomial INLA-SPDE with Matérn field, AR(1) across rounds, covariates = long-term rainfall, long-term temperature, log travel time to city, log population density, round effects; PC priors; 300 posterior draws; population-weighted district aggregation; 10-fold cross-validation.

## 8. What was tested

The whole pipeline (scripts 01–10) was run end to end on simulated data with the same structure as the GDHS files. Script 09 Part B (the INLA fit itself) could not be executed in the test environment because R-INLA was not installable there; it follows the current R-INLA/fmesher interface and its outputs feed script 10, which was tested. If 09 stops with an error on your machine, send the error message and it can be fixed quickly.

The earlier Stata do-file (`02_models_climate_cfp.do`) is superseded by this R pipeline.

## Changes in version 4

- **Script 03:** CHIRPS now downloads from NOAA CoastWatch ERDDAP by default (the UCSB server was unreachable). Download failures print the reason and stop early.
- **Script 04:** TerraClimate download (subset service, then yearly files).
- **Script 01:** food groups follow the DHS-8 numerator definitions item by item. Farming is identified from both the broad (`v717`, `v705`) and detailed (`v716`, `v704`) occupation codes, because GDHS 2022 files "market-oriented skilled agricultural and fishery workers" under "services".
- **Script 06:** Table 1 now has outcome rows and a weighting footnote. Maps show 2008–2022, with 2003 in a supplementary map. Scale bars are 100 km. Flowchart margins fixed.
