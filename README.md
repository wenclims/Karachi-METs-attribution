# Karachi-METs-attribution

Code and processed data for the manuscript on the **2024 Karachi heat event** and the loss of **sustainable metabolic capacity (METs)** for four groups: young adults and adults over 65, each indoors and outdoors. The analysis attributes the change to climate change and allocates it to individual countries' historical emissions.


---

## What the code does

1. **Liveability limits:** METs limits are calculated from hourly temperature and humidity with the HEAT-Lim model (Vanos et al., 2023). This step is run with the original HEAT-Lim code and is not included here. Its output is the annual minimum METs series used below.
2. **Trend fitting and attribution:** Non-stationary extreme-value models are fitted with GMST as covariate, following the World Weather Attribution (WWA) method. Observations (ERA5 and the Karachi station) and 10 CMIP6 models are analysed separately.
3. **Emissions allocation:** The attributed change is allocated to countries using their warming contributions. This extension is in the modified `rwwa-wcs` package.
4. **Synthesis:** Observation and model results are combined into one statement for each group.
5. **Figures:** Circular (Gola) activity plots for the 2015 and 2024 heatwaves, return-level and trend plots, and synthesis plots.

---

## Folder structure

```
Karachi-METs-attribution/
├── code/
│   ├── attribution/
│   │   ├── rwwa-wcs/              modified R package (see "Install")
│   │   └── R code/                numbered R scripts (run in order)
│   ├── karachi_heatwave_GolaPlot_2015.ipynb    Fig. 1 circular plots, 2015 heatwave
│   ├── karachi_heatwave_GolaPlot_2024.ipynb    Fig. 1 circular plots, 2024 heatwave
│   ├── plot_synthesis_confidence-interval.ipynb
│   └── plot_synthesis_share-of-attribution.ipynb
├── data/
│   ├── attribution/               series used for model fitting (see "Data")
│   └── 2015_2024_Heatwave/        hourly data for the Gola plots
└── outputs/                       figures and tables produced by the code
```

---

## Install

### R (version 4.x)

```r
install.packages(c("devtools", "extRemes", "plyr", "copula", "MASS",
                   "future", "future.apply"))

# install the modified rwwa package from this repository
devtools::install("code/attribution/rwwa-wcs")
library(rwwawcs)
```

### Python (version 3.9 or later) for the notebooks

```bash
pip install pandas numpy matplotlib plotly kaleido jupyter
```

`kaleido` is needed to save the Plotly figures as images.

---

## How to run

Open R **in the repository root** (do not change the working directory inside the scripts), then run the scripts in `code/attribution/R code/` in this order:

| Step | Script | Purpose | Main output |
|---|---|---|---|
| 1 | `01_trend_observation_plots.R` | Fit trends to the observed series, plot trends and return levels | `outputs/attribution/figures/figure1/` |
| 2 | `02_res_bootstrapping_obs.R` | Bootstrapped attribution and emitter allocation for ERA5 and station data | `outputs/attribution/tables/observation/` |
| 3 | `03_res_bootstrapping_models.R` | Same for the 10 CMIP6 models (runs in parallel) | `outputs/attribution/tables/models/` |
| 4 | `04_synthesis_global.R` | Synthesis of observations and models (probability ratio and intensity change) | `outputs/attribution/figures/synthesis/`, `.../tables/synthesis/` |
| 5 | `05_emission_allocation_synthesis.R` | Synthesis of country-level results | `outputs/attribution/tables/combined_emission/` |

> **Note:** The scripts currently carry the numbers 01, 03, 04, 05, 05 and 06. Rename them to match the table above, and update this table if your names differ.

Then run the notebooks in `code/` to draw the circular plots and the synthesis figures.

The bootstrap steps (2 and 3) take hours. Set `nsamp` at the top of each script to a smaller number (for example 50) to test the workflow quickly.

---

## Data

### Provided in this repository (`data/`)

| File | Content |
|---|---|
| `attribution/PAKISTAN_KARACHI_STATION_MSAI.csv` | Annual minimum METs, Karachi station, 1973 onwards |
| `attribution/PAKISTAN_KARACHI_ERA5_MSAI.csv` | Same from ERA5 |
| `attribution/KARACHI_<model>_MODEL_MASI.csv` | Same from each of 10 CMIP6 models (from 1900) |
| `attribution/countries_attribution_scaled_1.3K.csv` | Warming contribution of each country (K), scaled to 1.3 K |
| `attribution/gmst_smoothed.txt` | Global mean surface temperature (GISTEMP, 4-year running mean) |
| `2015_2024_Heatwave/*.csv` | Hourly temperature, humidity, wet-bulb temperature and METs limits for the 2015 and 2024 heatwaves |

Each series has four columns: Young_Adult_Indoor, Over_65_Years_Indoor, Young_Adult_Outdoor and Over_65_Years_Outdoor.

In the heatwave files, "3H" and "6H" refer to the duration over which the limit must be sustained. The rows are hourly.

### Original sources (not redistributed)

- **Station data:** Karachi (OPKC) METAR observations, Iowa Environmental Mesonet: https://mesonet.agron.iastate.edu/request/download.phtml?network=PK__ASOS
- **ERA5:** Copernicus Climate Data Store, https://doi.org/10.24381/cds.adbb2d47
- **CMIP6:** Earth System Grid Federation, https://esgf-node.llnl.gov/search/cmip6/
- **GMST:** NASA GISTEMP (https://data.giss.nasa.gov/gistemp/) via KNMI Climate Explorer.
- **Emissions:** Jones et al., https://doi.org/10.5281/zenodo.14054503
- **FaIR calibration:** https://doi.org/10.5281/zenodo.10566813



---
 
## Outputs
 
Everything the code produces is written to `outputs/`. The folders are created by the scripts (create them first if a script reports a missing folder).
 
```
outputs/
├── 2015_2024_Heatwave/                          from the Gola plot notebooks
│   └── karachi_heatwave_<year>_<group>_GolaPlot.png          (8 files)
└── attribution/
    ├── figures/
    │   ├── figure1/                             from script 1
    │   ├── synthesis/                           from script 4 and the confidence-interval notebook
    │   └── shareofattribution/                  from the share-of-attribution notebook
    └── tables/
        ├── observation/                         from script 2
        ├── models/                              from script 3
        ├── combined_emission/                   from scripts 2 and 3
        └── synthesis/                           from script 5
```
 
`<group>` is one of `Young_Adult_Indoor`, `Young_Adult_Outdoor`, `Over_65_Years_Indoor`, `Over_65_Years_Outdoor`.
 
### Figures
 
| Folder | Files | Content |
|---|---|---|
| `2015_2024_Heatwave/` | `karachi_heatwave_<year>_<group>_GolaPlot.png` | Circular (Gola) plots of the allowed activity level for each hour of each heatwave day. These make up Fig. 1. |
| `attribution/figures/figure1/` | `<dataset>_<group>_min_trend.png`, `_returnlevels.png`, `_det.png` | For each dataset (ERA5, station) and group: the fitted trend with GMST, the return-level plot, and the model diagnostics (24 files). |
| `attribution/figures/synthesis/` | `KARACHI_<group>_minPR.png`, `KARACHI_<group>_minabs.png` | Country-level synthesis of the probability ratio (PR) and the absolute intensity change (abs). |
| | `synthesis_PR_forest_plot_<group>.png`, `synthesis_abs_forest_plot_<group>.png` | Forest plots of the top contributing countries with confidence intervals. |
| `attribution/figures/shareofattribution/` | `synthesis_intensity_four_panel_pct.png` / `.pdf` | Four-panel figure of each country's share of the attributed intensity change (%). |
 
### Tables (all CSV)
 
| Folder | File pattern | Content |
|---|---|---|
| `tables/observation/` | `obs_<dataset>_KARACHI_PAKISTAN_<group>_min_bootstrapped_results_countries.csv` | Fitted parameters (mu0, sigma0, alpha_gmst, shape), event magnitude, return period (factual and counterfactual), probabilities and intensity change, each with the 95% confidence interval (2.5%, 97.5%), plus the results for each emitter. |
| | `..._bootstrapped_samples_countries.csv` | All bootstrap samples behind those intervals (large, about 13 MB each; kept on Zenodo). |
| `tables/models/` | `models_<model>_KARACHI_<group>_min_rp<N>_bootstrapped_results_countries.csv` | The same results for each of the 10 CMIP6 models. `rp<N>` is the return period (years) used to define the event for that group: 40, 75, 45 and 60 for Over_65 indoor, Over_65 outdoor, Young_Adult indoor and Young_Adult outdoor. |
| `tables/combined_emission/` | `combined_obs_KARACHI_<group>_min_bootstrapped_results_countries.csv`, `combined_models_...` | Results of all datasets (or all models) in one table per group, with one column set per emitter (estimate, lower, upper). Input for the synthesis. |
| `tables/synthesis/` | `synthesis_KARACHI_<group>_min.csv` | Final synthesised result for each country: probability ratio (PR) and absolute intensity change (abs), from observations, from models, and combined, with significance and heterogeneity (chi-square) statistics. |
 
Each file name carries the dataset or model, the group and the type of result. Figures and tables for one group can be found by searching for the group name.
 
---

---

## The modified `rwwa-wcs` package

`code/attribution/rwwa-wcs` is a fork of the **rwwa** package (Clair Barnes, World Weather Attribution, https://github.com/WorldWeatherAttribution/rwwa). The original is licensed under **CC BY-NC 4.0**.

Changes made:

- Added `cmodel_results_emitters()`, `emitter_ests()` and `boot_ci_emitters()` for emitter-level attribution (probability and intensity metrics).
- Added `rp_cf` (counterfactual return period) to the outputs of `cmodel_results()`.
- Changed default plot sizes and the appearance of some plots.

Emitter functions: they support one covariate (GMST), and the covariate must be defined relative to the pre-industrial counterfactual used in the scripts (`gmst_shift = 1.3`).

---

## References

- Vanos, J. et al. (2023). A physiological approach for assessing human survivability and liveability to heat in a changing climate. *Nature Communications*, 14, 7653. HEAT-Lim code: https://doi.org/10.5281/zenodo.15642387
- Barnes, C. et al. `rwwa` package: https://github.com/WorldWeatherAttribution/rwwa
- Otto, F. E. L. et al. (2024). Formally combining different lines of evidence in extreme-event attribution. *Advances in Statistical Climatology, Meteorology and Oceanography*, 10, 159–171.
- Jones, M. W. et al. National contributions to climate change: https://doi.org/10.5281/zenodo.14054503
- FaIR calibration: *Geoscientific Model Development*, 17, 8569 (2024), https://gmd.copernicus.org/articles/17/8569/2024/ **[use the full reference as in your manuscript]**
- GISTEMP Team. *GISS Surface Temperature Analysis (GISTEMP)*. NASA Goddard Institute for Space Studies. https://data.giss.nasa.gov/gistemp/
- Hansen, J., Ruedy, R., Sato, M., & Lo, K. (2010). Global surface temperature change. *Reviews of Geophysics*, 48, RG4004.

---

## License

- `code/attribution/rwwa-wcs/`: **CC BY-NC 4.0** (as the original rwwa). Not for commercial use.
- Data: see the licence of each original source above.
