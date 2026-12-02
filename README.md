# Replication package: Do Clean-Electricity Mandates Cost Manufacturing Jobs?

Code and data for "Do Clean-Electricity Mandates Cost Manufacturing Jobs? Evidence from U.S. States and Cross-Border County Pairs" by Moses Adebayo (working paper, 2026).

The package reproduces every table and figure in the paper. All data come from public sources.

## Contents

```
data/
  build_county_data.R            builds the two county panels with cbppanel
  county_manufacturing_panel.rds county manufacturing employment, 1990-2022
  border_pair_panel.rds          1,308 cross-border county pairs, 1990-2022
  bea_real_gdp.csv               BEA real GDP by state and industry, 1997-2025
  eia/avgprice_annual.xlsx       EIA average electricity price by state, 1990-2020
  eia/industrial_price_sales.csv EIA industrial price and sales, 2001-2025
  cbp_manuf_size_classes.csv     establishments by size class, 1998-2022
  download_cbp_raw.R             downloads the raw Census files for script 16
  cbp_raw/                       (empty; filled by download_cbp_raw.R)
analysis/
  01_border_pairs.R ... 20_honestdid_imputation.R
  run_all.R                      runs every script in order
  output/                        tables, figures and logs as reported in the paper
```

## Requirements

- R 4.5 (results in the paper were produced with R 4.5.3 on Windows 10).
- CRAN packages: data.table (1.17.8), fixest (0.14.1), did (2.5.0), didimputation (0.5.1), HonestDiD (0.2.8), ggplot2 (4.0.1), sf (1.0.22), tinytable (0.16.0), httr2 (1.3.0), readxl (1.5.0), maps (3.4.3).
- rpspanel, which codes state RPS policies: `install.packages("rpspanel")`, or the development version with `remotes::install_github("adebayomoses/rpspanel")`.
- cbppanel, which builds the county panels: `remotes::install_github("adebayomoses/cbppanel")`.

```r
install.packages(c("data.table", "fixest", "did", "didimputation", "HonestDiD",
                   "ggplot2", "sf", "tinytable", "httr2", "readxl", "maps",
                   "remotes", "rpspanel"))
remotes::install_github("adebayomoses/cbppanel")
```

## Running the analysis

The built data are included, so the analysis runs without downloading anything except the raw Census files for script 16.

```sh
cd analysis
Rscript --vanilla run_all.R
```

Each script can also be run on its own from the `analysis` folder, in the order listed in `run_all.R`. The bootstrap scripts (11, 15, 17, 20) take from several minutes to about half an hour each. Seeds are set in each script.

## Rebuilding the data from source (optional)

1. **County panels.** From the `data` folder, run `Rscript --vanilla build_county_data.R`. cbppanel downloads County Business Patterns and the imputed series of Eckert et al. (2021) and caches them.
2. **BEA and EIA data.** Script `analysis/07_fetch_bea_eia.R` downloads them through the BEA and EIA APIs. It needs free API keys, set in your user-level `~/.Renviron` file:
   ```
   BEA_API_KEY=your_key
   EIA_API_KEY=your_key
   ```
   Keys are available from https://apps.bea.gov/API/signup/ and https://www.eia.gov/opendata/register.php. Never commit this file. Then set `REFETCH <- TRUE` in `run_all.R`, or run script 07 directly.
3. **EIA price history.** `data/eia/avgprice_annual.xlsx` is the EIA "Average Price by State by Provider" file (EIA-861), from https://www.eia.gov/electricity/data/state/.
4. **Raw CBP files for script 16.** From the `data` folder, run `Rscript --vanilla download_cbp_raw.R` (about 360 MB).

## Where each result comes from

| Paper | Script |
|---|---|
| Table 1, Figures 1-2 | 12_descriptives.R |
| Table 2, rows (1)-(2) | 04_state_level.R, 08_output_prices.R |
| Table 2, rows (3)-(4) | 05_state_trends.R, 08_output_prices.R, 09_recession.R |
| Table 2, rows (5)-(6) (preferred estimate) | 17_state_imputation.R |
| Table 2, wild bootstrap; minimum detectable effects | 13_inference_mde.R |
| Figure 3; Table 3, state rows | 20_honestdid_imputation.R |
| Table 3, border rows | 06_honestdid.R |
| Figure 4 | 19_imputation_figure.R |
| Table 4, Figure 5 | 01_border_pairs.R, 02_event_study.R, 03_trends_intensive.R, 10_imputation.R, 11_imputation_trends.R |
| Table 5 | 09_recession.R, 14_robustness_extra.R, 17_state_imputation.R, 18_data_diagnostics.R |
| Table 6 | 15_establishments.R, 16_size_classes.R |
| Trend-break test, pre-trends by adoption wave, shift-share control | 17_state_imputation.R |
| Filled-cell diagnostics | 18_data_diagnostics.R |

## Data sources

- County Business Patterns, U.S. Census Bureau, and the imputed county series of Eckert, Fort, Schott and Yang (2021), via cbppanel.
- Real GDP by state (SAGDP9), U.S. Bureau of Economic Analysis.
- Electricity prices and sales, U.S. Energy Information Administration.
- RPS adoption and requirements, coded in rpspanel from state statutes and Lawrence Berkeley National Laboratory data.

## Licence

Code is released under the MIT licence (see LICENSE). The data are U.S. government works in the public domain.
