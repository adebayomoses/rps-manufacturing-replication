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
  bls_ces_state_mfg.csv          BLS CES state manufacturing employment, 1990-2022
  eia/avgprice_annual.xlsx       EIA average electricity price by state, 1990-2020
  eia/industrial_price_sales.csv EIA industrial price and sales, 2001-2025
  cbp_manuf_size_classes.csv     establishments by size class, 1998-2022
  asm/ASM_2016_31GS101_with_ann.xlsx  Annual Survey of Manufactures 2016 (electricity cost shares)
  download_cbp_raw.R             downloads the raw Census files for script 16
  cbp_raw/                       (empty; filled by download_cbp_raw.R)
analysis/
  01_border_pairs.R ... 20_honestdid_imputation.R
  run_all.R                      runs every script in order
  output/                        tables, figures and logs as reported in the paper
```

## Requirements

- R 4.5 (results in the paper were produced with R 4.5.3 on Windows 10).
- CRAN packages: data.table (1.17.8), fixest (0.14.1), did (2.5.0), didimputation (0.5.1), HonestDiD (0.2.8), fect (2.4.5), quadprog (1.5.8), ggplot2 (4.0.1), sf (1.0.22), tinytable (0.16.0), httr2 (1.3.0), readxl (1.5.0), maps (3.4.3).
- rpspanel, which codes state RPS policies: `install.packages("rpspanel")`, or the development version with `remotes::install_github("adebayomoses/rpspanel")`.
- cbppanel, which builds the county panels: `remotes::install_github("adebayomoses/cbppanel")`.

```r
install.packages(c("data.table", "fixest", "did", "didimputation", "HonestDiD", "fect", "quadprog",
                   "ggplot2", "sf", "tinytable", "httr2", "readxl", "maps",
                   "remotes", "rpspanel"))
remotes::install_github("adebayomoses/cbppanel")
```

## Running the analysis

The built data are included, so the analysis runs without downloading anything except the raw Census files for scripts 16 and 38a (the output of 38a is included, so 38b runs without them).

```sh
cd analysis
Rscript --vanilla run_all.R
```

Each script can also be run on its own from the `analysis` folder, in the order listed in `run_all.R`. The bootstrap scripts (11, 15, 17, 20, 22, 24-27) take from several minutes to about half an hour each. Seeds are set in each script.

## Rebuilding the data from source (optional)

1. **County panels.** From the `data` folder, run `Rscript --vanilla build_county_data.R`. cbppanel downloads County Business Patterns and the imputed series of Eckert et al. (2021) and caches them.
2. **BEA and EIA data.** Script `analysis/07_fetch_bea_eia.R` downloads them through the BEA and EIA APIs. It needs free API keys, set in your user-level `~/.Renviron` file:
   ```
   BEA_API_KEY=your_key
   EIA_API_KEY=your_key
   ```
   Keys are available from https://apps.bea.gov/API/signup/ and https://www.eia.gov/opendata/register.php. Never commit this file. Then set `REFETCH <- TRUE` in `run_all.R`, or run script 07 directly.
3. **EIA price history.** `data/eia/avgprice_annual.xlsx` is the EIA "Average Price by State by Provider" file (EIA-861), from https://www.eia.gov/electricity/data/state/.
4. **Raw CBP files for scripts 16 and 38a.** From the `data` folder, run `Rscript --vanilla download_cbp_raw.R` (about 360 MB).

## Where each result comes from

| Paper | Script |
|---|---|
| Table 1, Figures 1 and A4 | 12_descriptives.R |
| Table 2, rows (1)-(2) | 04_state_level.R, 08_output_prices.R |
| Table 2, rows (3)-(4) | 05_state_trends.R, 08_output_prices.R, 09_recession.R |
| Table 2, rows (5)-(6) (preferred estimate) | 17_state_imputation.R |
| Table 2, wild bootstrap; minimum detectable effects | 13_inference_mde.R |
| Figure 2; Table 4, state rows | 20_honestdid_imputation.R |
| Table 4, border rows | 06_honestdid.R |
| Figure 3 | 19b_figure3_bands.R (about 2 minutes; adds bands to the figure of 19_imputation_figure.R) |
| Hold-out test of the quadratic projection (Section 6.2, Table 3) | 40_quadratic_holdout.R |
| Right-to-work laws (Section 7, Table A9) | 41_right_to_work.R (about 2 minutes) |
| State establishment counts, preferred estimator and data to 2016 (Section 7, Table A5, Panels D-F) | 43_state_establishments_preferred.R (about 1 minute) |
| Starting conditions in 1990 (Section 6.2, Table A10) | 42_starting_conditions.R (about 3 minutes) |
| Table 5, Figure 4 | 01_border_pairs.R, 02_event_study.R, 03_trends_intensive.R, 10_imputation.R, 11_imputation_trends.R |
| Table 6 | 09_recession.R, 14_robustness_extra.R, 17_state_imputation.R, 18_data_diagnostics.R |
| Table A5 | 15_establishments.R, 16_size_classes.R |
| Trend-break test, pre-trends by adoption wave, shift-share control; Table A1 | 17_state_imputation.R |
| Filled-cell diagnostics | 18_data_diagnostics.R |
| Triple difference by electricity intensity, Figure A5, Table A3 | 21_triple_difference.R |
| Table A2: placebo, weighting, sample checks; weighted regressions | 22_preferred_robustness.R, 24_holdout_backtest.R |
| HonestDiD breakdown values; Table 5 rows (11)-(12) | 23_honestdid_calibration.R |
| Table A2: division-by-year effects, dropping the South or Texas, first-compliance timing, leave-one-out | 25_regional_checks.R |
| Table A4 (recession and sample checks), 1997-2022 design, Figure A1, division clustering | 26_preferred_recession_1997.R |
| Table A4 factor models (interactive fixed effects, matrix completion), Figure A2 | 27_factor_models.R |
| BLS CES cross-check (Section 7.2) | 28_bls_ces_check.R |
| Figure A3 (gap by adoption wave), exact breakdown values, Table A4 rows with 0-3 factors imposed, 1997-2022 preferred and factor estimates | 29_referee_round2.R |
| Table A4 out-of-sample placebo for the factor models (run after 27) | 29b_factor_placebo.R |
| Bias-corrected preferred estimate with joint bootstrap (Table A2), wave differences in the post-2003 slope, curvature of the pre-adoption coefficients | 30_referee_round3.R |
| One-sided smoothness bounds (counterfactual decline may only slow), Section 6.2 | 31_onesided_bounds.R |
| Linear and quadratic projections of the pre-adoption coefficients (Section 6.2 footnote) | 32_quadratic_projection.R |
| Preferred estimate by adoption wave and without voluntary-goal control states (Table A2, Table 6 row) | 33_waves_voluntary.R |
| Job and dollar conversions on a counterfactual base; event study on a balanced window; Callaway-Sant'Anna with not-yet-treated controls (Sections 6.1-6.2, Table A2 row) | 34_jobs_balanced_nyt.R |
| Estimators without state trends, with and without division-by-year effects (Section 6.1, Table A2 rows) | 35_divyear_notrends.R |
| Synthetic difference-in-differences and its hold-out test (Section 6.2, Table A4 rows) | 36_synthetic_did.R |
| Placebo-based standard errors for synthetic difference-in-differences (Section 6.2, Online Appendix S4, Table A4 row) | 37_sdid_placebo_se.R |
| Industries with electricity at least 3% of shipments (Section 6.2, Table A6) | 38a_exposed_industries_data.R (data), 38b_exposed_industries.R (estimates, about 4 minutes) |
| Employment in the same industries from 1990 (Section 6.2, Table A7) | data/build_efsy_state.R and 38c_exposed_long_data.R (data), 38d_exposed_long.R (estimates, about 2 minutes; runs from the included output of 38c) |
| Overlapping policies: restructuring, RGGI, AB 32 (Section 7, Table A8) | 39_overlapping_policies.R (about 4 minutes), 39b_overlap_sdid_checks.R (about 3 minutes; synthetic DiD, placebo standard errors, hold-outs) |
| Table 3 (counterfactuals side by side) | collects estimates from 04, 17, 25, 27, 29b, 30, 32, 24, 35 and 36 |

## Citing the packages

- Adebayo, M. (2026). rpspanel: US State Energy-Economy Panels with Renewable Portfolio Standards. R package. doi:10.5281/zenodo.23480612.
- Adebayo, M. (2026). cbppanel: County Manufacturing Panels and Cross-State Border Pairs. R package. doi:10.5281/zenodo.25060274.

## Data sources

- County Business Patterns, U.S. Census Bureau, and the imputed county series of Eckert, Fort, Schott and Yang (2021), via cbppanel.
- Real GDP by state (SAGDP9), U.S. Bureau of Economic Analysis.
- Electricity prices and sales, U.S. Energy Information Administration.
- RPS adoption and requirements, coded in rpspanel from state statutes and Lawrence Berkeley National Laboratory data.

## Licence

Code is released under the MIT licence (see LICENSE). The data are U.S. government works in the public domain.
