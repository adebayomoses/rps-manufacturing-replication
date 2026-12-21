# Run every analysis script in dependency order.
# Run from this folder: Rscript --vanilla run_all.R
# Script 07 needs BEA and EIA API keys (see README); its outputs are already
# in ../data, so it is skipped unless you set REFETCH <- TRUE.
# Scripts 16 and 38a need the Census files in ../data/cbp_raw (download_cbp_raw.R).
REFETCH <- FALSE
scripts <- c(
  "04_state_level.R",        # state panel, Callaway-Sant'Anna
  "05_state_trends.R",       # state-specific trends
  "01_border_pairs.R",       # border-pair TWFE
  "02_event_study.R",        # clean-pair event study
  "03_trends_intensive.R",   # county trends, high-target era
  if (REFETCH) "07_fetch_bea_eia.R",
  "08_output_prices.R",      # real GDP and prices to 2025
  "06_honestdid.R",          # HonestDiD on CS and border event studies
  "09_recession.R",
  "10_imputation.R",
  "11_imputation_trends.R",  # border imputation with pre-adoption trends
  "12_descriptives.R",       # Table 1, Figures 1 and A4
  "13_inference_mde.R",      # wild bootstrap, MDEs
  "14_robustness_extra.R",
  "15_establishments.R",
  if (dir.exists("../data/cbp_raw") &&
      length(list.files("../data/cbp_raw", "\\.zip$")) == 25) c("16_size_classes.R", "38a_exposed_industries_data.R"),
  "17_state_imputation.R",   # preferred estimator (state imputation)
  "18_data_diagnostics.R",
  "19_imputation_figure.R",  # Figure 3 without bands
  "19b_figure3_bands.R",     # Figure 3 (needs 11, 17)
  "20_honestdid_imputation.R", # Table 4 state rows, Figure 2
  "21_triple_difference.R",    # Figure A5, Table A3
  "22_preferred_robustness.R", # Table A2 (placebo, weights, samples)
  "23_honestdid_calibration.R",# breakdown values; Table 5 rows 11-12
  "24_holdout_backtest.R",     # Table A2 (hold-out test)
  "25_regional_checks.R",      # Table A2 (division-year, South, Texas, timing, leave-one-out)
  "26_preferred_recession_1997.R", # Table A4 rows 2-7, 1997+ design, Figure A1, division clustering
  "27_factor_models.R",        # Table A4 factor models, Figure A2 (needs fect)
  "28_bls_ces_check.R",        # BLS CES cross-check (downloads once from the BLS API)
  "29_referee_round2.R",       # Figure A3, exact breakdowns, Table A4 factor and 1997+ rows (needs 20, 27)
  "29b_factor_placebo.R",      # Table A4 out-of-sample factor placebo (needs 27)
  "30_referee_round3.R",        # Table A2 bias-corrected rows, wave differences, pre-trend curvature (needs 20)
  "31_onesided_bounds.R",      # Section 6.2 one-sided smoothness bounds (needs 20)
  "32_quadratic_projection.R", # Section 6.2 footnote, quadratic projection (needs 20)
  "33_waves_voluntary.R",      # Table A2 wave and voluntary-goal rows
  "34_jobs_balanced_nyt.R",    # job conversions, balanced event window, not-yet-treated CS
  "35_divyear_notrends.R",     # estimators without trends, division-by-year effects
  "36_synthetic_did.R",        # synthetic difference-in-differences, hold-out test
  "37_sdid_placebo_se.R",      # its placebo-based standard errors (reads script 36)
  "38b_exposed_industries.R",  # most electricity-intensive industries, Table A6 (reads script 36)
  if (file.exists("../data/efsy_raw/efsy_state_manufacturing.csv")) "38c_exposed_long_data.R",
  "38d_exposed_long.R",        # the same from 1990, employment only, Table A7
  "39_overlapping_policies.R", # restructuring, RGGI and AB 32, Table A8
  "39b_overlap_sdid_checks.R", # its synthetic DiD estimates and hold-outs (reads scripts 36, 37, 39)
  "40_quadratic_holdout.R",    # hold-out test of the quadratic projection
  "41_right_to_work.R",        # right-to-work laws, Table A9 (reads scripts 01, 11, 36, 37, 39)
  "42_starting_conditions.R",  # starting conditions in 1990, Table A10
  "43_state_establishments_preferred.R" # state plant counts, Table A5, Panels D-F (reads script 17)
)
dir.create("output", showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")
for (s in scripts) {
  message("== ", s)
  st <- system2(rscript, c("--vanilla", s))
  if (st != 0) stop(s, " failed")
}
message("All scripts finished.")
