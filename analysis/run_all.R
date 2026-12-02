# Run every analysis script in dependency order.
# Run from this folder: Rscript --vanilla run_all.R
# Script 07 needs BEA and EIA API keys (see README); its outputs are already
# in ../data, so it is skipped unless you set REFETCH <- TRUE.
# Script 16 needs the Census files in ../data/cbp_raw (download_cbp_raw.R).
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
  "12_descriptives.R",       # Table 1, Figures 1-2
  "13_inference_mde.R",      # wild bootstrap, MDEs
  "14_robustness_extra.R",
  "15_establishments.R",
  if (dir.exists("../data/cbp_raw") &&
      length(list.files("../data/cbp_raw", "\\.zip$")) == 25) "16_size_classes.R",
  "17_state_imputation.R",   # preferred estimator (state imputation)
  "18_data_diagnostics.R",
  "19_imputation_figure.R",  # Figure 4
  "20_honestdid_imputation.R" # Table 3 state rows, Figure 3
)
dir.create("output", showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")
for (s in scripts) {
  message("== ", s)
  st <- system2(rscript, c("--vanilla", s))
  if (st != 0) stop(s, " failed")
}
message("All scripts finished.")
