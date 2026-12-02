# Download the Census County Business Patterns county files (1998-2022)
# used by analysis/16_size_classes.R for establishment counts by size class.
# About 360 MB in total; not stored in the repository.
# Run from this folder: Rscript --vanilla download_cbp_raw.R
dir.create("cbp_raw", showWarnings = FALSE)
options(timeout = 600)
for (y in 1998:2022) {
  f <- sprintf("cbp%02dco.zip", y %% 100)
  dest <- file.path("cbp_raw", f)
  if (file.exists(dest)) next
  url <- sprintf("https://www2.census.gov/programs-surveys/cbp/datasets/%d/%s", y, f)
  message("Downloading ", url)
  download.file(url, dest, mode = "wb")
}
