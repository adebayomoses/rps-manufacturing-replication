# Build the county manufacturing panel and the border-pair panel for the
# paper (Part B), using the cbppanel package. Run from this folder:
#   Rscript --vanilla build_county_data.R
# Downloads are cached by cbppanel, so re-running is fast.

library(cbppanel)

years <- 1990:2022
t0 <- Sys.time()

message("Building county manufacturing panel ...")
county <- cbp_county_panel(years, detail = TRUE)
saveRDS(county, "county_manufacturing_panel.rds")
message("County panel: ", nrow(county), " rows, ",
        length(unique(county$geoid)), " counties")

message("Building border-pair panel ...")
border <- build_border_panel(
  years,
  industries = c("manufacturing", "energy_intensive", "other_manufacturing",
                 "322", "324", "325", "327", "331"),
  panel = county
)
saveRDS(border, "border_pair_panel.rds")
message("Border panel: ", nrow(border), " rows, ",
        length(unique(border$pair_id)), " pairs, ",
        length(unique(border$border)), " state borders")

writeLines(c(
  paste("Built:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("cbppanel", utils::packageVersion("cbppanel")),
  paste("rpspanel", utils::packageVersion("rpspanel")),
  capture.output(print(cbp_cache_list()))
), "build_log.txt")
message("Done in ", round(difftime(Sys.time(), t0, units = "mins"), 1),
        " minutes")
