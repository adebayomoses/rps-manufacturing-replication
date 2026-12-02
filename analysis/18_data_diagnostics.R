# County-data diagnostics requested by reviewers.
#   A. How much of the 2017-2022 county data comes from filled cells, by
#      industry group and by the state's RPS status.
#   B. Border estimates dropping every county-year that includes a filled
#      cell, for manufacturing, energy-intensive and primary metals, with and
#      without county trends (the pair-by-year version is in script 02).
# Output: output/18_data_diagnostics.txt, output/filled_cell_shares.csv
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
sink("output/18_data_diagnostics.txt", split = TRUE)

p <- as.data.table(readRDS("../data/county_manufacturing_panel.rds"))
g_of <- unique(fread("output/state_panel.csv")[, .(state, g)])
p <- merge(p, g_of, by = "state", all.x = TRUE)
p[, rps_group := fifelse(is.na(g), "excluded (Iowa)",
                         fifelse(g > 0, "adopting", "never-adopting"))]
p[, ind_group := fcase(industry == "manufacturing", "manufacturing (total)",
                       industry == "energy_intensive", "energy-intensive",
                       industry == "other_manufacturing", "other manufacturing",
                       default = "three-digit subsector")]

cat("== A. Filled cells, 2017-2022 ==\n")
cat("cells = share of county-industry-years flagged emp_imputed;",
    "employment = share of employment in flagged county-years.\n\n")
sh <- p[year >= 2017 & !is.na(emp),
        .(cells = mean(emp_imputed %in% TRUE),
          employment = sum(emp[emp_imputed %in% TRUE]) / sum(emp)),
        by = .(ind_group, rps_group)][order(ind_group, rps_group)]
print(sh, digits = 3)
cat("\nBy year, energy-intensive:\n")
print(dcast(p[year >= 2017 & industry == "energy_intensive" & !is.na(emp),
              .(cells = round(mean(emp_imputed %in% TRUE), 3)),
              by = .(year, rps_group)], year ~ rps_group, value.var = "cells"))
fwrite(sh, "output/filled_cell_shares.csv")

cat("\n== B. Border estimates dropping filled county-years ==\n")
b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
b <- b[!is.na(emp)][, ly := log1p(emp)]
cl <- ~ state + border
fmt <- function(m) {
  ct <- coeftable(m)["rps_adoption", ]
  star <- ifelse(ct[4] < 0.05, "*", ifelse(ct[4] < 0.10, "+", ""))
  sprintf("%.3f%s (%.3f) n=%s", ct[1], star, ct[2],
          format(nobs(m), big.mark = ","))
}
out <- rbindlist(lapply(c("manufacturing", "energy_intensive", "331"), function(i) {
  d <- b[industry == i]
  dk <- d[emp_imputed %in% FALSE]
  data.table(
    industry = i,
    pair_fe_all = fmt(feols(ly ~ rps_adoption | geoid + pair_id^year, d, cluster = cl)),
    pair_fe_nofill = fmt(feols(ly ~ rps_adoption | geoid + pair_id^year, dk, cluster = cl)),
    trends_all = fmt(feols(ly ~ rps_adoption | geoid[year] + pair_id^year, d, cluster = cl)),
    trends_nofill = fmt(feols(ly ~ rps_adoption | geoid[year] + pair_id^year, dk, cluster = cl)))
}))
print(t(out))
sink()
