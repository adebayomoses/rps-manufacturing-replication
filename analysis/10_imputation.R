# Imputation estimator (Borusyak, Jaravel and Spiess 2024) for the border
# pairs. The untreated outcome is fitted on untreated observations only
# (never-adopting side, and adopting side before adoption), so unit trends
# are estimated from pre-adoption years and cannot absorb the effect.
# Settles the clean-pair energy-intensive result that flipped sign with
# whole-period county trends (09_recession.R).
suppressPackageStartupMessages({
  library(didimputation)
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
sink("output/10_imputation.txt", split = TRUE)

b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
b <- b[!is.na(emp) & industry %in% c("manufacturing", "energy_intensive",
                                      "other_manufacturing", "331")]
b[, ly := log1p(emp)]
adopt <- b[rps_adoption == 1, .(adopt_year = min(year)), by = state]
b <- merge(b, adopt, by = "state", all.x = TRUE)
na <- setNames(adopt$adopt_year, adopt$state)
b[, nbr_adopt_year := na[neighbor_state]]
b[, unit := as.integer(factor(paste(pair_id, side)))]
b[, g := fifelse(is.na(adopt_year), 0L, as.integer(adopt_year))]
b[, pairyear := as.integer(factor(paste(pair_id, year)))]
# Units treated from the start have no untreated years: drop
b <- b[g == 0 | g > 1990]

samples <- list(
  clean = b[(g %between% c(1995, 2015) & is.na(nbr_adopt_year)) |
              (g == 0 & nbr_adopt_year %between% c(1995, 2015))],
  all = b
)
run <- function(d, trend, horizon = FALSE) {
  fs <- if (trend) ~ 0 | unit[year] + pairyear else ~ 0 | unit + pairyear
  did_imputation(data = as.data.frame(d), yname = "ly", gname = "g",
                 tname = "year", idname = "unit", first_stage = fs,
                 horizon = if (horizon) 0:12 else NULL,
                 pretrends = if (horizon) -8:-1 else NULL,
                 cluster_var = "state")
}
res <- list()
for (s in names(samples)) {
  for (i in c("manufacturing", "energy_intensive", "other_manufacturing",
              "331")) {
    for (trend in c(FALSE, TRUE)) {
      d <- samples[[s]][industry == i]
      r <- tryCatch(as.data.table(run(d, trend)),
                    error = function(e) data.table(term = "error",
                                                   estimate = NA_real_,
                                                   std.error = NA_real_,
                                                   msg = conditionMessage(e)))
      r[, `:=`(sample = s, industry = i, unit_trends = trend)]
      res[[length(res) + 1]] <- r
      cat(sprintf("%-6s %-20s trends=%-5s ATT = %7.3f (SE %.3f)\n", s, i,
                  trend, r$estimate[1], r$std.error[1]))
    }
  }
}
att <- rbindlist(res, fill = TRUE)
fwrite(att, "output/imputation_att.csv")

cat("\n== Event study: clean pairs, energy-intensive and manufacturing ==\n")
es <- rbindlist(lapply(c("manufacturing", "energy_intensive"), function(i) {
  rbindlist(lapply(c(FALSE, TRUE), function(trend) {
    r <- as.data.table(run(samples$clean[industry == i], trend,
                           horizon = TRUE))
    r[, `:=`(industry = i, unit_trends = trend)]
  }))
}))
fwrite(es, "output/imputation_event_study.csv")
print(es[, .(industry, unit_trends, term, estimate = round(estimate, 3),
             se = round(std.error, 3))], nrows = 200)
cat("\nJoint pre-trend tests (Wald, leads -8..-1):\n")
for (i in unique(es$industry)) for (tr in c(FALSE, TRUE)) {
  p <- es[industry == i & unit_trends == tr & as.integer(term) < 0]
  w <- sum((p$estimate / p$std.error)^2)
  cat(sprintf("%-18s trends=%-5s chi2(%d) = %.1f, p = %.3f (ignores covariance)\n",
              i, tr, nrow(p), w, pchisq(w, nrow(p), lower.tail = FALSE)))
}
sink()
