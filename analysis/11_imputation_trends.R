# Imputation estimator with unit-specific linear trends, by hand
# (Borusyak, Jaravel and Spiess 2024; didimputation cannot fit unit trends).
# Step 1: on untreated observations only, fit
#   ly = a_unit + b_unit * year + c_pair,year + e.
# Step 2: predict untreated outcomes for treated observations; the effect is
#   the mean of actual minus predicted (overall and by event year).
# Trends are fitted on pre-adoption years of treated units, so they cannot
# absorb the effect. Standard errors: block bootstrap over border segments.
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
set.seed(20261113)
sink("output/11_imputation_trends.txt", split = TRUE)

b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
b <- b[!is.na(emp) & industry %in% c("manufacturing", "energy_intensive",
                                      "331")]
b[, ly := log1p(emp)]
adopt <- b[rps_adoption == 1, .(adopt_year = min(year)), by = state]
b <- merge(b, adopt, by = "state", all.x = TRUE)
na <- setNames(adopt$adopt_year, adopt$state)
b[, nbr_adopt_year := na[neighbor_state]]
b[, g := fifelse(is.na(adopt_year), 0L, as.integer(adopt_year))]
b <- b[g == 0 | g > 1990]
b[, treated_obs := g > 0 & year >= g]
b[, rel := fifelse(g > 0, year - g, NA_integer_)]

samples <- list(
  clean = b[(g %between% c(1995, 2015) & is.na(nbr_adopt_year)) |
              (g == 0 & nbr_adopt_year %between% c(1995, 2015))],
  all = b
)

impute <- function(d, trend) {
  # d: one industry; columns unit, pairyear, year, ly, treated_obs, rel
  u <- d[treated_obs == FALSE]
  f <- if (trend) ly ~ 0 | unit[year] + pairyear else ly ~ 0 | unit + pairyear
  m <- feols(f, data = u, fixef.rm = "none")
  fe <- fixef(m)
  t <- d[treated_obs == TRUE]
  a <- fe$unit[as.character(t$unit)]
  c <- fe$pairyear[as.character(t$pairyear)]
  yhat <- a + c
  if (trend) yhat <- yhat + fe[["unit[[year]]"]][as.character(t$unit)] * t$year
  tau <- t$ly - yhat
  ok <- !is.na(tau)
  list(att = mean(tau[ok]), n = sum(ok),
       by_rel = tapply(tau[ok], pmin(t$rel[ok], 12L), mean))
}

prep <- function(d) {
  d <- copy(d)
  d[, unit := paste(draw, pair_id, side)]
  d[, pairyear := paste(draw, pair_id, year)]
  d
}
boot <- function(d, trend, reps) {
  borders <- unique(d$border)
  est <- impute(prep(d[, draw := 0L]), trend)
  bs <- replicate(reps, {
    pick <- sample(borders, length(borders), replace = TRUE)
    dd <- rbindlist(lapply(seq_along(pick), function(k)
      d[border == pick[k]][, draw := k]))
    impute(prep(dd), trend)$att
  })
  list(est = est, se = sd(bs, na.rm = TRUE))
}

reps <- c(clean = 999L, all = 999L)
out <- list()
evt <- list()
for (s in names(samples)) {
  for (i in c("manufacturing", "energy_intensive", "331")) {
    for (trend in c(FALSE, TRUE)) {
      r <- boot(samples[[s]][industry == i], trend, reps[[s]])
      cat(sprintf("%-6s %-17s trends=%-5s ATT = %7.3f (boot SE %.3f)  n = %d\n",
                  s, i, trend, r$est$att, r$se, r$est$n))
      out[[length(out) + 1]] <- data.table(sample = s, industry = i,
                                           unit_trends = trend,
                                           att = r$est$att, se = r$se,
                                           n_treated = r$est$n)
      if (s == "clean") {
        evt[[length(evt) + 1]] <- data.table(
          industry = i, unit_trends = trend,
          rel = as.integer(names(r$est$by_rel)),
          att = as.numeric(r$est$by_rel))
      }
    }
  }
}
fwrite(rbindlist(out), "output/imputation_trends_att.csv")
ev <- rbindlist(evt)
fwrite(ev, "output/imputation_trends_event.csv")
cat("\nClean pairs, effect by year since adoption (point estimates):\n")
print(dcast(ev, rel ~ industry + unit_trends, value.var = "att"),
      digits = 2)
sink()
