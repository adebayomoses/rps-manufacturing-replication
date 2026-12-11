# Hold-out backtest of the preferred estimator's extrapolation.
# For adopters with at least 10 pre-adoption years, hold out the last H
# pre-adoption years, fit each state's trend on the earlier pre-adoption
# years (as the preferred estimator does), and predict the held-out years,
# which are still untreated. The mean prediction error (actual - predicted)
# estimates the bias of linear extrapolation over H years; a positive error
# means the projection overstates the decline, biasing the preferred
# estimate upwards. H = 5 and H = 8. Block bootstrap over states (499).
# Output: output/24_holdout_backtest.txt
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
set.seed(20261205)
sink("output/24_holdout_backtest.txt", split = TRUE)
emp <- fread("output/state_panel.csv")

holdout <- function(d, H, min_fit = 5L) {
  d <- copy(d)
  d <- d[!(g > 0 & year >= g)]                     # untreated years only
  d[, rel := fifelse(g > 0, year - g, NA_integer_)]
  d[, test := g > 0 & rel >= -H]                   # held-out pre-years
  nfit <- d[g > 0 & !test, .N, by = unit]
  d <- d[unit %in% c(d[g == 0, unique(unit)], nfit[N >= min_fit, unit])]
  m <- feols(y ~ 1 | unit[year] + year, d[test == FALSE], fixef.rm = "none")
  f <- fixef(m)
  t <- d[test == TRUE]
  t[, err := y - (f$unit[as.character(unit)] + f$year[as.character(year)] +
                  f[["unit[[year]]"]][as.character(unit)] * year)]
  t[, h := rel + H]                                # 0 = first held-out year
  list(mean = mean(t$err, na.rm = TRUE),
       by_h = t[, .(err = mean(err, na.rm = TRUE)), keyby = h],
       n = uniqueN(t$unit))
}
boot <- function(d, H, reps = 499) {
  d <- copy(d)[, unit := state]
  est <- holdout(d, H)
  states <- unique(d$state)
  bs <- replicate(reps, {
    pick <- sample(states, length(states), replace = TRUE)
    dd <- rbindlist(lapply(seq_along(pick), function(k)
      d[state == pick[k]][, unit := paste(state, k)]))
    tryCatch(holdout(dd, H)$mean, error = function(e) NA_real_)
  })
  list(est = est, se = sd(bs, na.rm = TRUE))
}
for (o in c("l_mfg", "l_ei")) {
  d <- emp[!is.na(get(o)), .(state, year, g, y = get(o))]
  for (H in c(5L, 8L)) {
    r <- boot(d, H)
    cat(sprintf("\n%s, hold out last %d pre-adoption years: mean error %.3f (SE %.3f), adopters = %d\n",
                o, H, r$est$mean, r$se, r$est$n))
    print(r$est$by_h, digits = 3)
  }
}
sink()
