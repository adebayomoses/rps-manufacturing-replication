# Robustness of the preferred estimator (state imputation, trends fitted on
# pre-adoption years only, average over event years 0-12; script 17).
#   A. Backtest: for states that adopted in 2004 or later, pretend they
#      adopted in 1997, fit their trends on 1990-1996 only, and compare the
#      projection with their actual (still untreated) outcomes in 1997 up to
#      the year before true adoption. A good extrapolation gives about zero.
#   B. Placebo: assign fake adoption dates to half of the never-adopting
#      states, 500 times, and re-estimate on never-adopters only.
#   C. Weighting by each adopter's employment in the year before adoption.
#   D. Dropping DC; dropping Kansas and West Virginia (repealed 2015);
#      dropping all states that repealed (also Montana and Texas).
#   E. Employment years 1990-2016 only (before the county data change).
#   F. Employment-weighted TWFE and state-trend regressions.
# Output: output/22_preferred_robustness.txt, preferred_robustness.csv
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
set.seed(20261204)
sink("output/22_preferred_robustness.txt", split = TRUE)

emp <- fread("output/state_panel.csv")
bea <- fread("output/state_panel_bea_eia.csv")
outcomes <- list(
  l_mfg     = emp[, .(state, year, g, y = l_mfg, w0 = mfg)],
  l_ei      = emp[, .(state, year, g, y = l_ei, w0 = mfg)],
  l_gdp_mfg = bea[, .(state, year, g, y = l_gdp_mfg)]
)
outcomes <- lapply(outcomes, function(d) d[!is.na(y) & is.finite(y)])
# Weight: adopter's manufacturing employment in the year before adoption.
wpre <- emp[g > 0 & year == g - 1L, .(state, wt = mfg)]
outcomes <- lapply(outcomes, function(d) merge(d, wpre, by = "state", all.x = TRUE))

impute <- function(d, trend = TRUE, min_pre = 5L, weighted = FALSE) {
  d <- copy(d)
  d[, rel := fifelse(g > 0, year - g, NA_integer_)]
  d[, treated := g > 0 & year >= g]
  if (trend) {
    npre <- d[g > 0 & !treated, .N, by = unit]
    d <- d[unit %in% c(d[g == 0, unique(unit)], npre[N >= min_pre, unit])]
  }
  fe <- if (trend) "unit[year] + year" else "unit + year"
  m <- feols(as.formula(paste("y ~ 1 |", fe)), d[treated == FALSE],
             fixef.rm = "none")
  f <- fixef(m)
  t <- d[treated == TRUE]
  yhat <- f$unit[as.character(t$unit)] + f$year[as.character(t$year)]
  if (trend) yhat <- yhat + f[["unit[[year]]"]][as.character(t$unit)] * t$year
  t[, tau := y - yhat]
  t <- t[!is.na(tau) & rel <= 12]
  w <- if (weighted) t$wt else rep(1, nrow(t))
  list(att12 = sum(w * t$tau) / sum(w),
       by_rel = t[, .(att = mean(tau)), keyby = rel],
       n_adopters = uniqueN(t$unit))
}

boot <- function(d, reps = 499, ...) {
  d <- copy(d)[, unit := state]
  args <- list(...)  # captured here: inside replicate(), ... would not reach impute()
  est <- do.call(impute, c(list(d), args))
  states <- unique(d$state)
  bs <- replicate(reps, {
    pick <- sample(states, length(states), replace = TRUE)
    dd <- rbindlist(lapply(seq_along(pick), function(k)
      d[state == pick[k]][, unit := paste(state, k)]))
    tryCatch(do.call(impute, c(list(dd), args))$att12, error = function(e) NA_real_)
  })
  list(est = est, se = sd(bs, na.rm = TRUE))
}
res <- list()
row <- function(label, o, r) {
  cat(sprintf("%-42s %-10s %7.3f (%.3f)  adopters = %d\n", label, o,
              r$est$att12, r$se, r$est$n_adopters))
  res[[length(res) + 1]] <<- data.table(check = label, outcome = o,
    att12 = r$est$att12, se = r$se, adopters = r$est$n_adopters)
}

# ---- A. Backtest --------------------------------------------------------------
cat("== A. Backtest: trends fitted on 1990-1996, projected to the years before",
    "true adoption (adopters of 2004 or later) ==\n")
bt <- function(d) {
  d <- d[!(g > 0 & year >= g)]                  # keep untreated years only
  d <- d[g == 0 | g >= 2004]
  d[g > 0, g := 1997L]
  d
}
for (tr in c(FALSE, TRUE)) {
  r <- boot(bt(outcomes$l_mfg), trend = tr)
  row(paste("Backtest, mean error,", if (tr) "trends" else "no trends"), "l_mfg", r)
  if (tr) { cat("Mean error by horizon (years since 1997):\n"); print(r$est$by_rel, digits = 3) }
}

# ---- B. Placebo on never-adopters ---------------------------------------------
cat("\n== B. Placebo: fake adoption dates for never-adopting states ==\n")
nev <- outcomes$l_mfg[g == 0][, unit := state]
gs <- unique(emp[g > 0, .(state, g)])$g
ns <- unique(nev$state)
pl <- replicate(500, {
  d <- copy(nev)
  fake <- sample(ns, floor(length(ns) / 2))
  gmap <- setNames(sample(gs, length(fake), replace = TRUE), fake)
  d[state %in% fake, g := gmap[state]]
  tryCatch(impute(d, trend = TRUE)$att12, error = function(e) NA_real_)
})
cat(sprintf("500 placebo draws (%d never-adopting states, half given fake dates):\n",
            length(ns)))
cat(sprintf("  mean = %.3f, SD = %.3f, 2.5%%-97.5%% = [%.3f, %.3f]\n",
            mean(pl, na.rm = TRUE), sd(pl, na.rm = TRUE),
            quantile(pl, 0.025, na.rm = TRUE), quantile(pl, 0.975, na.rm = TRUE)))
cat(sprintf("  share of draws with |estimate| > 1.96 x 0.042: %.3f\n",
            mean(abs(pl) > 1.96 * 0.042, na.rm = TRUE)))
fwrite(data.table(placebo_att12 = pl), "output/placebo_never_adopters.csv")

# ---- C-E. Weighting, sample restrictions --------------------------------------
cat("\n== C-E. Preferred estimator, ATT(0-12), bootstrap SE (499) ==\n")
for (o in names(outcomes)) row("Baseline", o, boot(outcomes[[o]]))
for (o in c("l_mfg", "l_ei"))
  row("Weighted by pre-adoption employment", o,
      boot(outcomes[[o]], weighted = TRUE))
row("Drop DC", "l_mfg", boot(outcomes$l_mfg[state != "DC"]))
row("Drop Kansas and West Virginia", "l_mfg",
    boot(outcomes$l_mfg[!state %in% c("KS", "WV")]))
row("Drop all repealing states (KS, WV, MT, TX)", "l_mfg",
    boot(outcomes$l_mfg[!state %in% c("KS", "WV", "MT", "TX")]))
row("Employment 1990-2016 only", "l_mfg", boot(outcomes$l_mfg[year <= 2016]))
row("Employment 1990-2016 only", "l_ei", boot(outcomes$l_ei[year <= 2016]))
fwrite(rbindlist(res), "output/preferred_robustness.csv")

# ---- F. Employment-weighted regressions ---------------------------------------
cat("\n== F. Weighted by 1990 manufacturing employment (TWFE; state trends) ==\n")
w90 <- emp[year == 1990, .(state, w90 = mfg)]
ew <- merge(emp, w90, by = "state")
fm <- list(
  twfe   = feols(l_mfg ~ rps_adoption | state + year, ew, weights = ~ w90, cluster = ~ state),
  trends = feols(l_mfg ~ rps_adoption | state[year] + year, ew, weights = ~ w90, cluster = ~ state),
  twfe_ei   = feols(l_ei ~ rps_adoption | state + year, ew, weights = ~ w90, cluster = ~ state),
  trends_ei = feols(l_ei ~ rps_adoption | state[year] + year, ew, weights = ~ w90, cluster = ~ state))
etable(fm, digits = 3, fitstat = ~ n)
cat("\nPre-1997 divergence, weighted by 1990 employment:\n")
pre <- ew[year <= 1996][, `:=`(adopter = as.integer(g > 0), t0 = year - 1990)]
print(coeftable(feols(l_mfg ~ adopter:t0 | state + year, pre, weights = ~ w90,
                      cluster = ~ state)), digits = 3)
sink()
