# Referee checks on the preferred estimator (imputation with pre-adoption
# trends, event years 0-12; same estimator as scripts 17 and 30).
#   A. The estimate by adoption wave: early (adopted 1997-2003), main
#      (2004-2009) and late (2010 or later). The model is fitted once on all
#      untreated observations; only the averaging differs.
#   B. Dropping the states with voluntary renewable goals (Indiana, North
#      Dakota, Oklahoma, South Dakota, Utah) from the never-adopting group.
#   C. Weight of each adopter in the average (number of post-adoption years
#      0-12 it contributes).
#   D. Table 5 row: TWFE and TWFE with state trends without the
#      voluntary-goal states.
# Block bootstrap over states, 999 draws.
# Output: output/33_waves_voluntary.txt
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
set.seed(20261211)
sink("output/33_waves_voluntary.txt", split = TRUE)
emp <- fread("output/state_panel.csv")
voluntary <- c("IN", "ND", "OK", "SD", "UT")

impute <- function(d, min_pre = 5L) {          # preferred estimator (script 17)
  d <- copy(d)[, rel := fifelse(g > 0, year - g, NA_integer_)][, treated := g > 0 & year >= g]
  npre <- d[g > 0 & !treated, .N, by = unit]
  d <- d[unit %in% c(d[g == 0, unique(unit)], npre[N >= min_pre, unit])]
  m <- feols(y ~ 1 | unit[year] + year, d[treated == FALSE], fixef.rm = "none")
  f <- fixef(m); t <- d[treated == TRUE & rel <= 12]
  t[, tau := y - (f$unit[as.character(unit)] + f$year[as.character(year)] +
                  f[["unit[[year]]"]][as.character(unit)] * year)]
  t[!is.na(tau)]
}
wave_of <- function(g) fifelse(g <= 2003, "early", fifelse(g <= 2009, "main", "late"))
stats <- function(d) {
  t <- impute(d)[, wave := wave_of(g)]
  c(all = mean(t$tau), early = t[wave == "early", mean(tau)],
    main = t[wave == "main", mean(tau)], late = t[wave == "late", mean(tau)])
}
boot <- function(d, f, reps = 999) {
  est <- f(d); st <- unique(d$state)
  bs <- matrix(replicate(reps, {
    pk <- sample(st, length(st), TRUE)
    b <- rbindlist(lapply(seq_along(pk), function(k) d[state == pk[k]][, unit := paste(state, k)]))
    tryCatch(f(b), error = function(e) rep(NA_real_, length(est)))
  }), nrow = reps, byrow = TRUE)
  se <- apply(bs, 2, sd, na.rm = TRUE)
  data.table(quantity = names(est), est = est, se = se,
             pct = 100 * (exp(est) - 1),
             lo = 100 * (exp(est - 1.96 * se) - 1), hi = 100 * (exp(est + 1.96 * se) - 1))
}

for (o in c("l_mfg", "l_ei")) {
  d <- emp[!is.na(get(o)), .(state, year, g, rps_adoption, y = get(o))][, unit := state]
  cat("\n==", o, "==\n")
  t <- impute(d)[, wave := wave_of(g)]
  cat("A. Adopters and treated observations by wave:\n")
  print(t[, .(states = uniqueN(state), obs = .N), keyby = wave])
  print(boot(d, stats), digits = 3)
  cat("B. Without voluntary-goal states in the control group:\n")
  dv <- d[!state %in% voluntary]
  print(boot(dv, function(x) c(all = mean(impute(x)$tau))), digits = 3)
  tw <- feols(y ~ rps_adoption | state + year, d, cluster = ~state)
  twv <- feols(y ~ rps_adoption | state + year, dv, cluster = ~state)
  cat(sprintf("TWFE: all controls %.4f (%.4f); without voluntary-goal states %.4f (%.4f)\n",
              coef(tw)[1], se(tw)[1], coef(twv)[1], se(twv)[1]))
  if (o == "l_mfg") {
    cat("C. Post-adoption years (0-12) contributed by each adopter:\n")
    w <- t[, .(years = .N, g = g[1]), by = state][order(years)]
    print(w[years < 13])
    cat(sprintf("Adopters with all 13 years: %d of %d\n", w[years == 13, .N], nrow(w)))
  }
}
cat("
D. Table 5 row, without voluntary-goal states:
")
for (o in c("l_mfg", "l_ei")) {
  dv <- emp[!state %in% voluntary]
  m1 <- feols(as.formula(paste(o, "~ rps_adoption | state + year")), dv, cluster = ~state)
  m2 <- feols(as.formula(paste(o, "~ rps_adoption | state[year] + year")), dv, cluster = ~state)
  cat(sprintf("%s TWFE %.4f (%.4f) p=%.3f; + state trends %.4f (%.4f) p=%.3f
", o,
              coef(m1)[1], se(m1)[1], pvalue(m1)[1], coef(m2)[1], se(m2)[1], pvalue(m2)[1]))
}
sink()
