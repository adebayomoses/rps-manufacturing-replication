# Selection without extrapolation: estimators without state trends, with
# and without Census-division-by-year effects.
#   A. Imputation estimator (Borusyak, Jaravel and Spiess 2024) WITHOUT
#      unit trends, ATT over event years 0-12, untreated model with year
#      effects or with division-by-year effects. This is the staggered-
#      adoption-robust analogue of TWFE / Callaway-Sant'Anna and does not
#      extrapolate any trend.
#   B. TWFE with and without division-by-year effects (as in script 25, F).
# Output: output/35_divyear_notrends.txt
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
set.seed(20261213)
sink("output/35_divyear_notrends.txt", split = TRUE)

div <- c(CT=1,ME=1,MA=1,NH=1,RI=1,VT=1,NJ=2,NY=2,PA=2,IL=3,IN=3,MI=3,OH=3,
         WI=3,IA=4,KS=4,MN=4,MO=4,NE=4,ND=4,SD=4,DE=5,DC=5,FL=5,GA=5,MD=5,
         NC=5,SC=5,VA=5,WV=5,AL=6,KY=6,MS=6,TN=6,AR=7,LA=7,OK=7,TX=7,AZ=8,
         CO=8,ID=8,MT=8,NV=8,NM=8,UT=8,WY=8,AK=9,CA=9,HI=9,OR=9,WA=9)
emp <- fread("output/state_panel.csv")
emp[, division := div[state]]

impute <- function(d, divyear = FALSE) {
  d <- copy(d)
  d[, rel := fifelse(g > 0, year - g, NA_integer_)]
  d[, treated := g > 0 & year >= g]
  d[, dy := paste(division, year)]
  fe <- if (divyear) "unit + dy" else "unit + year"
  m <- feols(as.formula(paste("y ~ 1 |", fe)), d[treated == FALSE], fixef.rm = "none")
  f <- fixef(m)
  t <- d[treated == TRUE & rel <= 12]
  tf <- if (divyear) f$dy[t$dy] else f$year[as.character(t$year)]
  tau <- t$y - (f$unit[as.character(t$unit)] + tf)
  ok <- !is.na(tau)
  list(att12 = mean(tau[ok]), n = uniqueN(t$unit[ok]))
}
boot <- function(d, reps = 499, divyear = FALSE) {
  d <- copy(d)[, unit := state]
  est <- impute(d, divyear)
  states <- unique(d$state)
  bs <- replicate(reps, {
    pick <- sample(states, length(states), replace = TRUE)
    dd <- rbindlist(lapply(seq_along(pick), function(k)
      d[state == pick[k]][, unit := paste(state, k)]))
    tryCatch(impute(dd, divyear)$att12, error = function(e) NA_real_)
  })
  c(est = est$att12, se = sd(bs, na.rm = TRUE), n = est$n)
}
pct <- function(x) 100 * (exp(x) - 1)
cat("== A. Imputation without state trends, ATT(0-12), block bootstrap SE (499) ==\n")
for (o in c("l_mfg", "l_ei")) {
  d <- emp[!is.na(get(o)), .(state, year, g, division, y = get(o))]
  for (dv in c(FALSE, TRUE)) {
    r <- boot(d, divyear = dv)
    cat(sprintf("%-6s %-26s %7.4f (%.4f) = %+.1f%%  adopters = %d\n", o,
                if (dv) "division-by-year effects" else "year effects",
                r[["est"]], r[["se"]], pct(r[["est"]]), r[["n"]]))
  }
}
cat("\n== B. TWFE, state-clustered SE ==\n")
for (o in c("l_mfg", "l_ei")) for (fe in c("state + year", "state + division^year")) {
  ct <- coeftable(feols(as.formula(paste(o, "~ rps_adoption |", fe)), emp, cluster = ~ state))["rps_adoption", ]
  cat(sprintf("%-6s %-22s %7.4f (%.4f) p = %.3f = %+.1f%%\n", o, fe, ct[1], ct[2], ct[4], pct(ct[1])))
}
sink()
