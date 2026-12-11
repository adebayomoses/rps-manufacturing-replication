# Further checks on the preferred estimator (state imputation with trends
# fitted on pre-adoption years, average over event years 0-12):
#   A. Census-division-by-year effects in the untreated model, so adopters
#      are compared only with never-adopters in the same division.
#   B. Dropping the South (Census region 3), where most never-adopters are.
#   C. Dropping Texas (capacity standard, quickly non-binding).
#   D. Treatment dated from the first compliance year.
#   E. Leave-one-adopter-out.
#   F. TWFE and state-trend regressions with division-by-year effects.
# Output: output/25_regional_checks.txt, regional_checks.csv
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
set.seed(20261206)
sink("output/25_regional_checks.txt", split = TRUE)

div <- c(CT=1,ME=1,MA=1,NH=1,RI=1,VT=1,NJ=2,NY=2,PA=2,IL=3,IN=3,MI=3,OH=3,
         WI=3,IA=4,KS=4,MN=4,MO=4,NE=4,ND=4,SD=4,DE=5,DC=5,FL=5,GA=5,MD=5,
         NC=5,SC=5,VA=5,WV=5,AL=6,KY=6,MS=6,TN=6,AR=7,LA=7,OK=7,TX=7,AZ=8,
         CO=8,ID=8,MT=8,NV=8,NM=8,UT=8,WY=8,AK=9,CA=9,HI=9,OR=9,WA=9)
south <- names(div)[div %in% 5:7]
emp <- fread("output/state_panel.csv")
emp[, division := div[state]]

# First compliance year (as in script 14).
fc <- as.data.table(rpspanel::rps_stringency(1990:2022, method = "adoption",
                                             adopt_from = "first_compliance"))
gfc <- fc[rps_adoption == 1, .(g_fc = min(year)), by = state]
emp <- merge(emp, gfc, by = "state", all.x = TRUE)
emp[is.na(g_fc) | g == 0, g_fc := 0L]

impute <- function(d, divyear = FALSE, min_pre = 5L) {
  d <- copy(d)
  d[, rel := fifelse(g > 0, year - g, NA_integer_)]
  d[, treated := g > 0 & year >= g]
  npre <- d[g > 0 & !treated, .N, by = unit]
  d <- d[unit %in% c(d[g == 0, unique(unit)], npre[N >= min_pre, unit])]
  d[, dy := paste(division, year)]
  fe <- if (divyear) "unit[year] + dy" else "unit[year] + year"
  m <- feols(as.formula(paste("y ~ 1 |", fe)), d[treated == FALSE],
             fixef.rm = "none")
  f <- fixef(m)
  t <- d[treated == TRUE & rel <= 12]
  tf <- if (divyear) f$dy[t$dy] else f$year[as.character(t$year)]
  tau <- t$y - (f$unit[as.character(t$unit)] + tf +
                f[["unit[[year]]"]][as.character(t$unit)] * t$year)
  ok <- !is.na(tau)
  list(att12 = mean(tau[ok]), n = uniqueN(t$unit[ok]), units = unique(t$unit[ok]))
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
  cat(sprintf("%-40s %-6s %7.3f (%.3f)  adopters = %d\n", label, o,
              r$est$att12, r$se, r$est$n))
  res[[length(res) + 1]] <<- data.table(check = label, outcome = o,
    att12 = r$est$att12, se = r$se, adopters = r$est$n)
}
cat("== Preferred estimator, ATT(0-12), block bootstrap SE (499) ==\n")
for (o in c("l_mfg", "l_ei")) {
  d <- emp[!is.na(get(o)), .(state, year, g, g_fc, division, y = get(o))]
  row("Baseline", o, boot(d))
  row("Division-by-year effects", o, boot(d, divyear = TRUE))
  row("Drop the South", o, boot(d[!state %in% south]))
  row("Drop Texas", o, boot(d[state != "TX"]))
  row("Treatment from first compliance year", o,
      boot(copy(d)[, g := g_fc][g == 0 | g > 1991]))
}
fwrite(rbindlist(res), "output/regional_checks.csv")

cat("\n== Leave one adopter out (manufacturing employment, point estimates) ==\n")
d <- emp[!is.na(l_mfg), .(state, year, g, division, y = l_mfg)][, unit := state]
adopters <- impute(d)$units
loo <- rbindlist(lapply(adopters, function(s)
  data.table(dropped = s, att12 = impute(d[state != s])$att12)))
print(loo[order(att12)][c(1:3, (.N - 2):.N)], digits = 3)
cat(sprintf("Range: %.3f to %.3f\n", min(loo$att12), max(loo$att12)))
fwrite(loo, "output/leave_one_out.csv")

cat("\n== TWFE and state trends with division-by-year effects ==\n")
fmt <- function(m) {
  ct <- coeftable(m)["rps_adoption", ]
  sprintf("%.3f%s (%.3f)", ct[1], ifelse(ct[4] < 0.05, "*", ifelse(ct[4] < 0.10, "+", "")), ct[2])
}
for (o in c("l_mfg", "l_ei")) {
  f <- function(fe, dd = emp) fmt(feols(as.formula(paste(o, "~ rps_adoption |", fe)), dd, cluster = ~ state))
  cat(sprintf("%-6s TWFE %s | TWFE + div-year %s | trends %s | trends + div-year %s | TWFE no South %s\n",
              o, f("state + year"), f("state + division^year"),
              f("state[year] + year"), f("state[year] + division^year"),
              f("state + year", emp[!state %in% south])))
}
sink()
