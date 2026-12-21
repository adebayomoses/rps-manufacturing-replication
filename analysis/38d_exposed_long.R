# Employment effects in the most electricity-intensive industries, 1990-2016:
# script 38b rerun on the data of 38c, with the same outcomes, estimators and
# bootstrap. States need five pre-adoption years, so adopters from 1995 count
# ("long"). "short" repeats the 1998-2016 window of 38b on the same data, to
# separate the effect of more years from the effect of a different fill.
suppressPackageStartupMessages({library(data.table); library(fixest); library(quadprog); library(parallel)})
setFixest_notes(FALSE); REPS2 <- 499L
src <- readLines("36_synthetic_did.R"); eval(parse(text = src[!grepl("^if \\(!interactive\\(\\)\\) main\\(\\)", src)]))
K <- 12L; LAST <- 2016L
s <- fread("output/38_state_exposed_long.csv"); g0 <- unique(fread("output/state_panel.csv")[, .(state, g)])
s <- merge(s, g0, by = "state")                                   # drops Iowa
s <- s[g <= LAST]                                                 # drops Virginia (adopted 2020, after the data end)
L <- list()
for (w in c("long", "short")) for (gr in unique(s$group)) {
  if (w == "short" && gr != "exposed") next
  y0 <- if (w == "long") 1990L else 1998L
  x <- s[group == gr & year >= y0, .(state, g, year, a = emp, b = emp_all - emp)]
  x <- x[a > 0 & b > 0]; x <- x[state %in% x[, .N, by = state][N == LAST - y0 + 1L, state]]
  L[[paste(gr, w, "gap")]] <- x[, .(state, g, year, y = log(a) - log(b))]
  if (gr == "exposed") L[[paste(gr, w, "level")]] <- x[, .(state, g, year, y = log(a))]
}
imp <- function(d, trend) {                                       # Borusyak et al. imputation, as in script 17
  d <- d[g == 0 | g >= min(year) + 5L]; u <- d[g == 0 | year < g]
  m <- feols(as.formula(if (trend) "y ~ 1 | unit[year] + year" else "y ~ 1 | unit + year"), u, fixef.rm = "none")
  f <- fixef(m); t <- d[g > 0 & year >= g & year - g <= 12]
  h <- f$unit[as.character(t$unit)] + f$year[as.character(t$year)]
  if (trend) h <- h + f[["unit[[year]]"]][as.character(t$unit)] * t$year
  mean(t$y - h, na.rm = TRUE)
}
wide <- function(d) { m <- dcast(d, unit + g ~ year, value.var = "y"); list(Y = as.matrix(m[, -(1:2)]), g = m$g) }
all4 <- function(d) { w <- wide(d)
  c(imp_trend = imp(d, TRUE), imp_none = imp(d, FALSE), sdid = stag(w$Y, w$g)[["SDID"]],
    sdid_placebo3 = tryCatch(stag(w$Y, w$g, 3L)[["SDID"]], error = function(e) NA)) }
job <- function(n) {
  d <- copy(L[[n]])[, unit := state]; e <- all4(d); ss <- unique(d$state); by <- split(d, d$state)
  b <- replicate(REPS2, { p <- sample(ss, replace = TRUE)
    dd <- rbindlist(lapply(seq_along(p), function(k) copy(by[[p[k]]])[, unit := paste0(state, k)]))
    tryCatch(all4(dd), error = function(e) rep(NA_real_, 4)) })
  d[, D := as.integer(g > 0 & year >= g)]; tw <- feols(y ~ D | state + year, d[g == 0 | g > min(year)], cluster = ~ state)
  ev <- d[g == 0 | g >= min(year) + 5L]; ev[, rel := fifelse(g > 0, year - g, -999L)][, pt := fifelse(g > 0 & year < g, year, 0L)]
  pre <- feols(y ~ pt | state + year, ev[g == 0 | year < g], cluster = ~ state)         # pre-adoption trend gap
  data.table(outcome = n, est = c("twfe", names(e), "pre_trend_per_year"), b = c(coef(tw)[["D"]], e, coef(pre)[["pt"]]),
    se = c(se(tw)[["D"]], apply(b, 1, sd, na.rm = TRUE), se(pre)[["pt"]]),
    adopters = c(d[g > min(year), uniqueN(state)], rep(d[g >= min(year) + 5L, uniqueN(state)], 5)), controls = d[g == 0, uniqueN(state)], failed = sum(is.na(b[1, ])))
}
cl <- makeCluster(6); invisible(clusterEvalQ(cl, {library(data.table); library(fixest); library(quadprog); setDTthreads(1); setFixest_nthreads(1); setFixest_notes(FALSE)}))
clusterExport(cl, c("L", "imp", "wide", "all4", "job", "stag", "sdid", "simplex_ls", "K", "LAST", "REPS2")); clusterSetRNGStream(cl, 20261223)
r <- rbindlist(parLapplyLB(cl, names(L), function(n) job(n))); stopCluster(cl)
r[, `:=`(pct = 100 * (exp(b) - 1), lo = 100 * (exp(b - 1.96 * se) - 1), hi = 100 * (exp(b + 1.96 * se) - 1), p = 2 * pnorm(-abs(b / se)))]
fwrite(r, "output/38_exposed_long_results.csv")
sink("output/38_exposed_long.txt", split = TRUE)
for (n in names(L)) { cat("\n==", n, "==\n"); print(r[outcome == n, .(est, b = round(b, 4), se = round(se, 4), pct = round(pct, 1), lo = round(lo, 1), hi = round(hi, 1), p = round(p, 3), adopters, controls, failed)], row.names = FALSE) }
sink()
