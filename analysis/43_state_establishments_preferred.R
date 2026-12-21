# Number of manufacturing establishments by state with the preferred estimator
# (script 17: unit trends fitted on pre-adoption years, at least five of them, event
# years 0-12, state bootstrap with 499 draws), 1998-2022, against the specification
# of script 15 (TWFE with state trends over all years) on all states and on the same
# states as the preferred estimator. Added in revision, after a reader pointed out
# that the significant fall in energy-intensive plants came only from script 15.
# Every estimate is also run to 2016 only: from 2017 the Census Bureau leaves out cells
# with fewer than three establishments, and the national number of energy-intensive
# establishments falls from 39,166 to 33,517 in that year. TWFE is run with treatment
# permanent (as in script 15) and switched off on repeal (as in Table 2).
# Output: output/43_state_establishments.txt, .csv
suppressPackageStartupMessages({library(data.table); library(fixest); library(parallel)}); setFixest_notes(FALSE)
for (e in parse("17_state_imputation.R")) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("impute"))) eval(e)
p <- as.data.table(readRDS("../data/county_manufacturing_panel.rds"))
p <- p[industry %in% c("manufacturing", "energy_intensive", "other_manufacturing") & year >= 1998, .(est = sum(est, na.rm = TRUE)), by = .(state, year, industry)]
s <- merge(p, fread("output/state_panel.csv")[, .(state, year, g, D = rps_adoption)], by = c("state", "year"))[, y := log(est)]; stopifnot(all(is.finite(s$y)))
one <- function(j) { set.seed(20261700 + j[[3]]); d <- s[industry == j[[1]] & year <= j[[4]]]; d[g > j[[4]], g := 0L]; d[, unit := state]; by <- split(d, by = "state"); tr <- j[[2]]
  f <- function(x) impute(copy(x), tr)$att12
  bs <- replicate(499, { q <- sample(names(by), replace = TRUE); tryCatch(f(rbindlist(lapply(seq_along(q), function(k) copy(by[[q[k]]])[, unit := paste(state, k)]))), error = function(e) NA_real_) })
  data.table(outcome = j[[1]], end = j[[4]], est = if (tr) "preferred" else "imputation, no trends", b = f(d), se = sd(bs, na.rm = TRUE), n = d[g > 1998, if (tr) sum(tapply(year < g, state, sum) >= 5) else uniqueN(state)]) }
js <- CJ(o = unique(s$industry), tr = c(TRUE, FALSE), end = c(2022L, 2016L)); js <- lapply(seq_len(nrow(js)), function(i) list(js$o[i], js$tr[i], i, js$end[i]))
cl <- makeCluster(6); invisible(clusterEvalQ(cl, {library(data.table); library(fixest); setDTthreads(1); setFixest_nthreads(1); setFixest_notes(FALSE)})); clusterExport(cl, c("s", "impute"))
r <- rbindlist(parLapplyLB(cl, js, one, chunk.size = 1)); stopCluster(cl)
for (o in unique(s$industry)) for (e in c(2022L, 2016L)) for (tm in c("permanent", "off on repeal")) for (tr in c(TRUE, FALSE)) { d <- s[industry == o & year <= e][, A := if (tm == "permanent") as.integer(g > 0 & year >= g) else as.integer(D)]
  m <- coeftable(feols(if (tr) y ~ A | state[year] + year else y ~ A | state + year, d, cluster = ~ state))["A", ]
  r <- rbind(r, data.table(outcome = o, end = e, est = paste0("TWFE", if (tr) " + state trends", ", ", tm), b = m[[1]], se = m[[2]], n = d[A == 1, uniqueN(state)])) }
r[, `:=`(pct = 100 * (exp(b) - 1), lo = 100 * (exp(b - 1.96 * se) - 1), hi = 100 * (exp(b + 1.96 * se) - 1), p = 2 * pnorm(-abs(b / se)))]; setorder(r, outcome, -end, est)
fwrite(r, "output/43_state_establishments.csv"); sink("output/43_state_establishments.txt", split = TRUE); options(width = 150)
print(r[, .(outcome, end, est, b = round(b, 4), se = round(se, 4), pct = round(pct, 1), lo = round(lo, 1), hi = round(hi, 1), p = round(p, 3), adopters = n)], nrows = 100); sink()
