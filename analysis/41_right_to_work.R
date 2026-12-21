# Right-to-work (RTW) laws. Most never-adopting states have them and most
# adopters do not, so gains in RTW states could look like losses from an RPS.
# Design fixed on 20 December 2026, before estimating any effect.
# Dates: U.S. Department of Labor, State Right-to-Work Laws in effect as of
#  January 1, 2008, with year of passage (21 states before 1990; Oklahoma 2001);
#  later laws: Indiana 2012, Michigan 2013 (year in force), Wisconsin 2015, West
#  Virginia 2016, Kentucky 2017 (Economic Policy Institute 2026, from NCSL).
#  Missouri's 2017 law never took effect. Michigan's repeal (2024) is after the data.
# State level (log manufacturing and energy-intensive employment):
#  control      RTW indicator (in the imputation estimator identified only from
#               untreated state-years, i.e. Oklahoma, Indiana and Kentucky)
#  drop_switch  leave out the six states that changed their law
#  rtw_year     separate year effects for states with and without a law in 1990
#  rtw_only     only states with a law in 1990
#  TWFE, preferred imputation (trends, years 0-12, 499 draws), SDID (placebo SE as
#  in script 37, 2,000 draws; not possible with controls or separate year effects).
# Border pairs (log(1 + employment), pair-by-year effects, county effects):
#  control, pairs with the same RTW status in every year, pairs that ever differ;
#  clean pairs with trends fitted before adoption (script 11, 199 draws);
#  leakage regressions of script 01 with own and neighbour RTW indicators.
# Output: output/41_right_to_work.txt, .csv
suppressPackageStartupMessages({library(data.table); library(fixest); library(quadprog); library(parallel)}); setFixest_notes(FALSE)
x <- readLines("39_overlapping_policies.R"); eval(parse(text = x[!grepl("^if \\(!interactive\\(\\)\\) main39", x)]))
x <- readLines("37_sdid_placebo_se.R"); i <- grep("^p1 <- ", x); eval(parse(text = x[i:(i + 7)])); K <- 12L; LAST <- 2022L
old <- c("AL","AZ","AR","FL","GA","ID","IA","KS","LA","MS","NE","NV","NC","ND","SC","SD","TN","TX","UT","VA","WY")
sw <- c(OK = 2001, IN = 2012, MI = 2013, WI = 2015, WV = 2016, KY = 2017)
rtw <- function(s, y) as.integer(s %in% old | (s %in% names(sw) & y >= fcoalesce(sw[s], Inf)))
dat <- lapply(dat[c("l_mfg", "l_ei")], function(d) d[, `:=`(W = rtw(state, year), W0 = state %in% old)][])
pk <- function(d, s) switch(s, drop_switch = d[!state %in% names(sw)], rtw_only = d[W0 == TRUE], d)
impw <- function(d, s) {
  np <- d[g > 0 & D == 0, .N, by = unit]; d <- d[g == 0 | unit %in% np[N >= 5L, unit]][, yr := if (s == "rtw_year") paste(year, W0) else as.character(year)]
  m <- feols(as.formula(paste("y ~", if (s == "control") "W" else "1", "| unit[year] + yr")), d[D == 0], fixef.rm = "none")
  f <- fixef(m); t <- d[D == 1 & year - g <= K]; b <- if (s == "control") coef(m)[["W"]] else 0
  mean(t$y - f$unit[as.character(t$unit)] - f$yr[t$yr] - f[["unit[[year]]"]][as.character(t$unit)] * t$year - b * t$W, na.rm = TRUE)
}
job <- function(j) {
  o <- j[[1]]; s <- j[[2]]; set.seed(20261400 + j[[3]]); d <- pk(dat[[o]], s)
  f <- switch(s, control = y ~ A + W | state + year, rtw_year = y ~ A | state + W0^year, y ~ A | state + year)
  ct <- coeftable(feols(f, d, cluster = ~ state)); by <- split(d, d$state); ss <- names(by)
  b <- replicate(499, { p <- sample(ss, replace = TRUE); tryCatch(impw(rbindlist(lapply(seq_along(p), function(k) copy(by[[p[k]]])[, unit := paste(state, k)])), s), error = function(e) NA_real_) })
  r <- rbind(data.table(est = paste0("twfe_", rownames(ct)), b = ct[, 1], se = ct[, 2]), data.table(est = "preferred", b = impw(copy(d), s), se = sd(b, na.rm = TRUE)))
  if (!s %in% c("control", "rtw_year")) { m <- dcast(d[year <= LAST], unit + g ~ year, value.var = "y"); Y <- as.matrix(m[, -(1:2)]); k <- rowSums(!is.na(Y)) >= 32; Y <- Y[k, ]; g <- m$g[k]
    z <- stag(Y, g, detail = TRUE); coh <- data.table(g = as.integer(names(z)), n = sapply(z, `[[`, "n"), w = sapply(z, `[[`, "w"))
    r <- rbind(r, data.table(est = "sdid", b = stag(Y, g)[["SDID"]], se = sd(replicate(2000, p1(Y[g == 0, ], coh)[["all"]])))) }
  r[, `:=`(level = "state", outcome = o, spec = s, n = d[g > 0, uniqueN(state)], n0 = d[g == 0, uniqueN(state)])][]
}
# ---- border
bp <- as.data.table(readRDS("../data/border_pair_panel.rds"))[!is.na(emp) & industry %in% c("manufacturing", "energy_intensive")]
bp[, `:=`(ly = log1p(emp), W = rtw(state, year), Wn = rtw(neighbor_state, year))]
bp[, same := all(W == Wn), by = pair_id]
adopt <- bp[rps_adoption == 1, .(ay = min(year)), by = state]; na_ <- setNames(adopt$ay, adopt$state)
bp[, `:=`(g = fcoalesce(as.integer(na_[state]), 0L), ny = na_[neighbor_state])]
bp[, clean := g != 1990 & ((g %between% c(1995, 2015) & is.na(ny)) | (g == 0 & ny %between% c(1995, 2015)))]
for (e in parse("01_border_pairs.R")) if (length(e) == 3 && identical(e[[2]], as.name("div"))) eval(e)
src11 <- parse("11_imputation_trends.R"); for (e in src11) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% c("impute", "prep")) eval(e)
bjob <- function(j) {
  i <- j[[1]]; s <- j[[2]]; set.seed(20261500 + j[[3]]); d <- bp[industry == i]; cl <- ~ state + border
  out <- function(m, spec, n) { ct <- coeftable(m); data.table(est = rownames(ct), b = ct[, 1], se = ct[, 2], level = "border", outcome = i, spec = spec, n = n, n0 = NA_integer_) }
  if (s == "twfe") return(rbind(out(feols(ly ~ rps_adoption | geoid + pair_id^year, d, cluster = cl), "all", uniqueN(d$pair_id)),
    out(feols(ly ~ rps_adoption + W | geoid + pair_id^year, d, cluster = cl), "control", uniqueN(d$pair_id)),
    out(feols(ly ~ rps_adoption | geoid + pair_id^year, d[same == TRUE], cluster = cl), "same", d[same == TRUE, uniqueN(pair_id)]),
    out(feols(ly ~ rps_adoption | geoid + pair_id^year, d[same == FALSE], cluster = cl), "differ", d[same == FALSE, uniqueN(pair_id)]),
    out(feols(ly ~ rps_adoption | geoid + pair_id^year, d[clean == TRUE], cluster = cl), "clean", d[clean == TRUE, uniqueN(pair_id)]),
    out(feols(ly ~ rps_adoption | geoid + pair_id^year, d[clean == TRUE & same == TRUE], cluster = cl), "clean_same", d[clean == TRUE & same == TRUE, uniqueN(pair_id)])))
  if (s == "leak") { l <- unique(d[, .(geoid, state, neighbor_state, year, ly, rps_adoption, nbr_rps_adoption, W, Wn, g)])[, division := div[state]]
    f0 <- ly ~ rps_adoption + nbr_rps_adoption | geoid^neighbor_state + division^year; f1 <- ly ~ rps_adoption + nbr_rps_adoption + W + Wn | geoid^neighbor_state + division^year
    return(rbind(out(feols(f0, l, cluster = ~ state), "leak", NA), out(feols(f1, l, cluster = ~ state), "leak_control", NA),
      out(feols(ly ~ nbr_rps_adoption | geoid^neighbor_state + division^year, l[g == 0], cluster = ~ state), "leak_never", NA),
      out(feols(ly ~ nbr_rps_adoption + W + Wn | geoid^neighbor_state + division^year, l[g == 0], cluster = ~ state), "leak_never_control", NA))) }
  d <- d[clean == TRUE]; if (s == "imp_same") d <- d[same == TRUE]
  d[, `:=`(treated_obs = g > 0 & year >= g, rel = fifelse(g > 0, year - g, NA_integer_))]; bo <- unique(d$border)
  e <- impute(prep(copy(d)[, draw := 0L]), TRUE)$att
  bs <- replicate(199, { p <- sample(bo, replace = TRUE); tryCatch(impute(prep(rbindlist(lapply(seq_along(p), function(k) d[border == p[k]][, draw := k]))), TRUE)$att, error = function(e) NA_real_) })
  data.table(est = "imputation_trends", b = e, se = sd(bs, na.rm = TRUE), level = "border", outcome = i, spec = s, n = uniqueN(d$pair_id), n0 = length(bo))
}
js <- unlist(lapply(c("l_mfg", "l_ei"), function(o) lapply(c("base", "control", "drop_switch", "rtw_year", "rtw_only"), function(s) list(o, s))), FALSE); js <- lapply(seq_along(js), function(i) c(js[[i]], i))
jb <- unlist(lapply(c("manufacturing", "energy_intensive"), function(o) lapply(c("imp_clean", "imp_same", "twfe", "leak"), function(s) list(o, s))), FALSE); jb <- lapply(seq_along(jb), function(i) c(jb[[i]], i))
cl <- makeCluster(6); invisible(clusterEvalQ(cl, {library(data.table); library(fixest); library(quadprog); setDTthreads(1); setFixest_nthreads(1); setFixest_notes(FALSE)}))
clusterExport(cl, c("dat", "pk", "impw", "job", "bjob", "bp", "div", "impute", "prep", "sw", "old", "stag", "sdid", "simplex_ls", "K", "LAST", "p1"))
r <- rbindlist(parLapplyLB(cl, c(jb, js), function(j) if (nchar(j[[1]]) < 6) job(j) else bjob(j), chunk.size = 1), use.names = TRUE); stopCluster(cl)
r[, `:=`(pct = 100 * (exp(b) - 1), lo = 100 * (exp(b - 1.96 * se) - 1), hi = 100 * (exp(b + 1.96 * se) - 1), p = 2 * pnorm(-abs(b / se)))]
fwrite(r, "output/41_right_to_work.csv"); sink("output/41_right_to_work.txt", split = TRUE)
u <- unique(dat$l_mfg[, .(state, g, W0)]); cat("Adopters / never-adopters with a law in 1990:", u[g > 0, sum(W0)], "of", u[g > 0, .N], "/", u[g == 0, sum(W0)], "of", u[g == 0, .N], "\n\n")
options(width = 150); print(r[, .(level, outcome, spec, est, b = round(b, 4), se = round(se, 4), pct = round(pct, 1), lo = round(lo, 1), hi = round(hi, 1), p = round(p, 3), n, n0)], nrows = 200, row.names = FALSE); sink()
