# Policies that overlap with RPS adoption: retail electricity restructuring,
# the Regional Greenhouse Gas Initiative (RGGI) and California's AB 32.
# Design fixed on 20 December 2026, before estimating any effect.
#
# Policy dates
#  Restructuring: first year in which commercial and industrial customers could
#   choose a supplier, from the "Retail Access Timeline" in EIA, Status of State
#   Electric Industry Restructuring Activity (February 2003). The year counts if
#   access began by 1 July, otherwise the next year; New Hampshire is dated by
#   its largest utility (May 2001), Texas by full access (January 2002). Only
#   states that kept retail access count. Arizona, California, Montana, Nevada
#   and Virginia suspended or restricted it and count as restructured only in
#   the check "drop_restr_broad".
#  RGGI: compliance years by state (rggi.org, Elements of RGGI).
#  AB 32: cap-and-trade obligation from 1 January 2013 (CARB).
# All restructured and all RGGI states adopted an RPS, so no never-adopting
# state identifies these policies. Four approaches:
#  controls  indicators added. TWFE: all three. Imputation: restructuring only,
#            identified from adopters that restructured before adopting; RGGI and
#            AB 32 cannot be (only Vermont joined RGGI before its RPS).
#  censor    state-years dropped once RGGI (2009) or the California cap (2013)
#            applies; not possible for SDID, which needs complete series.
#  drop_*    states removed: RGGI members and California; restructured states;
#            both; both plus the states that suspended retail access.
# In TWFE adoption is coded as in Table 2 (off again after a repeal).
#  only_restr  restructured adopters against never-adopters.
# Outcomes: log manufacturing and energy-intensive employment, log industrial
# price. Estimators: TWFE; imputation with state trends (preferred, years 0-12);
# SDID (employment; estimated in script 39b with placebo standard errors); for prices also years 0-4, where the paper finds a rise,
# as changes since the year before adoption net of never-adopters (Figure 2).
# Output: output/39_overlapping_policies.txt, .csv. About one minute on 6 cores.
suppressPackageStartupMessages({library(data.table); library(fixest); library(quadprog); library(parallel)})
setFixest_notes(FALSE); B <- 499L
src <- readLines("36_synthetic_did.R"); eval(parse(text = src[!grepl("^if \\(!interactive\\(\\)\\) main\\(\\)", src)]))
K <- 12L; LAST <- 2022L
restr <- c(RI = 1997, MA = 1998, NY = 1998, PA = 1999, NJ = 2000, IL = 2000, DE = 2000, CT = 2000, ME = 2000, MD = 2000,
           OH = 2001, NH = 2001, DC = 2001, MI = 2002, TX = 2002, OR = 2002)
susp <- c("AZ", "CA", "MT", "NV", "VA")
rggi9 <- c("CT", "DE", "ME", "MD", "MA", "NH", "NY", "RI", "VT"); rggi <- c(rggi9, "NJ", "VA")
add <- function(d) { d <- copy(d)
  d[, RC := as.integer(state %in% names(restr) & year >= restr[state])][is.na(RC), RC := 0L]
  d[, RG := as.integer((state %in% rggi9 & year >= 2009) | (state == "NJ" & (year %in% 2009:2011 | year >= 2020)) | (state == "VA" & year %in% 2021:2023))]
  d[, AB := as.integer(state == "CA" & year >= 2013)]
  d[, cens := (state %in% c(rggi9, "NJ") & year >= 2009) | (state == "VA" & year >= 2021) | AB == 1L]
  d[, D := as.integer(g > 0 & year >= g)][, unit := state][] }
emp <- fread("output/state_panel.csv"); bea <- fread("output/state_panel_bea_eia.csv")
dat <- lapply(list(l_mfg = emp[, .(state, year, g, A = rps_adoption, y = l_mfg)], l_ei = emp[, .(state, year, g, A = rps_adoption, y = l_ei)],
                   l_pind = bea[, .(state, year, g, A = rps_adoption, y = l_pind)]), function(d) add(d[is.finite(y)]))
drops <- list(drop_rggi_ca = c(rggi, "CA"), drop_restr = names(restr), drop_all = c(rggi, "CA", names(restr)), drop_restr_broad = c(rggi, "CA", names(restr), susp))
pick <- function(d, sp) switch(sp, base = d, controls = d, censor = d[cens == FALSE],
  only_restr = d[g == 0 | state %in% names(restr)], d[!state %in% drops[[sp]]])
imp <- function(d, rc) {
  np <- d[g > 0 & D == 0, .N, by = unit]; d <- d[g == 0 | unit %in% np[N >= 5L, unit]]
  m <- feols(as.formula(paste("y ~", if (rc) "RC" else "1", "| unit[year] + year")), d[D == 0], fixef.rm = "none")
  f <- fixef(m); t <- d[D == 1 & year - g <= K]
  h <- f$unit[as.character(t$unit)] + f$year[as.character(t$year)] + f[["unit[[year]]"]][as.character(t$unit)] * t$year
  b <- 0; if (rc) { b <- coef(m)["RC"]; b <- if (is.na(b)) 0 else b[[1]]; h <- h + b * t$RC }
  c(mean(t$y - h, na.rm = TRUE), b)
}
early <- function(d) {
  np <- d[g > 0 & D == 0, .N, by = unit]; d <- d[g == 0 | unit %in% np[N >= 5L, unit]]
  gy <- fixef(feols(y ~ 1 | unit + year, d[g == 0], fixef.rm = "none"))$year
  a <- d[g > 0 & (year - g) %between% c(-1, 4)][, r := y - gy[as.character(year)]][, k := year - g]
  a <- merge(a, a[k == -1L, .(unit, r0 = r)], by = "unit"); a[k >= 0, .(v = mean(r - r0)), by = k][, mean(v)]
}
sd_ <- function(d) { m <- dcast(d[year <= LAST], unit + g ~ year, value.var = "y"); stag(as.matrix(m[, -(1:2)]), m$g)[["SDID"]] }
ests <- function(d, o, sp) {
  r <- imp(d, sp == "controls"); c(preferred = r[1], restr_coef = if (sp == "controls") r[2] else NA,
    early = if (o == "l_pind" && sp != "controls") early(d) else NA) }
job <- function(j) {
  o <- j[[1]]; sp <- j[[2]]; set.seed(20261224 + j[[3]]); d <- pick(dat[[o]], sp); e <- ests(d, o, sp)
  tw <- feols(if (sp == "controls") y ~ A + RC + RG + AB | state + year else y ~ A | state + year, d, cluster = ~ state)
  by <- split(d, d$state); ss <- names(by)
  b <- replicate(B, { p <- sample(ss, replace = TRUE)
    tryCatch(ests(rbindlist(lapply(seq_along(p), function(k) copy(by[[p[k]]])[, unit := paste(state, k)])), o, sp), error = function(e) rep(NA_real_, 3)) })
  ct <- coeftable(tw); nf <- sum(is.na(b[1, ]))
  rbind(data.table(est = names(e), b = e, se = apply(b, 1, sd, na.rm = TRUE)),
        data.table(est = paste0("twfe_", rownames(ct)), b = ct[, 1], se = ct[, 2]), use.names = TRUE)[
    , `:=`(outcome = o, spec = sp, adopters = d[g > 0, uniqueN(state)], controls = d[g == 0, uniqueN(state)], failed = nf)][is.finite(b)]
}
main39 <- function() {
jobs <- unlist(lapply(names(dat), function(o) lapply(c("base", "controls", "censor", names(drops), "only_restr"), function(s) list(o, s))), recursive = FALSE)
jobs <- lapply(seq_along(jobs), function(i) c(jobs[[i]], i))
cl <- makeCluster(6); invisible(clusterEvalQ(cl, {library(data.table); library(fixest); library(quadprog); setDTthreads(1); setFixest_nthreads(1); setFixest_notes(FALSE)}))
clusterExport(cl, c("dat", "drops", "pick", "imp", "early", "sd_", "ests", "stag", "sdid", "simplex_ls", "K", "LAST", "B", "restr"))
r <- rbindlist(parLapplyLB(cl, jobs, job)); stopCluster(cl)
r[, `:=`(pct = 100 * (exp(b) - 1), lo = 100 * (exp(b - 1.96 * se) - 1), hi = 100 * (exp(b + 1.96 * se) - 1), p = 2 * pnorm(-abs(b / se)))]
fwrite(r, "output/39_overlapping_policies.csv")
sink("output/39_overlapping_policies.txt", split = TRUE); on.exit(sink())
for (o in names(dat)) { cat("\n==", o, "==\n"); print(r[outcome == o, .(spec, est, b = round(b, 4), se = round(se, 4), pct = round(pct, 1), lo = round(lo, 1), hi = round(hi, 1), p = round(p, 3), adopters, controls, failed)], nrows = 200, row.names = FALSE) }
d <- unique(emp[, .(state, g)]); d[, `:=`(restr = restr[state], rggi = state %in% rggi)]
cat("\nPolicy overlap (RPS year g, restructuring year, RGGI):\n"); print(d[!is.na(restr) | rggi == TRUE][order(g)], nrows = 40)
}
if (!interactive()) main39()
