# Responses to referee-style comments on the state-level design.
#   A. Imputation estimator (Borusyak, Jaravel and Spiess 2024) with
#      state-specific linear trends fitted ONLY on untreated observations
#      (never-adopters, and adopters before adoption), so the trend cannot
#      absorb a post-adoption effect. Block bootstrap over states.
#      Variants: no trends; trends on all pre-years; trends on the last
#      8 pre-years only; trends plus a shift-share (Bartik) control.
#   B. Trend-break test: does the event-time slope change at adoption?
#   C. Pre-1997 divergence separately for early and late adopters.
#   D. Shift-share control for industry mix (national industry shocks,
#      including import competition) in TWFE with and without trends.
# Output: output/17_state_imputation.txt, output/state_imputation_att.csv,
#         output/state_imputation_event.csv
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
set.seed(20261202)
sink("output/17_state_imputation.txt", split = TRUE)

# ---- Data -------------------------------------------------------------------
emp <- fread("output/state_panel.csv")            # employment, 1990-2022
bea <- fread("output/state_panel_bea_eia.csv")    # GDP 1997-2025, price
g_of <- unique(emp[, .(state, g)])

# Shift-share (Bartik) predicted employment: 1990 state industry shares times
# leave-one-out national growth of each 3-digit industry.
p <- as.data.table(readRDS("../data/county_manufacturing_panel.rds"))
ind3 <- p[grepl("^3[0-9]{2}$", industry),
          .(e = sum(emp, na.rm = TRUE)), by = .(state, year, industry)]
ei_set <- c("322", "324", "325", "327", "331")
bartik <- function(d) {
  nat <- d[, .(N = sum(e)), by = .(industry, year)]
  d <- merge(d, nat, by = c("industry", "year"))
  base <- d[year == 1990, .(state, industry, e0 = e, N0 = N)]
  d <- merge(d, base, by = c("state", "industry"))
  d[, growth := (N - e) / (N0 - e0)]               # leave own state out
  d[, .(B = sum(e0 * growth, na.rm = TRUE)), by = .(state, year)][
    , l_bartik := log(B)][, B := NULL]
}
bk <- list(
  l_mfg = bartik(copy(ind3)),
  l_ei  = bartik(ind3[industry %in% ei_set]),
  l_oth = bartik(ind3[!industry %in% ei_set])
)
bk$l_gdp_mfg <- bk$l_mfg
bk$l_gdp_ei <- bk$l_ei
bk$l_pind <- bk$l_mfg
cat("Shift-share series built from", uniqueN(ind3$industry),
    "three-digit industries, 1990 shares.\n")

outcomes <- list(
  l_mfg     = emp[, .(state, year, g, y = l_mfg)],
  l_ei      = emp[, .(state, year, g, y = l_ei)],
  l_oth     = emp[, .(state, year, g, y = l_oth)],
  l_gdp_mfg = bea[, .(state, year, g, y = l_gdp_mfg)],
  l_gdp_ei  = bea[, .(state, year, g, y = l_gdp_ei)],
  l_pind    = bea[, .(state, year, g, y = l_pind)]
)
outcomes <- lapply(outcomes, function(d) d[!is.na(y) & is.finite(y)])

# ---- A. Imputation ----------------------------------------------------------
# d: state, year, g, y (and l_bartik if control = TRUE).
# window: number of pre-adoption years of each adopter used to fit its trend
#         (Inf = all available pre-years).
impute <- function(d, trend, window = Inf, control = FALSE, min_pre = 5L) {
  d <- copy(d)
  d[, rel := fifelse(g > 0, year - g, NA_integer_)]
  d[, treated := g > 0 & year >= g]
  if (trend) {
    npre <- d[g > 0 & !treated, .N, by = unit]
    keep <- c(d[g == 0, unique(unit)], npre[N >= min_pre, unit])
    d <- d[unit %in% keep]
  }
  u <- d[treated == FALSE & (g == 0 | rel >= -window)]
  rhs <- if (control) "l_bartik" else "1"
  fe <- if (trend) "unit[year] + year" else "unit + year"
  m <- feols(as.formula(paste("y ~", rhs, "|", fe)), data = u,
             fixef.rm = "none")
  f <- fixef(m)
  t <- d[treated == TRUE]
  yhat <- f$unit[as.character(t$unit)] + f$year[as.character(t$year)]
  if (trend) yhat <- yhat + f[["unit[[year]]"]][as.character(t$unit)] * t$year
  if (control) yhat <- yhat + coef(m)[["l_bartik"]] * t$l_bartik
  tau <- t$y - yhat
  ok <- !is.na(tau)
  list(att = mean(tau[ok]),
       att12 = mean(tau[ok & t$rel <= 12]),
       by_rel = tapply(tau[ok], pmin(t$rel[ok], 12L), mean),
       n_adopters = uniqueN(t$unit[ok]))
}

boot_impute <- function(d, reps = 499, ...) {
  d <- copy(d)[, unit := state]
  args <- list(...)  # captured here: inside replicate(), ... would not reach impute()
  est <- do.call(impute, c(list(d), args))
  states <- unique(d$state)
  bs <- t(replicate(reps, {
    pick <- sample(states, length(states), replace = TRUE)
    dd <- rbindlist(lapply(seq_along(pick), function(k)
      d[state == pick[k]][, unit := paste(state, k)]))
    r <- tryCatch(do.call(impute, c(list(dd), args)), error = function(e) NULL)
    if (is.null(r)) c(NA, NA) else c(r$att, r$att12)
  }))
  list(est = est, se = apply(bs, 2, sd, na.rm = TRUE))
}

variants <- list(
  no_trends       = list(trend = FALSE),
  trends_allpre   = list(trend = TRUE),
  trends_last8    = list(trend = TRUE, window = 8),
  trends_bartik   = list(trend = TRUE, control = TRUE)
)
res <- list(); evt <- list()
cat("\n== A. State-level imputation (Borusyak-Jaravel-Spiess), trends fitted",
    "on untreated years only ==\n")
cat("ATT = mean over all post-adoption years; ATT(0-12) = event years 0-12.",
    "Block bootstrap over states, 499 draws.\n\n")
for (o in names(outcomes)) {
  d <- outcomes[[o]]
  d <- merge(d, bk[[o]], by = c("state", "year"), all.x = TRUE)
  for (v in names(variants)) {
    args <- variants[[v]]
    dd <- if (isTRUE(args$control)) d[!is.na(l_bartik)] else d
    r <- do.call(boot_impute, c(list(d = dd), args))
    cat(sprintf("%-10s %-14s ATT = %7.3f (%.3f)  ATT(0-12) = %7.3f (%.3f)  adopters = %d\n",
                o, v, r$est$att, r$se[1], r$est$att12, r$se[2],
                r$est$n_adopters))
    res[[length(res) + 1]] <- data.table(
      outcome = o, variant = v, att = r$est$att, se = r$se[1],
      att12 = r$est$att12, se12 = r$se[2], adopters = r$est$n_adopters)
    evt[[length(evt) + 1]] <- data.table(
      outcome = o, variant = v, rel = as.integer(names(r$est$by_rel)),
      att = as.numeric(r$est$by_rel))
  }
}
fwrite(rbindlist(res), "output/state_imputation_att.csv")
fwrite(rbindlist(evt), "output/state_imputation_event.csv")

# ---- B. Trend-break test ----------------------------------------------------
# Adopters within event years -8..12 plus all never-adopters. tr is the
# adopter's linear event-time trend, post the level shift at adoption and
# post_tr the change in slope after adoption.
cat("\n== B. Trend-break test at adoption (event years -8 to 12) ==\n")
brk <- function(d) {
  d <- copy(d)[, rel := fifelse(g > 0, year - g, NA_integer_)]
  d <- d[g == 0 | rel %between% c(-8L, 12L)]
  d[, `:=`(tr = fifelse(g > 0, rel, 0L),
           post = as.integer(g > 0 & rel >= 0))]
  d[, post_tr := post * tr]
  feols(y ~ tr + post + post_tr | state + year, d, cluster = ~ state)
}
bt <- rbindlist(lapply(names(outcomes), function(o) {
  ct <- coeftable(brk(outcomes[[o]]))
  data.table(outcome = o,
             pre_slope = ct["tr", 1], pre_slope_se = ct["tr", 2],
             level_shift = ct["post", 1], level_shift_se = ct["post", 2],
             slope_change = ct["post_tr", 1], slope_change_se = ct["post_tr", 2],
             slope_change_p = ct["post_tr", 4])
}))
print(bt, digits = 3)

# ---- C. Pre-1997 divergence by adoption wave --------------------------------
cat("\n== C. 1990-1996 trend relative to never-adopters, by adoption wave ==\n")
pre <- copy(emp[year <= 1996])
pre[, wave := fcase(g == 0, "never", g <= 2003, "early_1997_2003",
                    g <= 2009, "main_2004_2009", default = "late_2010_plus")]
pre[, t0 := year - 1990]
for (y in c("l_mfg", "l_ei", "l_oth")) {
  m <- feols(as.formula(paste(y, "~ i(wave, t0, ref = 'never') | state + year")),
             pre, cluster = ~ state)
  cat("\n--", y, "--\n")
  print(coeftable(m), digits = 3)
}
cat("\nStates per wave:\n")
print(unique(pre[, .(state, wave)])[, .N, by = wave])

# ---- D. Shift-share control in TWFE -----------------------------------------
cat("\n== D. TWFE with shift-share (industry-mix) control ==\n")
fmt <- function(m) {
  ct <- coeftable(m)["rps_adoption", ]
  star <- ifelse(ct[4] < 0.05, "*", ifelse(ct[4] < 0.10, "+", ""))
  sprintf("%.3f%s (%.3f)", ct[1], star, ct[2])
}
st <- merge(emp, bk$l_mfg[, .(state, year, b_mfg = l_bartik)],
            by = c("state", "year"))
st <- merge(st, bk$l_ei[, .(state, year, b_ei = l_bartik)],
            by = c("state", "year"))
st <- merge(st, bk$l_oth[, .(state, year, b_oth = l_bartik)],
            by = c("state", "year"))
dt <- rbindlist(lapply(list(c("l_mfg", "b_mfg"), c("l_ei", "b_ei"),
                            c("l_oth", "b_oth")), function(v) {
  f0 <- paste(v[1], "~ rps_adoption")
  f1 <- paste(v[1], "~ rps_adoption +", v[2])
  data.table(
    outcome = v[1],
    twfe = fmt(feols(as.formula(paste(f0, "| state + year")), st, cluster = ~ state)),
    twfe_bartik = fmt(feols(as.formula(paste(f1, "| state + year")), st, cluster = ~ state)),
    trends = fmt(feols(as.formula(paste(f0, "| state[year] + year")), st, cluster = ~ state)),
    trends_bartik = fmt(feols(as.formula(paste(f1, "| state[year] + year")), st, cluster = ~ state)))
}))
print(dt)
cat("\nDoes the shift-share series predict employment? (TWFE, no RPS term)\n")
print(coeftable(feols(l_mfg ~ b_mfg | state + year, st, cluster = ~ state)),
      digits = 3)
sink()
