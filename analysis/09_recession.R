# Recession check. Ten of 32 adopters adopted in 2007-2009, during the
# Great Recession. Does differential exposure to the recession drive the
# results?
#  1. Drop the 2007-2009 adoption cohorts.
#  2. Drop the years 2008-2011.
#  3. Exposure controls: year-specific slopes on pre-period manufacturing
#     intensity and energy-intensive share (fixest `year[x]`).
#  4. Callaway-Sant'Anna with the same exposure covariates (conditional
#     parallel trends).
suppressPackageStartupMessages({
  library(fixest)
  library(data.table)
  library(did)
})
setFixest_notes(FALSE)
set.seed(20261113)
sink("output/09_recession.txt", split = TRUE)

# ---- State panel: employment 1990-2022 and BEA/EIA 1990-2025 ----------------
e <- fread("output/state_panel.csv")[, .(state, year, l_mfg, l_ei, l_oth, mfg,
                                         ei)]
o <- fread("output/state_panel_bea_eia.csv")
st <- merge(o, e, by = c("state", "year"), all.x = TRUE)
# Exposure measured before the recession and before most adoption:
# manufacturing share of state GDP and energy-intensive share of
# manufacturing employment, 1997-2000 averages.
base <- st[year %in% 1997:2000, .(x_mfgsh = mean(mfg_share, na.rm = TRUE),
                                  x_eish = mean(ei / mfg, na.rm = TRUE)),
           by = state]
st <- merge(st, base, by = "state")
st[, `:=`(x_mfgsh = (x_mfgsh - mean(x_mfgsh, na.rm = TRUE)) / sd(x_mfgsh, na.rm = TRUE),
          x_eish = (x_eish - mean(x_eish, na.rm = TRUE)) / sd(x_eish, na.rm = TRUE))]
cat("Adoption cohorts 2007-2009:",
    paste(unique(st[g %in% 2007:2009, state]), collapse = " "), "\n\n")

outs <- c(l_mfg = "Mfg employment", l_ei = "EI employment",
          l_gdp_mfg = "Real mfg GDP", l_gdp_ei = "Real EI GDP",
          l_pind = "Industrial price")
variants <- list(
  baseline = list(d = st, ctrl = FALSE),
  drop_2007_09_cohorts = list(d = st[!g %in% 2007:2009], ctrl = FALSE),
  drop_2008_11_years = list(d = st[!year %in% 2008:2011], ctrl = FALSE),
  exposure_controls = list(d = st, ctrl = TRUE)
)
fmt <- function(m) {
  ct <- coeftable(m)["rps_adoption", ]
  star <- ifelse(ct[4] < 0.05, "*", ifelse(ct[4] < 0.10, "+", ""))
  sprintf("%.3f%s (%.3f)", ct[1], star, ct[2])
}
twfe <- function(y, d, ctrl, trend) {
  fe <- c(if (trend) "state[year]" else "state", "year",
          if (ctrl) c("year[x_mfgsh]", "year[x_eish]"))
  feols(as.formula(paste(y, "~ rps_adoption |", paste(fe, collapse = " + "))),
        data = d, cluster = ~ state)
}
for (trend in c(FALSE, TRUE)) {
  cat(if (trend) "== Table R2: TWFE + state trends ==\n" else
    "== Table R1: TWFE, state + year FE ==\n")
  tab <- rbindlist(lapply(names(variants), function(v) {
    vv <- variants[[v]]
    as.data.table(c(list(variant = v), lapply(names(outs), function(y) {
      fmt(twfe(y, vv$d, vv$ctrl, trend))
    }) |> setNames(outs)))
  }))
  print(tab)
  fwrite(tab, sprintf("output/recession_twfe%s.csv", if (trend) "_trends" else ""))
  cat("\n")
}

cat("== Table R3: Callaway-Sant'Anna ATT, never-treated controls ==\n")
cs <- function(y, d, xf = ~ 1) {
  d <- d[!is.na(get(y))]
  full <- d[, .N, by = id][N == max(N), id]
  d <- d[id %in% full]
  m <- suppressWarnings(att_gt(
    yname = y, tname = "year", idname = "id", gname = "g", xformla = xf,
    data = as.data.frame(d), control_group = "nevertreated",
    est_method = "reg", base_period = "universal", bstrap = TRUE,
    biters = 999, clustervars = "id"))
  a <- suppressWarnings(aggte(m, type = "simple", na.rm = TRUE))
  dyn <- suppressWarnings(aggte(m, type = "dynamic", min_e = -8, max_e = 12,
                                na.rm = TRUE))
  sprintf("%.3f (%.3f) pre %.3f", a$overall.att, a$overall.se,
          mean(dyn$att.egt[dyn$egt < -1]))
}
cvars <- list(
  baseline = list(d = st, xf = ~ 1),
  drop_2007_09_cohorts = list(d = st[!g %in% 2007:2009], xf = ~ 1),
  exposure_covariates = list(d = st, xf = ~ x_mfgsh + x_eish)
)
tab3 <- rbindlist(lapply(names(cvars), function(v) {
  vv <- cvars[[v]]
  as.data.table(c(list(variant = v), lapply(names(outs), function(y) {
    tryCatch(cs(y, vv$d, vv$xf), error = function(e) "failed")
  }) |> setNames(outs)))
}))
print(tab3)
fwrite(tab3, "output/recession_cs.csv")

# ---- Border pairs ------------------------------------------------------------
cat("\n== Table R4: border pairs ==\n")
b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
b <- b[!is.na(emp) & industry %in% c("manufacturing", "energy_intensive")]
b[, ly := log1p(emp)]
cb <- b[year %in% 1997:2000, .(x_lmfg = mean(ly[industry == "manufacturing"]),
                              x_eish = sum(emp[industry == "energy_intensive"]) /
                                max(sum(emp[industry == "manufacturing"]), 1)),
        by = geoid]
b <- merge(b, unique(cb), by = "geoid")
adopt <- b[rps_adoption == 1, .(adopt_year = min(year)), by = state]
b <- merge(b, adopt, by = "state", all.x = TRUE)
na <- setNames(adopt$adopt_year, adopt$state)
b[, nbr_adopt_year := na[neighbor_state]]
b[, event_year := fifelse(is.na(adopt_year), nbr_adopt_year, adopt_year)]
clean <- b[(!is.na(adopt_year) & adopt_year %between% c(1995, 2015) &
              is.na(nbr_adopt_year)) |
             (is.na(adopt_year) & nbr_adopt_year %between% c(1995, 2015))]
clean[, post := as.integer(!is.na(adopt_year) & year >= adopt_year)]
cl <- ~ state + border
bfit <- function(d, i, ctrl, trend, x = "rps_adoption") {
  fe <- c(if (trend) "geoid[year]" else "geoid", "pair_id^year",
          if (ctrl) c("year[x_lmfg]", "year[x_eish]"))
  feols(as.formula(paste("ly ~", x, "|", paste(fe, collapse = " + "))),
        data = d[industry == i], cluster = cl)
}
fmtb <- function(m) {
  ct <- coeftable(m)[1, ]
  star <- ifelse(ct[4] < 0.05, "*", ifelse(ct[4] < 0.10, "+", ""))
  sprintf("%.3f%s (%.3f)", ct[1], star, ct[2])
}
rows <- list(
  "All pairs, baseline" = list(d = b, c = FALSE, x = "rps_adoption"),
  "All pairs, drop 2007-09 cohorts" = list(d = b[!state %in% adopt[adopt_year %in% 2007:2009, state] &
                                               !neighbor_state %in% adopt[adopt_year %in% 2007:2009, state]],
                                         c = FALSE, x = "rps_adoption"),
  "All pairs, drop 2008-11" = list(d = b[!year %in% 2008:2011], c = FALSE,
                                  x = "rps_adoption"),
  "All pairs, exposure controls" = list(d = b, c = TRUE, x = "rps_adoption"),
  "Clean pairs, baseline" = list(d = clean, c = FALSE, x = "post"),
  "Clean pairs, drop 2007-09 cohorts" = list(d = clean[!event_year %in% 2007:2009],
                                           c = FALSE, x = "post"),
  "Clean pairs, exposure controls" = list(d = clean, c = TRUE, x = "post")
)
tab4 <- rbindlist(lapply(names(rows), function(r) {
  rr <- rows[[r]]
  data.table(variant = r,
             mfg = fmtb(bfit(rr$d, "manufacturing", rr$c, FALSE, rr$x)),
             ei = fmtb(bfit(rr$d, "energy_intensive", rr$c, FALSE, rr$x)),
             mfg_trend = fmtb(bfit(rr$d, "manufacturing", rr$c, TRUE, rr$x)),
             ei_trend = fmtb(bfit(rr$d, "energy_intensive", rr$c, TRUE, rr$x)))
}))
print(tab4)
fwrite(tab4, "output/recession_border.csv")
sink()
