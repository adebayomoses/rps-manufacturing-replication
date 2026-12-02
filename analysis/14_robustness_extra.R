# Robustness checks not yet run at the state level, and the pre-trend check
# for establishments at the border.
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(did)
})
setFixest_notes(FALSE)
set.seed(20261114)
sink("output/14_robustness_extra.txt", split = TRUE)

st <- fread("output/state_panel.csv")
fmt <- function(m, x) {
  ct <- coeftable(m)[x, ]
  star <- ifelse(ct[4] < 0.05, "*", ifelse(ct[4] < 0.10, "+", ""))
  sprintf("%.3f%s (%.3f)", ct[1], star, ct[2])
}
cs_att <- function(d, y, gvar) {
  d <- d[!is.na(get(y))]
  full <- d[, .N, by = id][N == max(N), id]
  m <- suppressWarnings(att_gt(
    yname = y, tname = "year", idname = "id", gname = gvar,
    data = as.data.frame(d[id %in% full]), control_group = "nevertreated",
    est_method = "reg", base_period = "universal", bstrap = TRUE,
    biters = 999, clustervars = "id"))
  a <- suppressWarnings(aggte(m, type = "simple", na.rm = TRUE))
  sprintf("%.3f (%.3f)", a$overall.att, a$overall.se)
}

# First compliance year as treatment start
fc <- as.data.table(rpspanel::rps_stringency(1990:2022, method = "adoption",
                                             adopt_from = "first_compliance"))
setnames(fc, "rps_adoption", "rps_fc")
st <- merge(st, fc[, .(state, year, rps_fc)], by = c("state", "year"))
gfc <- st[rps_fc == 1, .(g_fc = min(year)), by = state]
st <- merge(st, gfc, by = "state", all.x = TRUE)
st[is.na(g_fc), g_fc := 0L]
# States whose first compliance year is 1990 have no pre-period
st_fc <- st[g_fc == 0 | g_fc > 1991]

rows <- list()
for (y in c("l_mfg", "l_ei", "l_oth")) {
  rows[[length(rows) + 1]] <- data.table(
    outcome = y,
    baseline_twfe = fmt(feols(as.formula(paste(y, "~ rps_adoption | state + year")),
                              st, cluster = ~ state), "rps_adoption"),
    baseline_trend = fmt(feols(as.formula(paste(y, "~ rps_adoption | state[year] + year")),
                               st, cluster = ~ state), "rps_adoption"),
    baseline_cs = cs_att(st, y, "g"),
    fc_twfe = fmt(feols(as.formula(paste(y, "~ rps_fc | state + year")),
                        st_fc, cluster = ~ state), "rps_fc"),
    fc_trend = fmt(feols(as.formula(paste(y, "~ rps_fc | state[year] + year")),
                         st_fc, cluster = ~ state), "rps_fc"),
    fc_cs = cs_att(st_fc, y, "g_fc"),
    to2016_twfe = fmt(feols(as.formula(paste(y, "~ rps_adoption | state + year")),
                            st[year <= 2016], cluster = ~ state), "rps_adoption"),
    to2016_trend = fmt(feols(as.formula(paste(y, "~ rps_adoption | state[year] + year")),
                             st[year <= 2016], cluster = ~ state), "rps_adoption"),
    to2016_cs = cs_att(st[year <= 2016], y, "g")
  )
}
cat("== Table R5: state level, timing and sample period ==\n")
r5 <- rbindlist(rows)
print(t(r5))
fwrite(r5, "output/robust_state_timing_period.csv")

# Establishments at the border: trends and clean-pair pre-trends
b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
b <- b[industry %in% c("manufacturing", "energy_intensive") & year >= 1998 &
         !is.na(est)]
b[, lest := log1p(est)]
cl <- ~ state + border
cat("\n== Table R6: establishments, border pairs, 1998-2022 ==\n")
r6 <- rbindlist(lapply(c("manufacturing", "energy_intensive"), function(i) {
  d <- b[industry == i]
  data.table(industry = i,
             pair_fe = fmt(feols(lest ~ rps_adoption | geoid + pair_id^year,
                                 d, cluster = cl), "rps_adoption"),
             county_trends = fmt(feols(lest ~ rps_adoption |
                                         geoid[year] + pair_id^year,
                                       d, cluster = cl), "rps_adoption"))
}))
print(r6)
adopt <- b[rps_adoption == 1, .(adopt_year = min(year)), by = state]
# adoption years from the full panel (1998 start would misdate earlier ones)
full <- as.data.table(readRDS("../data/border_pair_panel.rds"))[
  industry == "manufacturing" & rps_adoption == 1,
  .(adopt_year = min(year)), by = state]
b <- merge(b, full, by = "state", all.x = TRUE)
na <- setNames(full$adopt_year, full$state)
b[, nbr_adopt_year := na[neighbor_state]]
clean <- b[(adopt_year %between% c(2003, 2015) & is.na(nbr_adopt_year)) |
             (is.na(adopt_year) & nbr_adopt_year %between% c(2003, 2015))]
clean[, event_year := fifelse(is.na(adopt_year), nbr_adopt_year, adopt_year)]
clean[, treated := as.integer(!is.na(adopt_year))]
clean[, rel := pmin(pmax(year - event_year, -5L), 10L)]
cat("\nClean pairs with adoption 2003-2015 (at least 5 pre-years from 1998):",
    uniqueN(clean$pair_id), "pairs\n")
for (i in c("manufacturing", "energy_intensive")) {
  m <- feols(lest ~ i(rel, treated, ref = -1) | geoid + pair_id^year,
             clean[industry == i], cluster = cl)
  w <- wald(m, keep = "rel::-[2-5]:", print = FALSE)
  pool <- feols(lest ~ I(treated * (year >= event_year)) | geoid + pair_id^year,
                clean[industry == i], cluster = cl)
  cat(sprintf("%-17s clean-pair DiD %s; leads -5..-2 joint p = %.3f\n", i,
              fmt(pool, names(coef(pool))[1]), w$p))
}
sink()
