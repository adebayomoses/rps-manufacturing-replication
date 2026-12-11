# Investigating the establishment result (Section 7.5).
#  1. Bootstrap standard errors for the clean-pair imputation estimates
#     (trends fitted before adoption), by industry.
#  2. Average establishment size (employment per establishment): does it
#     rise, as consolidation would imply?
#  3. Ending in 2016: is the result driven by the 2017 switch to the
#     published Census files?
#  4. State-level establishment counts.
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(did)
})
setFixest_notes(FALSE)
set.seed(20261114)
sink("output/15_establishments.txt", split = TRUE)

b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
first <- b[industry == "manufacturing" & rps_adoption == 1,
           .(adopt_year = min(year)), by = state]
b <- b[industry %in% c("manufacturing", "energy_intensive",
                       "other_manufacturing") & year >= 1998 & !is.na(est)]
b <- merge(b, first, by = "state", all.x = TRUE)
na <- setNames(first$adopt_year, first$state)
b[, nbr := na[neighbor_state]]
cl <- b[(adopt_year %between% c(2003, 2015) & is.na(nbr)) |
          (is.na(adopt_year) & nbr %between% c(2003, 2015))]
cl[, `:=`(ev = fifelse(is.na(adopt_year), nbr, adopt_year),
          tr = as.integer(!is.na(adopt_year)))]
cl[, `:=`(D = tr == 1 & year >= ev, rel = year - ev)]
cl[, `:=`(lest = log1p(est), lemp = log1p(emp),
          lsize = log((emp + 1) / (est + 1)))]

impute <- function(d, y, trend) {
  d <- copy(d)
  d[, `:=`(unit = paste(draw, pair_id, side), py = paste(draw, pair_id, year))]
  f <- as.formula(paste(y, "~ 0 |", if (trend) "unit[year] + py" else
    "unit + py"))
  m <- feols(f, d[D == FALSE], fixef.rm = "none")
  fe <- fixef(m)
  t <- d[D == TRUE]
  yh <- fe$unit[t$unit] + fe$py[t$py]
  if (trend) yh <- yh + fe[["unit[[year]]"]][t$unit] * t$year
  tau <- t[[y]] - yh
  ok <- !is.na(tau)
  list(att = mean(tau[ok]), by_rel = tapply(tau[ok], pmin(t$rel[ok], 10L),
                                            mean))
}
boot <- function(d, y, trend, reps = 999) {
  borders <- unique(d$border)
  est <- impute(d[, draw := 0L], y, trend)
  bs <- replicate(reps, {
    pick <- sample(borders, length(borders), replace = TRUE)
    dd <- rbindlist(lapply(seq_along(pick), function(k)
      d[border == pick[k]][, draw := k]))
    impute(dd, y, trend)$att
  })
  list(est = est, se = sd(bs, na.rm = TRUE))
}

cat("== 1-2. Clean pairs (adoption 2003-2015, 345 pairs), imputation ==\n")
res <- list()
for (i in c("manufacturing", "other_manufacturing", "energy_intensive")) {
  for (y in c("lest", "lemp", "lsize")) {
    for (trend in c(FALSE, TRUE)) {
      r <- boot(cl[industry == i], y, trend)
      res[[length(res) + 1]] <- data.table(
        industry = i, outcome = y, trends = trend, att = r$est$att,
        se = r$se)
      cat(sprintf("%-20s %-6s trends=%-5s ATT = %7.3f (boot SE %.3f)\n", i,
                  y, trend, r$est$att, r$se))
    }
  }
}
fwrite(rbindlist(res), "output/establishments_imputation.csv")

cat("\n== 3. Ending in 2016 (clean pairs adopting 2003-2012) ==\n")
cl16 <- cl[year <= 2016 & ev <= 2012]
for (i in c("manufacturing", "other_manufacturing")) {
  for (trend in c(FALSE, TRUE)) {
    r <- boot(cl16[industry == i], "lest", trend, reps = 999)
    cat(sprintf("%-20s trends=%-5s ATT = %7.3f (boot SE %.3f)\n", i, trend,
                r$est$att, r$se))
  }
}

cat("\n== 4. State-level establishment counts, 1998-2022 ==\n")
p <- as.data.table(readRDS("../data/county_manufacturing_panel.rds"))
se <- p[industry %in% c("manufacturing", "energy_intensive",
                        "other_manufacturing") & year >= 1998,
        .(est = sum(est, na.rm = TRUE)), by = .(state, year, industry)]
se <- dcast(se, state + year ~ industry, value.var = "est")
st <- fread("output/state_panel.csv")[, .(state, year, g, id)]
se <- merge(se, st, by = c("state", "year"))
se[, `:=`(l_est = log(manufacturing), l_est_ei = log(energy_intensive),
          l_est_oth = log(other_manufacturing))]
fmt <- function(m) {
  ct <- coeftable(m)[1, ]
  sprintf("%.3f%s (%.3f)", ct[1], ifelse(ct[4] < 0.05, "*",
                                         ifelse(ct[4] < 0.1, "+", "")), ct[2])
}
for (y in c("l_est", "l_est_ei", "l_est_oth")) {
  d <- se[, rps := as.integer(g > 0 & year >= g)]
  a <- fmt(feols(as.formula(paste(y, "~ rps | state + year")), d,
                 cluster = ~ state))
  b2 <- fmt(feols(as.formula(paste(y, "~ rps | state[year] + year")), d,
                  cluster = ~ state))
  m <- suppressWarnings(att_gt(y, "year", "id", "g", data = as.data.frame(d),
                               control_group = "nevertreated",
                               base_period = "universal", bstrap = TRUE,
                               biters = 999, clustervars = "id"))
  s <- suppressWarnings(aggte(m, type = "simple", na.rm = TRUE))
  dy <- suppressWarnings(aggte(m, type = "dynamic", min_e = -5, max_e = 10,
                               na.rm = TRUE))
  cat(sprintf("%-10s TWFE %s | trends %s | CS %.3f (%.3f), pre-mean %.3f\n",
              y, a, b2, s$overall.att, s$overall.se,
              mean(dy$att.egt[dy$egt < -1])))
}
sink()
