# Referee checks (round with job counts, event-time composition and
# not-yet-treated controls).
#   A. Job and dollar conversions. A percentage effect x on the log scale
#      (beta) is converted with the counterfactual as the base: observed
#      2022 employment E would have been E * exp(-beta) without the policy,
#      so a loss of beta < 0 is E * (exp(-beta) - 1) jobs. Earlier scripts
#      (13, 20) multiplied E by the percentage loss, which understates it.
#   B. Event-time composition: the state event study of script 20 is
#      unbalanced (early adopters have at most 7-13 pre-adoption years).
#      Re-estimate it on adopters observed over the full window k = -7..12
#      (adoption 1997-2010) and compare the pre-adoption slope.
#   C. Callaway-Sant'Anna with not-yet-treated controls (script 04 uses
#      never-treated controls).
# Output: output/34_jobs_balanced_nyt.txt
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(did)
})
setFixest_notes(FALSE)
set.seed(20261212)
sink("output/34_jobs_balanced_nyt.txt", split = TRUE)

# ---- A. Conversions ---------------------------------------------------------
base <- c(l_mfg = 8443204, l_ei = 1450532, l_gdp_mfg = 1772542)   # 2022 jobs; 2025 $m
loss_old <- function(beta, E) E * (1 - exp(beta))     # share of observed level
loss_new <- function(beta, E) E * (exp(-beta) - 1)    # counterfactual base
w <- fread("output/wild_bootstrap.csv")
twfe <- w[level == "state" & outcome == "l_mfg" & trends == FALSE, estimate]
se_tr <- w[level == "state" & outcome == "l_mfg" & trends == TRUE, se]
h <- fread("output/honestdid_imputation.csv")[restriction == "smoothness" & M == 0]
cs_mfg <- -0.078                                      # script 04, never-treated controls
rows <- rbind(
  data.table(item = "Callaway-Sant'Anna loss", beta = cs_mfg, E = base[["l_mfg"]]),
  data.table(item = "TWFE loss", beta = twfe, E = base[["l_mfg"]]),
  data.table(item = "Robust bound, M = 0, manufacturing", beta = h[outcome == "l_mfg", lb], E = base[["l_mfg"]]),
  data.table(item = "Robust bound, M = 0, energy-intensive", beta = h[outcome == "l_ei", lb], E = base[["l_ei"]]),
  data.table(item = "Robust bound, M = 0, real mfg GDP ($m)", beta = h[outcome == "l_gdp_mfg", lb], E = base[["l_gdp_mfg"]]),
  data.table(item = "MDE, state trends (2.8 SE)", beta = -2.8 * se_tr, E = base[["l_mfg"]]),
  data.table(item = "Cost channel, 0.3% loss", beta = log(1 - 0.003), E = base[["l_mfg"]]))
rows[, `:=`(pct = 100 * (exp(beta) - 1), old = round(loss_old(beta, E)), new = round(loss_new(beta, E)))]
cat("== A. Losses in jobs (or $ million), old and corrected base ==\n")
print(rows[, .(item, beta = round(beta, 4), pct = round(pct, 2), old, new)])

# ---- B. Balanced event window --------------------------------------------------
emp <- fread("output/state_panel.csv")
K_PRE <- -7L; K_POST <- 12L
ks <- c(K_PRE:-2L, 0L:K_POST)
event_coefs <- function(d, keep = NULL) {              # as in script 20
  d <- copy(d)[, rel := fifelse(g > 0, year - g, NA_integer_)]
  d[, treated := g > 0 & year >= g]
  npre <- d[g > 0 & !treated, .N, by = unit]
  d <- d[unit %in% c(d[g == 0, unique(unit)], npre[N >= 5L, unit])]
  m <- feols(y ~ 1 | unit + year, d[g == 0], fixef.rm = "none")
  gy <- fixef(m)$year
  a <- d[g > 0 & rel %between% c(K_PRE, K_POST)]
  if (!is.null(keep)) a <- a[g %between% keep]
  a[, r := y - gy[as.character(year)]]
  a <- merge(a, a[rel == -1L, .(unit, r0 = r)], by = "unit")
  v <- a[, .(theta = mean(r - r0)), keyby = rel]
  setNames(v$theta, v$rel)[as.character(ks)]
}
pre_slope <- function(th) {                             # OLS slope through 0 at k = -1
  k <- ks[ks < 0] + 1; y <- th[ks < 0]; sum(k * y) / sum(k^2)
}
both <- function(d) {
  f <- event_coefs(d); b <- event_coefs(d, keep = c(1997L, 2010L))
  c(full = pre_slope(f), balanced = pre_slope(b), diff = pre_slope(b) - pre_slope(f))
}
d <- emp[!is.na(l_mfg), .(state, year, g, y = l_mfg)][, unit := state]
est <- both(d); st <- unique(d$state)
bs <- t(replicate(499, {
  pk <- sample(st, length(st), TRUE)
  b <- rbindlist(lapply(seq_along(pk), function(k) d[state == pk[k]][, unit := paste(state, k)]))
  tryCatch(both(b), error = function(e) rep(NA_real_, 3))
}))
cat("\n== B. Pre-adoption slope of the event study (log points per year, k = -7..-1) ==\n")
cat(sprintf("Adopters in balanced window (adopted 1997-2010): %d\n",
            d[g %between% c(1997L, 2010L), .(npre = sum(year < g)), by = state][npre >= 5L, .N]))
for (k in names(est)) cat(sprintf("  %-9s %.4f (SE %.4f)\n", k, est[[k]], sd(bs[, k], na.rm = TRUE)))
cat("Coefficients, full and balanced:\n")
print(data.table(k = ks, full = round(event_coefs(d), 4),
                 balanced = round(event_coefs(d, keep = c(1997L, 2010L)), 4)))

# ---- C. Callaway-Sant'Anna, not-yet-treated controls -------------------------
cat("\n== C. Callaway-Sant'Anna ATT, not-yet-treated vs never-treated controls ==\n")
st2 <- copy(emp)
for (y in c("l_mfg", "l_ei")) {
  dd <- st2[!is.na(get(y))]
  full <- dd[, .N, by = id][N == max(N), id]; dd <- dd[id %in% full]
  for (cg in c("nevertreated", "notyettreated")) {
    m <- att_gt(yname = y, tname = "year", idname = "id", gname = "g",
                data = as.data.frame(dd), control_group = cg, est_method = "reg",
                base_period = "universal", bstrap = TRUE, biters = 999, clustervars = "id")
    s <- aggte(m, type = "simple", na.rm = TRUE)
    cat(sprintf("%-6s %-14s ATT %.4f (SE %.4f) = %+.1f%%\n", y, cg, s$overall.att,
                s$overall.se, 100 * (exp(s$overall.att) - 1)))
  }
}
sink()
