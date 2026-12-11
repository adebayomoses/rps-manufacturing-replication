# Second-round referee requests.
#   A. Calendar-time gap by adoption wave: does the 2003-2010 widening appear
#      also for states that had already adopted (1997-2003) and for states
#      that had not yet adopted (2010 or later)? If so it is a calendar-time
#      shock, not adoption. Figure and regression (slope change after 2003).
#   B. Factor models compared out of sample: fect placebo test that holds out
#      the last three (and five) pre-adoption years and predicts them; and
#      interactive fixed effects with 0, 1, 2 and 3 factors.
#   C. Exact HonestDiD breakdown values on a fine grid of M.
#   D. Preferred estimator and interactive fixed effects on 1997-2022 only.
# Output: output/29_referee_round2.txt, fig_cohort_gap.png, factor_robustness.csv
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(fect)
  library(HonestDiD)
  library(ggplot2)
})
setFixest_notes(FALSE)
set.seed(20261213)
sink("output/29_referee_round2.txt", split = TRUE)
emp <- fread("output/state_panel.csv")

# ---- A. Gap by wave ---------------------------------------------------------------
cat("== A. Gap in mean log manufacturing employment vs never-adopters, by wave ==\n")
e <- emp[!is.na(l_mfg) & state != "DC"]
e[, wave := fcase(g == 0, "never", g <= 2003, "Early adopters (1997-2003, 8 states)",
                  g <= 2009, "Main wave (2004-2009, 21 states)", default = "Late adopters (2015, 2020; 2 states)")]
m <- e[, .(y = mean(l_mfg)), by = .(wave, year)]
m <- merge(m[wave != "never"], m[wave == "never", .(year, yn = y)], by = "year")
m[, gap := y - yn][, gap := gap - gap[year == 1990], by = wave]
for (w in unique(m$wave)) {
  gp <- m[wave == w][order(year)]; gv <- setNames(gp$gap, gp$year)
  f <- function(a, b) 100 * (gv[[as.character(b)]] - gv[[as.character(a)]]) / (b - a)
  cat(sprintf("%-40s per year: 1990-96 %5.2f | 1996-03 %5.2f | 2003-10 %5.2f | 2010-22 %5.2f\n",
              w, f(1990, 1996), f(1996, 2003), f(2003, 2010), f(2010, 2022)))
}
d <- e[year >= 1996 & year <= 2010][, t := year - 1996][, p2 := pmax(year - 2003, 0)]
d[, wv := fcase(wave == "never", "never", grepl("^Early", wave), "early",
                grepl("^Main", wave), "main", default = "late")]
mm <- feols(l_mfg ~ i(wv, t, ref = "never") + i(wv, p2, ref = "never") | state + year, d, cluster = ~ state)
cat("\nChange in each wave's slope relative to never-adopters after 2003 (1996-2010):\n")
ct <- coeftable(mm); print(round(ct[grep("p2", rownames(ct)), ], 4))
cat("Test that the post-2003 slope change is equal for all three waves: ")
w <- wald(mm, keep = "p2", print = FALSE)
h <- feols(l_mfg ~ i(wv, t, ref = "never") + I((wv != "never") * p2) | state + year, d, cluster = ~ state)
cat(sprintf("common change = %.4f (SE %.4f)\n", coef(h)[["I((wv != \"never\") * p2)"]], se(h)[["I((wv != \"never\") * p2)"]]))
g <- ggplot(m, aes(year, gap, colour = wave)) +
  annotate("rect", xmin = 2003, xmax = 2010, ymin = -Inf, ymax = Inf, alpha = 0.10) +
  geom_hline(yintercept = 0, colour = "grey40") + geom_line(linewidth = 0.8) +
  scale_colour_manual(values = c("#7b3294", "#1f6fb2", "#d4762c")) +
  scale_x_continuous(breaks = seq(1990, 2022, 4)) +
  labs(x = NULL, y = "Gap vs never-adopters, 1990 = 0 (log points)", colour = NULL) +
  theme_minimal(base_size = 11) + theme(legend.position = "top", panel.grid.minor = element_blank()) +
  guides(colour = guide_legend(nrow = 2))
ggsave("output/fig_cohort_gap.png", g, width = 7, height = 4.2, dpi = 200, bg = "white")

# ---- B. Factor models: placebo (out of sample) and number of factors -------------
cat("\n== B1. fect placebo test: hold out the last 3 / 5 pre-adoption years ==\n")
cat("placebo ATT = mean (actual - predicted) in the held-out untreated years; near 0 = good out-of-sample fit\n")
rows <- list()
for (o in c("l_mfg", "l_ei")) {
  dd <- as.data.frame(emp[!is.na(get(o)), .(state, year, y = get(o), D = as.integer(g > 0 & year >= g))])
  for (meth in c("ife", "mc")) for (pp in list(c(-2, 0), c(-4, 0))) {
    f <- tryCatch(
      fect(y ~ D, data = dd, index = c("state", "year"), method = meth, CV = TRUE,
           r = c(0, 4), force = "two-way", se = TRUE, nboots = 200, parallel = FALSE,
           placeboTest = TRUE, placebo.period = pp),
      error = function(e) { cat(o, meth, "failed:", conditionMessage(e), "\n"); NULL })
    if (is.null(f)) next
    pl <- f$est.placebo
    cat(sprintf("%-6s %-4s held out %d yrs: placebo ATT = %7.4f (SE %.4f, p = %.3f)\n", o, meth,
                diff(pp) + 1, pl[1, "ATT"], pl[1, "S.E."], pl[1, "p.value"]))
    rows[[length(rows) + 1]] <- data.table(outcome = o, method = meth, held_out = diff(pp) + 1,
                                           placebo = pl[1, "ATT"], se = pl[1, "S.E."], p = pl[1, "p.value"])
  }
}
cat("\n== B2. Interactive fixed effects with a fixed number of factors, ATT(0-12) ==\n")
for (o in c("l_mfg", "l_ei")) {
  dd <- as.data.frame(emp[!is.na(get(o)), .(state, year, y = get(o), D = as.integer(g > 0 & year >= g))])
  for (r in 0:3) {
    f <- fect(y ~ D, data = dd, index = c("state", "year"), method = "ife", CV = FALSE, r = r,
              force = "two-way", se = TRUE, nboots = 200, parallel = FALSE)
    post <- which(f$time >= 1 & f$time <= 13); w <- f$count[post] / sum(f$count[post])
    a <- sum(w * f$att[post]); s <- sd(colSums(w * f$att.boot[post, , drop = FALSE]))
    pre <- which(f$time >= -9 & f$time <= 0)
    cat(sprintf("%-6s factors = %d  ATT(0-12) = %7.3f (%.3f)  mean |pre-adoption residual| = %.4f\n",
                o, r, a, s, mean(abs(f$att[pre]))))
    rows[[length(rows) + 1]] <- data.table(outcome = o, method = paste0("ife_r", r), held_out = NA,
                                           placebo = a, se = s, p = NA)
  }
}
fwrite(rbindlist(rows, fill = TRUE), "output/factor_robustness.csv")

# ---- C. Exact breakdown values ---------------------------------------------------------
cat("\n== C. HonestDiD breakdown values, fine grid (step 0.00005) ==\n")
z <- readRDS("output/20_event_coefs.rds"); ks <- z$ks
npre <- sum(ks < 0); npost <- sum(ks >= 0); lv <- rep(1 / npost, npost)
for (o in c("l_mfg", "l_ei", "l_gdp_mfg")) {
  b <- z$coefs[[o]]
  s <- as.data.table(createSensitivityResults(b$beta, b$sigma, npre, npost,
                                              Mvec = seq(0, 0.002, by = 0.00005), l_vec = lv))
  cat(sprintf("%-10s rules out a 10%% loss up to M = %.5f; the TWFE loss (-0.096) up to M = %.5f\n", o,
              s[lb > log(0.9), max(M)], s[lb > -0.096, max(M)]))
}

# ---- D. 1997-2022 sample ------------------------------------------------------------------
cat("\n== D. Preferred estimator and interactive fixed effects on 1997-2022 ==\n")
impute <- function(d, min_pre = 5L) {
  d <- copy(d)[, rel := fifelse(g > 0, year - g, NA_integer_)][, treated := g > 0 & year >= g]
  npre <- d[g > 0 & !treated, .N, by = unit]
  d <- d[unit %in% c(d[g == 0, unique(unit)], npre[N >= min_pre, unit])]
  m <- feols(y ~ 1 | unit[year] + year, d[treated == FALSE], fixef.rm = "none")
  f <- fixef(m); t <- d[treated == TRUE & rel <= 12]
  tau <- t$y - (f$unit[as.character(t$unit)] + f$year[as.character(t$year)] +
                f[["unit[[year]]"]][as.character(t$unit)] * t$year)
  list(att12 = mean(tau, na.rm = TRUE), n = uniqueN(t$unit[!is.na(tau)]))
}
for (o in c("l_mfg", "l_ei")) {
  dd <- emp[year >= 1997 & !is.na(get(o)), .(state, year, g, y = get(o))][, unit := state]
  est <- impute(dd); st <- unique(dd$state)
  bs <- replicate(499, { pk <- sample(st, length(st), TRUE)
    b <- rbindlist(lapply(seq_along(pk), function(k) dd[state == pk[k]][, unit := paste(state, k)]))
    tryCatch(impute(b)$att12, error = function(e) NA_real_) })
  cat(sprintf("%-6s preferred, 1997+: %.3f (%.3f), adopters = %d\n", o, est$att12, sd(bs, na.rm = TRUE), est$n))
  f <- fect(y ~ D, data = as.data.frame(dd[, D := as.integer(g > 0 & year >= g)]),
            index = c("state", "year"), method = "ife", CV = TRUE, r = c(0, 4),
            force = "two-way", se = TRUE, nboots = 200, parallel = FALSE)
  post <- which(f$time >= 1 & f$time <= 13); w <- f$count[post] / sum(f$count[post])
  cat(sprintf("%-6s IFE, 1997+: %.3f (%.3f), factors = %d\n", o, sum(w * f$att[post]),
              sd(colSums(w * f$att.boot[post, , drop = FALSE])), f$r.cv))
}
sink()
