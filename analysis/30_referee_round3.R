# Third-round referee requests.
#   A. Bias-corrected preferred estimate with a joint block bootstrap: in each
#      draw over states, estimate the preferred imputation ATT (event years
#      0-12), the hold-out extrapolation error by horizon (last H untreated
#      pre-adoption years held out), extend a linear fit of that error to
#      event years 0-12, and subtract its average. H = 8 (main) and H = 5.
#   B. Cohort test: precision of the differences between waves in the change
#      of slope after 2003 (1996-2010, relative to never-adopters).
#   C. Curvature of the pre-adoption event-study coefficients: GLS quadratic
#      fit using the bootstrap covariance (needs output/20_event_coefs.rds).
#      2c is the implied constant second difference, comparable to HonestDiD M.
# Output: output/30_referee_round3.txt, output/bias_corrected.csv
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
set.seed(20261210)
sink("output/30_referee_round3.txt", split = TRUE)
emp <- fread("output/state_panel.csv")

# ---- A. Joint bootstrap of the bias-corrected estimate -----------------------------
impute <- function(d, min_pre = 5L) {          # preferred estimator (script 17)
  d <- copy(d)[, rel := fifelse(g > 0, year - g, NA_integer_)][, treated := g > 0 & year >= g]
  npre <- d[g > 0 & !treated, .N, by = unit]
  d <- d[unit %in% c(d[g == 0, unique(unit)], npre[N >= min_pre, unit])]
  m <- feols(y ~ 1 | unit[year] + year, d[treated == FALSE], fixef.rm = "none")
  f <- fixef(m); t <- d[treated == TRUE & rel <= 12]
  t[, tau := y - (f$unit[as.character(unit)] + f$year[as.character(year)] +
                  f[["unit[[year]]"]][as.character(unit)] * year)]
  t[!is.na(tau)]
}
holdout <- function(d, H, min_fit = 5L) {      # hold-out test (script 24)
  d <- copy(d)[!(g > 0 & year >= g)]
  d[, rel := fifelse(g > 0, year - g, NA_integer_)][, test := g > 0 & rel >= -H]
  nfit <- d[g > 0 & !test, .N, by = unit]
  d <- d[unit %in% c(d[g == 0, unique(unit)], nfit[N >= min_fit, unit])]
  m <- feols(y ~ 1 | unit[year] + year, d[test == FALSE], fixef.rm = "none")
  f <- fixef(m); t <- d[test == TRUE]
  t[, err := y - (f$unit[as.character(unit)] + f$year[as.character(year)] +
                  f[["unit[[year]]"]][as.character(unit)] * year)]
  t[, h := rel + H]                            # 0 = first held-out year
  t[!is.na(err)]
}
corrected <- function(d) {
  t <- impute(d); att <- mean(t$tau)
  out <- c(att = att)
  for (H in c(8L, 5L)) {
    e <- holdout(d, H)
    b <- coef(lm(err ~ h, e))                  # error grows linearly with horizon
    bias <- mean(b[1] + b[2] * t$rel)          # event year e = horizon e
    out[paste0("bias", H)] <- bias
    out[paste0("corr", H)] <- att - bias
    out[paste0("mean", H)] <- mean(e$err)
  }
  out
}
cat("== A. Bias-corrected preferred estimate, joint block bootstrap over states (999 draws) ==\n")
rows <- list()
for (o in c("l_mfg", "l_ei")) {
  d <- emp[!is.na(get(o)), .(state, year, g, y = get(o))][, unit := state]
  est <- corrected(d); st <- unique(d$state)
  bs <- t(replicate(999, {
    pk <- sample(st, length(st), TRUE)
    b <- rbindlist(lapply(seq_along(pk), function(k) d[state == pk[k]][, unit := paste(state, k)]))
    tryCatch(corrected(b), error = function(e) rep(NA_real_, length(est)))
  }))
  colnames(bs) <- names(est); ok <- complete.cases(bs)
  cat(sprintf("\n%s (valid draws %d)\n", o, sum(ok)))
  for (k in names(est)) {
    se <- sd(bs[ok, k]); q <- quantile(bs[ok, k], c(0.025, 0.975))
    cat(sprintf("  %-7s %7.4f (SE %.4f)  normal CI [%7.4f, %7.4f]  percentile CI [%7.4f, %7.4f]\n",
                k, est[[k]], se, est[[k]] - 1.96 * se, est[[k]] + 1.96 * se, q[1], q[2]))
    rows[[length(rows) + 1]] <- data.table(outcome = o, quantity = k, est = est[[k]], se = se,
                                           lo_pct = q[1], hi_pct = q[2])
  }
  cat(sprintf("  correlation of ATT and bias (H = 8) across draws: %.2f\n",
              cor(bs[ok, "att"], bs[ok, "bias8"])))
}
fwrite(rbindlist(rows), "output/bias_corrected.csv")

# ---- B. Cohorts: differences between waves -----------------------------------------
cat("\n== B. Change in slope after 2003, by wave (1996-2010, relative to never-adopters) ==\n")
e <- emp[!is.na(l_mfg) & state != "DC"]
e[, wv := fcase(g == 0, "never", g <= 2003, "early", g <= 2009, "main", default = "late")]
d <- e[year >= 1996 & year <= 2010][, t := year - 1996][, p2 := pmax(year - 2003, 0)]
mm <- feols(l_mfg ~ i(wv, t, ref = "never") + i(wv, p2, ref = "never") | state + year, d, cluster = ~ state)
b <- coef(mm); V <- vcov(mm)
nm <- function(w) paste0("wv::", w, ":p2")
for (pr in list(c("main", "late"), c("early", "late"), c("main", "early"))) {
  a <- nm(pr[1]); z <- nm(pr[2])
  dif <- b[[a]] - b[[z]]; se <- sqrt(V[a, a] + V[z, z] - 2 * V[a, z])
  cat(sprintf("%-5s minus %-5s: %.4f (SE %.4f), 95%% CI [%.4f, %.4f]\n",
              pr[1], pr[2], dif, se, dif - 1.96 * se, dif + 1.96 * se))
}
w <- wald(mm, keep = "p2", print = FALSE)
eq <- feols(l_mfg ~ i(wv, t, ref = "never") + I((wv != "never") * p2) | state + year, d, cluster = ~ state)
cat(sprintf("Joint test that all three slope changes are zero: F = %.2f, p = %.3f\n", w$stat, w$p))

# ---- C. Curvature of the pre-adoption coefficients ------------------------------------
cat("\n== C. Quadratic fit to the pre-adoption coefficients (GLS, bootstrap covariance) ==\n")
z <- readRDS("output/20_event_coefs.rds"); ks <- z$ks
for (o in c("l_mfg", "l_ei", "l_gdp_mfg")) {
  bb <- z$coefs[[o]]; pre <- which(ks < 0)
  y <- bb$beta[pre]; S <- bb$sigma[pre, pre]; k <- ks[pre] + 1   # 0 at the reference year -1
  X <- cbind(k, k^2)                                            # passes through 0 at k = -1
  Si <- solve(S); Vb <- solve(t(X) %*% Si %*% X); bh <- Vb %*% t(X) %*% Si %*% y
  curv <- 2 * bh[2]; se <- 2 * sqrt(Vb[2, 2])
  r <- y - X %*% bh; J <- as.numeric(t(r) %*% Si %*% r)
  d2 <- diff(c(y, 0), differences = 2)                          # raw second differences
  cat(sprintf("%-10s curvature (second difference) %.5f (SE %.5f), 95%% CI [%.5f, %.5f]; |2nd diff| of raw coefficients averages %.5f; fit chi2(%d) = %.2f, p = %.2f\n",
              o, curv, se, curv - 1.96 * se, curv + 1.96 * se, mean(abs(d2)),
              length(y) - 2, J, 1 - pchisq(J, length(y) - 2)))
}
sink()
