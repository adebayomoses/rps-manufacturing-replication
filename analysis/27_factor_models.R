# Counterfactual estimators that do not impose state-specific linear trends
# (referee request): interactive fixed effects (generalised synthetic
# control; Xu 2017) and matrix completion (Athey et al. 2021), both as
# implemented in the fect package (Liu, Wang and Xu 2024). The untreated
# outcome is modelled with state and year effects plus latent factors with
# state-specific loadings, fitted on untreated observations only; the
# number of factors (IFE) or the penalty (MC) is chosen by cross-validation.
# Factors can capture regional or industry-mix shocks that hit groups of
# states differently, such as the early-1990s decline or the post-2010
# recovery. Treatment is absorbing from adoption. Target: average effect in
# event years 0-12, as for the preferred estimator. Standard errors from a
# block bootstrap over states (200 draws).
# Also reported: fect's F test of pre-adoption residuals (no pre-trend).
# Output: output/27_factor_models.txt, factor_models.csv,
#         fig_factor_models.png
suppressPackageStartupMessages({
  library(data.table)
  library(fect)
  library(ggplot2)
})
set.seed(20261211)
sink("output/27_factor_models.txt", split = TRUE)
emp <- fread("output/state_panel.csv")
bea <- fread("output/state_panel_bea_eia.csv")
outcomes <- list(
  l_mfg     = emp[, .(state, year, g, y = l_mfg)],
  l_ei      = emp[, .(state, year, g, y = l_ei)],
  l_gdp_mfg = bea[, .(state, year, g, y = l_gdp_mfg)],
  l_pind    = bea[, .(state, year, g, y = l_pind)]
)
res <- list(); evt <- list()
for (o in names(outcomes)) for (meth in c("ife", "mc")) {
  d <- outcomes[[o]][!is.na(y) & is.finite(y)]
  d[, D := as.integer(g > 0 & year >= g)]
  t0 <- Sys.time()
  f <- tryCatch(
    if (meth == "ife")
      fect(y ~ D, data = as.data.frame(d), index = c("state", "year"),
           method = "ife", CV = TRUE, r = c(0, 4), force = "two-way",
           se = TRUE, nboots = 200, vartype = "bootstrap", parallel = FALSE)
    else
      fect(y ~ D, data = as.data.frame(d), index = c("state", "year"),
           method = "mc", CV = TRUE, force = "two-way",
           se = TRUE, nboots = 200, vartype = "bootstrap", parallel = FALSE),
    error = function(e) { cat(o, meth, "failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(f)) next
  tt <- f$time
  post <- which(tt >= 1 & tt <= 13)                      # event years 0-12
  w <- f$count[post] / sum(f$count[post])                 # weight by treated obs
  att12 <- sum(w * f$att[post])
  se12 <- if (!is.null(f$att.boot)) sd(colSums(w * f$att.boot[post, , drop = FALSE])) else NA
  fp <- tryCatch(f$test.out$f.p, error = function(e) NA)
  tune <- if (meth == "ife") paste0("factors = ", f$r.cv) else paste0("lambda = ", signif(f$lambda.cv, 3))
  cat(sprintf("%-10s %-4s %-14s ATT(0-12) = %7.3f (%.3f)  all post = %7.3f  pre-trend F test p = %s  [%.0f s]\n",
              o, meth, tune, att12, se12, f$att.avg, format(round(fp, 3)),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  res[[length(res) + 1]] <- data.table(outcome = o, method = meth, tuning = tune,
                                       att12 = att12, se12 = se12, att_all = f$att.avg, pretrend_p = fp)
  evt[[length(evt) + 1]] <- data.table(outcome = o, method = meth, rel = tt - 1L,
                                       att = f$att, n = f$count)
}
res <- rbindlist(res); evt <- rbindlist(evt)
fwrite(res, "output/factor_models.csv"); fwrite(evt, "output/factor_models_event.csv")
cat("\nPercent effects (exp(b) - 1) and 95% CI:\n")
print(res[, .(outcome, method, tuning, pct = round(100 * (exp(att12) - 1), 1),
              lo = round(100 * (exp(att12 - 1.96 * se12) - 1), 1),
              hi = round(100 * (exp(att12 + 1.96 * se12) - 1), 1), pretrend_p)])

lab <- c(l_mfg = "Manufacturing employment", l_ei = "Energy-intensive employment",
         l_gdp_mfg = "Real manufacturing GDP", l_pind = "Industrial electricity price")
fd <- evt[rel %between% c(-10, 12)]
fd[, `:=`(panel = factor(lab[outcome], lab),
          Method = fifelse(method == "ife", "Interactive fixed effects", "Matrix completion"))]
g <- ggplot(fd, aes(rel, att, colour = Method)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_vline(xintercept = -0.5, linetype = "dashed", colour = "grey60") +
  geom_line() + geom_point(size = 1) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = c("#1f6fb2", "#d4762c")) +
  labs(x = "Years since adoption", y = "Actual minus counterfactual (log points)", colour = NULL) +
  theme_minimal(base_size = 11) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave("output/fig_factor_models.png", g, width = 8, height = 6, dpi = 200, bg = "white")
cat("Saved output/fig_factor_models.png\n")
sink()
