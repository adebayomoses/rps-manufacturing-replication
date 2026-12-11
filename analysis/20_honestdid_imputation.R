# HonestDiD (Rambachan and Roth 2023) applied to the state-level imputation
# event study, so that the preferred estimator (script 17) and its
# sensitivity analysis come from one design.
#
# Event study (revised): for each adopter, the change in the outcome from
# the year before adoption to event year k, net of the year effects of
# never-adopting states, averaged across adopters (k = -8..12). Year effects
# are fitted on never-adopters only, so adopters' pre-adoption years do not
# enter the counterfactual and the leads are not mechanically flattened, as
# they would be if taken as residuals from a model fitted on those same
# years (Borusyak, Jaravel and Spiess 2024). This is the event-study form of
# imputation with never-adopting controls and a universal base period.
# HonestDiD then handles the pre-trend: smoothness M = 0 extrapolates the
# average pre-adoption trend linearly, M > 0 lets its slope change by up to
# M per year. Covariance from a block bootstrap over states (999 draws).
# Sample: same adopters as script 17's trend variant (at least five
# untreated years in the outcome's data).
# Target: simple average of the effects in event years 0..12.
# Output: output/20_honestdid_imputation.txt, honestdid_imputation.csv,
#         imputation_event_ref1.csv, fig_imputation_honest.png
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(HonestDiD)
  library(ggplot2)
})
setFixest_notes(FALSE)
set.seed(20261203)
sink("output/20_honestdid_imputation.txt", split = TRUE)

emp <- fread("output/state_panel.csv")
bea <- fread("output/state_panel_bea_eia.csv")
outcomes <- list(
  l_mfg     = emp[, .(state, year, g, y = l_mfg)],
  l_ei      = emp[, .(state, year, g, y = l_ei)],
  l_oth     = emp[, .(state, year, g, y = l_oth)],
  l_gdp_mfg = bea[, .(state, year, g, y = l_gdp_mfg)],
  l_gdp_ei  = bea[, .(state, year, g, y = l_gdp_ei)],
  l_pind    = bea[, .(state, year, g, y = l_pind)]
)
outcomes <- lapply(outcomes, function(d) d[!is.na(y) & is.finite(y)])
K_PRE <- -8L; K_POST <- 12L
ks <- c(K_PRE:-2L, 0L:K_POST)                      # -1 is the reference

# Event-time coefficients relative to k = -1. d needs a 'unit' column.
event_coefs <- function(d, min_pre = 5L) {
  d <- copy(d)
  d[, rel := fifelse(g > 0, year - g, NA_integer_)]
  d[, treated := g > 0 & year >= g]
  npre <- d[g > 0 & !treated, .N, by = unit]
  d <- d[unit %in% c(d[g == 0, unique(unit)], npre[N >= min_pre, unit])]
  # Year effects from never-adopters only, so adopters' own pre-adoption
  # years do not enter the counterfactual and the leads are not
  # mechanically flattened (Borusyak, Jaravel and Spiess 2024, Section 4.4).
  m <- feols(y ~ 1 | unit + year, d[g == 0], fixef.rm = "none")
  gy <- fixef(m)$year
  a <- d[g > 0 & rel %between% c(K_PRE, K_POST)]
  a[, r := y - gy[as.character(year)]]
  # Each adopter's change relative to its own year -1 (the unit effect
  # cancels); then average across adopters at each event year.
  base <- a[rel == -1L, .(unit, r0 = r)]
  a <- merge(a, base, by = "unit")
  mk <- a[, .(theta = mean(r - r0, na.rm = TRUE)), keyby = rel]
  v <- setNames(mk$theta, mk$rel)
  out <- v[as.character(ks)]
  attr(out, "n_adopters") <- uniqueN(a$unit)
  out
}

boot_coefs <- function(d, reps = 999) {
  d <- copy(d)[, unit := state]
  est <- event_coefs(d)
  states <- unique(d$state)
  bs <- t(replicate(reps, {
    pick <- sample(states, length(states), replace = TRUE)
    dd <- rbindlist(lapply(seq_along(pick), function(k)
      d[state == pick[k]][, unit := paste(state, k)]))
    tryCatch(as.numeric(event_coefs(dd)), error = function(e) rep(NA, length(ks)))
  }))
  ok <- complete.cases(bs)
  list(beta = as.numeric(est), sigma = cov(bs[ok, ]), n_ok = sum(ok),
       n_adopters = attr(est, "n_adopters"))
}

Mvec <- c(0, 0.0025, 0.005, 0.01, 0.02)
Mbarvec <- c(0, 0.5, 1)
n_pre <- sum(ks < 0); n_post <- sum(ks >= 0)
l_vec <- rep(1 / n_post, n_post)

res <- list(); evt <- list(); saved <- list()
for (o in names(outcomes)) {
  cat("\n==", o, "==\n")
  b <- boot_coefs(outcomes[[o]])
  saved[[o]] <- b
  cat("Adopters:", b$n_adopters, " usable bootstrap draws:", b$n_ok, "\n")
  evt[[o]] <- data.table(outcome = o, rel = c(ks, -1L),
                         att = c(b$beta, 0), se = c(sqrt(diag(b$sigma)), 0))
  orig <- constructOriginalCS(betahat = b$beta, sigma = b$sigma,
                              numPrePeriods = n_pre, numPostPeriods = n_post,
                              l_vec = l_vec)
  sd <- createSensitivityResults(betahat = b$beta, sigma = b$sigma,
                                 numPrePeriods = n_pre, numPostPeriods = n_post,
                                 Mvec = Mvec, l_vec = l_vec)
  rm <- tryCatch(createSensitivityResults_relativeMagnitudes(
    betahat = b$beta, sigma = b$sigma, numPrePeriods = n_pre,
    numPostPeriods = n_post, Mbarvec = Mbarvec, l_vec = l_vec,
    gridPoints = 200), error = function(e) NULL)
  out <- rbind(
    data.table(outcome = o, restriction = "parallel trends", M = NA_real_,
               lb = as.numeric(orig$lb), ub = as.numeric(orig$ub)),
    data.table(outcome = o, restriction = "smoothness", M = sd$M,
               lb = sd$lb, ub = sd$ub),
    if (!is.null(rm)) data.table(outcome = o, restriction = "relative magnitude",
                                 M = rm$Mbar, lb = rm$lb, ub = rm$ub))
  out[, `:=`(lb_pct = 100 * (exp(lb) - 1), ub_pct = 100 * (exp(ub) - 1),
             adopters = b$n_adopters)]
  print(out, digits = 3)
  res[[o]] <- out
}
res <- rbindlist(res); evt <- rbindlist(evt)
fwrite(res, "output/honestdid_imputation.csv")
fwrite(evt, "output/imputation_event_ref1.csv")
saveRDS(list(ks = ks, coefs = saved), "output/20_event_coefs.rds")  # for script 23

# Largest loss in jobs / $m under smoothness M = 0 (bases as in script 13).
base <- c(l_mfg = 8443204, l_ei = 1450532, l_gdp_mfg = 1772542)
h <- res[restriction == "smoothness" & M == 0 & outcome %in% names(base)]
h[, max_loss := round(-pmin(lb_pct, 0) / 100 * base[outcome])]
cat("\n== Smoothness M = 0: largest loss consistent with the data ==\n")
print(h[, .(outcome, lb_pct, ub_pct, max_loss)], digits = 3)
cat("Units: jobs for employment, $ million (2017) for real GDP.\n")

# Breakdown value: largest M at which the bound for manufacturing employment
# still excludes a loss of 5%.
cat("\nManufacturing employment, smoothness bounds by M (percent):\n")
print(res[outcome == "l_mfg" & restriction == "smoothness",
          .(M, lb_pct, ub_pct)], digits = 3)

# Figure: event-time coefficients with 95% pointwise intervals.
lab <- c(l_mfg = "Manufacturing employment", l_ei = "Energy-intensive employment",
         l_gdp_mfg = "Real manufacturing GDP", l_pind = "Industrial electricity price")
fd <- evt[outcome %in% names(lab)]
fd[, panel := factor(lab[outcome], lab)]
g <- ggplot(fd, aes(rel, att)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_vline(xintercept = -0.5, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = att - 1.96 * se, ymax = att + 1.96 * se),
              fill = "#1f6fb2", alpha = 0.15) +
  geom_line(colour = "#1f6fb2") + geom_point(colour = "#1f6fb2", size = 1.2) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_x_continuous(breaks = seq(-8, 12, 2)) +
  labs(x = "Years since adoption (reference: year -1)",
       y = "Imputation estimate, no trends (log points)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank())
ggsave("output/fig_imputation_honest.png", g, width = 8, height = 6,
       dpi = 200, bg = "white")
cat("\nSaved output/fig_imputation_honest.png\n")
sink()
