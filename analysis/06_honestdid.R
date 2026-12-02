# Sensitivity of the event-study estimates to violations of parallel trends
# (Rambachan and Roth 2023, HonestDiD).
# - Smoothness (Delta^SD): the pre-period trend may continue, with its slope
#   changing by at most M per year. M = 0 is linear extrapolation of the
#   pre-trend.
# - Relative magnitudes (Delta^RM): post-period violations no larger than
#   Mbar times the largest pre-period violation.
# Target: average effect over event years 0..12.
suppressPackageStartupMessages({
  library(HonestDiD)
  library(data.table)
  library(fixest)
})
sink("output/06_honestdid.txt", split = TRUE)

run_honest <- function(beta, sigma, n_pre, n_post, label) {
  l_vec <- rep(1 / n_post, n_post)
  orig <- constructOriginalCS(betahat = beta, sigma = sigma,
                              numPrePeriods = n_pre, numPostPeriods = n_post,
                              l_vec = l_vec)
  sd <- createSensitivityResults(betahat = beta, sigma = sigma,
                                 numPrePeriods = n_pre,
                                 numPostPeriods = n_post,
                                 Mvec = c(0, 0.005, 0.01, 0.02),
                                 l_vec = l_vec)
  rm <- tryCatch(
    createSensitivityResults_relativeMagnitudes(
      betahat = beta, sigma = sigma, numPrePeriods = n_pre,
      numPostPeriods = n_post, Mbarvec = c(0, 0.5, 1), l_vec = l_vec,
      gridPoints = 200),
    error = function(e) NULL)
  out <- rbind(
    data.table(outcome = label, restriction = "original", M = NA_real_,
               lb = as.numeric(orig$lb), ub = as.numeric(orig$ub)),
    data.table(outcome = label, restriction = "smoothness", M = sd$M,
               lb = sd$lb, ub = sd$ub),
    if (!is.null(rm)) data.table(outcome = label,
                                 restriction = "relative magnitude",
                                 M = rm$Mbar, lb = rm$lb, ub = rm$ub)
  )
  print(out, digits = 3)
  out
}

res <- list()

# ---- Part A: state level, Callaway-Sant'Anna dynamic effects ---------------
cat("== Part A: state level (Callaway-Sant'Anna, universal base period) ==\n")
a <- readRDS("output/04_models.rds")$res
a8 <- readRDS("output/08_models.rds")$cs
names(a8) <- paste0(names(a8), "_2025")
a <- c(a, a8)
for (y in names(a)) {
  d <- a[[y]]$dyn
  keep <- d$egt != -1
  inf <- d$inf.function$dynamic.inf.func.e
  sigma <- crossprod(inf) / nrow(inf)^2
  beta <- d$att.egt[keep]
  sigma <- sigma[keep, keep]
  e <- d$egt[keep]
  res[[paste0("A_", y)]] <- run_honest(beta, sigma, sum(e < 0), sum(e >= 0),
                                       paste("State", y))
}

# ---- Part B: clean border pairs, fixest event study -------------------------
cat("\n== Part B: clean border pairs (pair x year FE) ==\n")
es <- readRDS("output/02_models.rds")$es
for (i in c("manufacturing", "energy_intensive", "331")) {
  m <- es[[i]]
  beta <- coef(m)
  sigma <- vcov(m)
  rel <- as.integer(sub("rel::(-?[0-9]+):treated", "\\1", names(beta)))
  o <- order(rel)
  res[[paste0("B_", i)]] <- run_honest(beta[o], sigma[o, o], sum(rel < 0),
                                       sum(rel >= 0), paste("Border", i))
}
all <- rbindlist(res)
fwrite(all, "output/honestdid_bounds.csv")
sink()
