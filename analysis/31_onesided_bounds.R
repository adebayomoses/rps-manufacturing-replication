# One-sided smoothness bounds (fourth-round referee, point 2.3).
#
# The smoothness restriction of Rambachan and Roth (2023) bounds the change
# in the slope of the differential trend by M in either direction:
# |delta_{t+1} - 2 delta_t + delta_{t-1}| <= M. The pre-adoption
# coefficients bend upward (the decline was slowing; script 30, part C), so
# we also report the set under the one-sided restriction
# 0 <= delta_{t+1} - 2 delta_t + delta_{t-1} <= M: the counterfactual
# decline may slow but not speed up. HonestDiD has no built-in option for
# the sign of the curvature (biasDirection restricts the sign of delta and
# monotonicityDirection its first difference), so we pass the polyhedron
# A delta <= d directly to the package's conditional-test routine, with the
# least-favourable hybrid. The two-sided set is computed the same way, so
# the two are comparable.
# Input:  output/20_event_coefs.rds (script 20)
# Output: output/31_onesided_bounds.txt, output/onesided_bounds.csv
suppressPackageStartupMessages({
  library(data.table)
  library(HonestDiD)
})
set.seed(20261211)
sink("output/31_onesided_bounds.txt", split = TRUE)

ev <- readRDS("output/20_event_coefs.rds")
ks <- ev$ks
n_pre <- sum(ks < 0); n_post <- sum(ks >= 0)
l_vec <- rep(1 / n_post, n_post)

cs <- function(b, M, convex, grid = 1000) {
  A <- HonestDiD:::.create_A_SD(n_pre, n_post, postPeriodMomentsOnly = FALSE)
  d <- HonestDiD:::.create_d_SD(n_pre, n_post, M = M, postPeriodMomentsOnly = FALSE)
  # Rows 1..R: +second difference <= M; rows R+1..2R: -second difference <= M.
  R <- nrow(A) / 2
  if (convex) d[(R + 1):(2 * R)] <- 0          # second difference >= 0
  post <- (n_pre + 1):ncol(A)
  rows <- which(rowSums(A[, post, drop = FALSE] != 0) > 0)
  sdT <- sqrt(c(t(l_vec) %*% b$sigma[post, post] %*% l_vec))
  th <- sum(l_vec * b$beta[post])
  lf <- HonestDiD:::.compute_least_favorable_cv(
    X_T = NULL, sigma = A[rows, ] %*% b$sigma %*% t(A[rows, ]),
    hybrid_kappa = 0.005, seed = 0)
  ci <- HonestDiD:::.ARP_computeCI(
    betahat = b$beta, sigma = b$sigma, numPrePeriods = n_pre,
    numPostPeriods = n_post, A = A, d = d, l_vec = l_vec, alpha = 0.05,
    hybrid_flag = "LF", hybrid_list = list(hybrid_kappa = 0.005, lf_cv = lf),
    returnLength = FALSE, grid.lb = th - 30 * sdT - 13 * 13 * M,
    grid.ub = th + 30 * sdT + 13 * 13 * M, gridPoints = grid,
    rowsForARP = rows)
  acc <- ci$grid[ci$accept == 1]
  c(lb = min(acc), ub = max(acc))
}

Mvec <- c(0, 0.00115, 0.0025, 0.005)
out <- list()
for (o in c("l_mfg", "l_ei", "l_gdp_mfg")) {
  b <- ev$coefs[[o]]
  for (M in Mvec) for (cv in c(FALSE, TRUE)) {
    r <- cs(b, M, cv)
    out[[length(out) + 1]] <- data.table(
      outcome = o, M = M,
      restriction = if (cv) "one-sided (decline may only slow)" else "two-sided",
      lb = r[["lb"]], ub = r[["ub"]])
  }
}
out <- rbindlist(out)
out[, `:=`(lb_pct = 100 * (exp(lb) - 1), ub_pct = 100 * (exp(ub) - 1))]
cat("Confidence sets for the average effect, event years 0-12",
    "(conditional test, least-favourable hybrid; percent)\n")
print(out[, .(outcome, M, restriction, lb_pct = round(lb_pct, 1),
              ub_pct = round(ub_pct, 1))])
fwrite(out, "output/onesided_bounds.csv")

# Breakdown: largest M at which a 10% loss in manufacturing employment is
# still excluded, two-sided and one-sided.
cat("\nManufacturing employment: lower bound by M\n")
grid_M <- seq(0, 0.003, by = 0.00025)
bd <- rbindlist(lapply(grid_M, function(M) data.table(
  M = M,
  two_sided = 100 * (exp(cs(ev$coefs$l_mfg, M, FALSE)[["lb"]]) - 1),
  one_sided = 100 * (exp(cs(ev$coefs$l_mfg, M, TRUE)[["lb"]]) - 1))))
print(bd, digits = 3)
sink()
