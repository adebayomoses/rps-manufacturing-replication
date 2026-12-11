# Linear and quadratic projections of the pre-adoption event-study
# coefficients (fifth-round referee, point 2.2).
# The pre-adoption coefficients (k = -8..-2, with k = -1 normalised to 0)
# are fitted by GLS with their bootstrap covariance, as a line or a
# quadratic through 0 at k = -1, and projected over event years 0-12. The
# effect is the average post-adoption coefficient minus the average
# projection. Both are linear in the coefficients, so the standard error
# comes from the full bootstrap covariance.
# Input:  output/20_event_coefs.rds (script 20)
# Output: output/32_quadratic_projection.txt
suppressPackageStartupMessages(library(data.table))
sink("output/32_quadratic_projection.txt", split = TRUE)
ev <- readRDS("output/20_event_coefs.rds"); ks <- ev$ks
pre <- which(ks < 0); post <- which(ks >= 0)
kp <- ks[pre] + 1; kq <- ks[post] + 1
for (o in c("l_mfg", "l_ei", "l_gdp_mfg")) {
  b <- ev$coefs[[o]]; S <- b$sigma; Si <- solve(S[pre, pre])
  for (deg in 1:2) {
    X  <- if (deg == 1) cbind(kp) else cbind(kp, kp^2)
    Xq <- if (deg == 1) cbind(kq) else cbind(kq, kq^2)
    H  <- solve(t(X) %*% Si %*% X) %*% t(X) %*% Si      # coef = H %*% beta_pre
    w <- numeric(length(ks))
    w[post] <- 1 / length(post)
    w[pre]  <- -colMeans(Xq %*% H)
    est <- sum(w * b$beta); se <- sqrt(c(t(w) %*% S %*% w))
    co <- H %*% b$beta[pre]
    turn <- if (deg == 2 && co[2] > 0) -co[1] / (2 * co[2]) - 1 else NA
    cat(sprintf("%-10s %-9s effect %.4f (SE %.4f) = %+.1f%% [%+.1f%%, %+.1f%%]%s\n",
      o, c("linear", "quadratic")[deg], est, se, 100 * (exp(est) - 1),
      100 * (exp(est - 1.96 * se) - 1), 100 * (exp(est + 1.96 * se) - 1),
      if (!is.na(turn)) sprintf("; fitted decline reverses at event year %.1f", turn) else ""))
  }
}
sink()
