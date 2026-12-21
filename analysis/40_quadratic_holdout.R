# Hold-out test of the quadratic projection of script 32, beside the linear
# projection fitted in the same way. Adoption is moved H = 3, 5 or 8 years
# earlier and only years before true adoption are used, so the true effect is
# zero. As in script 32: event-study coefficients relative to the year before
# (moved) adoption, net of never-adopters; a line or a quadratic through 0 at
# k = -1, fitted to k = -8..-2 by GLS with the bootstrap covariance; effect =
# mean coefficient over the held-out years minus mean projection. Adopters need
# five years before moved adoption, as in the other hold-out tests. 999 draws.
# "each H on H = 8 adopters" keeps the sample fixed across horizons.
# Output: output/40_quadratic_holdout.txt
suppressPackageStartupMessages({library(data.table); library(fixest)}); setFixest_notes(FALSE); setDTthreads(2)
set.seed(20261226); B <- 999L
emp <- fread("output/state_panel.csv")
sink("output/40_quadratic_holdout.txt", split = TRUE)
for (o in c("l_mfg", "l_ei")) {
  m <- dcast(emp[is.finite(get(o))], state + g ~ year, value.var = o); Y <- as.matrix(m[, -(1:2)]); ok <- !is.na(rowSums(Y)); Y <- Y[ok, ]; g <- m$g[ok]; yrs <- as.integer(colnames(Y))
  for (cfg in list(c(3, 3), c(5, 5), c(8, 8), c(3, 8), c(5, 8))) {
    H <- cfg[1]; ks <- c(-8:-2, 0:(H - 1)); tr <- which(g > 0 & g - cfg[2] - 1990 >= 5); ctl <- which(g == 0)
    R <- t(sapply(tr, function(i) { v <- function(k, M) M[cbind(rep(1, length(k)), match(g[i] - H + k, yrs))]; v(ks, Y[i, , drop = FALSE]) - v(-1, Y[i, , drop = FALSE]) }))
    pos <- t(sapply(tr, function(i) match(g[i] - H + c(ks, -1), yrs)))
    co <- function(a, u) { cm <- colMeans(Y[u, , drop = FALSE]); P <- pos[a, , drop = FALSE]
      N <- matrix(cm[P], nrow(P)); N <- N[, seq_along(ks), drop = FALSE] - N[, length(ks) + 1]; colMeans(R[a, , drop = FALSE] - N, na.rm = TRUE) }
    b <- co(seq_along(tr), ctl); n1 <- length(tr); n0 <- length(ctl)
    S <- cov(t(replicate(B, { s <- sample(n1 + n0, replace = TRUE); co(s[s <= n1], ctl[s[s > n1] - n1]) })), use = "complete.obs")
    pre <- 1:7; post <- 8:length(ks); Si <- solve(S[pre, pre]); kp <- ks[pre] + 1; kq <- ks[post] + 1
    for (deg in 1:2) { X <- outer(kp, 1:deg, `^`); Xq <- outer(kq, 1:deg, `^`); Hm <- solve(t(X) %*% Si %*% X) %*% t(X) %*% Si
      w <- c(-colMeans(Xq %*% Hm), rep(1 / length(post), length(post))); e <- sum(w * b); se <- sqrt(c(t(w) %*% S %*% w))
      cat(sprintf("%-6s H=%d (adopters %d%s) %-9s false effect %+.1f%% (SE %.1f) [%+.1f, %+.1f] p=%.3f\n", o, H, n1, if (cfg[1] != cfg[2]) ", H=8 sample" else "", c("linear", "quadratic")[deg],
        100 * (exp(e) - 1), 100 * se, 100 * (exp(e - 1.96 * se) - 1), 100 * (exp(e + 1.96 * se) - 1), 2 * pnorm(-abs(e / se)))) }
  }
}
sink()
