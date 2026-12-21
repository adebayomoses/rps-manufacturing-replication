# Placebo-based standard errors for the synthetic difference-in-differences
# estimates of script 36. The bootstrap there can be unreliable because four
# cohorts contain a single state. The usual placebo variance (Arkhangelsky et
# al. 2021, Algorithm 4) reassigns treatment among the controls, which needs
# more controls than treated states; here there are 18 and 31. Two versions:
#   P1 (main, no rescaling): in each draw, every cohort g gets N_g placebo
#      adopters drawn without replacement from the 18 never-adopting states,
#      independently across cohorts, with the other 18 - N_g as donors. States
#      are reused across cohorts and donors are fewer than in the estimate,
#      so this tends to overstate the standard error.
#   P2: half of the never-adopters (9) get adoption years drawn from the
#      actual ones and the other 9 are donors; the SD is scaled by
#      sqrt((1/31 + 1/18) / (1/9 + 1/9)), as in the placebo test of the
#      preferred estimator.
# Both assume that adopters' shocks have the same variance as never-adopters'.
# Output: output/37_sdid_placebo_se.txt (a few seconds).
suppressPackageStartupMessages({library(data.table); library(quadprog); library(parallel)})
src <- readLines("36_synthetic_did.R")            # functions only, not main()
eval(parse(text = src[!grepl("^if \\(!interactive\\(\\)\\) main\\(\\)", src)]))
REPS <- 2000L
p1 <- function(Yc, coh) {                          # coh: cohort year, n, weight
  yrs <- as.integer(colnames(Yc)); tau <- numeric(nrow(coh))
  for (j in seq_len(nrow(coh))) {
    tr <- sample(nrow(Yc), coh$n[j]); yy <- which(yrs <= min(coh$g[j] + K, LAST))
    tau[j] <- sdid(Yc[-tr, yy], colMeans(Yc[tr, yy, drop = FALSE]), sum(yrs < coh$g[j]), coh$n[j])$est[["SDID"]]
  }
  c(all = sum(tau * coh$w) / sum(coh$w), tau)
}
p2 <- function(Yc, gs) { g <- integer(nrow(Yc)); g[sample(nrow(Yc), nrow(Yc) %/% 2)] <- sample(gs, nrow(Yc) %/% 2, TRUE)
  stag(Yc, g)[["SDID"]] }
sink("output/37_sdid_placebo_se.txt", split = TRUE)
emp <- fread("output/state_panel.csv"); pct <- function(x) 100 * (exp(x) - 1)
cl <- makeCluster(6); invisible(clusterEvalQ(cl, library(quadprog))); clusterSetRNGStream(cl, 20261221)
clusterExport(cl, c("simplex_ls", "sdid", "stag", "K", "LAST", "p1", "p2"))
for (o in c("l_mfg", "l_ei")) {
  m <- dcast(emp, state + g ~ year, value.var = o); g <- m$g
  Y <- as.matrix(m[, -(1:2)]); keep <- rowSums(!is.na(Y)) >= 32; Y <- Y[keep, ]; g <- g[keep]
  d <- stag(Y, g, detail = TRUE); e <- stag(Y, g)[["SDID"]]
  coh <- data.table(g = as.integer(names(d)), n = sapply(d, `[[`, "n"), w = sapply(d, `[[`, "w"))
  Yc <- Y[g == 0, ]; gs <- rep(coh$g, coh$n); clusterExport(cl, c("Yc", "coh", "gs"))
  a <- parSapply(cl, seq_len(REPS), function(i) p1(Yc, coh)); b <- parSapply(cl, seq_len(REPS), function(i) p2(Yc, gs))
  f <- sqrt((1 / sum(g > 0) + 1 / nrow(Yc)) / (2 / 9))
  cat(sprintf("\n== %s: estimate %.4f = %.1f%% ==\n", o, e, pct(e)))
  show <- function(l, se, mn) cat(sprintf("%-34s SE %.4f  95%% CI [%+.1f, %+.1f]%%  mean placebo %+.4f\n", l, se, pct(e - 1.96 * se), pct(e + 1.96 * se), mn))
  show("P1 cohort-by-cohort, not rescaled", sd(a["all", ]), mean(a["all", ]))
  show("P2 half-sample, rescaled", sd(b) * f, mean(b)); cat(sprintf("   (P2 unscaled SD %.4f, factor %.3f)\n", sd(b), f))
  cat(sprintf("P1 two-sided placebo p = %.3f; P1 2.5/97.5 pct of placebos: %+.4f / %+.4f\n", mean(abs(a["all", ]) >= abs(e)), quantile(a["all", ], .025), quantile(a["all", ], .975)))
  cat("P1 SD by cohort:", paste(coh$g, round(apply(a[-1, ], 1, sd), 3), sep = "=", collapse = " "), "\n")
}
stopCluster(cl); sink()
