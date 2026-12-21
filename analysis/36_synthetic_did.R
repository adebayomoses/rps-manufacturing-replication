# Synthetic difference-in-differences (Arkhangelsky et al. 2021) for
# staggered adoption. The synthdid package is not on CRAN, so the estimator
# is written out here:
#   - one estimate per adoption cohort g, on years 1990..min(g + 12, 2022),
#     with the never-adopting states as controls;
#   - unit weights: ridge penalty zeta^2 * T0, zeta = (N1*T1)^(1/4) * sd of
#     the controls' pre-period first differences, free intercept;
#   - time weights: free intercept, negligible ridge (1e-6 * sd);
#   - cohorts averaged by treated state-years, so the estimate covers event
#     years 0-12 like the preferred estimator (DC dropped: < 5 pre-years).
# For comparison, on the same cohorts and windows: SC (unit weights only, no
# intercept), DID (equal weights), TimeW (SDID time weights, equal unit
# weights) and UnitW (SDID unit weights, equal time weights).
#   A. Checks: simulated data with a known effect, with and without
#      selection; weights against an independent Frank-Wolfe solver.
#   B. Estimates; block bootstrap over states, leave-one-state-out jackknife.
#   C. Hold-out: adoption moved 3, 5 or 8 years earlier, estimated only on
#      years before true adoption, so the true effect is zero.
#   D. Pre-adoption fit and weights.
# Output: output/36_synthetic_did.txt. About one minute on 6 cores.
suppressPackageStartupMessages({library(data.table); library(quadprog); library(parallel)})
REPS <- 999L; K <- 12L; LAST <- 2022L

simplex_ls <- function(A, b, ridge, center = TRUE) {
  # min ||A w + w0 - b||^2 + ridge ||w||^2, w >= 0, sum(w) = 1
  if (center) { A <- sweep(A, 2, colMeans(A)); b <- b - mean(b) }
  n <- ncol(A); D <- crossprod(A); s <- mean(diag(D)) + 1e-12
  D <- (D + diag(max(ridge, 1e-9 * s), n)) / s
  w <- solve.QP(D, crossprod(A, b) / s, cbind(1, diag(n)), c(1, rep(0, n)), meq = 1)$solution
  w <- pmax(w, 0); w / sum(w)
}
sdid <- function(Yc, yt, T0, N1) {            # Yc: controls x years; yt: cohort mean
  T1 <- ncol(Yc) - T0; pre <- seq_len(T0); post <- T0 + seq_len(T1)
  s <- sd(apply(Yc[, pre, drop = FALSE], 1, diff)); zeta <- (N1 * T1)^0.25 * s
  om <- simplex_ls(t(Yc[, pre]), yt[pre], zeta^2 * T0)
  la <- simplex_ls(Yc[, pre], rowMeans(Yc[, post, drop = FALSE]), (1e-6 * s)^2 * nrow(Yc))
  sc <- simplex_ls(t(Yc[, pre]), yt[pre], (1e-6 * s)^2 * T0, center = FALSE)
  gap <- function(w) yt - drop(w %*% Yc)
  u <- rep(1 / nrow(Yc), nrow(Yc))
  list(est = c(SDID = mean(gap(om)[post]) - sum(la * gap(om)[pre]),
               SC = mean(gap(sc)[post]),
               DID = mean(gap(u)[post]) - mean(gap(u)[pre]),
               TimeW = mean(gap(u)[post]) - sum(la * gap(u)[pre]),
               UnitW = mean(gap(om)[post]) - mean(gap(om)[pre])),
       om = om, la = la, gap = gap(om)[pre])
}
# Y: state x year matrix; g: adoption year (0 = never). shift moves adoption
# earlier and stops the data the year before true adoption.
stag <- function(Y, g, shift = 0L, min_pre = 5L, detail = FALSE) {
  yrs <- as.integer(colnames(Y)); ctl <- which(g == 0); out <- list()
  for (c0 in sort(unique(g[g > 0]))) {
    tr <- which(g == c0); g0 <- c0 - shift
    last <- if (shift > 0) c0 - 1L else min(c0 + K, LAST)
    yy <- which(yrs <= last); T0 <- sum(yrs < g0)
    tr <- tr[!is.na(rowSums(Y[tr, yy, drop = FALSE]))]
    if (T0 < min_pre || !length(tr)) next
    r <- sdid(Y[ctl, yy], colMeans(Y[tr, yy, drop = FALSE]), T0, length(tr))
    out[[as.character(c0)]] <- c(r, list(w = length(tr) * (length(yy) - T0), n = length(tr)))
  }
  w <- sapply(out, `[[`, "w"); e <- sapply(out, `[[`, "est")
  if (detail) return(out)
  c(drop(e %*% w) / sum(w), n = sum(sapply(out, `[[`, "n")))
}
draw <- function(g) { i <- sample(length(g), replace = TRUE); i }
main <- function() {
  sink("output/36_synthetic_did.txt", split = TRUE)
  emp <- fread("output/state_panel.csv"); pct <- function(x) 100 * (exp(x) - 1)
  cl <- makeCluster(6); on.exit({stopCluster(cl); sink()})
  clusterEvalQ(cl, library(quadprog))
  clusterExport(cl, c("simplex_ls", "sdid", "stag", "draw", "K", "LAST"), envir = globalenv())
  clusterSetRNGStream(cl, 20261220)

  cat("== A. Simulated data: true effect -0.05 ==\n")
  g <- c(rep(0L, 18), rep(c(1997L, 2004L, 2007L), c(7, 12, 12)))
  for (sel in c(FALSE, TRUE)) {
  sim <- parSapply(cl, 1:200, function(i, g, sel) {
    T <- 33; f <- cumsum(rnorm(T, -0.02, 0.02)); l <- if (sel) ifelse(g > 0, runif(49, .4, 1), runif(49, 0, 1.2)) else runif(49, 0, 1.2)
    Y <- rnorm(49) + outer(l, f) + matrix(rnorm(49 * T, 0, .01), 49); colnames(Y) <- 1990:2022
    for (k in which(g > 0)) Y[k, 1990:2022 >= g[k]] <- Y[k, 1990:2022 >= g[k]] - 0.05
    stag(Y, g)[1:3]
  }, g = g, sel = sel)
  cat(if (sel) "selection on a common factor\n" else "no selection\n")
  print(round(rbind(mean = rowMeans(sim), sd = apply(sim, 1, sd)), 4))
  }

  for (o in c("l_mfg", "l_ei")) {
    m <- dcast(emp, state + g ~ year, value.var = o); g <- m$g
    Y <- as.matrix(m[, -(1:2)]); rownames(Y) <- m$state
    keep <- rowSums(!is.na(Y)) >= 32; Y <- Y[keep, ]; g <- g[keep]
    clusterExport(cl, c("Y", "g"), envir = environment())
    cat(sprintf("\n== B/C. %s: %d adopters, %d controls ==\n", o, sum(g > 0), sum(g == 0)))
    for (sh in c(0L, 3L, 5L, 8L)) {
      e <- stag(Y, g, sh)
      b <- parSapply(cl, seq_len(REPS), function(i, sh) {
        k <- draw(g); if (sum(g[k] == 0) < 3) return(rep(NA_real_, 6))
        tryCatch(stag(Y[k, ], g[k], sh), error = function(e) rep(NA_real_, 6)) }, sh = sh)
      jk <- parSapply(cl, seq_along(g), function(i, sh) stag(Y[-i, ], g[-i], sh), sh = sh)
      n <- length(g)
      for (v in c("SDID", "SC", "DID", "TimeW", "UnitW")) {
        se <- sd(b[v, ], na.rm = TRUE); sj <- sqrt((n - 1) / n * sum((jk[v, ] - mean(jk[v, ]))^2))
        cat(sprintf("%-14s %-5s %7.4f (boot %.4f, jack %.4f) = %+5.1f%% [%+.1f, %+.1f]  p = %.3f  adopters %d  failed %d\n",
          if (sh) paste0("hold-out ", sh, "y") else "estimate", v, e[[v]], se, sj, pct(e[[v]]),
          pct(e[[v]] - 1.96 * se), pct(e[[v]] + 1.96 * se), 2 * pnorm(-abs(e[[v]] / se)), e[["n"]], sum(is.na(b[v, ]))))
      }
    }
    # Frank-Wolfe with exact line search, as in Arkhangelsky et al. (2021)
    fw <- function(A, b, ridge, it = 2e5) { A <- sweep(A, 2, colMeans(A)); b <- b - mean(b)
      x <- rep(1 / ncol(A), ncol(A))
      for (k in seq_len(it)) { r <- drop(A %*% x) - b; gr <- drop(crossprod(A, r)) + ridge * x
        j <- which.min(gr); dx <- -x; dx[j] <- dx[j] + 1; if (-sum(gr * dx) < 1e-12) break
        x <- x + min(1, -sum(gr * dx) / (sum((A %*% dx)^2) + ridge * sum(dx^2))) * dx }
      x }
    yy <- as.integer(colnames(Y)); tr <- g == 2004; pre <- yy < 2004; Yc <- Y[g == 0, ]
    z <- (sum(tr) * 13)^0.5 * sd(apply(Yc[, pre], 1, diff))^2 * sum(pre)
    a <- simplex_ls(t(Yc[, pre]), colMeans(Y[tr, pre]), z); b <- fw(t(Yc[, pre]), colMeans(Y[tr, pre]), z)
    cat(sprintf("\nSolver check, 2004 cohort: largest difference in unit weights %.5f\n", max(abs(a - b))))
    d <- stag(Y, g, detail = TRUE)
    cat("\n-- D. By cohort: estimate, pre-adoption gap slope per year, effective number of controls, top weight --\n")
    print(rbindlist(lapply(names(d), function(k) { x <- d[[k]]; t <- seq_along(x$gap)
      data.table(cohort = k, n = x$n, w = x$w, sdid = round(x$est[["SDID"]], 4), slope = round(coef(lm(x$gap ~ t))[[2]], 4),
                 rmse = round(sd(x$gap), 4), neff = round(1 / sum(x$om^2), 1),
                 top = rownames(Y)[g == 0][which.max(x$om)], top_w = round(max(x$om), 2),
                 time_w_last3 = round(sum(tail(x$la, 3)), 2)) })))
  }
}
if (!interactive()) main()
