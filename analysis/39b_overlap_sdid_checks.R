# Checks on the synthetic DiD estimates of script 39. Added AFTER seeing that
# script's results, because SDID shows a loss among adopters that restructured
# their electricity markets and none among the others. The checks are the ones
# the paper applies to its main SDID estimate:
#  - placebo standard errors (script 37, version P1, 2,000 draws);
#  - hold-outs with adoption moved 3, 5 or 8 years earlier (true effect zero);
#  - bootstrap of the difference between the two groups of adopters, for SDID and
#    for the preferred estimator;
#  - pre-adoption trend gap by group; leaving out the Northeast.
# Output: output/39b_overlap_sdid_checks.txt, .csv. About four minutes.
x <- readLines("39_overlapping_policies.R"); eval(parse(text = x[!grepl("^if \\(!interactive\\(\\)\\) main39", x)]))
x <- readLines("37_sdid_placebo_se.R"); i <- grep("^p1 <- ", x); eval(parse(text = x[i:(i + 7)])); REPS <- 2000L; R2 <- 299L
K <- 12L; LAST <- 2022L; NE <- c("CT", "MA", "ME", "NH", "RI", "VT", "NJ", "NY", "PA")
sp <- c("base", names(drops), "only_restr", "only_restr_no_NE", "only_NE")
get_d <- function(o, s) { d <- dat[[o]]; switch(s, only_restr_no_NE = d[g == 0 | (state %in% names(restr) & !state %in% NE)], only_NE = d[g == 0 | state %in% NE], pick(d, s)) }
mat <- function(d) { m <- dcast(d[year <= LAST], unit + g ~ year, value.var = "y"); Y <- as.matrix(m[, -(1:2)]); k <- rowSums(!is.na(Y)) >= 32; list(Y = Y[k, ], g = m$g[k]) }
one <- function(j) {
  o <- j[[1]]; s <- j[[2]]; set.seed(20261300 + j[[3]]); d <- get_d(o, s); w <- mat(d); det <- stag(w$Y, w$g, detail = TRUE); e <- stag(w$Y, w$g)[["SDID"]]
  coh <- data.table(g = as.integer(names(det)), n = sapply(det, `[[`, "n"), w = sapply(det, `[[`, "w"))
  a <- replicate(REPS, p1(w$Y[w$g == 0, ], coh)[["all"]])
  ho <- function(z) sapply(c(3L, 5L, 8L), function(h) tryCatch(stag(z$Y, z$g, h)[["SDID"]], error = function(e) NA))
  h <- ho(w); by <- split(d, d$state); ss <- names(by)
  b <- replicate(R2, { p <- sample(ss, replace = TRUE); tryCatch(ho(mat(rbindlist(lapply(seq_along(p), function(k) copy(by[[p[k]]])[, unit := paste(state, k)])))), error = function(e) rep(NA_real_, 3)) })
  pt <- d[D == 0][, pt := fifelse(g > 0, year, 0L)]; f <- feols(y ~ pt | state + year, pt, cluster = ~ state)
  data.table(outcome = o, spec = s, est = c("sdid", "hold3", "hold5", "hold8", "pre_trend"), b = c(e, h, coef(f)[["pt"]]), se = c(sd(a), apply(b, 1, sd, na.rm = TRUE), se(f)[["pt"]]), n = sum(coh$n))
}
dif <- function(j) { o <- j[[1]]; set.seed(j[[2]]); d <- dat[[o]]; by <- split(d, d$state); ss <- names(by)
  f <- function(z) { u <- z[g == 0 | state %in% names(restr)]; v <- z[!state %in% names(restr)]; c(sdid = sd_(u) - sd_(v), preferred = imp(u, FALSE)[1] - imp(v, FALSE)[1]) }
  list(e = f(d), b = replicate(100, { p <- sample(ss, replace = TRUE); tryCatch(f(rbindlist(lapply(seq_along(p), function(k) copy(by[[p[k]]])[, unit := paste(state, k)]))), error = function(e) c(NA, NA)) })) }
cl <- makeCluster(6); invisible(clusterEvalQ(cl, {library(data.table); library(fixest); library(quadprog); setDTthreads(1); setFixest_nthreads(1); setFixest_notes(FALSE)}))
clusterExport(cl, c("dat", "drops", "pick", "imp", "early", "sd_", "stag", "sdid", "simplex_ls", "K", "LAST", "restr", "p1", "REPS", "R2", "NE", "get_d", "mat", "one", "dif"))
jobs <- unlist(lapply(c("l_mfg", "l_ei"), function(o) lapply(sp, function(s) list(o, s))), recursive = FALSE); jobs <- lapply(seq_along(jobs), function(i) c(jobs[[i]], i))
r <- rbindlist(parLapplyLB(cl, jobs, one, chunk.size = 1))
q <- parLapplyLB(cl, unlist(lapply(c("l_mfg", "l_ei"), function(o) lapply(1:5, function(i) list(o, i))), recursive = FALSE), dif, chunk.size = 1); stopCluster(cl)
for (z in 1:2) { k <- (z - 1) * 5 + 1:5; B2 <- do.call(cbind, lapply(q[k], `[[`, "b")); e <- q[[k[1]]]$e
  r <- rbind(r, data.table(outcome = c("l_mfg", "l_ei")[z], spec = "restructured minus other", est = names(e), b = e, se = apply(B2, 1, sd, na.rm = TRUE), n = NA)) }
r[, `:=`(pct = 100 * (exp(b) - 1), lo = 100 * (exp(b - 1.96 * se) - 1), hi = 100 * (exp(b + 1.96 * se) - 1), p = 2 * pnorm(-abs(b / se)))]
fwrite(r, "output/39b_overlap_sdid_checks.csv"); sink("output/39b_overlap_sdid_checks.txt", split = TRUE)
print(r[, .(outcome, spec, est, b = round(b, 4), se = round(se, 4), pct = round(pct, 1), lo = round(lo, 1), hi = round(hi, 1), p = round(p, 3), n)], nrows = 200, row.names = FALSE); sink()
