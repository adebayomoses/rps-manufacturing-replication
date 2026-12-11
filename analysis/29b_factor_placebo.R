# Out-of-sample comparison of the two factor models (referee request):
# fect's placebo test holds out the last 3 (and 5) pre-adoption years,
# fits the model without them and predicts them. Those years are untreated,
# so a model that extrapolates the pre-adoption path well gives a placebo
# effect near zero. The tuning parameters are those chosen by
# cross-validation in script 27 (fect does not allow cross-validation
# together with the placebo test).
# Output: output/29b_factor_placebo.txt, factor_placebo.csv
suppressPackageStartupMessages({
  library(data.table)
  library(fect)
})
set.seed(20261214)
sink("output/29b_factor_placebo.txt", split = TRUE)
emp <- fread("output/state_panel.csv")
cvd <- fread("output/factor_models.csv")
rows <- list()
for (o in c("l_mfg", "l_ei")) {
  dd <- as.data.frame(emp[!is.na(get(o)), .(state, year, y = get(o), D = as.integer(g > 0 & year >= g))])
  r_ife <- as.integer(sub("factors = ", "", cvd[outcome == o & method == "ife", tuning]))
  lam <- as.numeric(sub("lambda = ", "", cvd[outcome == o & method == "mc", tuning]))
  for (meth in c("ife", "mc")) for (pp in list(c(-2, 0), c(-4, 0))) {
    f <- tryCatch(
      if (meth == "ife")
        fect(y ~ D, data = dd, index = c("state", "year"), method = "ife", CV = FALSE, r = r_ife,
             force = "two-way", se = TRUE, nboots = 200, parallel = FALSE,
             placeboTest = TRUE, placebo.period = pp)
      else
        fect(y ~ D, data = dd, index = c("state", "year"), method = "mc", CV = FALSE, lambda = lam,
             force = "two-way", se = TRUE, nboots = 200, parallel = FALSE,
             placeboTest = TRUE, placebo.period = pp),
      error = function(e) { cat(o, meth, "failed:", conditionMessage(e), "\n"); NULL })
    if (is.null(f)) next
    pl <- f$est.placebo
    tune <- if (meth == "ife") paste("factors =", r_ife) else paste("lambda =", signif(lam, 3))
    cat(sprintf("%-6s %-4s %-18s held out last %d pre-adoption years: placebo = %7.4f (SE %.4f, p = %.3f)\n",
                o, meth, tune, diff(pp) + 1, pl[1, "ATT.placebo"], pl[1, "S.E."], pl[1, "p.value"]))
    rows[[length(rows) + 1]] <- data.table(outcome = o, method = meth, tuning = tune, held_out = diff(pp) + 1,
                                           placebo = pl[1, "ATT.placebo"], se = pl[1, "S.E."], p = pl[1, "p.value"])
  }
}
fwrite(rbindlist(rows), "output/factor_placebo.csv")
sink()
