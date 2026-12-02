# Part B checks: (1) county-specific linear trends absorb pre-existing
# divergence; (2) intensive margin: RPS target growth after 2010 (the
# high-target era), when most adopting states had already adopted.
suppressPackageStartupMessages({
  library(fixest)
  library(data.table)
})
setFixest_notes(FALSE)
sink("output/03_trends_intensive.txt", split = TRUE)
b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
b <- b[!is.na(emp)]
b[, ly := log1p(emp)]
b[, nominal10 := rps_nominal * 10]
cl <- ~ state + border
inds <- c("manufacturing", "energy_intensive", "other_manufacturing", "331")

cat("== Table B9: adoption with county-specific linear trends ==\n")
t1 <- lapply(inds, function(i) {
  feols(ly ~ rps_adoption | geoid[year] + pair_id^year,
        data = b[industry == i], cluster = cl)
})
names(t1) <- inds
etable(t1, digits = 3, fitstat = ~ n)

cat("\n== Table B10: nominal target per 10 pp, 2010-2022 only ==\n")
t2 <- lapply(inds, function(i) {
  feols(ly ~ nominal10 | geoid + pair_id^year,
        data = b[industry == i & year >= 2010], cluster = cl)
})
names(t2) <- inds
etable(t2, digits = 3, fitstat = ~ n)

cat("\n== Table B11: nominal target, 2010-2022, with county trends ==\n")
t3 <- lapply(inds, function(i) {
  feols(ly ~ nominal10 | geoid[year] + pair_id^year,
        data = b[industry == i & year >= 2010], cluster = cl)
})
names(t3) <- inds
etable(t3, digits = 3, fitstat = ~ n)
cat("\nSD of 10-pp nominal target change 2010-2022 across states:\n")
s <- unique(b[year %in% c(2010, 2022), .(state, year, rps_nominal)])
s <- dcast(s, state ~ year, value.var = "rps_nominal")
print(summary((s[["2022"]] - s[["2010"]]) * 10))
saveRDS(list(t1 = t1, t2 = t2, t3 = t3), "output/03_models.rds")
sink()
