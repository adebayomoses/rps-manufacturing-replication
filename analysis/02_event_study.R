# Part B: event study with clean comparisons, and robustness.
# Event sample: pairs where one state adopts an RPS during 1995-2015 and the
# other state never adopts (clean control). Stacked by pair, with pair-by-
# year FE, so each treated county is compared only with its neighbour.
suppressPackageStartupMessages({
  library(fixest)
  library(data.table)
  library(ggplot2)
})
setFixest_notes(FALSE)
out_dir <- "output"
sink(file.path(out_dir, "02_event_study.txt"), split = TRUE)

b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
b <- b[!is.na(emp)]
b[, ly := log1p(emp)]
cl <- ~ state + border

adopt <- b[rps_adoption == 1, .(adopt_year = min(year)), by = state]
b <- merge(b, adopt, by = "state", all.x = TRUE)
nbr_adopt <- setNames(adopt$adopt_year, adopt$state)
b[, nbr_adopt_year := nbr_adopt[neighbor_state]]

# Clean pairs: one side adopts 1995-2015, the other never adopts
clean <- b[(!is.na(adopt_year) & adopt_year >= 1995 & adopt_year <= 2015 &
              is.na(nbr_adopt_year)) |
             (is.na(adopt_year) & !is.na(nbr_adopt_year) &
                nbr_adopt_year >= 1995 & nbr_adopt_year <= 2015)]
clean[, event_year := fifelse(is.na(adopt_year), nbr_adopt_year, adopt_year)]
clean[, treated := as.integer(!is.na(adopt_year))]
clean[, rel := pmin(pmax(year - event_year, -8L), 12L)]
cat("Clean pairs:", uniqueN(clean$pair_id), " borders:",
    uniqueN(clean$border), " treated states:",
    uniqueN(clean$state[clean$treated == 1]), "\n")
print(unique(clean[treated == 1, .(state, event_year)])[order(event_year)])

inds <- c("manufacturing", "energy_intensive", "other_manufacturing", "331")
es <- lapply(inds, function(i) {
  feols(ly ~ i(rel, treated, ref = -1) | geoid + pair_id^year,
        data = clean[industry == i], cluster = cl)
})
names(es) <- inds

# Pooled post-period estimate with the same clean sample
cat("\n== Table B7: clean-pair DiD (treated x post) ==\n")
pool <- lapply(inds, function(i) {
  feols(ly ~ I(treated * (year >= event_year)) | geoid + pair_id^year,
        data = clean[industry == i], cluster = cl)
})
names(pool) <- inds
etable(pool, digits = 3, fitstat = ~ n)

# Pre-trend joint test (leads -8..-2)
cat("\n== Joint test that all leads are zero ==\n")
for (i in inds) {
  w <- wald(es[[i]], keep = "rel::-[2-8]:", print = FALSE)
  cat(sprintf("%-20s F = %.2f, p = %.3f\n", i, w$stat, w$p))
}

coefs <- rbindlist(lapply(inds, function(i) {
  ct <- as.data.table(coeftable(es[[i]]), keep.rownames = "term")
  ct[, rel := as.integer(sub("rel::(-?[0-9]+):treated", "\\1", term))]
  rbind(ct[, .(rel, est = Estimate, se = `Std. Error`)],
        data.table(rel = -1L, est = 0, se = 0))[, industry := i]
}))
fwrite(coefs, file.path(out_dir, "event_study_coefs.csv"))
lab <- c(manufacturing = "All manufacturing",
         energy_intensive = "Energy-intensive (322, 324, 325, 327, 331)",
         other_manufacturing = "Other manufacturing",
         "331" = "Primary metals (331)")
coefs[, panel := factor(lab[industry], levels = lab)]
g <- ggplot(coefs, aes(rel, est)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_vline(xintercept = -0.5, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se),
              fill = "#2a6fdb", alpha = 0.18) +
  geom_line(colour = "#2a6fdb") + geom_point(colour = "#2a6fdb", size = 1.4) +
  facet_wrap(~ panel, ncol = 2) +
  labs(x = "Years since own state adopted an RPS (end points binned)",
       y = "log(1 + employment), RPS side minus neighbour") +
  theme_minimal(base_size = 11)
ggsave(file.path(out_dir, "fig_event_study.png"), g, width = 8, height = 6,
       dpi = 200, bg = "white")

# ---- Robustness on the full pair design (Table B1 spec) --------------------
cat("\n== Table B8: robustness, all manufacturing and primary metals ==\n")
fit2 <- function(d, i) feols(ly ~ rps_adoption | geoid + pair_id^year,
                              data = d[industry == i], cluster = cl)
fc <- rpspanel::rps_stringency(1990:2022, method = "adoption",
                               adopt_from = "first_compliance")
fc <- setNames(fc$rps_adoption, paste(fc$state, fc$year))
bfc <- copy(b)[, rps_adoption := fc[paste(state, year)]]
b_est <- b[year >= 1998 & !is.na(est)][, ly := log1p(est)]
rob <- function(i) list(
  baseline = fit2(b, i),
  to_2016 = fit2(b[year <= 2016], i),
  no_imputed = fit2(b[emp_imputed %in% FALSE], i),
  first_compliance = fit2(bfc, i),
  from_1998 = fit2(b[year >= 1998], i),
  establishments = fit2(b_est, i)
)
for (i in c("manufacturing", "energy_intensive", "331")) {
  cat("\n--", i, "--\n")
  print(etable(rob(i), digits = 3, fitstat = ~ n))
}
saveRDS(list(es = es, pool = pool), file.path(out_dir, "02_models.rds"))
sink()
