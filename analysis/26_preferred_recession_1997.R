# Referee requests, round 5.
#   A. Table 5 for the preferred estimator (state imputation, trends fitted
#      on pre-adoption years, years 0-12): drop 2007-2009 adopters, drop
#      2008-2011, recession-exposure controls (year-specific slopes on the
#      1997-2000 manufacturing GDP share and energy-intensive employment
#      share), employment 1990-2016, weighting. Block bootstrap (499).
#   B. Standard designs on 1997 onwards only, when the divergence was slower.
#   C. Calendar-time gap in mean log manufacturing employment, adopters minus
#      never-adopters, states weighted equally (figure).
#   D. Clustering by Census division (9 clusters), wild cluster bootstrap-t
#      with Webb weights, and a division block bootstrap for the preferred
#      estimator.
# Output: output/26_preferred_recession_1997.txt, preferred_table5.csv,
#         fig_calendar_gap.png
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(did)
  library(ggplot2)
})
setFixest_notes(FALSE)
set.seed(20261210)
sink("output/26_preferred_recession_1997.txt", split = TRUE)

div <- c(CT=1,ME=1,MA=1,NH=1,RI=1,VT=1,NJ=2,NY=2,PA=2,IL=3,IN=3,MI=3,OH=3,
         WI=3,IA=4,KS=4,MN=4,MO=4,NE=4,ND=4,SD=4,DE=5,DC=5,FL=5,GA=5,MD=5,
         NC=5,SC=5,VA=5,WV=5,AL=6,KY=6,MS=6,TN=6,AR=7,LA=7,OK=7,TX=7,AZ=8,
         CO=8,ID=8,MT=8,NV=8,NM=8,UT=8,WY=8,AK=9,CA=9,HI=9,OR=9,WA=9)
emp <- fread("output/state_panel.csv")
bea <- fread("output/state_panel_bea_eia.csv")
base <- merge(bea[year %in% 1997:2000, .(x_mfgsh = mean(mfg_share, na.rm = TRUE)), by = state],
              emp[year %in% 1997:2000, .(x_eish = mean(ei / mfg, na.rm = TRUE)), by = state],
              by = "state")
base[, `:=`(x_mfgsh = as.numeric(scale(x_mfgsh)), x_eish = as.numeric(scale(x_eish)))]
emp <- merge(emp, base, by = "state", all.x = TRUE)
emp[, division := div[state]]
wpre <- emp[g > 0 & year == g - 1L, .(state, wt = mfg)]
emp <- merge(emp, wpre, by = "state", all.x = TRUE)

# ---- Preferred estimator --------------------------------------------------------
impute <- function(d, exposure = FALSE, weighted = FALSE, min_pre = 5L) {
  d <- copy(d)
  d[, rel := fifelse(g > 0, year - g, NA_integer_)]
  d[, treated := g > 0 & year >= g]
  npre <- d[g > 0 & !treated, .N, by = unit]
  d <- d[unit %in% c(d[g == 0, unique(unit)], npre[N >= min_pre, unit])]
  fe <- "unit[year] + year"
  if (exposure) { d <- d[!is.na(x_mfgsh) & !is.na(x_eish)]; fe <- paste(fe, "+ year[x_mfgsh] + year[x_eish]") }
  m <- feols(as.formula(paste("y ~ 1 |", fe)), d[treated == FALSE], fixef.rm = "none")
  f <- fixef(m)
  t <- d[treated == TRUE & rel <= 12]
  yr <- as.character(t$year)
  yhat <- f$unit[as.character(t$unit)] + f$year[yr] + f[["unit[[year]]"]][as.character(t$unit)] * t$year
  if (exposure) yhat <- yhat + f[["year[[x_mfgsh]]"]][yr] * t$x_mfgsh + f[["year[[x_eish]]"]][yr] * t$x_eish
  tau <- t$y - yhat; ok <- !is.na(tau)
  w <- if (weighted) t$wt[ok] else rep(1, sum(ok))
  list(att12 = sum(w * tau[ok]) / sum(w), n = uniqueN(t$unit[ok]))
}
boot <- function(d, reps = 499, block = "state", ...) {
  args <- list(...)
  d <- copy(d)[, unit := state]
  est <- do.call(impute, c(list(d), args))
  blocks <- unique(d[[block]])
  bs <- replicate(reps, {
    pick <- sample(blocks, length(blocks), replace = TRUE)
    dd <- rbindlist(lapply(seq_along(pick), function(k)
      d[get(block) == pick[k]][, unit := paste(state, k)]))
    tryCatch(do.call(impute, c(list(dd), args))$att12, error = function(e) NA_real_)
  })
  list(est = est, se = sd(bs, na.rm = TRUE))
}
res <- list()
row <- function(label, o, r) {
  cat(sprintf("%-46s %-6s %7.3f (%.3f)  adopters = %d\n", label, o, r$est$att12, r$se, r$est$n))
  res[[length(res) + 1]] <<- data.table(check = label, outcome = o, att12 = r$est$att12,
                                        se = r$se, adopters = r$est$n)
}
cat("== A. Preferred estimator under the Table 5 variants (block bootstrap, 499) ==\n")
for (o in c("l_mfg", "l_ei", "l_oth")) {
  d <- emp[!is.na(get(o)), .(state, year, g, division, x_mfgsh, x_eish, wt, y = get(o))]
  row("Baseline", o, boot(d))
  row("Drop 2007-2009 adopters", o, boot(d[!g %in% 2007:2009]))
  row("Drop 2008-2011", o, boot(d[!year %in% 2008:2011]))
  row("Recession-exposure controls", o, boot(d, exposure = TRUE))
  row("Employment 1990-2016 only", o, boot(d[year <= 2016]))
  row("Weighted by pre-adoption employment", o, boot(d, weighted = TRUE))
  row("Division block bootstrap (9 blocks)", o, boot(d, block = "division"))
}
fwrite(rbindlist(res), "output/preferred_table5.csv")

# ---- B. 1997 onwards ------------------------------------------------------------
cat("\n== B. Standard designs on 1997-2022 only ==\n")
e97 <- emp[year >= 1997 & !(g > 0 & g <= 1997)]        # cohorts need a pre-year
fmt <- function(m, x = "rps_adoption") {
  ct <- coeftable(m)[x, ]
  sprintf("%.3f%s (%.3f)", ct[1], ifelse(ct[4] < 0.05, "*", ifelse(ct[4] < 0.10, "+", "")), ct[2])
}
for (o in c("l_mfg", "l_ei")) {
  tw <- feols(as.formula(paste(o, "~ rps_adoption | state + year")), e97, cluster = ~ state)
  tr <- feols(as.formula(paste(o, "~ rps_adoption | state[year] + year")), e97, cluster = ~ state)
  cs <- att_gt(yname = o, tname = "year", idname = "id", gname = "g",
               data = as.data.frame(e97[!is.na(get(o))]), control_group = "nevertreated",
               base_period = "universal", est_method = "reg", bstrap = TRUE,
               biters = 999, clustervars = "id", allow_unbalanced_panel = TRUE)
  a <- aggte(cs, type = "simple", na.rm = TRUE)
  dy <- aggte(cs, type = "dynamic", min_e = -6, max_e = 12, na.rm = TRUE)
  pre <- dy$att.egt[dy$egt < -1]
  cat(sprintf("%-6s TWFE %s | TWFE + trends %s | CS %.3f (%.3f) | CS leads -6..-2: %s\n", o,
              fmt(tw), fmt(tr), a$overall.att, a$overall.se,
              paste(sprintf("%.3f", pre), collapse = " ")))
}
cat("\nMain-wave (2004-2009) adopters vs never-adopters, 1997-2003 trend (log points a year):\n")
pw <- emp[year %between% c(1997, 2003) & (g == 0 | g %between% c(2004, 2009))]
pw[, `:=`(mw = as.integer(g > 0), t0 = year - 1997)]
for (o in c("l_mfg", "l_ei"))
  print(coeftable(feols(as.formula(paste(o, "~ mw:t0 | state + year")), pw, cluster = ~ state)), digits = 3)

# ---- C. Calendar-time gap, states weighted equally ----------------------------
cat("\n== C. Equal-weighted gap in mean log manufacturing employment (adopters - never) ==\n")
gp <- emp[!is.na(l_mfg) & state != "DC", .(m = mean(l_mfg)), by = .(grp = fifelse(g > 0, "adopt", "never"), year)]
gp <- dcast(gp, year ~ grp, value.var = "m")[, gap := adopt - never]
gp[, gap := gap - gap[year == 1990]]
print(gp[year %in% c(1990, 1996, 2000, 2003, 2007, 2010, 2013, 2016, 2019, 2022), .(year, gap = round(gap, 3))])
g <- ggplot(gp, aes(year, gap)) +
  annotate("rect", xmin = 2004, xmax = 2009, ymin = -Inf, ymax = Inf, alpha = 0.12) +
  annotate("rect", xmin = c(1990.5, 2001, 2007.9), xmax = c(1991.2, 2001.9, 2009.5),
           ymin = -Inf, ymax = Inf, fill = "#c0392b", alpha = 0.10) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_line(colour = "#1f6fb2", linewidth = 0.9) + geom_point(colour = "#1f6fb2", size = 1.2) +
  scale_x_continuous(breaks = seq(1990, 2022, 4)) +
  labs(x = NULL, y = "Gap in mean log employment, relative to 1990") +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank())
ggsave("output/fig_calendar_gap.png", g, width = 7, height = 3.8, dpi = 200, bg = "white")
cat("Saved output/fig_calendar_gap.png\n")

# ---- D. Division clustering -----------------------------------------------------
cat("\n== D. Clustering by Census division (9 clusters), wild bootstrap-t (Webb, 999) ==\n")
webb <- c(-sqrt(3 / 2), -1, -sqrt(1 / 2), sqrt(1 / 2), 1, sqrt(3 / 2))
wcr <- function(d, y, fe, B = 999) {
  d <- d[!is.na(get(y))]
  m <- feols(as.formula(paste(y, "~ rps_adoption |", fe)), d, cluster = ~ division)
  t0 <- coeftable(m)["rps_adoption", "t value"]
  d <- d[obs(m)]
  r <- feols(as.formula(paste(y, "~ 1 |", fe)), d)
  g <- as.integer(factor(d$division)); G <- max(g)
  W <- matrix(sample(webb, G * B, replace = TRUE), G, B)
  Y <- fitted(r) + resid(r) * W[g, , drop = FALSE]
  colnames(Y) <- paste0("yb", seq_len(B))
  mb <- feols(as.formula(paste0("c(", paste(colnames(Y), collapse = ","), ") ~ rps_adoption | ", fe)),
              cbind(d, Y), cluster = ~ division)
  tstar <- vapply(mb, function(z) coeftable(z)["rps_adoption", "t value"], 0)
  sprintf("%.3f (division SE %.3f, state SE %.3f) wild p = %.3f",
          coef(m)[[1]], se(m)[[1]],
          se(feols(as.formula(paste(y, "~ rps_adoption |", fe)), d, cluster = ~ state))[[1]],
          mean(abs(tstar) >= abs(t0)))
}
for (o in c("l_mfg", "l_ei"))
  for (fe in c("state + year", "state[year] + year"))
    cat(sprintf("%-6s %-20s %s\n", o, fe, wcr(emp, o, fe)))
sink()
