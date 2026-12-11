# Two follow-ups to the HonestDiD bounds of script 20 (state imputation
# event study), and the leakage test with county trends.
#   A. Calibrate M to the data: the largest and the average absolute second
#      difference of the pre-adoption coefficients (how much the pre-trend
#      itself bends from year to year), and the bounds at those values.
#   B. Breakdown values: the largest M at which the robust set still
#      excludes (i) a loss of 10% and (ii) the TWFE estimate of -0.096.
#   C. Leakage (Table 4, Panel C) with county-by-neighbour linear trends.
# Needs output/20_event_coefs.rds from script 20.
# Output: output/23_honestdid_calibration.txt, honestdid_breakdown.csv
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(HonestDiD)
})
setFixest_notes(FALSE)
sink("output/23_honestdid_calibration.txt", split = TRUE)

z <- readRDS("output/20_event_coefs.rds")
ks <- z$ks; n_pre <- sum(ks < 0); n_post <- sum(ks >= 0)
l_vec <- rep(1 / n_post, n_post)
pct <- function(x) 100 * (exp(x) - 1)
grid <- seq(0, 0.005, by = 0.00025)
out <- list()
for (o in c("l_mfg", "l_ei", "l_gdp_mfg", "l_pind")) {
  b <- z$coefs[[o]]
  pre <- c(b$beta[seq_len(n_pre)], 0)          # k = -8..-2, then -1 = 0
  d2 <- abs(diff(pre, differences = 2))
  s <- as.data.table(createSensitivityResults(
    betahat = b$beta, sigma = b$sigma, numPrePeriods = n_pre,
    numPostPeriods = n_post, Mvec = sort(unique(c(grid, max(d2), mean(d2)))),
    l_vec = l_vec))
  bd10 <- s[lb > log(0.9), suppressWarnings(max(M))]
  bdtw <- s[lb > -0.096, suppressWarnings(max(M))]
  cat(sprintf("\n== %s ==\nPre-period second differences: max %.4f, mean %.4f\n",
              o, max(d2), mean(d2)))
  at <- s[M %in% c(mean(d2), max(d2))]
  cat(sprintf("Bounds at M = mean (%.4f): [%.1f%%, %.1f%%]\n", mean(d2),
              pct(at[M == mean(d2), lb]), pct(at[M == mean(d2), ub])))
  cat(sprintf("Bounds at M = max  (%.4f): [%.1f%%, %.1f%%]\n", max(d2),
              pct(at[M == max(d2), lb]), pct(at[M == max(d2), ub])))
  cat(sprintf("Breakdown: rules out a 10%% loss up to M = %s; rules out the TWFE estimate (-0.096) up to M = %s\n",
              format(bd10), format(bdtw)))
  print(s[M %in% grid[c(1, 2, 3, 5, 9)], .(M, lb_pct = pct(lb), ub_pct = pct(ub))],
        digits = 3)
  out[[o]] <- data.table(outcome = o, M_mean = mean(d2), M_max = max(d2),
                         breakdown_10pct = bd10, breakdown_twfe = bdtw,
                         lb_at_mean = at[M == mean(d2), lb], ub_at_mean = at[M == mean(d2), ub],
                         lb_at_max = at[M == max(d2), lb], ub_at_max = at[M == max(d2), ub])
}
fwrite(rbindlist(out), "output/honestdid_breakdown.csv")

# ---- C. Leakage with county trends --------------------------------------------
cat("\n== C. Leakage decomposition with county-by-neighbour linear trends ==\n")
b <- as.data.table(readRDS("../data/border_pair_panel.rds"))[!is.na(emp)]
b[, ly := log1p(emp)]
div <- c(CT=1,ME=1,MA=1,NH=1,RI=1,VT=1,NJ=2,NY=2,PA=2,IL=3,IN=3,MI=3,OH=3,
         WI=3,IA=4,KS=4,MN=4,MO=4,NE=4,ND=4,SD=4,DE=5,DC=5,FL=5,GA=5,MD=5,
         NC=5,SC=5,VA=5,WV=5,AL=6,KY=6,MS=6,TN=6,AR=7,LA=7,OK=7,TX=7,AZ=8,
         CO=8,ID=8,MT=8,NV=8,NM=8,UT=8,WY=8,AK=9,CA=9,HI=9,OR=9,WA=9)
l <- unique(b[, .(geoid, state, neighbor_state, year, industry, ly,
                  rps_adoption, nbr_rps_adoption)])
l[, `:=`(division = div[state], cn = paste(geoid, neighbor_state))]
never <- l[, .(never = all(rps_adoption == 0)), by = state][never == TRUE, state]
for (i in c("manufacturing", "energy_intensive")) {
  m1 <- feols(ly ~ rps_adoption + nbr_rps_adoption | cn[year] + division^year,
              l[industry == i], cluster = ~ state)
  m2 <- feols(ly ~ nbr_rps_adoption | cn[year] + division^year,
              l[industry == i & state %in% never], cluster = ~ state)
  cat("\n--", i, "--\n")
  print(etable(list(all_counties = m1, never_adopting_states = m2), digits = 3,
         fitstat = ~ n))
}
sink()
