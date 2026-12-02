# Part A check: TWFE with state-specific linear trends (pre-existing
# divergence between adopters and never-adopters).
suppressPackageStartupMessages({ library(fixest); library(data.table) })
setFixest_notes(FALSE)
sink("output/05_state_trends.txt", split = TRUE)
st <- fread("output/state_panel.csv")
cat("== Table A3: state and year FE plus state linear trends ==\n")
a3 <- feols(c(l_pind, l_mfg, l_ei, l_oth) ~ rps_adoption | state[year] + year,
            data = st, cluster = ~ state)
etable(a3, digits = 3, fitstat = ~ n)
a3n <- feols(c(l_pind, l_mfg, l_ei, l_oth) ~ nominal10 | state[year] + year,
             data = st, cluster = ~ state)
cat("\nNominal target per 10 pp, with trends:\n")
etable(a3n, digits = 3, fitstat = ~ n)
cat("\nPre-1997 trend in log manufacturing employment, later adopters vs never:\n")
pre <- st[year <= 1996]
print(coeftable(feols(l_mfg ~ i(g > 0, year, ref = FALSE) | state + year, data = pre[, year := year - 1990], cluster = ~ state)))
saveRDS(list(a3 = a3, a3n = a3n), "output/05_models.rds")
sink()
