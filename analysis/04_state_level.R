# Part A: state level. Does RPS adoption raise industrial electricity prices
# (H1) and lower state manufacturing employment (H2), especially in
# energy-intensive industries (H3)?
# Prices: EIA average price by state (data/eia/avgprice_annual.xlsx,
# 1990-2020, nominal cents/kWh; year FE absorb inflation).
# Employment: county panel summed to states (cbppanel), 1990-2022.
suppressPackageStartupMessages({
  library(fixest)
  library(data.table)
  library(did)
  library(ggplot2)
})
setFixest_notes(FALSE)
set.seed(20261113)
sink("output/04_state_level.txt", split = TRUE)

p <- as.data.table(readRDS("../data/county_manufacturing_panel.rds"))
st <- p[industry %in% c("manufacturing", "energy_intensive",
                        "other_manufacturing"),
        .(emp = sum(emp, na.rm = TRUE)), by = .(state, year, industry)]
st <- dcast(st, state + year ~ industry, value.var = "emp")
setnames(st, c("manufacturing", "energy_intensive", "other_manufacturing"),
         c("mfg", "ei", "oth"))

pr <- as.data.table(readxl::read_excel("../data/eia/avgprice_annual.xlsx",
                                       skip = 1))
pr <- pr[`Industry Sector Category` == "Total Electric Industry" &
           State %in% st$state,
         .(state = State, year = as.integer(Year),
           p_ind = as.numeric(Industrial), p_res = as.numeric(Residential))]
st <- merge(st, pr, by = c("state", "year"), all.x = TRUE)

r <- as.data.table(rpspanel::rps_stringency(1990:2022,
                                            method = c("adoption", "nominal")))
st <- merge(st, r[, .(state, year, rps_adoption, rps_nominal)],
            by = c("state", "year"))
adopt <- st[rps_adoption == 1, .(g = min(year)), by = state]
st <- merge(st, adopt, by = "state", all.x = TRUE)
st[is.na(g), g := 0L]
st[, `:=`(l_pind = log(p_ind), l_pres = log(p_res), l_mfg = log(mfg),
          l_ei = log(ei), l_oth = log(oth), nominal10 = rps_nominal * 10,
          id = as.integer(factor(state)))]
# Drop states treated at the start of the sample (no pre-period)
st <- st[g == 0 | g > 1991]
fwrite(st, "output/state_panel.csv")
cat("States:", uniqueN(st$state), " adopters:", uniqueN(st$state[st$g > 0]),
    " never:", uniqueN(st$state[st$g == 0]), "\n")

cat("\n== Table A1: TWFE, state and year FE, cluster by state ==\n")
ys <- c(l_pind = "1990-2020", l_pres = "1990-2020", l_mfg = "", l_ei = "",
        l_oth = "")
a1 <- feols(c(l_pind, l_pres, l_mfg, l_ei, l_oth) ~ rps_adoption |
              state + year, data = st, cluster = ~ state)
etable(a1, digits = 3, fitstat = ~ n)
a1n <- feols(c(l_pind, l_pres, l_mfg, l_ei, l_oth) ~ nominal10 |
               state + year, data = st, cluster = ~ state)
cat("\nNominal target per 10 pp:\n")
etable(a1n, digits = 3, fitstat = ~ n)

cat("\n== Table A2: Callaway-Sant'Anna, never-treated controls ==\n")
cs <- function(y, d) {
  d <- d[!is.na(get(y))]
  # balanced panel only
  full <- d[, .N, by = id][N == max(N), id]
  d <- d[id %in% full]
  att_gt(yname = y, tname = "year", idname = "id", gname = "g",
         data = as.data.frame(d), control_group = "nevertreated",
         est_method = "reg", base_period = "universal", bstrap = TRUE,
         biters = 999, clustervars = "id")
}
res <- list()
for (y in c("l_pind", "l_mfg", "l_ei", "l_oth")) {
  d <- if (y == "l_pind") st[year <= 2020] else st
  m <- cs(y, d)
  simple <- aggte(m, type = "simple", na.rm = TRUE)
  dyn <- aggte(m, type = "dynamic", min_e = -8, max_e = 12, na.rm = TRUE)
  res[[y]] <- list(m = m, simple = simple, dyn = dyn)
  pre <- dyn$att.egt[dyn$egt < -1]
  cat(sprintf("%-7s ATT = %7.3f (SE %.3f)  95%% CI [%.3f, %.3f]  mean pre-period = %.3f\n",
              y, simple$overall.att, simple$overall.se,
              simple$overall.att - 1.96 * simple$overall.se,
              simple$overall.att + 1.96 * simple$overall.se, mean(pre)))
  cat(sprintf("        effect at e = 5: %.3f (%.3f); e = 10: %.3f (%.3f)\n",
              dyn$att.egt[dyn$egt == 5], dyn$se.egt[dyn$egt == 5],
              dyn$att.egt[dyn$egt == 10], dyn$se.egt[dyn$egt == 10]))
}

lab <- c(l_pind = "Industrial electricity price (log)",
         l_mfg = "Manufacturing employment (log)",
         l_ei = "Energy-intensive employment (log)",
         l_oth = "Other manufacturing employment (log)")
dd <- rbindlist(lapply(names(res), function(y) {
  x <- res[[y]]$dyn
  data.table(e = x$egt, att = x$att.egt, se = x$se.egt, outcome = lab[y])
}))
dd[, outcome := factor(outcome, levels = lab)]
fwrite(dd, "output/cs_dynamic.csv")
g <- ggplot(dd, aes(e, att)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_vline(xintercept = -0.5, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = att - 1.96 * se, ymax = att + 1.96 * se),
              fill = "#c2410c", alpha = 0.18) +
  geom_line(colour = "#c2410c") + geom_point(colour = "#c2410c", size = 1.4) +
  facet_wrap(~ outcome, ncol = 2, scales = "free_y") +
  labs(x = "Years since RPS adoption", y = "ATT (log points)") +
  theme_minimal(base_size = 11)
ggsave("output/fig_state_cs.png", g, width = 8, height = 6, dpi = 200,
       bg = "white")
saveRDS(list(a1 = a1, a1n = a1n, res = lapply(res, function(x)
  x[c("simple", "dyn")])), "output/04_models.rds")
sink()
