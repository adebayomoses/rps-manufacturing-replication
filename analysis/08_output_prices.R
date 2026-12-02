# H1 (prices, now to 2025) and H2 (real manufacturing output, BEA 1997-2025).
suppressPackageStartupMessages({
  library(fixest)
  library(data.table)
  library(did)
  library(ggplot2)
})
setFixest_notes(FALSE)
set.seed(20261113)
sink("output/08_output_prices.txt", split = TRUE)

yrs <- 1990:2025
r <- as.data.table(rpspanel::rps_stringency(yrs, method = c("adoption",
                                                           "nominal")))
cat("RPS measures cover", min(r$year), "-", max(r$year), "\n")

# Prices: spreadsheet 1990-2000, API 2001-2025
x <- as.data.table(readxl::read_excel("../data/eia/avgprice_annual.xlsx",
                                      skip = 1))
x <- x[`Industry Sector Category` == "Total Electric Industry" &
         as.integer(Year) <= 2000,
       .(state = State, year = as.integer(Year),
         p_ind = as.numeric(Industrial), sales_ind = NA_real_)]
api <- fread("../data/eia/industrial_price_sales.csv")
pr <- rbind(x, api)
bea <- fread("../data/bea_real_gdp.csv")
bea[, gdp_ei := gdp_322 + gdp_324 + gdp_325 + gdp_327 + gdp_331]

st <- merge(r[, .(state, year, rps_adoption, rps_nominal)], pr,
            by = c("state", "year"), all.x = TRUE)
st <- merge(st, bea, by = c("state", "year"), all.x = TRUE)
adopt <- st[rps_adoption == 1, .(g = min(year)), by = state]
st <- merge(st, adopt, by = "state", all.x = TRUE)
st[is.na(g), g := 0L]
st <- st[g == 0 | g > 1991]
st[, `:=`(l_pind = log(p_ind), l_sales = log(sales_ind),
          l_gdp_mfg = log(gdp_mfg), l_gdp_ei = log(gdp_ei),
          l_gdp_oth = log(gdp_mfg - gdp_ei), mfg_share = gdp_mfg / gdp_all,
          l_gdp_322 = log(gdp_322), l_gdp_324 = log(gdp_324),
          l_gdp_325 = log(gdp_325), l_gdp_327 = log(gdp_327),
          l_gdp_331 = log(gdp_331), nominal10 = rps_nominal * 10,
          id = as.integer(factor(state)))]
for (v in grep("^l_", names(st), value = TRUE)) {
  st[!is.finite(get(v)), (v) := NA_real_]
}
fwrite(st, "output/state_panel_bea_eia.csv")

outs <- c("l_pind", "l_sales", "l_gdp_mfg", "l_gdp_ei", "l_gdp_oth",
          "mfg_share")
cat("\n== Table A4: TWFE, state + year FE ==\n")
f1 <- feols(.[outs] ~ rps_adoption | state + year, data = st,
            cluster = ~ state)
etable(f1, digits = 3, fitstat = ~ n)
cat("\n== Table A5: TWFE + state linear trends ==\n")
f2 <- feols(.[outs] ~ rps_adoption | state[year] + year, data = st,
            cluster = ~ state)
etable(f2, digits = 3, fitstat = ~ n)
cat("\n== Table A6: nominal target per 10 pp, with state trends ==\n")
f3 <- feols(.[outs] ~ nominal10 | state[year] + year, data = st,
            cluster = ~ state)
etable(f3, digits = 3, fitstat = ~ n)
cat("\n== Table A7: energy-intensive subsectors, real GDP, with trends ==\n")
subs <- c("l_gdp_322", "l_gdp_324", "l_gdp_325", "l_gdp_327", "l_gdp_331")
f4 <- feols(.[subs] ~ rps_adoption | state[year] + year, data = st,
            cluster = ~ state)
etable(f4, digits = 3, fitstat = ~ n)

cat("\n== Table A8: Callaway-Sant'Anna, never-treated controls ==\n")
cs <- function(y) {
  d <- st[!is.na(get(y))]
  full <- d[, .N, by = id][N == max(N), id]
  d <- d[id %in% full]
  m <- att_gt(yname = y, tname = "year", idname = "id", gname = "g",
              data = as.data.frame(d), control_group = "nevertreated",
              est_method = "reg", base_period = "universal", bstrap = TRUE,
              biters = 999, clustervars = "id")
  list(simple = aggte(m, type = "simple", na.rm = TRUE),
       dyn = aggte(m, type = "dynamic", min_e = -8, max_e = 12,
                   na.rm = TRUE))
}
csr <- list()
for (y in c("l_pind", "l_gdp_mfg", "l_gdp_ei", "l_gdp_oth")) {
  csr[[y]] <- suppressWarnings(cs(y))
  s <- csr[[y]]$simple
  dyn <- csr[[y]]$dyn
  cat(sprintf("%-10s ATT = %7.3f (SE %.3f)  pre-mean = %6.3f  e=5: %6.3f  e=10: %6.3f\n",
              y, s$overall.att, s$overall.se,
              mean(dyn$att.egt[dyn$egt < -1]),
              dyn$att.egt[dyn$egt == 5], dyn$att.egt[dyn$egt == 10]))
}
lab <- c(l_pind = "Industrial electricity price (log), 1990-2025",
         l_gdp_mfg = "Real manufacturing GDP (log), 1997-2025",
         l_gdp_ei = "Real energy-intensive GDP (log)",
         l_gdp_oth = "Real other manufacturing GDP (log)")
dd <- rbindlist(lapply(names(csr), function(y) {
  x <- csr[[y]]$dyn
  data.table(e = x$egt, att = x$att.egt, se = x$se.egt, outcome = lab[y])
}))
dd[, outcome := factor(outcome, levels = lab)]
fwrite(dd, "output/cs_dynamic_bea_eia.csv")
g <- ggplot(dd, aes(e, att)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_vline(xintercept = -0.5, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = att - 1.96 * se, ymax = att + 1.96 * se),
              fill = "#0f766e", alpha = 0.18) +
  geom_line(colour = "#0f766e") + geom_point(colour = "#0f766e", size = 1.4) +
  facet_wrap(~ outcome, ncol = 2, scales = "free_y") +
  labs(x = "Years since RPS adoption", y = "ATT (log points)") +
  theme_minimal(base_size = 11)
ggsave("output/fig_state_output_price.png", g, width = 8, height = 6,
       dpi = 200, bg = "white")
saveRDS(list(f1 = f1, f2 = f2, f3 = f3, f4 = f4, cs = csr),
        "output/08_models.rds")
sink()
