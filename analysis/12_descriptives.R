# Section 4 exhibits:
#   Table 1  summary statistics (state panel and border-pair panel)
#   Figure 1 map of RPS adoption timing with cross-border county pairs
#   Figure 2 raw manufacturing trends, adopting vs never-adopting states
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(sf)
  library(tinytable)
})
sf_use_s2(FALSE)
out <- "output"

# ---- Data -------------------------------------------------------------------
st <- fread(file.path(out, "state_panel_bea_eia.csv"))
emp <- fread(file.path(out, "state_panel.csv"))[, .(state, year, mfg, ei, oth)]
st <- merge(st, emp, by = c("state", "year"), all.x = TRUE)
st[, group := fifelse(g > 0, "Adopting states", "Never-adopting states")]
cat("States:", uniqueN(st$state), "adopting:", uniqueN(st[g > 0, state]),
    "never:", uniqueN(st[g == 0, state]), "\n")
b <- as.data.table(readRDS("../data/border_pair_panel.rds"))

# ---- Table 1 -----------------------------------------------------------------
ms <- function(x, digits = 1) {
  x <- x[!is.na(x)]
  sprintf(paste0("%.", digits, "f (%.", digits, "f)"), mean(x), sd(x))
}
nobs <- function(x) format(sum(!is.na(x)), big.mark = ",")
rowA <- function(label, v, digits = 1, years = "") {
  a <- st[g > 0][[v]]
  n <- st[g == 0][[v]]
  data.table(Variable = label, Years = years,
             `Adopting states` = ms(a, digits),
             `Never-adopting states` = ms(n, digits),
             `N (state-years)` = nobs(st[[v]]))
}
st[, `:=`(mfg_k = mfg / 1e3, ei_k = ei / 1e3, ei_pct = 100 * ei / mfg,
          gdp_mfg_bn = gdp_mfg / 1e3, mfg_gdp_pct = 100 * mfg_share,
          sales_twh = sales_ind / 1e3, nominal_pct = 100 * rps_nominal)]
tA <- rbind(
  rowA("Manufacturing employment (thousands)", "mfg_k", 1, "1990–2022"),
  rowA("Energy-intensive employment (thousands)", "ei_k", 1, "1990–2022"),
  rowA("Energy-intensive share of manufacturing employment (%)", "ei_pct", 1,
       "1990–2022"),
  rowA("Real manufacturing GDP (billion 2017 $)", "gdp_mfg_bn", 1,
       "1997–2025"),
  rowA("Manufacturing share of state GDP (%)", "mfg_gdp_pct", 1, "1997–2025"),
  rowA("Industrial electricity price (cents/kWh, nominal)", "p_ind", 2,
       "1990–2025"),
  rowA("Industrial electricity sales (TWh)", "sales_twh", 1, "2001–2025"),
  rowA("RPS in force (share of state-years)", "rps_adoption", 2, "1990–2025"),
  rowA("Nominal RPS target (% of sales)", "nominal_pct", 1, "1990–2025")
)

bp <- b[industry %in% c("manufacturing", "energy_intensive")]
bp <- dcast(bp, pair_id + side + geoid + state + year + rps_adoption +
              nbr_rps_adoption ~ industry, value.var = c("emp", "est"))
bp[, side_group := fifelse(rps_adoption == 1, "RPS side", "Non-RPS side")]
rowB <- function(label, v, digits = 0, years = "") {
  data.table(Variable = label, Years = years,
             `Adopting states` = ms(bp[rps_adoption == 1][[v]], digits),
             `Never-adopting states` = ms(bp[rps_adoption == 0][[v]], digits),
             `N (state-years)` = nobs(bp[[v]]))
}
tB <- rbind(
  rowB("County manufacturing employment", "emp_manufacturing", 0,
       "1990–2022"),
  rowB("County energy-intensive employment", "emp_energy_intensive", 0,
       "1990–2022"),
  rowB("County manufacturing establishments", "est_manufacturing", 1,
       "1998–2022")
)
disc <- b[industry == "manufacturing",
          .(ever = any(rps_adoption != nbr_rps_adoption)), by = pair_id]
counts <- data.table(
  Variable = c("States and DC (Iowa excluded: adopted 1983)",
               "County pairs on state borders",
               "Pairs whose two states differ in RPS status in some year",
               "State borders (segments)", "Counties in border pairs"),
  Years = "",
  `Adopting states` = c(uniqueN(st[g > 0, state]), "", "", "", ""),
  `Never-adopting states` = c(uniqueN(st[g == 0, state]), "", "", "", ""),
  `N (state-years)` = format(c(uniqueN(st$state), uniqueN(b$pair_id),
                               sum(disc$ever), uniqueN(b$border),
                               uniqueN(b$geoid)), big.mark = ",", trim = TRUE)
)
tab1 <- rbind(
  data.table(Variable = "Panel A. State-year panel", Years = "",
             `Adopting states` = "", `Never-adopting states` = "",
             `N (state-years)` = ""),
  tA,
  data.table(Variable = "Panel B. Border-pair panel (county-pair-years)",
             Years = "", `Adopting states` = "RPS in force",
             `Never-adopting states` = "No RPS",
             `N (state-years)` = "N (county-pair-years)"),
  tB,
  data.table(Variable = "Panel C. Sample sizes", Years = "",
             `Adopting states` = "", `Never-adopting states` = "",
             `N (state-years)` = ""),
  counts
)
fwrite(tab1, file.path(out, "table1_summary.csv"))
tt1 <- tt(tab1, notes = paste(
  "Means with standard deviations in parentheses. Panel A: adopting states",
  "are the", uniqueN(st[g > 0, state]), "states that adopted an RPS between",
  "1997 and 2020; never-adopting states had no RPS by 2025. Employment from",
  "County Business Patterns (cbppanel); real GDP from BEA (SAGDP9); prices",
  "and sales from EIA; RPS measures from rpspanel. Panel B: county pairs",
  "straddle a state border; columns split county-pair-years by whether the",
  "county's own state has an RPS in force."))
tt1 <- style_tt(tt1, i = c(1, nrow(tA) + 2, nrow(tA) + nrow(tB) + 3),
                bold = TRUE)
save_tt(tt1, file.path(out, "table1_summary.docx"), overwrite = TRUE)
save_tt(tt1, file.path(out, "table1_summary.html"), overwrite = TRUE)
print(tab1)

# ---- Figure 1: map ------------------------------------------------------------
states_sf <- st_as_sf(maps::map("state", plot = FALSE, fill = TRUE))
fips_state <- data.table(name = tolower(state.name), state = state.abb)
fips_state <- rbind(fips_state, data.table(name = "district of columbia",
                                           state = "DC"))
states_sf$state <- fips_state$state[match(states_sf$ID, fips_state$name)]
adopt <- unique(st[, .(state, g)])
adopt <- rbind(adopt, data.table(state = "IA", g = 1983L))
adopt[, cohort := fcase(
  g == 0, "No RPS",
  g <= 2000, "Before 2001",
  g <= 2005, "2001–2005",
  g <= 2010, "2006–2010",
  default = "After 2010")]
adopt[, cohort := factor(cohort, levels = c("Before 2001", "2001–2005",
                                            "2006–2010", "After 2010",
                                            "No RPS"))]
states_sf <- merge(states_sf, adopt, by = "state", all.x = TRUE)

cty <- st_as_sf(maps::map("county", plot = FALSE, fill = TRUE))
cf <- as.data.table(maps::county.fips)
cty$fips <- sprintf("%05d", cf$fips[match(cty$ID, cf$polyname)])
pair_cty <- unique(b[geoid %in% b[industry == "manufacturing" &
                                    rps_adoption != nbr_rps_adoption,
                                  geoid], geoid])
cty_b <- cty[cty$fips %in% unique(b$geoid), ]
cty_b$discordant <- cty_b$fips %in% pair_cty

pal <- c("Before 2001" = "#08306b", "2001–2005" = "#2171b5",
         "2006–2010" = "#6baed6", "After 2010" = "#c6dbef",
         "No RPS" = "#f2e8cf")
g1 <- ggplot() +
  geom_sf(data = states_sf, aes(fill = cohort), colour = "white",
          linewidth = 0.3) +
  geom_sf(data = cty_b[cty_b$discordant, ], fill = NA, colour = "#b2182b",
          linewidth = 0.15) +
  geom_sf(data = states_sf, fill = NA, colour = "grey25", linewidth = 0.25) +
  scale_fill_manual(values = pal, name = "RPS adopted",
                    na.translate = FALSE, drop = FALSE) +
  coord_sf(crs = st_crs(5070), datum = NA) +
  labs(caption = paste(
    "Red outlines: counties in cross-border pairs whose two states differ in",
    "RPS status in at least one year.\nAlaska and Hawaii not shown",
    "(no land border pairs); Iowa adopted in 1983.")) +
  theme_void(base_size = 11) +
  theme(legend.position = "right",
        plot.caption = element_text(hjust = 0, size = 8.5, colour = "grey30"),
        plot.margin = margin(5, 20, 5, 5))
ggsave(file.path(out, "fig1_map.png"), g1, width = 9, height = 5.6,
       dpi = 300, bg = "white")

# ---- Figure 2: raw trends -----------------------------------------------------
tr <- st[year <= 2022 & !is.na(mfg),
         .(Manufacturing = sum(mfg), `Energy-intensive` = sum(ei),
           `Other manufacturing` = sum(oth)), by = .(group, year)]
tr <- melt(tr, id.vars = c("group", "year"), variable.name = "industry",
           value.name = "emp")
tr[, index := 100 * emp / emp[year == 1990], by = .(group, industry)]
ad <- unique(st[g > 0, .(state, g)])
g2 <- ggplot(tr, aes(year, index, colour = group)) +
  annotate("rect", xmin = 2004, xmax = 2009.99, ymin = -Inf, ymax = Inf,
           fill = "grey90") +
  annotate("text", x = 2007, y = Inf, vjust = 1.4, size = 2.9,
           colour = "grey35", label = "Most adoptions\n2004–2009") +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ industry, nrow = 1) +
  scale_colour_manual(values = c("Adopting states" = "#2171b5",
                                 "Never-adopting states" = "#d95f02"),
                      name = NULL) +
  labs(x = NULL, y = "Employment, 1990 = 100") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(file.path(out, "fig2_raw_trends.png"), g2, width = 9, height = 4,
       dpi = 300, bg = "white")
cat("\nIndex in 2007 and 2022:\n")
print(dcast(tr[year %in% c(1997, 2007, 2022)], industry + group ~ year,
            value.var = "index"), digits = 3)
cat("\nAdoption years:\n")
print(ad[order(g)])
