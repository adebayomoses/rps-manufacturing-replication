# Event-time profile of the imputation estimates (point estimates by year
# since adoption), state level (script 17) and border clean pairs (script 11).
# Shows whether the averages are driven by the longest horizons.
# Output: output/fig_imputation_event.png
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
st <- fread("output/state_imputation_event.csv")[
  variant %in% c("no_trends", "trends_allpre") &
    outcome %in% c("l_mfg", "l_ei", "l_gdp_mfg", "l_pind")]
st[, panel := factor(outcome, c("l_mfg", "l_ei", "l_gdp_mfg", "l_pind"),
                     c("State: manufacturing employment",
                       "State: energy-intensive employment",
                       "State: real manufacturing GDP",
                       "State: industrial electricity price"))]
st[, spec := fifelse(variant == "no_trends", "No trends",
                     "Trends fitted before adoption")]
bd <- fread("output/imputation_trends_event.csv")[
  industry %in% c("manufacturing", "energy_intensive")]
bd[, panel := factor(industry, c("manufacturing", "energy_intensive"),
                     c("Border clean pairs: manufacturing",
                       "Border clean pairs: energy-intensive"))]
bd[, spec := fifelse(unit_trends, "Trends fitted before adoption", "No trends")]
d <- rbind(st[, .(panel, spec, rel, att)], bd[, .(panel, spec, rel, att)])
d[, panel := factor(panel, c(levels(st$panel), levels(bd$panel)))]

g <- ggplot(d, aes(rel, att, colour = spec)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_line() + geom_point(size = 1.2) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = c("No trends" = "grey55",
                                 "Trends fitted before adoption" = "#1f6fb2")) +
  scale_x_continuous(breaks = seq(0, 12, 2)) +
  labs(x = "Years since adoption (12 = 12 or more)",
       y = "Imputation estimate (log points)", colour = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave("output/fig_imputation_event.png", g, width = 8, height = 8.5,
       dpi = 200, bg = "white")
cat("Saved output/fig_imputation_event.png\n")
