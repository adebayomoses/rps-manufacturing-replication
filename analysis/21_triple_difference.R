# Triple difference by electricity intensity (state x three-digit industry x
# year). If RPS raise industrial electricity prices, employment should fall
# more in industries where electricity is a larger share of costs. State-by-
# year fixed effects absorb every state-level shock and trend, including the
# pre-adoption decline in adopting states; industry-by-year effects absorb
# national industry shocks; state-by-industry effects absorb levels.
#   y_sjt = b * RPS_st x e_j + a_st + d_jt + g_sj + u_sjt
# e_j = cost of purchased electricity / value of shipments, ASM 2016 (also
# / value added). b is the effect of adoption per percentage point of e_j.
# Output: output/21_triple_difference.txt, electricity_shares.csv,
#         fig_triple_difference.png
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(ggplot2)
})
setFixest_notes(FALSE)
sink("output/21_triple_difference.txt", split = TRUE)

# ---- Electricity intensity by three-digit industry, ASM 2016 ----------------
a <- as.data.table(readxl::read_excel(
  "../data/asm/ASM_2016_31GS101_with_ann.xlsx", col_names = FALSE, skip = 1,
  .name_repair = "minimal"))[, c(2, 3, 4, 33, 43, 57), with = FALSE]
setnames(a, c("industry", "name", "year", "elec", "ship", "va"))
a <- a[as.character(year) == "2016" & grepl("^3[0-9]{2}$", industry)]
for (v in c("elec", "ship", "va")) set(a, j = v, value = as.numeric(a[[v]]))
a[, `:=`(e_ship = 100 * elec / ship, e_va = 100 * elec / va)]
sh <- a[, .(industry, name, e_ship, e_va)][order(-e_ship)]
cat("== Purchased electricity as % of shipments and of value added, 2016 ==\n")
print(sh, digits = 3)
fwrite(sh, "output/electricity_shares.csv")

# ---- State x industry x year employment ---------------------------------------
p <- as.data.table(readRDS("../data/county_manufacturing_panel.rds"))
d <- p[grepl("^3[0-9]{2}$", industry),
       .(emp = sum(emp, na.rm = TRUE)), by = .(state, industry, year)]
st <- fread("output/state_panel.csv")[, .(state, year, g, rps_adoption)]
d <- merge(d, st, by = c("state", "year"))           # drops Iowa
d <- merge(d, sh[, .(industry, e_ship, e_va)], by = "industry")
d[, `:=`(si = paste(state, industry), y = log(emp),
         post = as.integer(g > 0 & year >= g))]
base <- d[year == 1990, .(si, w90 = emp)]
d <- merge(d, base, by = "si", all.x = TRUE)
dl <- d[emp > 0]
cat("\nCells:", uniqueN(d$si), "state-industries;", nrow(dl),
    "state-industry-years with positive employment;",
    uniqueN(d$industry), "industries;", uniqueN(d$state), "states\n")

fe <- "| state^year + industry^year + si"
est <- function(f, data, ...) feols(as.formula(f), data, cluster = ~ state, ...)
m <- list(
  "Adoption x elec. share"            = est(paste("y ~ rps_adoption:e_ship", fe), dl),
  "Absorbing adoption x elec. share"  = est(paste("y ~ post:e_ship", fe), dl),
  "+ state-industry trends"           = est(paste("y ~ rps_adoption:e_ship | state^year + industry^year + si[year]"), dl),
  "Weighted by 1990 employment"       = est(paste("y ~ rps_adoption:e_ship", fe), dl[w90 > 0], weights = ~ w90),
  "Share of value added"              = est(paste("y ~ rps_adoption:e_va", fe), dl),
  "Employment to 2016"                = est(paste("y ~ rps_adoption:e_ship", fe), dl[year <= 2016])
)
m$Poisson <- fepois(as.formula(paste("emp ~ rps_adoption:e_ship", fe)), d,
                    cluster = ~ state)
cat("\n== Triple difference: effect of adoption per percentage point of",
    "electricity cost share ==\n")
etable(m, digits = 4, fitstat = ~ n, se.below = TRUE)

# Implied differential between a high- and a low-intensity industry.
q <- quantile(sh$e_ship, c(0.1, 0.9))
b <- coef(m[[1]])[1]; s <- se(m[[1]])[1]
cat(sprintf("\n10th / 90th percentile electricity share: %.2f%% / %.2f%%\n", q[1], q[2]))
cat(sprintf("Implied 90-10 differential: %.2f%% (95%% CI %.2f%% to %.2f%%)\n",
            100 * (exp(b * diff(q)) - 1),
            100 * (exp((b - 1.96 * s) * diff(q)) - 1),
            100 * (exp((b + 1.96 * s) * diff(q)) - 1)))
bs <- coef(m[["Share of value added"]])[1]
cat(sprintf("Per pp of value added: %.4f (SE %.4f)\n", bs, se(m[["Share of value added"]])[1]))

# ---- Event study: is there a pre-trend in the intensity gradient? -----------
dl[, rel := fifelse(g > 0, pmin(pmax(year - g, -8L), 12L), -1L)]
es <- feols(as.formula(paste("y ~ i(rel, e_ship, ref = -1)", fe)), dl,
            cluster = ~ state)
ct <- as.data.table(coeftable(es), keep.rownames = "term")
ct[, rel := as.integer(sub("rel::(-?[0-9]+):e_ship", "\\1", term))]
setnames(ct, c("Estimate", "Std. Error"), c("b", "se"))
ct <- rbind(ct[, .(rel, b, se)], data.table(rel = -1L, b = 0, se = 0))[order(rel)]
cat("\n== Event study of the intensity gradient (endpoints binned) ==\n")
print(ct, digits = 3)
pre <- grep("rel::-[2-8]:", names(coef(es)), value = TRUE)
w <- wald(es, keep = paste0("^(", paste(gsub("([:\\-])", "\\\\\\1", pre), collapse = "|"), ")$"),
          print = FALSE)
cat(sprintf("Joint test of leads -8..-2: F = %.2f, p = %.3f\n", w$stat, w$p))
fwrite(ct, "output/triple_difference_event.csv")

# HonestDiD on the intensity-gradient event study (target: mean of 0..12).
library(HonestDiD)
bb <- coef(es); vv <- vcov(es)
rr <- as.integer(sub("rel::(-?[0-9]+):e_ship", "\\1", names(bb)))
o <- order(rr); bb <- bb[o]; vv <- vv[o, o]; rr <- rr[o]
npre <- sum(rr < 0); npost <- sum(rr >= 0); lv <- rep(1 / npost, npost)
hd <- rbind(
  data.table(restriction = "parallel trends", M = NA_real_,
             as.data.table(constructOriginalCS(bb, vv, npre, npost, l_vec = lv))[, .(lb, ub)]),
  data.table(restriction = "smoothness",
             as.data.table(createSensitivityResults(bb, vv, npre, npost,
               Mvec = c(0, 0.0025, 0.005), l_vec = lv))[, .(M, lb, ub)]))
cat("\n== HonestDiD, intensity gradient, mean effect over years 0-12 (log points per pp) ==\n")
print(hd, digits = 3)
fwrite(hd, "output/triple_difference_honestdid.csv")

g <- ggplot(ct, aes(rel, b)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_vline(xintercept = -0.5, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = b - 1.96 * se, ymax = b + 1.96 * se),
              fill = "#1f6fb2", alpha = 0.15) +
  geom_line(colour = "#1f6fb2") + geom_point(colour = "#1f6fb2", size = 1.2) +
  scale_x_continuous(breaks = seq(-8, 12, 2)) +
  labs(x = "Years since adoption (end points binned; reference: year -1)",
       y = "Effect per pp of electricity cost share (log points)") +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank())
ggsave("output/fig_triple_difference.png", g, width = 7, height = 4,
       dpi = 200, bg = "white")
cat("\nSaved output/fig_triple_difference.png\n")
sink()
