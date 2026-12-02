# Inference and interpretation of the null:
#  1. Wild cluster bootstrap-t p-values (restricted, Webb 6-point weights,
#     clusters = states) for the main state-level and border estimates.
#  2. Minimum detectable effects (80% power, 5% two-sided: 2.8 x SE).
#  3. Bounds and MDEs converted into jobs and dollars for adopting states.
#  4. Benchmark: employment effect implied by the price effect and a range
#     of employment elasticities with respect to the electricity price.
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
set.seed(20261114)
sink("output/13_inference_mde.txt", split = TRUE)

webb <- c(-sqrt(3 / 2), -1, -sqrt(1 / 2), sqrt(1 / 2), 1, sqrt(3 / 2))

# Restricted wild cluster bootstrap-t for H0: coefficient on `x` = 0.
wcr <- function(d, y, x, fe, cl, B = 999, chunk = 100) {
  d <- as.data.table(d)[!is.na(get(y)) & !is.na(get(x))]
  f_full <- as.formula(paste(y, "~", x, "|", fe))
  m <- feols(f_full, data = d, cluster = cl)
  t0 <- coeftable(m)[x, "t value"]
  d <- d[obs(m)]
  r <- feols(as.formula(paste(y, "~ 1 |", fe)), data = d)
  fit_r <- fitted(r)
  res_r <- resid(r)
  g <- as.integer(factor(d[[all.vars(cl)[1]]]))
  G <- max(g)
  tstar <- numeric(0)
  done <- 0
  while (done < B) {
    k <- min(chunk, B - done)
    W <- matrix(sample(webb, G * k, replace = TRUE), G, k)
    Y <- fit_r + res_r * W[g, , drop = FALSE]
    colnames(Y) <- paste0("yb", seq_len(k))
    db <- cbind(d, Y)
    mb <- feols(as.formula(paste0("c(", paste(colnames(Y), collapse = ","),
                                  ") ~ ", x, " | ", fe)),
                data = db, cluster = cl)
    tstar <- c(tstar, vapply(mb, function(z) coeftable(z)[x, "t value"], 0))
    done <- done + k
  }
  data.table(estimate = coef(m)[[x]], se = se(m)[[x]],
             p_cluster = pvalue(m)[[x]],
             p_wild = mean(abs(tstar) >= abs(t0)), B = B,
             clusters = G, n = nobs(m))
}

# ---- State level --------------------------------------------------------------
st <- fread("output/state_panel_bea_eia.csv")
e <- fread("output/state_panel.csv")[, .(state, year, l_mfg, l_ei, l_oth)]
st <- merge(st, e, by = c("state", "year"), all.x = TRUE)
specs <- CJ(y = c("l_mfg", "l_ei", "l_gdp_mfg", "l_gdp_ei", "l_pind"),
            trend = c(FALSE, TRUE), sorted = FALSE)
cat("== Wild cluster bootstrap, state level (999 draws, 50 state clusters) ==\n")
ws <- rbindlist(lapply(seq_len(nrow(specs)), function(i) {
  fe <- if (specs$trend[i]) "state[year] + year" else "state + year"
  r <- wcr(st, specs$y[i], "rps_adoption", fe, ~ state, B = 999)
  cbind(level = "state", outcome = specs$y[i], trends = specs$trend[i], r)
}))
print(ws, digits = 3)

# ---- Border level --------------------------------------------------------------
b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
b <- b[!is.na(emp) & industry %in% c("manufacturing", "energy_intensive")]
b[, ly := log1p(emp)]
b[, pairyear := paste(pair_id, year)]
cat("\n== Wild cluster bootstrap, border pairs (499 draws, state clusters) ==\n")
wb <- rbindlist(lapply(c("manufacturing", "energy_intensive"), function(i) {
  rbindlist(lapply(c(FALSE, TRUE), function(tr) {
    fe <- if (tr) "geoid[year] + pairyear" else "geoid + pairyear"
    r <- wcr(b[industry == i], "ly", "rps_adoption", fe, ~ state, B = 499,
             chunk = 50)
    cbind(level = "border", outcome = i, trends = tr, r)
  }))
}))
print(wb, digits = 3)
wild <- rbind(ws, wb)
fwrite(wild, "output/wild_bootstrap.csv")

# ---- Minimum detectable effects and bounds in jobs ----------------------------
base_emp <- 8443204     # adopting states' manufacturing employment, 2022
base_ei <- 1450532      # adopting states' energy-intensive employment, 2022
base_gdp <- 1772542     # adopting states' real manufacturing GDP, 2025, $m
pct <- function(x) 100 * (exp(x) - 1)
scale <- c(l_mfg = base_emp, l_ei = base_ei, l_gdp_mfg = base_gdp,
           l_gdp_ei = NA, l_pind = NA)

cat("\n== Minimum detectable effects (80% power, 5% test: 2.8 x SE) ==\n")
mde <- ws[, .(outcome, trends, se, mde_logpts = 2.8 * se,
              mde_pct = pct(-2.8 * se))]
mde[, mde_units := round(abs(mde_pct) / 100 * scale[outcome])]
print(mde, digits = 3)

cat("\n== HonestDiD bounds (linear pre-trend, M = 0) in jobs and dollars ==\n")
h <- fread("output/honestdid_bounds.csv")
h <- h[restriction == "smoothness" & M == 0 &
         outcome %in% c("State l_mfg", "State l_ei", "State l_oth",
                        "State l_gdp_mfg_2025", "State l_gdp_ei_2025",
                        "State l_pind_2025")]
h[, `:=`(lb_pct = pct(lb), ub_pct = pct(ub))]
h[, base := fcase(outcome == "State l_mfg", base_emp,
                  outcome == "State l_ei", base_ei,
                  outcome == "State l_gdp_mfg_2025", base_gdp,
                  default = NA_real_)]
h[, max_loss_units := round(-pmin(lb_pct, 0) / 100 * base)]
print(h[, .(outcome, lb_pct, ub_pct, max_loss_units)], digits = 3)
cat("Units: jobs for employment, $ million (2017) for real GDP.\n")

# ---- Benchmark: what the price effect should imply ----------------------------
cat("\n== Benchmark: employment effect implied by the price effect ==\n")
bench <- CJ(price_effect = c(0.034, 0.059), elasticity = c(-0.1, -0.2, -0.5))
bench[, implied_emp_pct := 100 * price_effect * elasticity]
bench[, implied_jobs := round(implied_emp_pct / 100 * base_emp)]
print(bench)
cat("Compare with the MDE for manufacturing employment with state trends:",
    round(mde[outcome == "l_mfg" & trends == TRUE, mde_pct], 2), "%\n")
fwrite(mde, "output/mde.csv")
fwrite(h, "output/honestdid_bounds_jobs.csv")
fwrite(bench, "output/price_benchmark.csv")
sink()
