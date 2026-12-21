# Figure 3 with pointwise 95% bands: bootstrap of the event-time imputation
# estimates of scripts 17 (states, 499 draws) and 11 (clean border pairs, 199
# draws over border segments). Point estimates are those of the two scripts.
# Output: output/19b_figure3_bands.csv, output/fig_imputation_event.png (replaces script 19)
suppressPackageStartupMessages({library(data.table); library(fixest); library(parallel); library(ggplot2)}); setFixest_notes(FALSE)
take <- function(f, nm) for (e in parse(f)) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in% nm) assign(as.character(e[[2]]), eval(e[[3]]), globalenv())
take("17_state_imputation.R", "impute"); imp_s <- impute; take("11_imputation_trends.R", c("impute", "prep")); imp_b <- impute
emp <- fread("output/state_panel.csv"); bea <- fread("output/state_panel_bea_eia.csv")
S <- list(l_mfg = emp[, .(state, year, g, y = l_mfg)], l_ei = emp[, .(state, year, g, y = l_ei)], l_gdp_mfg = bea[, .(state, year, g, y = l_gdp_mfg)], l_pind = bea[, .(state, year, g, y = l_pind)])
S <- lapply(S, function(d) d[is.finite(y)])
b <- as.data.table(readRDS("../data/border_pair_panel.rds"))[!is.na(emp) & industry %in% c("manufacturing", "energy_intensive")]
b[, ly := log1p(emp)]; ad <- b[rps_adoption == 1, .(a = min(year)), by = state]; na_ <- setNames(ad$a, ad$state)
b[, `:=`(g = fcoalesce(as.integer(na_[state]), 0L), ny = na_[neighbor_state])]; b <- b[g == 0 | g > 1990]
b <- b[(g %between% c(1995, 2015) & is.na(ny)) | (g == 0 & ny %between% c(1995, 2015))]
b[, `:=`(treated_obs = g > 0 & year >= g, rel = fifelse(g > 0, year - g, NA_integer_))]
v13 <- function(z) { o <- setNames(rep(NA_real_, 13), 0:12); o[names(z)] <- z; o }
job <- function(j) { set.seed(20261600 + j[[3]]); tr <- j[[2]]
  if (j[[1]] %in% names(S)) { d <- S[[j[[1]]]]; by <- split(d, d$state); f <- function(p) v13(imp_s(rbindlist(lapply(seq_along(p), function(k) copy(by[[p[k]]])[, unit := paste(state, k)])), tr)$by_rel); R <- 499 }
  else { d <- b[industry == j[[1]]]; by <- split(d, d$border); f <- function(p) v13(imp_b(prep(rbindlist(lapply(seq_along(p), function(k) copy(by[[p[k]]])[, draw := k]))), tr)$by_rel); R <- 199 }
  bs <- replicate(R, tryCatch(f(sample(names(by), replace = TRUE)), error = function(e) rep(NA_real_, 13)))
  data.table(id = j[[1]], trend = tr, rel = 0:12, att = f(names(by)), se = apply(bs, 1, sd, na.rm = TRUE)) }
js <- unlist(lapply(c("manufacturing", "energy_intensive", names(S)), function(o) lapply(c(TRUE, FALSE), function(t) list(o, t))), FALSE); js <- lapply(seq_along(js), function(i) c(js[[i]], i))
cl <- makeCluster(3); invisible(clusterEvalQ(cl, {library(data.table); library(fixest); setDTthreads(1); setFixest_nthreads(1); setFixest_notes(FALSE)}))
clusterExport(cl, c("S", "b", "v13", "imp_s", "imp_b", "prep")); r <- rbindlist(parLapplyLB(cl, js, job, chunk.size = 1)); stopCluster(cl)
o1 <- fread("output/state_imputation_event.csv")[variant %in% c("no_trends", "trends_allpre"), .(id = outcome, trend = variant == "trends_allpre", rel, old = att)]
o2 <- fread("output/imputation_trends_event.csv")[, .(id = industry, trend = unit_trends, rel, old = att)]
k <- merge(r, rbind(o1, o2), by = c("id", "trend", "rel")); cat("Rows matched", nrow(k), "of", nrow(r), "; largest difference from the published points", max(abs(k$att - k$old)), "\n")
fwrite(r, "output/19b_figure3_bands.csv")
lb <- c(l_mfg = "State: manufacturing employment", l_ei = "State: energy-intensive employment", l_gdp_mfg = "State: real manufacturing GDP", l_pind = "State: industrial electricity price",
        manufacturing = "Border clean pairs: manufacturing", energy_intensive = "Border clean pairs: energy-intensive")
r[, `:=`(panel = factor(lb[id], lb), spec = fifelse(trend, "Trends fitted before adoption", "No trends"))]
cols <- c("No trends" = "grey45", "Trends fitted before adoption" = "#1f6fb2")
p <- ggplot(r, aes(rel, att, colour = spec, fill = spec, linetype = spec)) + geom_hline(yintercept = 0, colour = "grey40") +
  geom_ribbon(aes(ymin = att - 1.96 * se, ymax = att + 1.96 * se), alpha = .16, colour = NA) + geom_line() + geom_point(size = 1.2) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") + scale_colour_manual(values = cols) + scale_fill_manual(values = cols) + scale_linetype_manual(values = c("No trends" = "dashed", "Trends fitted before adoption" = "solid")) +
  scale_x_continuous(breaks = seq(0, 12, 2)) + labs(x = "Years since adoption (12 = 12 or more)", y = "Imputation estimate (log points)", colour = NULL, fill = NULL, linetype = NULL) +
  theme_minimal(base_size = 11) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave("output/fig_imputation_event.png", p, width = 8, height = 8.5, dpi = 200, bg = "white")
