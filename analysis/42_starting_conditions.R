# Starting conditions in 1990. Do differences between adopting and never-adopting
# states in 1990 explain the pre-adoption decline, and do the estimates change once
# year effects vary with those conditions? Outcome: log manufacturing employment.
# Conditions: log industrial electricity price, energy-intensive share of
# manufacturing employment, log manufacturing employment (all 1990, standardised).
# This check was suggested by a reader after the main results were known. The three
# conditions and the estimators below were fixed before the estimates were run, and
# all of them are reported, including the version with the price alone.
# (a) gap in 1990-96 trends; (b) TWFE and imputation (years 0-12; without and with
# unit trends; state bootstrap, 499 draws) with and without condition-by-year effects;
# (c) hold-outs of 5 and 8 years; (d) Callaway-Sant'Anna (years 0-12), regression
# and doubly robust. 49 states with 1990 data (no DC).
# Output: output/42_starting_conditions.txt, .csv
suppressPackageStartupMessages({library(data.table); library(fixest); library(parallel)}); setFixest_notes(FALSE); if (!interactive()) sink("output/42_starting_conditions.txt", split = TRUE)
p <- fread("output/state_panel.csv")[year <= 2022 & is.finite(l_mfg)]
b <- p[year == 1990, .(state, x1 = l_pind, x2 = ei / mfg, x3 = l_mfg)]; cat("1990 rows", nrow(b), " missing:", b[!complete.cases(b), state], "\n")
d <- merge(p[, .(state, year, g, y = l_mfg, D = as.integer(rps_adoption))], b[complete.cases(b)], by = "state"); d[, unit := state]
for (v in c("x1","x2","x3")) d[, (v) := (get(v) - mean(b[[v]], na.rm = TRUE)) / sd(b[[v]], na.rm = TRUE)]
s <- d[year <= 1996, .(sl = 100 * coef(lm(y ~ year))[[2]]), by = .(state, A = as.integer(g > 0), x1, x2, x3)]
cat("states", nrow(s), " adopters", sum(s$A), "\n")
for (f in c("sl ~ A","sl ~ A + x1","sl ~ A + x2","sl ~ A + x3","sl ~ A + x1 + x2 + x3")) { m <- coeftable(feols(as.formula(f), s[state != "DC"], vcov = "hetero")); cat(sprintf("%-24s gap %.2f (%.2f)\n", f, m["A",1], m["A",2])) }
imp <- function(d, tr, cv, H = 0L) {
  d <- copy(d); if (H > 0) { d <- d[g == 0 | year < g]; d[g > 0, g := g - H] }
  np <- d[g > 0 & year < g, .N, by = unit]; d <- d[g == 0 | unit %in% np[N >= if (tr) 5L else 2L, unit]]
  ref <- if (tr) c(1990, 1991) else 1990; rhs <- "1"; X <- NULL
  if (cv) { X <- do.call(cbind, lapply(c("x1","x2","x3"), function(v) sapply(setdiff(sort(unique(d$year)), ref), function(t) d[[v]] * (d$year == t)))); colnames(X) <- paste0("z", seq_len(ncol(X))); d <- cbind(d, X); rhs <- paste(colnames(X), collapse = "+") }
  u <- d[g == 0 | year < g]; m <- feols(as.formula(paste("y ~", rhs, "|", if (tr) "unit[year] + year" else "unit + year")), u, fixef.rm = "none")
  f <- fixef(m); t <- d[g > 0 & year >= g & year - g <= 12]; h <- f$unit[as.character(t$unit)] + f$year[as.character(t$year)]
  if (tr) h <- h + f[["unit[[year]]"]][as.character(t$unit)] * t$year
  if (cv) { k <- intersect(names(coef(m)), colnames(X)); h <- h + as.numeric(as.matrix(t[, ..k]) %*% coef(m)[k]) }
  mean(t$y - h, na.rm = TRUE)
}
js <- CJ(tr = c(TRUE, FALSE), cv = c(FALSE, TRUE), H = c(0L, 5L, 8L))
run <- function(i) { j <- js[i]; set.seed(400 + i); by <- split(d[state != "DC"], by = "state")
  bs <- replicate(499, { q <- sample(names(by), replace = TRUE); tryCatch(imp(rbindlist(lapply(seq_along(q), function(k) copy(by[[q[k]]])[, unit := paste(state, k)])), j$tr, j$cv, j$H), error = function(e) NA_real_) })
  data.table(j, b = imp(d[state != "DC"], j$tr, j$cv, j$H), se = sd(bs, na.rm = TRUE), fail = sum(is.na(bs))) }
cl <- makeCluster(6); invisible(clusterEvalQ(cl, {library(data.table); library(fixest); setDTthreads(1); setFixest_nthreads(1); setFixest_notes(FALSE)})); clusterExport(cl, c("d","js","imp"))
r <- rbindlist(parLapplyLB(cl, 1:12, run, chunk.size = 1)); stopCluster(cl)
r[, `:=`(pct = round(100*(exp(b)-1),1), lo = round(100*(exp(b-1.96*se)-1),1), hi = round(100*(exp(b+1.96*se)-1),1), p = round(2*pnorm(-abs(b/se)),3))]; print(r); fwrite(r, "output/42_starting_conditions.csv")
for (f in c("y ~ D | state + year", "y ~ D + i(year, x1, 1990) | state + year", "y ~ D + i(year, x1, 1990) + i(year, x2, 1990) + i(year, x3, 1990) | state + year")) { m <- coeftable(feols(as.formula(f), d, cluster = ~state))["D",]; cat("TWFE", round(100*(exp(m[1])-1),1), "se", round(m[2],3), "p", round(m[4],3), "\n") }
library(did); p <- p[state != "DC"]; b <- p[year == 1990, .(state, x1 = l_pind, x2 = ei / mfg, x3 = l_mfg)]
d <- merge(p[, .(state, year, g, y = l_mfg)], b, by = "state"); d[, n := .N, by = state]; cat("incomplete:", d[n < 33, unique(state)], " late g:", d[g > 2015, unique(state)], "\n")
d <- d[n == 33]; z <- data.frame(y = d$y, year = as.numeric(d$year), id = as.numeric(factor(d$state)), g = as.numeric(d$g), x1 = d$x1, x2 = d$x2, x3 = d$x3)
for (xf in list(~1, ~x1, ~x1+x2+x3)) for (em in c("dr","reg")) for (cg in c("nevertreated","notyettreated")) { set.seed(1)
 o <- tryCatch({ a <- suppressMessages(suppressWarnings(att_gt("y","year","id","g", xformla = xf, data = z, control_group = cg, est_method = em, base_period = "universal", faster_mode = FALSE)))
  e <- aggte(a,"dynamic",min_e=0,max_e=12,na.rm=TRUE); q <- aggte(a,"dynamic",min_e=-8,max_e=12,na.rm=TRUE); k <- q$egt < -1
  sprintf("ATT %.1f%% (SE %.3f) pre: %s | missing %d/%d", 100*(exp(e$overall.att)-1), e$overall.se, paste(round(100*q$att.egt[k],1),collapse=" "), sum(is.na(a$att)), length(a$att)) }, error = function(e) conditionMessage(e))
 cat(deparse(xf), em, cg, ":", o, "\n") }
if (!interactive()) sink()
