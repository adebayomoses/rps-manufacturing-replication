# State x year data for the most electricity-intensive six-digit industries.
#
# DESIGN, FIXED BEFORE ANY EFFECT WAS ESTIMATED (20 December 2026):
#  * Exposed industries: every six-digit 2012 NAICS manufacturing industry in
#    which purchased electricity was at least 3% of shipments in the 2016
#    Annual Survey of Manufactures (no industry added or dropped by hand;
#    the five-digit figure is used where the survey publishes no six-digit one,
#    which brings in paper mills, 32212).
#  * Data: raw County Business Patterns files 1998-2016. They start in 1998
#    because NAICS does, and stop in 2016 because from 2017 the Census Bureau
#    leaves out cells with fewer than three establishments.
#  * Outcomes: employment; establishments; establishments with 20+ employees.
#  * Main comparison: log(exposed) - log(rest of manufacturing) in the same
#    state and year, so that shocks to a state's manufacturing drop out. Also
#    log(exposed) on its own, and six groups of related industries.
#  * Estimators as in the paper: TWFE, imputation with state trends fitted on
#    at least five pre-adoption years (preferred), synthetic
#    difference-in-differences. Script 38b.
# Establishment counts are published for every cell. Employment is suppressed
# in small cells; those are filled from the number of plants in each size
# class times the average size in that class (fitted on published cells of the
# same year), kept inside the published employment range.
# Output: output/38_state_exposed.csv, output/38_exposed_shares.csv
suppressPackageStartupMessages({library(data.table); library(parallel)})
a <- suppressWarnings(as.data.table(readxl::read_excel("../data/asm/ASM_2016_31GS101_with_ann.xlsx",
       col_names = FALSE, skip = 1, .name_repair = "minimal"))[, c(2, 3, 4, 33, 43), with = FALSE])
setnames(a, c("naics", "name", "year", "elec", "ship"))
a <- a[as.character(year) == "2016"]
a <- a[is.finite(suppressWarnings(as.numeric(elec) / as.numeric(ship)))]
p5 <- a[grepl("^3[0-9]{4}$", naics) & !naics %in% substr(a[nchar(naics) == 6, naics], 1, 5)]
a <- rbind(a[grepl("^3[0-9]{5}$", naics)], p5)        # five-digit only where no six-digit figure is published
a[, share := suppressWarnings(100 * as.numeric(elec) / as.numeric(ship))]
ex <- a[share >= 3][order(-share), .(naics, name, share, ship_bn = as.numeric(ship) / 1e6)]
# earlier codes that were merged into a 2012 code
old <- list("331313" = c("331311", "331312"), "325180" = c("325181", "325182", "325188"),
            "331410" = c("331411", "331419"), "331110" = c("331111", "331112"),
            "313110" = c("313111", "313112", "313113"),
            "32212" = c("322121", "322122"))
map <- rbindlist(lapply(ex$naics, function(n) data.table(code = c(n, old[[n]]), naics = n)))
grp <- c("327310" = "cement_lime", "327410" = "cement_lime", "327213" = "glass", "327212" = "glass", "327993" = "glass",
         "331110" = "steel_foundries", "331511" = "steel_foundries", "331313" = "nonferrous", "331410" = "nonferrous",
         "325120" = "gases_chemicals", "325180" = "gases_chemicals", "325311" = "gases_chemicals",
         "32212" = "paper_mills", "322130" = "paper_mills")
ex[, group := fifelse(naics %in% names(grp), grp[naics], "other_exposed")]
print(ex); fwrite(ex, "output/38_exposed_shares.csv"); cat("share of shipments, all exposed:",
  round(a[share >= 3, sum(as.numeric(elec)) / sum(as.numeric(ship)) * 100], 2), "%\n")
map <- merge(map, ex[, .(naics, group)], by = "naics")
one <- function(y, map, dir) {
  library(data.table)
  z <- file.path(dir, sprintf("cbp%02dco.zip", y %% 100)); tmp <- tempfile(); dir.create(tmp)
  d <- fread(unzip(z, exdir = tmp)[1], colClasses = list(character = c("fipstate", "naics", "empflag")), showProgress = FALSE)
  unlink(tmp, recursive = TRUE); setnames(d, tolower(names(d)))
  d <- d[naics == "31----" | grepl("^3[123][0-9]{4}$", naics)]
  cls <- c("n1_4", "n5_9", "n10_19", "n20_49", "n50_99", "n100_249", "n250_499", "n500_999", "n1000_1", "n1000_2", "n1000_3", "n1000_4")
  for (v in c(cls, "est", "emp")) set(d, j = v, value = as.numeric(d[[v]]))
  lo <- c(1, 5, 10, 20, 50, 100, 250, 500, 1000, 1500, 2500, 5000); hi <- c(4, 9, 19, 49, 99, 249, 499, 999, 1499, 2499, 4999, 12000)
  X <- as.matrix(d[, ..cls]); sup <- d$empflag != ""
  six <- d$naics != "31----"
  one_cls <- rowSums(X > 0) == 1 & !sup & six          # average size where all plants share a class
  mu <- sapply(seq_along(cls), function(k) { i <- one_cls & X[, k] > 0
    m <- if (sum(X[i, k]) >= 20) sum(d$emp[i]) / sum(X[i, k]) else sqrt(lo[k] * hi[k]); min(max(m, lo[k]), hi[k]) })
  fl <- data.table(empflag = LETTERS[c(1:3, 5:13)], a = c(0, 20, 100, 250, 500, 1000, 2500, 5000, 10000, 25000, 50000, 100000),
                   b = c(19, 99, 249, 499, 999, 2499, 4999, 9999, 24999, 49999, 99999, 2e5))
  j <- match(d$empflag, fl$empflag); fit <- drop(X %*% mu)
  # check of the fill on published cells
  chk <- d[!sup & six, .(emp, fit = fit[!sup & six])]
  d[, e := fifelse(sup, pmin(pmax(fit, fl$a[j]), fl$b[j]), emp)]
  d[, big := rowSums(.SD), .SDcols = cls[4:12]][, sup := sup]
  tot <- d[naics == "31----", .(emp_all = sum(e), est_all = sum(est), big_all = sum(big)), by = fipstate]
  x <- merge(d[naics != "31----"], map, by.x = "naics", by.y = "code")
  s <- rbind(x[, .(group = "exposed", emp = sum(e), est = sum(est), big = sum(big), fill = sum(e[sup])), by = fipstate],
             x[, .(emp = sum(e), est = sum(est), big = sum(big), fill = sum(e[sup])), by = .(fipstate, group)], use.names = TRUE)
  s <- merge(s, tot, by = "fipstate"); s[, year := y]
  list(s = s, chk = data.table(year = y, r = cor(chk$emp, chk$fit), ratio = sum(chk$fit) / sum(chk$emp)))
}
cl <- makeCluster(5); r <- parLapplyLB(cl, 1998:2016, one, map = map, dir = normalizePath("../data/cbp_raw")); stopCluster(cl)
s <- rbindlist(lapply(r, `[[`, "s")); chk <- rbindlist(lapply(r, `[[`, "chk"))
st <- as.data.table(rpspanel::us_states()); s[, state := st$abbr[match(sprintf("%02d", as.integer(fipstate)), sprintf("%02d", as.integer(st$fips)))]]
s <- s[!is.na(state)]; sink("output/38_exposed_data.txt", split = TRUE); print(ex)
fwrite(s[, !"fipstate"], "output/38_state_exposed.csv")
cat("\nFill checked on published cells (correlation, fitted / actual total):\n"); print(chk[order(year)], digits = 3)
n <- s[group == "exposed", .(exposed = sum(emp), filled = sum(fill) / sum(emp), est = sum(est), big = sum(big), mfg = sum(emp_all)), by = year][order(year)]
cat("\nNational totals:\n"); print(n, digits = 3)
p <- as.data.table(readRDS("../data/county_manufacturing_panel.rds"))[industry == "manufacturing", .(m = sum(emp, na.rm = TRUE)), by = .(state, year)]
q <- merge(s[group == "exposed"], p, by = c("state", "year")); cat("\nTotal manufacturing vs the paper's panel: correlation of logs", round(q[, cor(log(m), log(emp_all))], 4), " ratio", round(q[, sum(emp_all) / sum(m)], 3), "\n")
sink()
