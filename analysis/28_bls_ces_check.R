# Cross-check of the county-based state employment series against an
# independent source: BLS Current Employment Statistics (CES), state
# manufacturing employment (series SMU{fips}000003000000001, not seasonally
# adjusted, annual average of monthly values), 1990-2022. Downloaded from
# the BLS public API v1 (no key) and saved to data/bls_ces_state_mfg.csv;
# if that file exists it is used instead of downloading again.
# Repeats: (1) agreement of the two series, (2) the 1990-1996 divergence,
# (3) TWFE and state-trend regressions, (4) the preferred estimator.
# Output: output/28_bls_ces_check.txt
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(httr2)
})
setFixest_notes(FALSE)
set.seed(20261212)
sink("output/28_bls_ces_check.txt", split = TRUE)

fips <- c(AL="01",AK="02",AZ="04",AR="05",CA="06",CO="08",CT="09",DE="10",DC="11",FL="12",
          GA="13",HI="15",ID="16",IL="17",IN="18",IA="19",KS="20",KY="21",LA="22",ME="23",
          MD="24",MA="25",MI="26",MN="27",MS="28",MO="29",MT="30",NE="31",NV="32",NH="33",
          NJ="34",NM="35",NY="36",NC="37",ND="38",OH="39",OK="40",OR="41",PA="42",RI="44",
          SC="45",SD="46",TN="47",TX="48",UT="49",VT="50",VA="51",WA="53",WV="54",WI="55",WY="56")
f_out <- "../data/bls_ces_state_mfg.csv"
if (!file.exists(f_out)) {
  ids <- paste0("SMU", fips, "000003000000001")
  batches <- split(ids, ceiling(seq_along(ids) / 25))
  spans <- list(c(1990, 1999), c(2000, 2009), c(2010, 2019), c(2020, 2022))
  out <- list()
  for (b in batches) for (sp in spans) {
    r <- request("https://api.bls.gov/publicAPI/v1/timeseries/data/") |>
      req_user_agent("rps-manufacturing-replication") |>
      req_body_json(list(seriesid = as.list(b), startyear = as.character(sp[1]),
                         endyear = as.character(sp[2]))) |>
      req_perform() |> resp_body_json()
    if (r$status != "REQUEST_SUCCEEDED") stop("BLS API: ", paste(unlist(r$message), collapse = "; "))
    for (s in r$Results$series) for (x in s$data)
      out[[length(out) + 1]] <- data.table(series = s$seriesID, year = as.integer(x$year),
                                           period = x$period, value = as.numeric(x$value))
    Sys.sleep(1)
  }
  ces <- rbindlist(out)[grepl("^M(0[1-9]|1[0-2])$", period),
                        .(ces = 1000 * mean(value), months = .N), by = .(series, year)]
  ces[, state := names(fips)[match(substr(series, 4, 5), fips)]]
  fwrite(ces[, .(state, year, ces, months)], f_out)
}
ces <- fread(f_out)
cat("CES series:", uniqueN(ces$state), "states,", min(ces$year), "-", max(ces$year),
    "; state-years with fewer than 12 months:", ces[months < 12, .N], "\n")

emp <- fread("output/state_panel.csv")
d <- merge(emp, ces[months == 12, .(state, year, ces)], by = c("state", "year"))
d[, l_ces := log(ces)]
cat("\n== 1. Agreement with the county-based series ==\n")
cat(sprintf("Correlation of log levels: %.3f; of within-state deviations: %.3f; of annual log changes: %.3f\n",
            d[!is.na(l_mfg), cor(l_mfg, l_ces)],
            d[!is.na(l_mfg), .(a = l_mfg - mean(l_mfg), b = l_ces - mean(l_ces)), by = state][, cor(a, b)],
            d[order(state, year)][, .(a = diff(l_mfg), b = diff(l_ces)), by = state][!is.na(a), cor(a, b)]))
cat(sprintf("Mean ratio CBP-based / CES employment: %.3f\n", d[!is.na(mfg), mean(mfg / ces)]))

cat("\n== 2. 1990-1996 divergence, adopters vs never-adopters (log points a year) ==\n")
pre <- d[year <= 1996][, `:=`(adopter = as.integer(g > 0), t0 = year - 1990)]
for (y in c("l_mfg", "l_ces"))
  cat(y, ":", sprintf("%.4f (SE %.4f)", coef(feols(as.formula(paste(y, "~ adopter:t0 | state + year")), pre, cluster = ~ state))[1],
                      se(feols(as.formula(paste(y, "~ adopter:t0 | state + year")), pre, cluster = ~ state))[1]), "\n")

cat("\n== 3. TWFE and state trends, CES employment ==\n")
fmt <- function(m) { ct <- coeftable(m)["rps_adoption", ]
  sprintf("%.3f%s (%.3f)", ct[1], ifelse(ct[4] < 0.05, "*", ifelse(ct[4] < 0.10, "+", "")), ct[2]) }
for (y in c("l_mfg", "l_ces"))
  cat(sprintf("%-6s TWFE %s | state trends %s\n", y,
              fmt(feols(as.formula(paste(y, "~ rps_adoption | state + year")), d, cluster = ~ state)),
              fmt(feols(as.formula(paste(y, "~ rps_adoption | state[year] + year")), d, cluster = ~ state))))

cat("\n== 4. Preferred estimator, CES employment (block bootstrap, 499) ==\n")
impute <- function(d, min_pre = 5L) {
  d <- copy(d)
  d[, rel := fifelse(g > 0, year - g, NA_integer_)][, treated := g > 0 & year >= g]
  npre <- d[g > 0 & !treated, .N, by = unit]
  d <- d[unit %in% c(d[g == 0, unique(unit)], npre[N >= min_pre, unit])]
  m <- feols(y ~ 1 | unit[year] + year, d[treated == FALSE], fixef.rm = "none")
  f <- fixef(m); t <- d[treated == TRUE & rel <= 12]
  tau <- t$y - (f$unit[as.character(t$unit)] + f$year[as.character(t$year)] +
                f[["unit[[year]]"]][as.character(t$unit)] * t$year)
  list(att12 = mean(tau, na.rm = TRUE), n = uniqueN(t$unit[!is.na(tau)]))
}
for (y in c("l_mfg", "l_ces")) {
  dd <- d[!is.na(get(y)), .(state, year, g, y = get(y))][, unit := state]
  est <- impute(dd); states <- unique(dd$state)
  bs <- replicate(499, { pick <- sample(states, length(states), TRUE)
    b <- rbindlist(lapply(seq_along(pick), function(k) dd[state == pick[k]][, unit := paste(state, k)]))
    tryCatch(impute(b)$att12, error = function(e) NA_real_) })
  cat(sprintf("%-6s ATT(0-12) = %.3f (%.3f)  adopters = %d\n", y, est$att12, sd(bs, na.rm = TRUE), est$n))
}
sink()
