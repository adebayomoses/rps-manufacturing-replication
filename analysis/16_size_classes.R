# Which manufacturing establishments disappear on the RPS side of borders?
# Reads establishment counts by employment-size class from the Census county
# CBP files (data/cbp_raw, 1998-2022) for total manufacturing, groups them
# into small (<20 employees), medium (20-99) and large (100+), and repeats
# the clean-pair imputation by size group.
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_notes(FALSE)
set.seed(20261114)
sink("output/16_size_classes_to2016.txt", split = TRUE)
raw <- "../data/cbp_raw"

read_sizes <- function(year) {
  yy <- sprintf("%02d", year %% 100)
  zip <- file.path(raw, sprintf("cbp%sco.zip", yy))
  inner <- grep("\\.txt$", unzip(zip, list = TRUE)$Name, value = TRUE)[1]
  con <- unz(zip, inner, open = "r")
  on.exit(close(con))
  header <- tolower(gsub('"', "", strsplit(readLines(con, 1), ",")[[1]]))
  pos <- match("naics", header)
  pat <- paste0("^", strrep("[^,]*,", pos - 1), "\"?31----\"?,")
  keep <- character()
  repeat {
    x <- readLines(con, n = 2e5, warn = FALSE)
    if (!length(x)) break
    keep <- c(keep, x[grepl(pat, x)])
  }
  d <- fread(text = paste(keep, collapse = "\n"), header = FALSE,
             col.names = header, colClasses = "character")
  num <- function(v) suppressWarnings(as.numeric(d[[v]]))
  small_cols <- intersect(c("n1_4", "n<5", "n5_9", "n10_19"), header)
  mid_cols <- intersect(c("n20_49", "n50_99"), header)
  small <- Reduce(`+`, lapply(small_cols, num))
  mid <- Reduce(`+`, lapply(mid_cols, num))
  est <- num("est")
  data.table(geoid = paste0(sprintf("%02d", as.integer(d$fipstate)),
                            sprintf("%03d", as.integer(d$fipscty))),
             year = as.integer(year), est = est, small = small, mid = mid,
             large = pmax(est - small - mid, 0))
}
sz <- rbindlist(lapply(1998:2022, read_sizes))
sz <- sz[substr(geoid, 3, 5) != "999"]
sz[geoid == "46113", geoid := "46102"]
sz[geoid == "02270", geoid := "02158"]
cat("Size-class records:", nrow(sz), " years:", paste(range(sz$year),
                                                         collapse = "-"), "\n")
print(sz[, .(est = sum(est), small = sum(small, na.rm = TRUE),
             mid = sum(mid, na.rm = TRUE), large = sum(large, na.rm = TRUE)),
         by = year][year %in% c(1998, 2007, 2016, 2017, 2022)])
cat("NA small/mid:", sum(is.na(sz$small)), sum(is.na(sz$mid)), "\n")
fwrite(sz, "../data/cbp_manuf_size_classes.csv")

# Clean pairs as in script 15
b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
first <- b[industry == "manufacturing" & rps_adoption == 1,
           .(adopt_year = min(year)), by = state]
b <- unique(b[industry == "manufacturing" & year >= 1998,
              .(pair_id, side, border, geoid, state, neighbor_state, year)])
b <- merge(b, first, by = "state", all.x = TRUE)
na <- setNames(first$adopt_year, first$state)
b[, nbr := na[neighbor_state]]
cl <- b[(adopt_year %between% c(2003, 2015) & is.na(nbr)) |
          (is.na(adopt_year) & nbr %between% c(2003, 2015))]
cl[, `:=`(ev = fifelse(is.na(adopt_year), nbr, adopt_year),
          tr = as.integer(!is.na(adopt_year)))]
cl[, `:=`(D = tr == 1 & year >= ev, rel = year - ev)]
# From 2017 many size-class cells are suppressed ("N"); use 1998-2016 only,
# with adopters from 2003-2012 so each has pre- and post-adoption years.
cl <- cl[year <= 2016 & ev <= 2012]
cl <- merge(cl, sz, by = c("geoid", "year"), all.x = TRUE)
cat("Missing size classes in 1998-2016 sample:",
    sum(is.na(cl$small) & !is.na(cl$est)), "
")
for (v in c("est", "small", "mid", "large")) cl[is.na(get(v)), (v) := 0]
cl[, `:=`(l_est = log1p(est), l_small = log1p(small), l_mid = log1p(mid),
          l_large = log1p(large))]
cat("Clean pairs:", uniqueN(cl$pair_id), "\n")

impute <- function(d, y, trend) {
  d <- copy(d)
  d[, `:=`(unit = paste(draw, pair_id, side), py = paste(draw, pair_id, year))]
  f <- as.formula(paste(y, "~ 0 |", if (trend) "unit[year] + py" else
    "unit + py"))
  m <- feols(f, d[D == FALSE], fixef.rm = "none")
  fe <- fixef(m)
  t <- d[D == TRUE]
  yh <- fe$unit[t$unit] + fe$py[t$py]
  if (trend) yh <- yh + fe[["unit[[year]]"]][t$unit] * t$year
  mean(t[[y]] - yh, na.rm = TRUE)
}
boot <- function(d, y, trend, reps = 199) {
  borders <- unique(d$border)
  est <- impute(d[, draw := 0L], y, trend)
  bs <- replicate(reps, {
    pick <- sample(borders, length(borders), replace = TRUE)
    impute(rbindlist(lapply(seq_along(pick), function(k)
      d[border == pick[k]][, draw := k])), y, trend)
  })
  c(est, sd(bs, na.rm = TRUE))
}
cat("\n== Clean-pair imputation by establishment size ==\n")
out <- rbindlist(lapply(c("l_est", "l_small", "l_mid", "l_large"), function(y) {
  rbindlist(lapply(c(FALSE, TRUE), function(tr) {
    r <- boot(cl, y, tr)
    cat(sprintf("%-8s trends=%-5s ATT = %7.3f (boot SE %.3f)\n", y, tr, r[1],
                r[2]))
    data.table(outcome = y, trends = tr, att = r[1], se = r[2])
  }))
}))
fwrite(out, "output/size_classes_imputation_to2016.csv")

cat("\n== Clean-pair event study leads (pair x year FE) ==\n")
for (y in c("l_small", "l_mid", "l_large")) {
  m <- feols(as.formula(paste(y, "~ i(pmin(pmax(rel, -5), 10), tr, ref = -1)",
                              "| geoid + pair_id^year")),
             cl, cluster = ~ state + border)
  w <- wald(m, keep = "::-[2-5]:", print = FALSE)
  pool <- feols(as.formula(paste(y, "~ D | geoid + pair_id^year")), cl,
                cluster = ~ state + border)
  cat(sprintf("%-8s DiD %.3f (%.3f); leads joint p = %.3f\n", y, coef(pool),
              se(pool), w$p))
}
sink()
