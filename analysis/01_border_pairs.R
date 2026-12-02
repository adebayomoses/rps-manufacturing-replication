# Part B: cross-border county pairs.
# Do RPS states lose manufacturing employment relative to the county just
# across the border, and is the loss larger in energy-intensive industries?
# Run from this folder: Rscript --vanilla 01_border_pairs.R
suppressPackageStartupMessages({
  library(fixest)
  library(data.table)
})
setFixest_notes(FALSE)
out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE)
log_file <- file.path(out_dir, "01_border_pairs.txt")
sink(log_file, split = TRUE)

b <- as.data.table(readRDS("../data/border_pair_panel.rds"))
b <- b[!is.na(emp)]
b[, ly := log1p(emp)]
b[, nominal10 := rps_nominal * 10]          # per 10 percentage points
b[, nbr_nominal10 := nbr_rps_nominal * 10]
b[, discord := rps_adoption != nbr_rps_adoption]

cat("Border panel:", uniqueN(b$pair_id), "pairs,", uniqueN(b$border),
    "borders,", min(b$year), "-", max(b$year), "\n")
dp <- b[industry == "manufacturing", .(ever = any(discord)), by = pair_id]
cat("Pairs ever discordant in RPS status:", sum(dp$ever), "of", nrow(dp),
    "\n\n")

inds <- c("manufacturing", "energy_intensive", "other_manufacturing",
          "322", "324", "325", "327", "331")
cl <- ~ state + border

# ---- Table B1: pair-by-year fixed effects -----------------------------------
cat("== Table B1: log(1+emp) on own-state RPS, county + pair-by-year FE ==\n")
b1 <- lapply(inds, function(i) {
  feols(ly ~ rps_adoption | geoid + pair_id^year, data = b[industry == i],
        cluster = cl)
})
names(b1) <- inds
etable(b1, digits = 3, fitstat = ~ n)

cat("\n== Table B2: nominal RPS target (per 10 pp) ==\n")
b2 <- lapply(inds[1:3], function(i) {
  feols(ly ~ nominal10 | geoid + pair_id^year, data = b[industry == i],
        cluster = cl)
})
names(b2) <- inds[1:3]
etable(b2, digits = 3, fitstat = ~ n)

cat("\n== Table B3: Poisson (PPML), levels with zeros ==\n")
b3 <- lapply(inds[1:3], function(i) {
  fepois(emp ~ rps_adoption | geoid + pair_id^year, data = b[industry == i],
         cluster = cl)
})
names(b3) <- inds[1:3]
etable(b3, digits = 3, fitstat = ~ n)

# ---- Triple difference: energy-intensive vs other within county ------------
cat("\n== Table B4: energy-intensive minus other manufacturing (DDD) ==\n")
d <- b[industry %in% c("energy_intensive", "other_manufacturing")]
d[, ei := as.integer(industry == "energy_intensive")]
b4 <- feols(ly ~ rps_adoption:ei | geoid^ei + pair_id^year^ei +
              geoid^year, data = d, cluster = cl)
etable(b4, digits = 3, fitstat = ~ n)

# ---- Leakage decomposition --------------------------------------------------
# One row per county, neighbour state and year; own and neighbour RPS
# identified separately with county and division-by-year FE.
cat("\n== Table B5: own vs neighbour-state RPS (leakage decomposition) ==\n")
div <- c(CT=1,ME=1,MA=1,NH=1,RI=1,VT=1,NJ=2,NY=2,PA=2,IL=3,IN=3,MI=3,OH=3,
         WI=3,IA=4,KS=4,MN=4,MO=4,NE=4,ND=4,SD=4,DE=5,DC=5,FL=5,GA=5,MD=5,
         NC=5,SC=5,VA=5,WV=5,AL=6,KY=6,MS=6,TN=6,AR=7,LA=7,OK=7,TX=7,AZ=8,
         CO=8,ID=8,MT=8,NV=8,NM=8,UT=8,WY=8,AK=9,CA=9,HI=9,OR=9,WA=9)
l <- unique(b[, .(geoid, state, neighbor_state, year, industry, ly, emp,
                  rps_adoption, nbr_rps_adoption)])
l[, division := div[state]]
b5 <- lapply(inds[1:3], function(i) {
  feols(ly ~ rps_adoption + nbr_rps_adoption | geoid^neighbor_state +
          division^year, data = l[industry == i], cluster = ~ state)
})
names(b5) <- inds[1:3]
etable(b5, digits = 3, fitstat = ~ n)

# Non-RPS side only: does a neighbour's adoption raise employment?
cat("\n== Table B6: counties whose own state never adopts ==\n")
never <- l[, .(never = all(rps_adoption == 0)), by = state][never == TRUE,
                                                              state]
b6 <- lapply(inds[1:3], function(i) {
  feols(ly ~ nbr_rps_adoption | geoid^neighbor_state + division^year,
        data = l[industry == i & state %in% never], cluster = ~ state)
})
names(b6) <- inds[1:3]
etable(b6, digits = 3, fitstat = ~ n)

saveRDS(list(b1 = b1, b2 = b2, b3 = b3, b4 = b4, b5 = b5, b6 = b6),
        file.path(out_dir, "01_models.rds"))
sink()
