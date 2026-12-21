# State totals by manufacturing industry, 1990-2016, from the imputed County
# Business Patterns panel of Eckert et al. (2021). Used by analysis/38c.
# First download efsy_panel_naics.csv.zip (about 340 MB) into data/efsy_raw from
# https://github.com/fpeckert/website/releases/download/cbp-data/efsy_panel_naics.csv.zip
# Run from the data folder. Needs the unzip command.
library(data.table)
a <- fread(cmd = "unzip -p efsy_raw/efsy_panel_naics.csv.zip", select = c("fipstate", "naics12", "emp", "year"),
           colClasses = c(naics12 = "character"))
a <- a[year >= 1990 & year <= 2016 & grepl("^3[123]", naics12)]
fwrite(a[, .(emp = sum(emp)), by = .(fips = fipstate, code = naics12, year)], "efsy_raw/efsy_state_manufacturing.csv")
