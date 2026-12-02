# Fetch state real manufacturing GDP (BEA SAGDP9, chained 2017 dollars,
# 1997 onward) and EIA industrial electricity price and sales (API v2,
# 2001 onward). Keys come from .Renviron (BEA_API_KEY, EIA_API_KEY); they
# are never printed or saved.
suppressPackageStartupMessages({
  library(data.table)
  library(httr2)
})
# Keys are read from ~/.Renviron (see README); --vanilla skips it otherwise.
if (file.exists("~/.Renviron")) readRenviron("~/.Renviron")

# ---- BEA real GDP by state ---------------------------------------------------
lines <- c(gdp_all = 1, gdp_mfg = 12, gdp_322 = 29, gdp_324 = 31,
           gdp_325 = 32, gdp_327 = 15, gdp_331 = 16)
bea <- rbindlist(lapply(names(lines), function(v) {
  x <- as.data.table(rpspanel::fetch_bea("SAGDP9", lines[[v]]))
  x[, .(state, year, var = v, value)]
}))
bea <- dcast(bea, state + year ~ var, value.var = "value")
cat("BEA:", nrow(bea), "state-years,", min(bea$year), "-", max(bea$year),
    "\n")
print(bea[, lapply(.SD, function(z) sum(is.na(z))), .SDcols = names(lines)])
fwrite(bea, "../data/bea_real_gdp.csv")

# ---- EIA industrial price and sales ----------------------------------------
req <- request("https://api.eia.gov/v2/electricity/retail-sales/data/") |>
  req_url_query(api_key = Sys.getenv("EIA_API_KEY"), frequency = "annual",
                `data[0]` = "price", `data[1]` = "sales",
                `facets[sectorid][]` = "IND", start = "2001",
                length = 5000) |>
  req_retry(max_tries = 3)
resp <- req_perform(req) |> resp_body_json()
d <- rbindlist(lapply(resp$response$data, function(x) {
  data.table(state = x$stateid, year = as.integer(x$period),
             p_ind = as.numeric(x$price), sales_ind = as.numeric(x$sales))
}))
d <- d[state %in% c(state.abb, "DC")]
cat("EIA:", nrow(d), "state-years,", min(d$year), "-", max(d$year), "\n")
fwrite(d, "../data/eia/industrial_price_sales.csv")

# Check against the spreadsheet in the overlap years
x <- as.data.table(readxl::read_excel("../data/eia/avgprice_annual.xlsx",
                                      skip = 1))
x <- x[`Industry Sector Category` == "Total Electric Industry",
       .(state = State, year = as.integer(Year), p_xlsx = as.numeric(Industrial))]
m <- merge(d, x, by = c("state", "year"))
cat("Overlap", min(m$year), "-", max(m$year), ": max abs difference",
    round(max(abs(m$p_ind - m$p_xlsx), na.rm = TRUE), 3), "cents/kWh\n")
