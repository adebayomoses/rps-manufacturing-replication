# Employment in the most electricity-intensive industries, 1990-2016, from the
# imputed County Business Patterns panel of Eckert et al. (2021), industry file
# efsy_panel_naics.csv.zip, summed to states (data/efsy_raw). It has employment
# only, no plant counts. Design fixed on 20 December 2026, before estimating any
# effect with these data:
#  - same exposed industries as 38a (electricity >= 3% of shipments in 2016);
#  - before 1998 part of the employment sits in codes for broader groups. An
#    industry is kept only if national employment in 1998 is within 10% of 1997;
#  - paper and paperboard mills exist before 1998 only within 3221 (pulp, paper
#    and paperboard mills), so the whole of 3221 is used in every year;
#  - outcome, comparison and estimators as in 38b, employment only.
suppressPackageStartupMessages(library(data.table))
a <- fread("../data/efsy_raw/efsy_state_manufacturing.csv", colClasses = c(code = "character"))
ex <- fread("output/38_exposed_shares.csv", colClasses = c(naics = "character"))
a[, ind := fifelse(substr(code, 1, 4) == "3221", "3221", code)]
g <- ex[!naics %in% c("322130", "32212"), .(ind = naics, name, group)]
g <- rbind(g, data.table(ind = "3221", name = "Pulp, paper and paperboard mills", group = "paper_mills"))
n <- dcast(a[ind %in% g$ind & year %in% c(1990, 1997, 1998, 2016), .(emp = sum(emp)), by = .(ind, year)], ind ~ year, value.var = "emp", fill = 0)
n <- merge(g, n, by = "ind", all.x = TRUE); n[, ratio := `1998` / `1997`]; n[, keep := is.finite(ratio) & abs(ratio - 1) <= .10]
fips <- unique(fread("output/38_state_exposed.csv")[, .(state)])
st <- data.table(fips = c(1,2,4,5,6,8,9,10,11,12,13,15:42,44:51,53:56), state = c("AL","AK","AZ","AR","CA","CO","CT","DE","DC","FL","GA","HI","ID","IL","IN","IA","KS","KY","LA","ME","MD","MA","MI","MN","MS","MO","MT","NE","NV","NH","NJ","NM","NY","NC","ND","OH","OK","OR","PA","RI","SC","SD","TN","TX","UT","VT","VA","WA","WV","WI","WY"))
a <- merge(a, st, by = "fips"); tot <- a[, .(emp_all = sum(emp)), by = .(state, year)]
x <- merge(a[ind %in% n[keep == TRUE, ind]], g[, .(ind, group)], by = "ind")
s <- rbind(x[, .(group = "exposed", emp = sum(emp)), by = .(state, year)], x[, .(emp = sum(emp)), by = .(state, year, group)], use.names = TRUE)
s <- merge(s, tot, by = c("state", "year")); fwrite(s, "output/38_state_exposed_long.csv")
sink("output/38_exposed_long_data.txt", split = TRUE)
print(n[, .(ind, name = substr(name, 1, 45), e1990 = round(`1990`), e1997 = round(`1997`), e1998 = round(`1998`), e2016 = round(`2016`), ratio = round(ratio, 3), keep)])
e <- s[group == "exposed"]; setorder(e, state, year); e[, d := log(emp) - shift(log(emp)), by = state]
cat("\nSpread across states of yearly log changes (the classification change is 1997-98):\n")
print(e[is.finite(d), .(sd = round(sd(d), 3), iqr = round(IQR(d), 3), national = round(sum(emp))), by = year][order(year)])
o <- fread("output/38_state_exposed.csv")[group == "exposed"]; m <- merge(e, o, by = c("state", "year"))
cat("\nAgainst 38a (own fill; 38a adds cement, leaves out pulp): correlation of logs", round(m[emp.x > 0 & emp.y > 0, cor(log(emp.x), log(emp.y))], 3), " ratio", round(m[, sum(emp.x) / sum(emp.y)], 3), "\n")
p <- fread("output/state_panel.csv"); cat("states in panel:", uniqueN(p$state), "\n")
sink()
