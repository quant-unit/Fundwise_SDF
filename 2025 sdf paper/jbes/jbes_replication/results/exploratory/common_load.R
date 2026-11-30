## Shared Preqin loader for the exploratory scripts (same as results/empirical_extensions.R)
suppressMessages({ source("simulation/mc_driver.R"); source("helper/jive_pathiv_extensions.R") })
pub <- mc.public.factors(); fc <- unique(c("RF", setdiff(colnames(pub), "Date")))
load.units <- function(w, vyp, type) {
  d <- read.csv(sprintf("empirical/data_prepared_2026_c/preqin_cashflows_%s%s_North America_NAV.csv", w, if (vyp) "_VYP" else ""), stringsAsFactors = FALSE)
  d$Date <- as.Date(d$Date); d$Fund.ID <- as.factor(paste(d$Fund.ID, d$type, sep = "_"))
  d <- pad.all.units(d, "first.cf", max(d$Date)); d <- merge(d, pub, by = "Date", all.x = TRUE)
  d <- d[d$type == type & d$Vintage <= 2010, ]; d$Fund.ID <- droplevels(as.factor(as.character(d$Fund.ID))); prepare.fast(d, fc)
}
est.U <- function(w) if (w == "FW") MC.ESTIMATORS$U.eq.fw else MC.ESTIMATORS$U.eq
u.sz <- function(w, ff) if (w == "FW") ff$size else rep(1, ff$n.units)
out.dir <- "results/figures_bovc_us_g1/extensions"
