# Venture test repeated with WSIB 1995-2002 (plan and results: wsib_venture_test.md). Builds one series per fund.
# Needs the fund_library tables (python3 -m fund_library all) and the files of prep_vc_public.R.
# Fund-level output goes to the git-ignored vc_public folder.
# From r_project/: LANG=en_US.UTF-8 Rscript empirical/public/venture/prep_vc_wsib.R
suppressPackageStartupMessages(library(data.table))
root <- "empirical/data_in/public_datasets/vc_public"
tables <- "../fund_library/data/tables"
cutoff <- as.Date("2017-09-30")
quarters <- seq(as.Date("1980-04-01"), as.Date("2027-01-01"), by = "quarter") - 1
quarter_end <- function(d) quarters[findInterval(d - 1, quarters) + 1L]
months_between <- function(a, b) as.numeric(b - a) / 30.4375

obs <- fread(file.path(tables, "observations.csv"), na.strings = "", colClasses = list(character = c("start", "flags", "irr")))
pos <- fread(file.path(tables, "positions.csv"), na.strings = "")
checks <- fread(file.path(tables, "checks.csv"), na.strings = "")
obs[, `:=`(as_of = as.Date(as_of), irr = as.numeric(irr))]
obs[pos, on = .(source_id, position_key), `:=`(fund_id = i.fund_id, strategy = i.strategy)]

# ---- WSIB ----------------------------------------------------------------
managed <- c("W0019", "W0042")                    # INVESCO (Sovereign) and Pathway: accounts, not funds
not_venture <- "W0009"                            # Cornerstone Equity Investors IV: a buyout fund
growth <- c("W0050", "W0046", "W0057", "W0166")   # TA/Advent VIII, Spectrum IV, Warburg Pincus Ventures, Oak XI
second_stake <- c("W0086", "W0165", "W0258")      # Phoenix secondary, Mobius side fund, second stake in NEA 10
evergreen <- c("W0011", "W0012", "W0013", "W0014", "W0025")   # partnerships made for WSIB
ids <- union(obs[source_id == "wsib" & as_of == as.Date("2002-12-31") & strategy_raw == "VC", position_key],
             pos[source_id == "wsib" & strategy == "venture" & start_year %between% c(2003, 2008), position_key])
ids <- setdiff(ids, c(managed, not_venture, second_stake))
w <- obs[source_id == "wsib" & position_key %in% ids & !is.na(paid_in) & !is.na(distributed)]
w <- w[!obs_id %in% checks[check == "other_basis", obs_id]]   # September 2002: other valuation basis
month_start <- function(x) {                     # "Nov-94", "1994-11", "1994-11-18"
  full <- as.Date(x, "%Y-%m-%d")
  short <- as.Date(paste0("01-", x), "%d-%b-%y")
  ym <- as.Date(paste0(x, "-01"), "%Y-%m-%d")
  fifelse(!is.na(full), full, fifelse(!is.na(ym), ym, short))
}
Sys.setlocale("LC_TIME", "C") -> ignored
w[, begin := month_start(start)]
setorder(w, position_key, as_of)
wsib <- w[, {
  funded <- which(paid_in > 0)[1]
  b <- begin[!is.na(begin)]
  exact <- if (length(b)) as.Date(names(sort(table(as.character(b)), decreasing = TRUE))[1]) else as_of[funded]
  .(as_of, paid_in, distributed, nav, irr, size = commitment[funded], start = min(exact, as_of[funded]))
}, by = .(id = position_key, fund_id)]
wsib[, `:=`(source = "wsib", strict = !id %in% growth, evergreen = id %in% evergreen)]

# ---- Minnesota before 1997 -----------------------------------------------
# The funds of pilot sample D. The library holds September 1991 and 1992 and five later cells as read from the page
# images; the pilot's own rows had reading errors there (First Century paid in 59.0m instead of 9.0m).
mn_start <- fread(text = "id,start,size
dsviv,1985-04-01,10000000
firstcenturyiii,1984-12-01,10000000
inmanbowman,1985-06-01,7500000
matrixii,1985-08-01,10000000
matrixiii,1990-05-01,10000000
norwest,1984-01-01,10000000
coralii,1990-07-01,10000000
coraliv,1994-07-01,15000000")[, start := as.Date(start)]
early <- obs[source_id == "mn_sbi" & position_key %in% mn_start$id & as_of <= cutoff & year(as_of) != 1994 & !is.na(distributed),
             .(id = position_key, as_of, paid_in, distributed, nav, irr)]         # 1994: columns misread
early[irr > 80 | (id == "firstcenturyiii" & irr > 70) | (id == "coraliv" & irr == -20), irr := NA]   # lost decimal points
early <- early[!is.na(paid_in) | id %in% c("dsviv", "firstcenturyiii", "matrixiii")]
early[is.na(paid_in), paid_in := 10000000]         # fully paid in before and after
early <- early[, .(paid_in = sum(paid_in), distributed = sum(distributed), nav = sum(nav), irr = irr[1]), by = .(id, as_of)]
early <- merge(early, mn_start, by = "id")[, source := "mn"]

# ---- SERS 1990-1996 ------------------------------------------------------
sers_keys <- list(pointii = "pointii", healthcareiii = "healthcareiii", nepaii = c("nepaii", "nepaventureii"),
                  pa = c("piaiapaifostinii", "paiapaifostinii", "piai"), neavi = c("neavi", "newenterpriseassocvi"))
sers <- rbindlist(lapply(names(sers_keys), function(k) obs[source_id == "pa_sers" & position_key %in% sers_keys[[k]] & paid_in > 0 & as_of <= cutoff,
  .(id = k, start = as.Date(start), as_of, paid_in, distributed, size = commitment)]))
sers <- sers[!(id == "nepaii" & as_of == as.Date("2004-12-31"))]   # misprint: distributions 26.1m between 30.9m and 34.0m
setorder(sers, id, as_of)
sers[, `:=`(start = start[1], size = size[1], source = "sers", nav = NA_real_, irr = NA_real_), by = id]
stopifnot(sers[, months_between(start[1], as_of[1]), by = id]$V1 <= 33)

series <- rbind(wsib[, .(source, id, as_of, start, size, paid_in, distributed, nav, irr, strict, evergreen)],
                early[, .(source, id, as_of, start, size, paid_in, distributed, nav, irr, strict = TRUE, evergreen = FALSE)],
                sers[, .(source, id, as_of, start, size, paid_in, distributed, nav, irr, strict = TRUE, evergreen = FALSE)])
setorder(series, source, id, as_of)
series[, vintage := year(start)]
stopifnot(!anyDuplicated(series[, .(source, id, as_of)]), !anyNA(series[, .(size, paid_in, distributed, start)]),
          !anyNA(series[source != "sers", .SD[.N], by = .(source, id)]$nav))
fwrite(series, file.path(root, "wsib_test_series.csv"))

# ---- flows ---------------------------------------------------------------
xirr <- function(cf, age) tryCatch(uniroot(function(r) sum(cf * exp(-r * age)), c(-3, 5))$root, error = function(e) NA_real_)

# rule: "even", "irr" (paid in over five years), "irr3" and "irr8" (three and eight years; added after the plan)
make_flows <- function(x, rule) {
  base <- switch(rule, irr3 = 3, irr8 = 8, 5)
  x <- copy(x)[, `:=`(prev = shift(as_of), d_in = paid_in - shift(paid_in, fill = 0), d_out = distributed - shift(distributed, fill = 0)), by = .(source, id)]
  x[, `:=`(CON = -pmax(d_in, 0) + pmin(d_out, 0), DIS = pmax(d_out, 0) - pmin(d_in, 0))]
  x[, {
    first_quarter <- quarter_end(start[1])
    grid <- lapply(seq_len(.N), function(i) {
      q <- quarters[quarters > (if (i == 1L) first_quarter - 1 else prev[i]) & quarters <= as_of[i]]
      if (length(q)) q else as_of[i]
    })
    con <- lapply(seq_len(.N), function(i) rep(CON[i] / length(grid[[i]]), length(grid[[i]])))
    dis <- lapply(seq_len(.N), function(i) rep(DIS[i] / length(grid[[i]]), length(grid[[i]])))
    target <- which(!is.na(irr) & !is.na(nav) & as_of > start[1] + 365)[1]
    tilt_used <- period_used <- NA_real_
    if (rule != "even" && length(grid[[1]]) > 4L && !is.na(target)) {
      age <- (seq_along(grid[[1]]) - 1) / 4
      paid <- function(period) { z <- pmin(1, pmax(0, 4 * (period - age))); z / sum(z) }
      tilt <- function(k) { z <- exp(k * (age - mean(age))) * (age >= 1); z / sum(z) }
      later <- if (target > 1L) 2:target else integer(0)
      dates <- c(grid[[1]], grid[[1]], as.Date(unlist(grid[later])), as_of[target])
      years <- as.numeric(dates - min(dates)) / 365.25
      miss <- function(k, period) xirr(c(CON[1] * paid(period), DIS[1] * tilt(k), unlist(con[later]) + unlist(dis[later]), nav[target]), years) -
        log1p(irr[target] / 100)
      solve <- function(f, range) tryCatch(uniroot(f, range)$root, error = function(e) {
        at <- c(range[1], mean(range), range[2])
        m <- abs(vapply(at, f, numeric(1)))
        if (all(is.na(m))) at[2] else at[which.min(m)]
      })
      tilt_used <- if (DIS[1] > 0) solve(function(k) miss(k, base), c(-2, 2)) else 0
      period_used <- base
      # Tilting the payouts is not enough: capital was called faster or more slowly than assumed
      if (abs(miss(tilt_used, base)) > 0.002) period_used <- solve(function(y) miss(tilt_used, y), c(0.25, 10))
      con[[1]] <- CON[1] * paid(period_used)
      if (DIS[1] > 0) dis[[1]] <- DIS[1] * tilt(tilt_used)
    }
    .(Date = as.Date(unlist(grid)), CON = unlist(con), DIS = unlist(dis), tilt = tilt_used, period = period_used)
  }, by = .(source, id, vintage, size, strict, evergreen)]
}

flows <- rbindlist(lapply(c("irr", "even", "irr3", "irr8"), function(rule) make_flows(series, rule)[, rule := rule]))
total <- flows[, .(net = sum(CON + DIS)), by = .(rule, source, id)]
total[series[, .SD[.N], by = .(source, id)], on = .(source, id), net1 := i.distributed - i.paid_in]
stopifnot(max(abs(total$net - total$net1)) < 1)
fwrite(flows, file.path(root, "wsib_test_flows.csv"))

# ---- rebuilt against printed IRR -----------------------------------------
first_seen <- series[, .(delay = months_between(start[1], as_of[1])), by = .(source, id)]
printed <- series[!is.na(irr) & !is.na(nav) & as_of >= start + 2 * 365]
check_at <- function(when) {
  p <- printed[as_of <= when, .SD[.N], by = .(source, id)][as_of >= when - 800]
  f <- merge(flows, p[, .(source, id, as_of, nav, printed = irr)], by = c("source", "id"))[Date <= as_of]
  r <- f[, .(rebuilt = 100 * expm1(xirr(c(CON + DIS, nav[1]), as.numeric(c(Date, as_of[1]) - min(Date)) / 365.25)), printed = printed[1]),
         by = .(rule, source, id, vintage)][, at := when]
  merge(r, first_seen, by = c("source", "id"))
}
irr_check <- rbindlist(lapply(as.Date(c("1995-12-31", "2002-12-31", "2010-12-31", "2017-09-30")), check_at))
irr_check[, gap := abs(rebuilt - printed)]
fwrite(irr_check, file.path(root, "wsib_test_irr.csv"))
options(width = 160)
print(irr_check[source == "wsib", .(funds = .N, no_irr = sum(is.na(rebuilt)), median_gap = round(median(gap, na.rm = TRUE), 2), p90 = round(quantile(gap, .9, na.rm = TRUE), 2),
                    largest = round(max(gap, na.rm = TRUE), 2)), keyby = .(rule, seen_early = delay <= 12, at)])
print(irr_check[source == "mn", .(funds = .N, median_gap = round(median(gap, na.rm = TRUE), 2), largest = round(max(gap, na.rm = TRUE), 2)), keyby = .(rule, at)])
print(dcast(unique(series[vintage <= 2008, .(source, id, vintage)]), source ~ vintage, value.var = "id", fun.aggregate = length))
