# Link the public snapshots and audit coverage before estimating any beta.
# From r_project/: LANG=en_US.UTF-8 Rscript empirical/public/venture/prep_vc_public.R
suppressPackageStartupMessages(library(data.table))
root <- "empirical/data_in/public_datasets/vc_public"
out <- "results/figures_public_vc"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cutoff <- as.Date("2017-09-30")
read <- function(file) {
  d <- fread(file.path(root, file), na.strings = c("", "NA"), colClasses = "character")
  d[, lapply(.SD, type.convert, as.is = TRUE, tryLogical = FALSE)]
}

fund_key <- function(name) {
  key <- tolower(iconv(name, to = "ASCII//TRANSLIT"))
  key <- gsub("^\\s*[0-9]+[ .]+|\\b(l\\.?p\\.?|limited partnership)\\s*$", "", key, perl = TRUE)
  key <- gsub("(ventures|partners|capital) early( stage)?$", "\\1", key)
  key <- gsub("[!|/]", "i", key)
  key <- gsub("\\b(lll|ii1|iil)\\b", "iii", key)
  key <- gsub("\\b(ll|i1|il)\\b", "ii", key)
  key <- gsub("[^a-z0-9 ]", "", key)
  key <- gsub("\\b(fund|partnership|partners|venture|ventures|capital|investment|investments)\\b", "", key)
  key <- gsub(" ", "", key)
  aliases <- c(
    "technologyleadersiii" = "tliii", "technologyleadersiv" = "tliv", "technologyleadersv" = "tlv",
    "newenterpriseassocvii" = "neavii", "newenterprisesassociatesvii" = "neavii",
    "newenterpriseassociatesvii" = "neavii", "newenterpriseassociatesix" = "neaix",
    "newenterpriseassociatesx" = "neax", "newenterpriseassociates11" = "neaxi",
    "newenterpriseassociates12" = "neaxii", "newenterpriseassociates13" = "neaxiii",
    "newenterpriseassociatesvi" = "neavi", "adventviii" = "taadventviii",
    "taassociatesadventviii" = "taadventviii", "taiadventviii" = "taadventviii",
    "taassociatesadventix" = "taadventix", "taiadventix" = "taadventix",
    "whitneyequityiii" = "jhwhitneyiii", "jhwhitneyequityiii" = "jhwhitneyiii",
    "whitneyequityiv" = "jhwhitneyiv", "jhwhitneyequityiv" = "jhwhitneyiv",
    "whitneyequityv" = "jhwhitneyv", "jhwhitneyequityv" = "jhwhitneyv",
    "jpmorganpooledi" = "jpmorganinvestorsi", "jpmorganpooled" = "jpmorganinvestorsi",
    "jpmorganpooledcapii" = "jpmorganinvestorsii", "jpmorganvcinstlinvestorsi" = "jpmorganinvestorsi",
    "jpmorganvcinstlinvestorsii" = "jpmorganinvestorsii", "investorsi" = "jpmorganinvestorsi",
    "investorsii" = "jpmorganinvestorsii", "jpmorganinvestors" = "jpmorganinvestorsi",
    "vii" = "harbourvestvii", "vi" = "harbourvestvi",
    "novovitakeystonevi" = "keystonevi",
    "nepamidatlantic" = "midatlanticiii", "nepamidatlanticiii" = "midatlanticiii",
    "nepaiiimidatlantic" = "midatlanticiii", "nepamidatlanticiv" = "midatlanticiv",
    "iaiusii" = "crescendoii", "iaiusiii" = "crescendoiii", "crescendoi" = "crescendoii",
    "piperjaffrayhealthcare" = "piperjaffrayhealthcareii",
    "charlesriverxicidgreaterchina" = "charlesriverxi", "ii" = "cidgreaterchinaii",
    "lightspeedviiimediaicommunications" = "lightspeedviii", "v" = "mediaicommunications",
    "frazieriv" = "frazierhealthcareiv", "morganthaler" = "morgenthalervii",
    "quakerbio" = "quakerbioventures", "apaiexcelsiorvi" = "excelsiorvi",
    "piperjaffreyhealthcare" = "piperjaffrayhealthcareii", "piperjattrayhealthcareii" = "piperjaffrayhealthcareii",
    "piperjaffrayhealthcareiii" = "piperjaffrayhealthcareiii", "piperjaftrayhealthcareiii" = "piperjaffrayhealthcareiii",
    "dsv" = "dsviv", "firstcentury" = "firstcenturyiii", "northwest" = "norwest",
    "apafostini" = "fostini", "apaxexcelsiorvi" = "excelsiorvi", "apaexcelsiorvi" = "excelsiorvi",
    "frazieiv" = "frazierhealthcareiv", "apexv" = "apexv", "crossatlantictechnii" = "crossatlantictechnologyii",
    "abingworth" = "abingworthbioventuresiv", "drapertriangle" = "drapertrianglei",
    "worldwide" = "worldviewtechnologyiv", "worldviewiv" = "worldviewtechnologyiv",
    "novitakeystonevi" = "keystonevi", "novovita" = "keystonevi", "novitovita" = "keystonevi",
    "draperfischerjurvetsonvi" = "draperfisherjurvetsonvi",
    "charlesriver" = "charlesriverxi", "atvvi" = "advancedtechnologyvi",
    "summitaccelerator" = "summitacceleratori", "summitacceleratorsummit" = "summitacceleratori",
    # Piper Jaffray Healthcare II-IV were renamed Sightline (same start dates and commitments)
    "sightlinehealthcareii" = "piperjaffrayhealthcareii", "sightlinehealthcareiii" = "piperjaffrayhealthcareiii",
    "sightlinehealthcare111" = "piperjaffrayhealthcareiii", "piperjaftrayhealthcareill" = "piperjaffrayhealthcareiii",
    "sightlinehealthcareiv" = "piperjaffrayhealthcareiv",
    # Renamed in the SERS reports (same start dates and commitments)
    "ignitionii" = "ipii", "ignitioniii" = "ipiii", "paearlystageiii" = "novitasiii"
  )
  hit <- match(key, names(aliases))
  key[!is.na(hit)] <- aliases[hit[!is.na(hit)]]
  key
}

strategy <- function(source, key, stages) {
  # Specific fund names and fund mandate trump the legacy broad schedule labels.
  if (grepl("trowe|liquidation", key)) return("account")
  if (grepl("harbourvest|harborvest|fairview|weathergage|knights?bridge|jpmorgan|sigulerguff|adamstreet|adamsstreet|brinson", key) ||
      grepl("fund[ -]*of[ -]*fund|fund.of.$", stages, ignore.case = TRUE)) return("fund of funds")
  if (grepl("mezzanine|subdebt|debt|credit", key)) return("debt")
  if (grepl("secondar|dljstrategic|lexington", key)) return("secondaries")
  if (grepl("halpern|^advent|^ta.*advent|^excelsiorvi$|whitney|meridian|^p[a]?iii$|^insightvi$", key) ||
      grepl("buyout", stages, ignore.case = TRUE)) return("buyout")
  if (grepl("oakxi|meritech|mediaicommunications|westonpresidio|summit(i|ii|iii|iv|v|vi|vii|viii|ix|x)$|growth|^keystonev$|^jmi|highlandconsumer", key)) return("growth/later")
  if (source == "mn") {
    if (grepl("^crescendo|^piperjaffrayhealthcare|^coral|^matrix|^dsv|firstcentury|norwest|inmanbowman|^splitrock|^iaiventures|^blueheron|^fflventures|^cardinal|^thomasmcnerney|^clarus|^sante|^versant|^svlife|^kpcb|^affinity|^rwi|^archventure", key)) return("venture")
    return("other / unclassified")
  }
  if (grepl("^grotechv$|^frazierhealthcareiii$", key)) return("venture")
  if (grepl("^(middle|late|later|growth)(/later?)?([ -]stage)?$", stages, ignore.case = TRUE)) return("growth/later")
  "venture"
}

snapshots <- rbindlist(list(read("sers_snapshots.csv"), read("mn_snapshots.csv")), fill = TRUE)
snapshots[, `:=`(start = as.Date(start), asof = as.Date(asof), key = fund_key(name))]
snapshots <- snapshots[nzchar(key) & !is.na(asof) & asof <= cutoff]
# In SERS, identical first-payment date and commitment within the same manager
# identify name variants without using any subsequent performance.
anchors <- snapshots[source == "sers" & !is.na(start) & commitment > 0,
                     .N, by = .(start, commitment, key)]
anchors[, root_name := sub("[ivx0-9]+$", "", key)]
anchors[, canonical := key[which.max(N)], by = .(start, commitment, root_name)]
snapshots[anchors[, .(start, commitment, key, canonical)],
          key := fifelse(source == "sers", i.canonical, key), on = .(start, commitment, key)]
# SERS misprints. The 2002 and 2011 reports print the amounts of sister funds in the wrong rows: the row of
# `printed` belongs to `fund`. Swapped back, the histories fit the years before and after. The 2008 report has
# an unfunded $20m row labelled Morgenthaler VIII (fits IX).
misprint <- fread(text = "asof,fund,printed
2002-12-31,neavii,neax
2002-12-31,neax,neavii
2011-09-30,austinviii,austinix
2011-09-30,austinix,austinviii
2011-09-30,interwestviii,interwestix
2011-09-30,interwestix,interwestviii
2011-09-30,morgenthalervii,morgenthalerviii
2011-09-30,morgenthalerviii,morgenthalerix
2011-09-30,morgenthalerix,morgenthalervii")[, asof := as.Date(asof)]
sers_row <- function(date, k) snapshots[, which(source == "sers" & asof == date & key == k)]
to <- mapply(sers_row, misprint$asof, misprint$fund)
from <- mapply(sers_row, misprint$asof, misprint$printed)
stopifnot(is.integer(to), is.integer(from))   # exactly one row each
for (column in c("commitment", "paid_in", "distributed")) set(snapshots, to, column, snapshots[[column]][from])
snapshots <- snapshots[!(source == "sers" & key == "morgenthalerviii" & asof == as.Date("2008-09-30") & paid_in == 0)]
# Summit Partners Venture Capital Fund II appears under several names, one of which collides with Summit II
snapshots[source == "sers" & grepl("^Summit (Partners )?V(enture |[.]? ?)C", name), key := "summitvcii"]
setorder(snapshots, source, key, asof, commitment)

# A provisional extraction only becomes a dated history after two complete
# observations. The earliest funded snapshot fixes SERS vintage and size.
# For Minnesota, explicit inception is preferred; otherwise use the paid-in
# transition and the period column when it identifies a consistent date.
snapshots[, complete := !is.na(paid_in) & !is.na(distributed) & commitment > 0 &
            (source == "sers" | !is.na(nav))]
funds <- snapshots[, {
  funded <- which(complete & paid_in > 0 & !is.na(start) & start <= asof)
  eligible <- if (.BY$source == "mn") funded[period[funded] < 60 | is.na(period[funded])] else funded
  first <- if (length(eligible)) eligible[1] else NA_integer_
  latest_stage <- tail(na.omit(stage[nchar(stage) > 3]), 1)
  s <- if (length(latest_stage)) latest_stage else ""
  if (any(grepl("Fund of Funds|Fund-of-funds", stage, ignore.case = TRUE), na.rm = TRUE)) s <- "Fund of Funds"
  .(name = name[.N], inception = start[first], size = commitment[which(!is.na(commitment) & commitment > 0)[1]],
    cls = strategy(.BY$source, .BY$key, s), n = sum(complete, na.rm = TRUE),
    observations = uniqueN(asof[complete %in% TRUE]), first_report = asof[first])
}, by = .(source, key)]
funds[, vintage := as.integer(format(inception, "%Y"))]
funds[, reason := fcase(cls != "venture", cls, is.na(vintage), "start year unresolved",
                        observations < 2, "fewer than two complete reports", default = "usable")]
funds[source == "sers" & reason == "usable" & key %in% funds[source == "mn" & reason == "usable", key],
      reason := "overlap; Minnesota retained"]
counts <- funds[!is.na(vintage), .(found = .N, usable = sum(reason == "usable"),
                                  left_out = sum(reason != "usable")), by = .(source, vintage)]
write <- function(x, file) fwrite(x, file.path(out, file))
audit <- rbindlist(list(read("sers_checks.csv"), read("mn_checks.csv")), fill = TRUE)
write(audit[, .N, by = .(source, report, asof, check, status)][order(source, report, check, status)],
      "report_checks.csv")
write(counts[order(vintage, source)], "fund_counts.csv")
write(funds[, .N, by = .(source, vintage, reason)][order(vintage, source, reason)], "exclusions.csv")
fwrite(funds, file.path(root, "funds.csv"))
fwrite(snapshots, file.path(root, "linked_snapshots.csv"))
main <- data.table(vintage = 1997:2005)
main[counts[, .(usable = sum(usable)), by = vintage], usable := i.usable, on = "vintage"]
main[is.na(usable), usable := 0L]
main[, meets_threshold := usable >= 5]
write(main, "gate1_counts.csv")
print(main)

# Compare the last known balances with the change in the inactive pool.
# Commitment is the control for whether the exit set can explain the change.
last_of <- function(x) x[order(asof), .SD[.N], by = key]
last_active <- last_of(snapshots[source == "sers" & portfolio == "active" & complete == TRUE])
last_inactive <- last_of(snapshots[source == "sers" & portfolio == "inactive" & complete == TRUE])
exits <- last_active[asof < cutoff & paid_in > 0]
calendar <- sort(unique(snapshots[source == "sers", asof]))
exits[, exit_date := calendar[findInterval(asof, calendar) + 1L]]
exits[, `:=`(close_paid = NA_real_, close_dist = NA_real_, upper_paid = NA_real_, upper_dist = NA_real_,
             status = "aggregate unavailable or did not reconcile")]
exits[last_inactive, on = "key", `:=`(close_paid = fifelse(i.asof > asof, i.paid_in, close_paid),
                                        close_dist = fifelse(i.asof > asof, i.distributed, close_dist),
                                        status = fifelse(i.asof > asof, "named inactive row", status))]
inactive <- read("sers_totals.csv")[portfolio == "inactive"][order(asof)]
inactive[, asof := as.Date(asof)]
inactive[, `:=`(dc = commitment - shift(commitment), dp = paid_in - shift(paid_in),
                dd = distributed - shift(distributed))]
interval_checks <- list()
for (i in seq_len(nrow(inactive))[-1]) {
  t <- inactive[i]
  hit <- exits[exit_date == t$asof]
  if (!nrow(hit) || anyNA(t[, .(dc, dp, dd)])) next
  named <- hit[status == "named inactive row"]
  unknown <- hit[status != "named inactive row"]
  if (!nrow(unknown)) next
  commitment_gap <- t$dc - sum(hit$commitment)
  budget_paid <- t$dp - sum(named$close_paid) - sum(unknown$paid_in)
  budget_dist <- t$dd - sum(named$close_dist) - sum(unknown$distributed)
  tolerance <- if (year(t$asof) <= 2001L) 200000 else 100
  reconciles <- abs(commitment_gap) <= tolerance && budget_paid >= -tolerance && budget_dist >= -tolerance
  interval_checks[[length(interval_checks) + 1L]] <- data.table(
    asof = t$asof, departing = nrow(hit), named = nrow(named), commitment_gap, budget_paid, budget_dist, reconciles)
  if (reconciles) {
    exits[key %in% unknown$key, `:=`(upper_paid = max(0, budget_paid), upper_dist = max(0, budget_dist),
                                     status = "bounded by inactive pool")]
    if (nrow(unknown) == 1L) {
      exits[key == unknown$key, `:=`(close_paid = paid_in + max(0, budget_paid),
                                    close_dist = distributed + max(0, budget_dist), status = "single reconciled exit")]
    }
  }
}
write(rbindlist(interval_checks), "sers_exit_interval_checks.csv")
exits[exit_date > as.Date("2013-09-30") & is.na(close_paid), status := "no inactive total after 2013"]
fwrite(exits, file.path(root, "sers_exit_audit.csv"))
exits <- merge(exits, funds[source == "sers" & reason == "usable", .(key, vintage)], by = "key")
write(exits[, .(funds = .N, last_paid_in = sum(paid_in)), by = .(vintage, status)][order(vintage, status)],
      "sers_exits.csv")
write(exits[status == "bounded by inactive pool", .(funds = .N, upper_paid = max(upper_paid), upper_dist = max(upper_dist)),
            by = .(vintage, exit_date)][order(vintage, exit_date)], "sers_exit_bounds.csv")

# Interpolate only cumulative changes. Retain refunds and negative distributions
# with the sign convention used by the WSIB adapter.
usable <- funds[reason == "usable" & vintage %between% c(1984L, 2008L) & (vintage >= 1997L | source == "mn")]
observed <- merge(snapshots[complete == TRUE], usable[, .(source, key, inception, size, vintage)], by = c("source", "key"))
observed <- observed[asof >= inception]
# Combine distinct Minnesota Basic and Post balances. The combined schedules
# supersede those accounts in later reports.
observed <- unique(observed, by = c("source", "key", "asof", "portfolio"))
observed <- observed[, .(paid_in = sum(paid_in), distributed = sum(distributed),
                         nav = sum(nav), report = report[1], page = page[1],
                         irr = if (.N == 1L) irr[1] else NA_real_),
                     by = .(source, key, inception, size, vintage, asof)]
setorder(observed, source, key, asof)
closing <- exits[!is.na(close_paid) & !is.na(close_dist) & exit_date <= cutoff]
closing <- merge(closing[, .(source, key, asof = exit_date, paid_in = close_paid, distributed = close_dist,
                              nav = 0, report, page, irr = NA_real_)],
                 usable[, .(source, key, inception, size, vintage)], by = c("source", "key"))
closing <- closing[!observed, on = .(source, key, asof)]
series <- rbindlist(list(observed, closing), use.names = TRUE)
setorder(series, source, key, asof)
series[, `:=`(d_paid = paid_in - shift(paid_in, fill = 0), d_dist = distributed - shift(distributed, fill = 0),
              prev = shift(asof)), by = .(source, key)]
all_changes <- copy(snapshots[complete == TRUE])
all_changes[, `:=`(d_paid = paid_in - shift(paid_in), d_dist = distributed - shift(distributed)),
            by = .(source, key, portfolio)]
negative <- all_changes[d_paid < -1 | d_dist < -1]
fwrite(negative, file.path(root, "flow_decreases.csv"))
write(negative[, .(paid_in_decreases = sum(d_paid < -1, na.rm = TRUE), distribution_decreases = sum(d_dist < -1, na.rm = TRUE)),
               by = .(source, report)][order(source, report)], "flow_decreases.csv")

quarters <- seq(as.Date("1984-01-01"), cutoff + 1, by = "quarter") - 1
make_flows <- function(timing) {
  series[, {
    low <- max(prev, inception - 1, na.rm = TRUE)
    q <- if (timing == "late") asof else quarters[quarters > low & quarters <= asof]
    if (!length(q)) q <- asof
    .(Date = q, CON = (-pmax(d_paid, 0) + pmin(d_dist, 0)) / length(q),
      DIS = (pmax(d_dist, 0) - pmin(d_paid, 0)) / length(q))
  }, by = .(source, key, vintage, size, asof)]
}

xirr <- function(cf, dates) {
  if (all(cf >= 0) || all(cf <= 0)) return(NA_real_)
  age <- as.numeric(dates - min(dates)) / 365.25
  tryCatch(100 * uniroot(function(log_r) sum(cf * exp(-log_r * age)), c(-4, 4), tol = 1e-10)$root,
           error = function(e) NA_real_) -> log_percent
  100 * expm1(log_percent / 100)
}
for (timing in c("even", "late")) {
  flows <- make_flows(timing)
  check <- observed[source == "mn" & !is.na(irr), .SD[.N], by = key]
  irrs <- merge(flows[source == "mn"], check[, .(key, last = asof, nav, printed = irr)], by = "key")
  irrs <- irrs[Date <= last][order(Date), .(rebuilt = xirr(CON + DIS + ifelse(Date == last, nav, 0), Date),
                                            printed = printed[1]), by = key]
  fwrite(irrs, file.path(root, paste0("irr_", timing, ".csv")))
  gap <- abs(irrs$rebuilt - irrs$printed)
  gap <- gap[is.finite(gap)]
  write(data.table(timing = timing, funds = length(gap),
                   median_gap_pp = if (length(gap)) median(gap) else NA_real_,
                   max_gap_pp = if (length(gap)) max(gap) else NA_real_), paste0("irr_", timing, ".csv"))
  fwrite(flows, file.path(root, paste0("flows_", timing, ".csv")))
}

if (sum(main$meets_threshold) < 7L) {
  cat("Gate 1 failed. Final values and beta estimates were skipped.\n")
  quit(save = "no", status = 0L)
}

# SERS funds end on the common cutoff. Minnesota funds end with their last reported NAV, on that report's date.
final <- series[, .SD[.N], by = .(source, key)]
final[, found_nav := source == "mn" & (asof == cutoff | nav == 0)]
final[, value_mn := fifelse(source == "mn", nav, 0)]
final[, end := fifelse(source == "mn", asof, cutoff)]
write(final[source == "mn", .(funds = .N, final_paid_in = sum(paid_in), last_reported_nav = sum(nav)),
            by = .(vintage, has_2017_or_zero_nav = found_nav)], "mn_terminal_coverage.csv")

ratio <- 967300000 / read("sers_totals.csv")[asof == cutoff & portfolio == "active", paid_in][1]
nav_refs <- list(snapshots[source == "mn" & paid_in > 0 & !is.na(nav), .(key, asof, nav, paid_in, origin = "MN")])
wsib <- file.path(dirname(root), "wsib_pe/wsib_snapshots.csv")
if (file.exists(wsib)) {
  nav_refs <- c(nav_refs, list(fread(wsib, colClasses = list(character = c("nav", "paid_in")))[as.numeric(paid_in) > 0 & !is.na(nav),
                              .(key = fund_key(name), asof = as.Date(asof), nav = as.numeric(nav), paid_in = as.numeric(paid_in), origin = "WSIB")]))
}
uc <- file.path(root, "uc_nav.csv")
if (file.exists(uc)) {
  nav_refs <- c(nav_refs, list(read("uc_nav.csv")[paid_in > 0 & !is.na(nav),
                              .(key = fund_key(name), asof = as.Date(asof), nav, paid_in, origin = "UC")]))
}
refs <- rbindlist(nav_refs)[is.finite(nav / paid_in) & nav >= 0]
refs[, distance := abs(as.integer(asof - cutoff))]
setorder(refs, distance, origin)
references <- refs[, .(borrowed = nav[1] / paid_in[1], origin = origin[1], ref_date = asof[1]), by = key]
final[references, on = "key", `:=`(borrowed = i.borrowed, origin = i.origin, ref_date = i.ref_date)]
active <- final[source == "sers" & asof == cutoff]
matched <- active[is.finite(borrowed)]
for (v in unique(active$vintage)) {
  nearby <- matched[abs(vintage - v) <= 3L, borrowed]
  if (!length(nearby)) nearby <- matched$borrowed
  active[vintage == v & is.na(borrowed), `:=`(borrowed = median(nearby), origin = "age-matched median")]
}
active[, `:=`(Zero = 0, Pro_rata = ratio * paid_in, Borrowed = borrowed * paid_in, High = 2 * ratio * paid_in)]
write(active[, .(funds = .N, pro_rata = sum(Pro_rata), borrowed = sum(Borrowed)), by = origin], "borrowed_nav.csv")
final[, `:=`(Zero = value_mn, Pro_rata = value_mn, Borrowed = value_mn, High = value_mn)]
final[active, on = .(source, key), `:=`(Zero = i.Zero, Pro_rata = i.Pro_rata, Borrowed = i.Borrowed, High = i.High,
                                              active_paid_in = i.paid_in)]
fwrite(final[, .(source, key, vintage, end, active_paid_in, Zero, Pro_rata, Borrowed, High)], file.path(root, "terminal_values.csv"))
