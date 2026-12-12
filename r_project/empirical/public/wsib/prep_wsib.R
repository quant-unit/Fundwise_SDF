###############################################################################
# empirical/public/wsib/prep_wsib.R
# =====================
# Public private equity benchmark: fund cash flows of the Washington State
# Investment Board (WSIB), rebuilt from its quarterly portfolio reports.
#
#   python3 empirical/public/wsib/fetch_wsib.py    # report PDFs
#   python3 empirical/public/wsib/parse_wsib.py    # wsib_snapshots.csv (2002-12 to 2026-06)
#   (cd .. && python3 -m fund_library all)         # reports 1995-12 to 2002-06, from a records request
#   Rscript empirical/public/wsib/prep_wsib.R      # this file
#
# Flows are changes in cumulative paid-in and distributed capital between two
# reports, in USD, dated at quarter-ends as in prep_preqin.R. Gaps in the
# archive (1996-06, 2000-09, 2002-09, 2016-06 to 2017-09 and 2017-09 to 2019-06)
# are filled by spreading the change evenly over the missing quarters ("even"),
# or by booking it in the last quarter ("late").
#
# Vintage = year of WSIB's first investment in the fund. Size = commitment in
# the first report with paid-in capital (USD mn); flows are per unit of Size.
# All filters use the fund's name and strategy only, never its performance.
###############################################################################

if (sys.nframe() == 0L) rm(list = ls())
suppressPackageStartupMessages({
  library(data.table)
  source("helper/public_cf_engine.R")
})

DIR <- "empirical/data_in/public_datasets/wsib_pe"
OUT <- file.path(DIR, "prepared")
dir.create(OUT, showWarnings = FALSE)
EARLY <- "../fund_library/data/tables/observations.csv"
FIRST_VINTAGE <- 1995L   # first report: 1995-12-31
LAST_VINTAGE  <- 2021L

parse_start <- function(x) {   # 8/27/2012 or 08/27/12
  p <- tstrsplit(x, "/", fixed = TRUE)
  y <- as.integer(p[[3]]) %% 100L
  as.Date(sprintf("%04d-%02d-%02d", y + ifelse(y >= 60L, 1900L, 2000L), as.integer(p[[1]]), as.integer(p[[2]])))
}

snap <- fread(file.path(DIR, "wsib_snapshots.csv"))
snap[, asof := as.Date(asof)]
if (!file.exists(EARLY)) stop("Reports before December 2002 missing: run python3 -m fund_library all")
early <- fread(EARLY, na.strings = "", colClasses = list(character = c("start", "flags", "irr")))[source_id == "wsib"]
early[, asof := as.Date(as_of)]
early <- early[asof >= "1995-12-31" & asof < "2002-12-31" & asof != "2002-09-30"]   # 2002-09: other valuation basis
early[is.na(nav), nav := 0]
snap <- rbind(snap, early[, .(asof, id = position_key, name, commitment, paid_in, nav, distributed)], fill = TRUE)

# GTCR VII and VII-A are printed as one stake from 2006-12 to 2010-06: one fund in all reports
gtcr <- c("W0067", "W0068", "W0252", "W0253")
both <- snap[id %in% gtcr, lapply(.SD, sum), by = asof, .SDcols = c("commitment", "paid_in", "nav", "distributed")]
both <- merge(both, snap[id %in% c("W0067", "W0252"), .(asof, strategy, name, start, irr = NA)], by = "asof")
snap <- rbind(snap[!id %in% gtcr], both[, id := "W0067"], fill = TRUE)
setorder(snap, id, asof)
stopifnot(!anyDuplicated(snap[, .(id, asof)]), !anyNA(snap[, .(commitment, paid_in, nav, distributed)]))

# One row per fund, described by its latest report
funds <- snap[, .SD[.N], by = id, .SDcols = c("name", "strategy", "start")]
funds <- funds[grepl("^[0-9]+/[0-9]+/[0-9]+$", start)]   # no day: never called, or last seen before 2006
funds[, start := parse_start(start)]
funds[, Vintage := year(start)]
funds[, group := fcase(grepl("^Corporate Finance", strategy), "BO", strategy == "Growth Equity", "GR",
                       strategy == "Venture Capital", "VC", default = "other")]
# Not a primary commitment to a fund: secondary purchases, co-investment, side and continuation vehicles,
# the second commitment to KKR North America XI, and two accounts with many funds (Pathway, Invesco)
funds[, side := strategy == "Co-Investment" | grepl("Secondary|Second Commitment|Co-?[Ii]nvest|Side Fund| - Note|SPV|CV1|Pathway|Invesco Portfolio", name)]
# U.S. buyout: drop funds under WSIB's "International" label (2002-2010) and later funds of such managers
intl <- unique(snap[strategy %in% c("Int'l", "International"), id])
funds[, us := !(id %in% intl | grepl(paste0("Europe|Asia|Latin America|China|Nordic|Charterhouse|Cinven|Permira|Apax|Triton|Advent|",
                                            "Bridgepoint|Actis|PAG |PAI |BGH"), name))]
size <- snap[paid_in > 0, .(Size = commitment[1] / 1e6), by = id]
funds <- merge(funds, size, by = "id")
funnel <- funds[Vintage %between% c(FIRST_VINTAGE, LAST_VINTAGE),
                .(all = .N, side = sum(side), other = sum(!side & group == "other"),
                  BO = sum(!side & group == "BO"), US = sum(!side & group == "BO" & us), GR = sum(!side & group == "GR"), VC = sum(!side & group == "VC")),
                keyby = Vintage]
funds <- funds[Vintage %between% c(FIRST_VINTAGE, LAST_VINTAGE) & !side & group != "other"]

# Changes between reports. Reductions in paid-in capital are refunds (DIS), reductions in distributions are CON.
x <- snap[id %in% funds$id]
x[, `:=`(prev = shift(asof), d_in = paid_in - shift(paid_in, fill = 0), d_out = distributed - shift(distributed, fill = 0)), by = id]
x[, `:=`(CON = -pmax(d_in, 0) + pmin(d_out, 0), DIS = pmax(d_out, 0) - pmin(d_in, 0))]
x <- merge(x, funds[, .(id, start0 = start)], by = "id")

quarter_ends <- function(from, to) {   # quarter-ends after `from`, up to `to`
  q <- seq(as.Date(sprintf("%d-04-01", FIRST_VINTAGE)), as.Date("2030-01-01"), by = "quarter") - 1
  q[q > from & q <= to]
}
make_flows <- function(gap = c("even", "late")) {
  gap <- match.arg(gap)
  x[, {
    from <- max(prev, start0 - 1, na.rm = TRUE)   # no flow before the fund's first day
    q <- if (gap == "even" && from < asof) quarter_ends(from, asof) else asof
    .(Date = q, CON = CON / length(q), DIS = DIS / length(q), NAV = nav)
  }, by = .(id, asof)][, asof := NULL][]
}

make_panel <- function(flows, nav_share) {
  p <- merge(flows, funds[, .(id, Vintage, group, us, Size)], by = "id")
  p[, `:=`(CON = CON / (Size * 1e6), DIS = DIS / (Size * 1e6), NAV = NAV / (Size * 1e6))]
  p[, last := Date == max(Date), by = id]
  p[last == TRUE, DIS := DIS + nav_share * NAV]   # final NAV booked as a distribution
  p[, first := min(Date[CON != 0 | DIS != 0]), by = id]
  p <- p[Date >= first]
  one <- function(tp, keep) p[keep, .(Fund.ID = paste(tp, id, sep = "_"), Date, CF = CON + DIS, NAV, CON, DIS,
                                                 Vintage, type = tp, Size)]
  as.data.frame(rbind(one("BO", p$group == "BO"), one("US", p$group == "BO" & p$us), one("PE", TRUE | p$us)))
}

if (sys.nframe() == 0L) {
  factors <- load_benchmark_factors("empirical/data_prepared_2026/ff5_factors.csv")
  for (gap in c("even", "late")) {
    flows <- make_flows(gap)
    chk <- merge(flows[, .(net = sum(CON + DIS)), by = id], snap[, .(net1 = distributed[.N] - paid_in[.N]), by = id], by = "id")
    stopifnot(max(abs(chk$net - chk$net1)) < 1)
    shares <- if (gap == "even") c(NAV100 = 1, NC50 = 0.5, NC0 = 0) else c(LATE = 1)
    for (tag in names(shares)) {
      ew <- make_panel(flows, shares[[tag]])
      summ <- validate_cf_panel(ew, factors, label = tag)
      quad <- build_cf_panel_quad(ew)
      names(quad) <- c("EW", "FW", "EW_VYP", "FW_VYP")
      for (k in names(quad)) fwrite(quad[[k]], file.path(OUT, sprintf("wsib_%s_%s.csv", k, tag)))
    }
  }
  # Check: IRRs of the rebuilt flows against the IRRs printed in the latest report (GTCR VII and VII-A: printed separately)
  ew <- as.data.table(make_panel(make_flows("even"), 1))[type == "PE"]
  irr <- ew[, .(irr = 100 * (uniroot(function(r) sum(CF * (1 + r)^(-as.numeric(Date - Date[1]) / 365.25)), c(-0.6, 3), tol = 1e-9)$root)),
            by = .(id = sub("^PE_", "", Fund.ID), Vintage)]
  irr <- merge(irr, snap[asof == max(asof) & id != "W0067", .(id, printed = as.numeric(irr))], by = "id")
  irr[, gap := abs(irr - printed)]
  cat(sprintf("IRR check, %d of %d funds: median gap %.2f points, largest %.2f, correlation %.4f\n",
              sum(is.finite(irr$gap)), nrow(funds), median(irr$gap, na.rm = TRUE), max(irr$gap, na.rm = TRUE), cor(irr$irr, irr$printed, use = "complete")))
  fwrite(funnel, file.path(OUT, "wsib_funnel.csv"))
  fwrite(funds, file.path(OUT, "wsib_funds.csv"))
  print(funnel); print(summ)
}
