###############################################################################
# prep_cas_schedule_p.R
# =====================
# Convert CAS / NAIC Schedule P (1988-1997 and 1998-2007, 5 P&C lines) into
# unit-level and constant-composition vintage-year portfolio (VYP) cash-flow
# CSVs matching the exact schema of r_project/empirical/data_prepared_2026_c/:
#   Fund.ID, Date, CF, NAV, CON, DIS, Vintage, type, Size
#
# Limits of the source (see Additional Results, Section S.8):
#   - Survivors only: CAS keeps an insurer only if its later filings are complete, so
#     no size filter below can make the sample free of look-ahead.
#   - Medical malpractice is excluded: from accident year 2000 the raw file appears to
#     switch from claims-made to occurrence policies (84% of sizeable insurers' lag-1
#     reserves change more than fivefold and the payment pattern slows sharply).
#   - A booked reserve is an accounting estimate, not a transaction price.
#
# Two cash-flow specifications (Section S.8 uses RES only):
#   1. RES  (Reserve Run-Off, zero external parameters):
#      - Origin t0 = YYYY-12-31 (end of Accident Year y).
#      - Outlay CON = -1 per dollar of lag-1 booked unpaid loss reserve
#        R1 = IncurLoss(lag=1) - CumPaidLoss(lag=1) (strictly F_{t0}-measurable).
#      - Inflows DIS = realized incremental paid losses at mid-year
#        (YYYY + k - 1)-06-30 for development lags k = 2..10.
#      - Terminal valuation NAV = lag-10 unpaid reserve R10 / R1 booked at
#        (YYYY + 9)-12-31 (analogous to Preqin terminal NAV; also emits NC0
#        paid-only and NC50 50%-haircut variants).
#      - Ex-ante size filter: R1 >= 500 ($500k; units in NAIC Schedule P are $k).
#
#   2. PREM (Underwriting Premium-to-Claims, Myers-Cohn 1987):
#      - Origin t0 = (YYYY - 1)-12-31 (start of Accident Year y).
#      - Outlay CON = -1 per dollar of Net Earned Premium P (raw e = 0; net-of-
#        expense scaling CON = -(1 - e) can be applied cleanly at estimation time
#        without changing inflows).
#      - Inflows DIS = realized incremental paid losses at mid-year
#        (YYYY + k - 1)-06-30 for development lags k = 1..10.
#      - Terminal valuation NAV = R10 / P booked at (YYYY + 9)-12-31.
#      - Size filter: EarnedPremNet >= 1000 ($1M); earned premium is known only at
#        the end of the accident year, so this filter is not ex ante.
#      - Do not use WKCOMP AY 2001: net earned premium is more than 80% below its
#        2000/2002 average for 42 of the 70 insurers with premium above $1M.
#
# Sign convention:
#   Writing outlay as negative (-1) and claim payoffs as positive (+paid/base)
#   is the exact sign-flip of the insurer's liability stream (+premium, -claims).
#   Because PV_i(theta) is linear in CF, PV_i^2, U_{v,H}, \breve{U}_{v,H}, and
#   the trade-off curve beta(alpha) are strictly sign-invariant, while keeping
#   positive inflows makes empirical.div.sensitivity() (cf.val > 0) work verbatim.
#
# Usage (from r_project/):
#   Rscript empirical/public/insurance/prep_cas_schedule_p.R
###############################################################################

if (sys.nframe() == 0L) rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
})

source("helper/pool_vintage.R")

RAW_DIR <- "empirical/data_in/public_datasets/cas_schedule_p"
OUT_DIR <- "empirical/data_in/public_datasets/cas_schedule_p/prepared"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LINES <- c(
  PPAUTO   = "ppauto",
  COMAUTO  = "comauto",
  WKCOMP   = "wkcomp",
  OTHLIAB  = "othliab",
  PRODLIAB = "prodliab"
)

# Read and harmonize one line across 1988-1997 (suffixed cols) and 1998-2007 (unsuffixed cols)
read_cas_line <- function(line_slug) {
  read_block <- function(block) {
    p <- file.path(RAW_DIR, sprintf("%s_%s.csv", line_slug, block))
    dt <- fread(p, showProgress = FALSE)
    cn <- names(dt)
    pick <- function(pattern) {
      hit <- grep(pattern, cn, ignore.case = TRUE, value = TRUE)
      if (length(hit) < 1L) stop("Missing column matching ", pattern, " in ", p)
      hit[1L]
    }
    data.table(
      GRCODE      = as.character(dt[[pick("^GRCODE$")]]),
      GRNAME      = as.character(dt[[pick("^GRNAME$")]]),
      AccidentYear = as.integer(dt[[pick("^AccidentYear$")]]),
      DevYear      = as.integer(dt[[pick("^DevelopmentYear$")]]),
      DevLag       = as.integer(dt[[pick("^DevelopmentLag$")]]),
      IncurLoss    = as.numeric(dt[[pick("^Incur")]]),
      CumPaidLoss  = as.numeric(dt[[pick("CumPaidLoss")]]),
      BulkLoss     = as.numeric(dt[[pick("^BulkLoss")]]),
      EarnedPremDIR   = as.numeric(dt[[pick("EarnedPremDIR")]]),
      EarnedPremCeded = as.numeric(dt[[pick("EarnedPremCeded")]]),
      EarnedPremNet   = as.numeric(dt[[pick("EarnedPremNet")]]),
      Single       = as.integer(dt[[pick("^Single$")]]),
      Block        = block
    )
  }
  dt <- rbindlist(list(read_block("1988_1997"), read_block("1998_2007")), use.names = TRUE)
  # Ensure strict ordering and check full 10-lag completeness
  setorder(dt, GRCODE, AccidentYear, DevLag)
  dt
}

# Build unit-level cash flows for Spec 1 (RES: Reserve Run-Off) and Spec 2 (PREM: Underwriting)
build_spec_cfs <- function(dt, type_code, spec = c("RES", "PREM"),
                           min_base = NULL, nav_mult = 1.0) {
  spec <- match.arg(spec)
  if (is.null(min_base)) min_base <- if (spec == "RES") 500 else 1000

  # Keep only complete 10-lag triangles (all rows in CAS are complete, verify anyway)
  lag_n <- dt[, .N, by = .(GRCODE, AccidentYear)]
  complete_keys <- lag_n[N == 10L, .(GRCODE, AccidentYear)]
  dt <- dt[complete_keys, on = .(GRCODE, AccidentYear)]
  setorder(dt, GRCODE, AccidentYear, DevLag)

  # Extract inception base (strictly F_{t0}-measurable)
  lag1  <- dt[DevLag == 1L, .(GRCODE, AccidentYear, EP = EarnedPremNet,
                              Paid1 = CumPaidLoss, Incur1 = IncurLoss,
                              R1 = IncurLoss - CumPaidLoss)]
  lag10 <- dt[DevLag == 10L, .(GRCODE, AccidentYear, Paid10 = CumPaidLoss,
                               Incur10 = IncurLoss, R10 = IncurLoss - CumPaidLoss)]
  meta <- merge(lag1, lag10, by = c("GRCODE", "AccidentYear"))
  meta[, Base := if (spec == "RES") R1 else EP]

  # Ex-ante size filter
  keep <- meta[is.finite(Base) & Base >= min_base]
  if (nrow(keep) == 0L) stop("No units pass filter for ", type_code, " ", spec)

  # Incremental paid losses by lag
  dt_k <- dt[keep[, .(GRCODE, AccidentYear, Base, R10)], on = .(GRCODE, AccidentYear)]
  setorder(dt_k, GRCODE, AccidentYear, DevLag)
  dt_k[, IncPaid := CumPaidLoss - shift(CumPaidLoss, 1L, fill = 0), by = .(GRCODE, AccidentYear)]

  # Construct dated cash flows per unit of Base (EW)
  if (spec == "RES") {
    # Inception outlay at end of AccidentYear (YYYY-12-31)
    cf_init <- keep[, .(
      Fund.ID = paste0(type_code, "_", GRCODE, "_", AccidentYear),
      Date    = as.Date(sprintf("%d-12-31", AccidentYear)),
      CON     = -1.0,
      DIS     = 0.0,
      NAV     = 1.0,
      Vintage = AccidentYear,
      type    = type_code,
      Size    = Base / 1000.0
    )]
    # Realized payments for lags 2..10 at mid-year (YYYY + lag - 1)-06-30
    cf_pay <- dt_k[DevLag >= 2L, .(
      Fund.ID = paste0(type_code, "_", GRCODE, "_", AccidentYear),
      Date    = as.Date(sprintf("%d-06-30", AccidentYear + DevLag - 1L)),
      CON     = 0.0,
      DIS     = IncPaid / Base,
      NAV     = pmax(0, IncurLoss - CumPaidLoss) / Base,
      Vintage = AccidentYear,
      type    = type_code,
      Size    = Base / 1000.0
    )]
    # Terminal lag-10 unpaid reserve booked at (YYYY + 9)-12-31 (scaled by nav_mult)
    cf_term <- keep[, .(
      Fund.ID = paste0(type_code, "_", GRCODE, "_", AccidentYear),
      Date    = as.Date(sprintf("%d-12-31", AccidentYear + 9L)),
      CON     = 0.0,
      DIS     = nav_mult * (R10 / Base),
      NAV     = nav_mult * (R10 / Base),
      Vintage = AccidentYear,
      type    = type_code,
      Size    = Base / 1000.0
    )]
  } else {
    # PREM: Inception outlay at (YYYY - 1)-12-31; payments lags 1..10 at mid-year
    cf_init <- keep[, .(
      Fund.ID = paste0(type_code, "_", GRCODE, "_", AccidentYear),
      Date    = as.Date(sprintf("%d-12-31", AccidentYear - 1L)),
      CON     = -1.0,
      DIS     = 0.0,
      NAV     = 1.0,
      Vintage = AccidentYear,
      type    = type_code,
      Size    = Base / 1000.0
    )]
    cf_pay <- dt_k[, .(
      Fund.ID = paste0(type_code, "_", GRCODE, "_", AccidentYear),
      Date    = as.Date(sprintf("%d-06-30", AccidentYear + DevLag - 1L)),
      CON     = 0.0,
      DIS     = IncPaid / Base,
      NAV     = pmax(0, IncurLoss - CumPaidLoss) / Base,
      Vintage = AccidentYear,
      type    = type_code,
      Size    = Base / 1000.0
    )]
    cf_term <- keep[, .(
      Fund.ID = paste0(type_code, "_", GRCODE, "_", AccidentYear),
      Date    = as.Date(sprintf("%d-12-31", AccidentYear + 9L)),
      CON     = 0.0,
      DIS     = nav_mult * (R10 / Base),
      NAV     = nav_mult * (R10 / Base),
      Vintage = AccidentYear,
      type    = type_code,
      Size    = Base / 1000.0
    )]
  }

  ew <- rbindlist(list(cf_init, cf_pay, cf_term), use.names = TRUE)
  ew[, CF := CON + DIS]
  setorder(ew, Vintage, Fund.ID, Date)

  # Size-weighted (FW) unit table follows exact repo convention (objective.R / pool_vintage.R):
  # CF/CON/DIS/NAV multiplied by Size so u.pair(e, s = Size) & pool.vintage(..., TRUE) match verbatim
  fw <- copy(ew)
  fw[, `:=`(CF = CF * Size, CON = CON * Size, DIS = DIS * Size, NAV = NAV * Size)]

  # Constant-composition VYPs
  vyp_ew <- pool.all.vintages(as.data.frame(ew), fund.size.weighting = FALSE)
  vyp_fw <- pool.all.vintages(as.data.frame(fw), fund.size.weighting = TRUE)

  # Summary diagnostics
  tot_base <- sum(keep$Base)
  tot_paid <- sum(if (spec == "RES") (keep$Paid10 - keep$Paid1) else keep$Paid10)
  tot_r10  <- sum(keep$R10)
  nav_share <- tot_r10 / (tot_paid + tot_r10)
  n_by_v <- keep[, .N, by = AccidentYear]

  list(
    ew = as.data.frame(ew),
    fw = as.data.frame(fw),
    vyp_ew = vyp_ew,
    vyp_fw = vyp_fw,
    summary = data.frame(
      type = type_code, spec = spec, nav_mult = nav_mult,
      n_raw = nrow(meta), n_kept = nrow(keep),
      V = nrow(n_by_v), n_min = min(n_by_v$N), n_med = as.integer(median(n_by_v$N)), n_max = max(n_by_v$N),
      tot_base_M = tot_base / 1e3,
      fw_undisc_ratio = (tot_paid + nav_mult * tot_r10) / tot_base,
      nav_share_pct = 100 * nav_share,
      stringsAsFactors = FALSE
    )
  )
}

cat("Preparing CAS / NAIC Schedule P cash-flow panels (1988-2007)...\n")
summaries <- list()

for (spec in c("RES", "PREM")) {
  nav_grid <- if (spec == "RES") c(1.0, 0.5, 0.0) else c(1.0, 0.0)
  for (nm in nav_grid) {
    tag <- if (nm == 1.0) "NAV100" else if (nm == 0.5) "NC50" else "NC0"
    ew_all <- list(); fw_all <- list(); vyp_ew_all <- list(); vyp_fw_all <- list()
    for (type_code in names(LINES)) {
      dt <- read_cas_line(LINES[[type_code]])
      res <- build_spec_cfs(dt, type_code, spec = spec, nav_mult = nm)
      ew_all[[type_code]]     <- res$ew
      fw_all[[type_code]]     <- res$fw
      vyp_ew_all[[type_code]] <- res$vyp_ew
      vyp_fw_all[[type_code]] <- res$vyp_fw
      summaries[[length(summaries) + 1L]] <- res$summary
    }
    fwrite(rbindlist(ew_all),     file.path(OUT_DIR, sprintf("cas_%s_EW_%s.csv", spec, tag)))
    fwrite(rbindlist(fw_all),     file.path(OUT_DIR, sprintf("cas_%s_FW_%s.csv", spec, tag)))
    fwrite(rbindlist(vyp_ew_all), file.path(OUT_DIR, sprintf("cas_%s_EW_VYP_%s.csv", spec, tag)))
    fwrite(rbindlist(vyp_fw_all), file.path(OUT_DIR, sprintf("cas_%s_FW_VYP_%s.csv", spec, tag)))
  }
}

sum_df <- do.call(rbind, summaries)
fwrite(sum_df, file.path(OUT_DIR, "cas_sample_summary.csv"))

cat("\n=== CAS / NAIC SCHEDULE P PREPARED SAMPLE SUMMARY (NAV100) ===\n")
print(sum_df[sum_df$nav_mult == 1.0, ], row.names = FALSE, digits = 3)
cat("\nSaved prepared CSVs to:", OUT_DIR, "\n")
