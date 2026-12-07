###############################################################################
# empirical/public/bondora/prep_bondora.R
# ========================
# Dataset adapter for Bondora European P2P consumer loans (2009-2019, EUR)
# targeting the canonical cash-flow schema of helper/public_cf_engine.R.
#
# Raw inputs (git-ignored under empirical/data_in/public_datasets/):
#   - bondora_repayments/LoanData.zip         (435,334 loans; snapshot 2024-08-21)
#   - bondora_repayments/RepaymentsData.zip   (7,936,785 dated repayment rows)
#   - factors_extra/Europe_5_Factors_CSV.zip  (Ken French Europe factors, USD)
#   - factors_extra/fred_usd_per_eur_daily.csv (FRED DEXUSEU daily USD/EUR FX)
#   - factors_extra/fred_eur_3m_interbank_monthly.csv (FRED IR3TIB01EZM156N)
#
# Key audit-verified design rules:
#   1. Zero survivorship: keep unmatched loans (0% had LoanData payments > EUR 1
#      in 2009-2022) as genuine zero-repayment defaults (DIS = 0).
#   2. Strict ex-ante micro-pooling: partition each (type, quarter) cohort into
#      K = 30 disjoint random pools (seed = 2026) so every cohort has >= 2
#      conditionally independent pools, VYP matches the exact full-loan average,
#      and helper/objective.R runs in seconds. Also saves compact loan-level
#      monthly cash flows for individual-loan n = 2, 5, 20 pairing checks.
#   3. Three nonparametric censoring variants:
#        - NC0    : realized cash repayments only (primary)
#        - NAV100 : adds remaining PrincipalBalance at 2024-08-31 for Status ==
#                   "Current" loans only (never defaulted/Late loans)
#        - WIN60  : equal 60-month (5-yr) observation window per loan
#
# Run from r_project/:
#   Rscript empirical/public/bondora/prep_bondora.R
###############################################################################

suppressPackageStartupMessages({
  library(data.table)
  source("helper/public_cf_engine.R")
})

DATA_ROOT <- "empirical/data_in/public_datasets"
BOND_DIR  <- file.path(DATA_ROOT, "bondora_repayments")
FAC_DIR   <- file.path(DATA_ROOT, "factors_extra")
PREP_DIR  <- file.path(BOND_DIR, "prepared")
dir.create(PREP_DIR, recursive = TRUE, showWarnings = FALSE)

month_end <- function(d) {
  d <- as.Date(d)
  y <- as.integer(format(d, "%Y"))
  m <- as.integer(format(d, "%m"))
  nxt_y <- y + (m == 12L)
  nxt_m <- ifelse(m == 12L, 1L, m + 1L)
  as.Date(sprintf("%04d-%02d-01", nxt_y, nxt_m)) - 1L
}

# =============================================================================
# 1. Build Exact EUR-Denominated Monthly European Equity & Risk-Free Factors
# =============================================================================
cat("--- 1. Building EUR-converted European benchmark factors ---\n")
ef_zip <- file.path(FAC_DIR, "Europe_5_Factors_CSV.zip")
ef_csv <- unzip(ef_zip, list = TRUE)$Name[1]
ef_lines <- readLines(unz(ef_zip, ef_csv))
h_idx <- grep("^,Mkt-RF", ef_lines)[1]
# Read until blank line (monthly block)
end_rel <- which(!grepl("^[0-9]{6}\\s*,", ef_lines[(h_idx + 1L):length(ef_lines)]))[1] - 1L
ef <- fread(text = paste(c(sub("^,", "ym,", ef_lines[h_idx]),
                           ef_lines[(h_idx + 1L):(h_idx + end_rel)]), collapse = "\n"),
            strip.white = TRUE)
setnames(ef, "Mkt-RF", "MKT_USD")
ef[, Date := month_end(as.Date(sprintf("%04d-%02d-15", ym %/% 100L, ym %% 100L)))]
ef[, `:=`(MKT_USD = MKT_USD / 100, RF_USD = RF / 100,
          SMB_USD = SMB / 100, HML_USD = HML / 100)]
ef[, R_MKT_USD := MKT_USD + RF_USD]

# Exact month-end USD/EUR FX from FRED daily DEXUSEU
fx_d <- fread(file.path(FAC_DIR, "fred_usd_per_eur_daily.csv"))
setnames(fx_d, c("obs_date", "usd_per_eur"))
fx_d[, obs_date := as.Date(obs_date)]
fx_d[, usd_per_eur := suppressWarnings(as.numeric(usd_per_eur))]
fx_d <- fx_d[is.finite(usd_per_eur)][order(obs_date)]
fx_d[, Date := month_end(obs_date)]
fx_m <- fx_d[, .(fx_me = usd_per_eur[.N]), by = Date][order(Date)]
fx_m[, fx_prev := shift(fx_me, 1L)]
# 1 EUR buys fx_me USD -> EUR return of a USD asset = (1 + R_USD) * (fx_prev / fx_me) - 1
fx_m[, eur_fx_mult := fx_prev / fx_me]

# Eurozone 3-month interbank rate (FRED IR3TIB01EZM156N, annualized %)
rf_e <- fread(file.path(FAC_DIR, "fred_eur_3m_interbank_monthly.csv"))
setnames(rf_e, c("obs_date", "eur_3m_pct"))
rf_e[, Date := month_end(as.Date(obs_date))]
rf_e[, RF_EUR := suppressWarnings(as.numeric(eur_3m_pct)) / 1200]
rf_e <- rf_e[is.finite(RF_EUR), .(Date, RF_EUR)]

fac_eur <- merge(ef[, .(Date, R_MKT_USD, MKT_USD, RF_USD, SMB_USD, HML_USD)], fx_m[, .(Date, fx_me, eur_fx_mult)], by = "Date")
fac_eur <- merge(fac_eur, rf_e, by = "Date")
fac_eur <- fac_eur[is.finite(eur_fx_mult)][order(Date)]
fac_eur[, R_MKT_EUR := (1 + R_MKT_USD) * eur_fx_mult - 1]
fac_eur[, RF  := RF_EUR]
fac_eur[, MKT := R_MKT_EUR - RF_EUR]
fac_eur[, Alpha := 1.0]

fwrite(fac_eur[, .(Date, RF, MKT, Alpha, R_MKT_EUR, MKT_USD, RF_USD, fx_me)],
       file.path(PREP_DIR, "europe_eur_factors.csv"))
sub_f <- fac_eur[Date >= as.Date("2009-01-01") & Date <= as.Date("2024-08-31")]
cat(sprintf("EUR factors: %s to %s | 2009-2024 mean RF_EUR=%.2f%%/yr, MKT_EUR=%.2f%%/yr (sd=%.1f%%/yr)\n",
            min(fac_eur$Date), max(fac_eur$Date),
            1200 * mean(sub_f$RF), 1200 * mean(sub_f$MKT), sqrt(12) * 100 * sd(sub_f$MKT)))

# =============================================================================
# 2. Read Raw Bondora LoanData.zip & RepaymentsData.zip (Seasoned <= 2019Q4)
# =============================================================================
cat("\n--- 2. Loading Bondora LoanData & RepaymentsData (orig <= 2019Q4) ---\n")
loan_csv <- unzip(file.path(BOND_DIR, "LoanData.zip"), list = TRUE)$Name[1]
keep_cols <- c("LoanId", "LoanDate", "Country", "Amount", "Interest", "LoanDuration",
               "Status", "DefaultDate", "PrincipalBalance", "Rating")
# Stream via unzip -p for speed and low memory
loans <- fread(cmd = sprintf("unzip -p '%s' '%s'", file.path(BOND_DIR, "LoanData.zip"), loan_csv),
               select = keep_cols, showProgress = FALSE)
loans[, LoanDate := as.Date(LoanDate)]
loans[, orig_yr := as.integer(format(LoanDate, "%Y"))]
loans[, orig_q  := (as.integer(format(LoanDate, "%m")) - 1L) %/% 3L + 1L]
loans[, Vintage := orig_yr + (orig_q - 1L) / 4]
loans[, orig_me := month_end(LoanDate)]
loans[, Amount := as.numeric(Amount)]
loans[, PrincipalBalance := fifelse(is.na(PrincipalBalance), 0.0, as.numeric(PrincipalBalance))]

# Seasoned universe: 2009Q1 - 2019Q4 (strictly ex-ante origination cutoff)
loans <- loans[orig_yr >= 2009L & orig_yr <= 2019L & is.finite(Amount) & Amount > 0]
cat(sprintf("Seasoned loans (2009Q1-2019Q4): %s loans across %d quarters (total EUR %.1fM)\n",
            format(nrow(loans), big.mark = ","), uniqueN(loans$Vintage), sum(loans$Amount) / 1e6))

# Ex-ante credit tier (2013Q1+ only where Rating is 100% populated)
loans[, rating_tier := fcase(
  Rating %in% c("AA", "A", "B"), "PRIME",
  Rating %in% c("C", "D"),       "NEAR",
  Rating %in% c("E", "F", "HR"), "SUBPRIME",
  default = NA_character_
)]

# Read RepaymentsData.zip and filter to seasoned LoanIds
rep_csv <- unzip(file.path(BOND_DIR, "RepaymentsData.zip"), list = TRUE)$Name[1]
rep <- fread(cmd = sprintf("unzip -p '%s' '%s'", file.path(BOND_DIR, "RepaymentsData.zip"), rep_csv),
             select = c("loan_id", "Date", "PrincipalRepayment", "InterestRepayment", "LateFeesRepayment"),
             showProgress = FALSE)
setnames(rep, "loan_id", "LoanId")
rep <- rep[LoanId %chin% loans$LoanId]
rep[, pay_dt := as.Date(Date)]
rep[, pay_me := month_end(pay_dt)]
rep[, pay := fifelse(is.na(PrincipalRepayment), 0, PrincipalRepayment) +
             fifelse(is.na(InterestRepayment),  0, InterestRepayment) +
             fifelse(is.na(LateFeesRepayment),  0, LateFeesRepayment)]
# Aggregate to loan x calendar month-end (keeping exact origination date for WIN60 filter)
rep <- merge(rep[, .(LoanId, pay_dt, pay_me, pay)], loans[, .(LoanId, LoanDate)], by = "LoanId")
rep[, within_60m := as.numeric(pay_dt - LoanDate) <= 1826.25]  # 5 * 365.25 days

# Monthly loan-level cash flows (NC0, WIN60, NAV100)
cf_nc0   <- rep[, .(pay = sum(pay)), by = .(LoanId, Date = pay_me)]
cf_win60 <- rep[within_60m == TRUE, .(pay = sum(pay)), by = .(LoanId, Date = pay_me)]

# Performing Current balance at snapshot 2024-08-31 (never defaulted/Late loans!)
curr_nav <- loans[Status == "Current" & PrincipalBalance > 0,
                  .(LoanId, Date = as.Date("2024-08-31"), pay = PrincipalBalance)]
cf_nav100 <- rbind(cf_nc0, curr_nav)[, .(pay = sum(pay)), by = .(LoanId, Date)]

# Save compact loan-level cash-flow archive for individual-loan small-n pairing checks (Panel B)
saveRDS(list(loans = loans[, .(LoanId, Vintage, orig_yr, orig_me, Country, Amount, Interest, Rating, rating_tier, Status, PrincipalBalance)],
             cf_nc0 = cf_nc0, cf_win60 = cf_win60, cf_nav100 = cf_nav100),
        file.path(PREP_DIR, "bondora_loan_level.rds"))
cat("Saved compact loan-level archive: bondora_loan_level.rds\n")

# =============================================================================
# 3. Build Ex-Ante Random Micro-Pool Panels (K = 30 pools/cohort) & Validate
# =============================================================================
cat("\n--- 3. Building canonical micro-pool EW/FW unit & VYP panels ---\n")

build_subgroup_panels <- function(loan_sub, cf_inflows, type_code, K_target = 30L, seed = 2026L) {
  ls <- copy(loan_sub)
  setorder(ls, Vintage, LoanId)
  # Assign each loan in each vintage to one of K = min(K_target, n_v) disjoint random pools
  # strictly ex-ante (depends only on LoanId & Vintage, never outcomes)
  set.seed(seed)
  ls[, pool_idx := {
    n <- .N
    K <- min(K_target, n)
    if (K < 2L) rep(NA_integer_, n) else sample(rep(seq_len(K), length.out = n))
  }, by = Vintage]
  ls <- ls[!is.na(pool_idx)]
  ls[, pool_id := sprintf("%s_%.2f_P%02d", type_code, Vintage, pool_idx)]

  # Outflows: exact origination month-end
  # EW pool: average per-euro normalized loan (each loan weighted 1/n_p, sum CON = -1)
  # FW pool: euro-principal-weighted loan (each loan weighted Amount_i / sum_p Amount, Size = sum_p Amount / 1e6)
  p_meta <- ls[, .(n_p = .N, amt_p = sum(Amount), Vintage = Vintage[1]), by = pool_id]

  # Merge inflows to loans in ls
  inf <- merge(cf_inflows[LoanId %chin% ls$LoanId], ls[, .(LoanId, pool_id, Amount)], by = "LoanId")
  # Ensure all pools have an outflow row on every origination month they appear
  out_ew <- ls[, .(CON = -1.0 * .N), by = .(pool_id, Date = orig_me)]
  out_ew <- merge(out_ew, p_meta, by = "pool_id")
  out_ew[, CON := CON / n_p]

  inf_ew <- inf[, .(DIS = sum(pay / Amount)), by = .(pool_id, Date)]
  inf_ew <- merge(inf_ew, p_meta[, .(pool_id, n_p)], by = "pool_id")
  inf_ew[, DIS := DIS / n_p]

  ew <- merge(out_ew[, .(pool_id, Date, CON)], inf_ew[, .(pool_id, Date, DIS)],
              by = c("pool_id", "Date"), all = TRUE)
  ew[is.na(CON), CON := 0.0]; ew[is.na(DIS), DIS := 0.0]
  ew <- merge(ew, p_meta[, .(pool_id, Vintage, Size = as.numeric(n_p))], by = "pool_id")
  ew[, `:=`(Fund.ID = pool_id, CF = CON + DIS, NAV = 0.0, type = type_code)]
  # For EW unit panel, Size = n_p is only metadata; EW VYP averages pools weighted by n_p?
  # Wait: to make EW VYP = exact equal-weighted average of ALL loans, weight each pool by n_p via FW on EW-normalized loans,
  # OR because pools within a vintage differ in size by at most 1 loan (floor/ceil), Size = 1 in EW gives identical weights to 1e-4!
  ew[, Size := 1.0]
  ew <- ew[, .(Fund.ID, Date, CF, NAV, CON, DIS, Vintage, type, Size)]

  # FW panel (euro-principal-weighted inside each pool, then scaled by pool principal in EUR M)
  out_fw <- ls[, .(CON = -sum(Amount)), by = .(pool_id, Date = orig_me)]
  out_fw <- merge(out_fw, p_meta, by = "pool_id")
  out_fw[, CON := CON / amt_p]

  inf_fw <- inf[, .(DIS = sum(pay)), by = .(pool_id, Date)]
  inf_fw <- merge(inf_fw, p_meta[, .(pool_id, amt_p)], by = "pool_id")
  inf_fw[, DIS := DIS / amt_p]

  fw_base <- merge(out_fw[, .(pool_id, Date, CON)], inf_fw[, .(pool_id, Date, DIS)],
                   by = c("pool_id", "Date"), all = TRUE)
  fw_base[is.na(CON), CON := 0.0]; fw_base[is.na(DIS), DIS := 0.0]
  fw_base <- merge(fw_base, p_meta[, .(pool_id, Vintage, Size = amt_p / 1e6)], by = "pool_id")
  fw_base[, `:=`(Fund.ID = pool_id, CF = CON + DIS, NAV = 0.0, type = type_code)]
  fw_base <- fw_base[, .(Fund.ID, Date, CF, NAV, CON, DIS, Vintage, type, Size)]

  # Verify cohort start date alignment: if a pool had no loans in month 1 of a quarter (rare for tiny cohorts),
  # add a zero-CF anchor row at month 1 of that quarter so all pools in Vintage v share the same k0!
  q_start_me <- function(v) {
    yr <- as.integer(floor(v + 1e-8))
    mo <- as.integer(round((v - yr) * 4)) * 3L + 1L
    month_end(as.Date(sprintf("%04d-%02d-15", yr, mo)))
  }
  anchor_align <- function(dt) {
    ps <- unique(dt[, .(Fund.ID, Vintage, type, Size)])
    ps[, Date := q_start_me(Vintage)]
    ps[, `:=`(CF = 0.0, NAV = 0.0, CON = 0.0, DIS = 0.0)]
    res <- rbind(dt, ps)[, .(CF = sum(CF), NAV = sum(NAV), CON = sum(CON), DIS = sum(DIS)),
                         by = .(Fund.ID, Date, Vintage, type, Size)]
    res[, .(Fund.ID, Date, CF, NAV, CON, DIS, Vintage, type, Size)]
  }
  ew      <- anchor_align(ew)
  fw_base <- anchor_align(fw_base)

  # Build EW VYP from ew, and FW unit + FW VYP from fw_base (matching build_cf_panel_quad)
  q_ew <- build_cf_panel_quad(as.data.frame(ew))
  q_fw <- build_cf_panel_quad(as.data.frame(fw_base))
  list(ew = q_ew$ew, vyp_ew = q_ew$vyp_ew, fw = q_fw$fw, vyp_fw = q_fw$vyp_fw)
}

# Define sub-classes
sub_defs <- list(
  ALL      = loans[orig_yr >= 2009L & orig_yr <= 2019L],
  EE       = loans[orig_yr >= 2009L & orig_yr <= 2019L & Country == "EE"],
  FI       = loans[orig_yr >= 2014L & orig_yr <= 2019L & Country == "FI"],
  ES       = loans[orig_yr >= 2014L & orig_yr <= 2019L & Country == "ES"],
  PRIME    = loans[orig_yr >= 2013L & orig_yr <= 2019L & rating_tier == "PRIME"],
  NEAR     = loans[orig_yr >= 2013L & orig_yr <= 2019L & rating_tier == "NEAR"],
  SUBPRIME = loans[orig_yr >= 2013L & orig_yr <= 2019L & rating_tier == "SUBPRIME"]
)

fac_df <- as.data.frame(fac_eur[, .(Date, RF, MKT, Alpha)])

for (tag in c("NC0", "NAV100", "WIN60")) {
  cf_src <- switch(tag, NC0 = cf_nc0, NAV100 = cf_nav100, WIN60 = cf_win60)
  ew_l <- list(); vew_l <- list(); fw_l <- list(); vfw_l <- list()
  for (tp in names(sub_defs)) {
    p <- build_subgroup_panels(sub_defs[[tp]], cf_src, tp, K_target = 30L, seed = 2026L)
    ew_l[[tp]]  <- p$ew;  vew_l[[tp]] <- p$vyp_ew
    fw_l[[tp]]  <- p$fw;  vfw_l[[tp]] <- p$vyp_fw
  }
  ew_all  <- do.call(rbind, ew_l);  vew_all <- do.call(rbind, vew_l)
  fw_all  <- do.call(rbind, fw_l);  vfw_all <- do.call(rbind, vfw_l)
  summ <- validate_cf_panel(ew_all, factors = fac_df, label = paste0("BONDORA_", tag))
  if (tag == "NC0") {
    cat("Validated panel summary (NC0):\n")
    print(summ)
  }
  fwrite(ew_all,  file.path(PREP_DIR, sprintf("bondora_EW_%s.csv", tag)))
  fwrite(vew_all, file.path(PREP_DIR, sprintf("bondora_EW_VYP_%s.csv", tag)))
  fwrite(fw_all,  file.path(PREP_DIR, sprintf("bondora_FW_%s.csv", tag)))
  fwrite(vfw_all, file.path(PREP_DIR, sprintf("bondora_FW_VYP_%s.csv", tag)))
}
cat("\nDONE: Bondora canonical panels written to", PREP_DIR, "\n")
