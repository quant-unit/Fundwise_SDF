# Bondora European P2P Consumer Loans: Exploratory Application & Lessons Learned

## 1. Decision & Executive Summary

We applied the dataset-agnostic cash-flow pricing pipeline (`helper/public_cf_engine.R`) to **Bondora** European peer-to-peer (P2P) consumer loans (`2009Q1–2019Q4`, EUR) as a second public stress test alongside CAS / NAIC Schedule P (`additional_results.tex`, Section S.8).

**Decision:** Keep the scripts (`empirical/public/bondora/prep_bondora.R`, `empirical/public/bondora/run_bondora_benchmark.R`) and aggregated output CSVs (`results/figures_public_bondora/*.csv`) in the repository for engineering provenance and methodological reference, and **do not** add Bondora to `additional_results.tex`.

**What the exercise cleanly established:**
1. **Pipeline reuse & bug catch:** Onboarding a quarterly-cohort (`vintage_step = 0.25`), 130,132-loan exact-transaction dataset exposed and fixed a Bartlett lattice-scaling bug in `helper/public_cf_engine.R` (lines 527–534) and validated a strictly ex-ante micro-pooling workaround (`K = 30` disjoint pools/quarter) for large-$N$ panels.
2. **Small-$n$ pairing confirmation on actual transaction cash flows:** On raw individual loans (`n = 2, 5, 20` loans/quarter), cohort-portfolio `L2` exhibits large upward finite-pool bias (`+0.21` to `+0.89` at `n = 2` when $\alpha = 0$; `+0.19` to `+0.67` when $\alpha = \hat\alpha_{2\text{D}}$), while cross-loan pairing $U_{v,0}$ remains nearly unbiased (`-0.05` to `+0.03`) across both $\alpha = 0$ and $\alpha \neq 0$.

**Why Bondora is not a suitable empirical benchmark for estimating $\beta$ in the paper:**
1. **Severe $\alpha$–$\beta$ confounding at $\alpha = 0$:** Because loan duration is short (`1.5–2.2 yr`) and `2009–2024` European equity returns were persistently positive (`9.80%/yr`), cross-cohort market-return dispersion is low (`CV = 0.31–0.50`). Forcing $\alpha = 0$ pushes large cross-country and cross-grade return wedges directly into $\hat\beta$ (e.g., Estonia `+1.11` vs. Spain `-1.58`; Prime `+1.13` vs. Subprime `+0.22`).
2. **Short calendar span + strong secular underwriting trend confound 2D $(\alpha, \beta)$ and horizon sweeps:** Allowing $\alpha \neq 0$ removes the $\alpha$-absorption artifact, but `V = 20–40` quarterly cohorts span only **5–10 calendar years** of overlapping loans. Exact Bartlett fixed-$b$ 95% CIs on $\hat\beta_{2\text{D}}$ span `±0.8` to `±1.9`. Worse, realized cohort returns decline almost monotonically over time (`cor(r, t) = -0.70` to `-0.96`), coinciding with declining experienced European market returns over `2013–2018` (`cor(F, t) = -0.37` to `-0.44`). Dropping `2013` eliminates `cor(F, t)` and collapses `cor(r, F)` to `+0.05` in Estonia and `+0.25` in Finland. The same secular trend causes forward compounding ($H > 0$) to reweight early vs. late cohorts, making horizon drift non-stationary and uninterpretable as shared-shock removal.

---

## 2. Raw Data Audit & Verified Accounting Identities

Raw inputs live in the git-ignored folder `r_project/empirical/data_in/public_datasets/bondora_repayments/` (`LoanData.zip` and `RepaymentsData.zip`; snapshot `ReportAsOfEOD = 2024-08-21`) and `factors_extra/`. All audit numbers below were computed directly from the raw archives.

### 2.1 Coverage, Reconciliation & Zero Survivorship
- **Full archive:** `435,334` unique loans (`LoanDate` `2009-02-28` to `2024-08-21`, zero missing `LoanDate`, zero `Amount <= 0`) and `7,936,785` dated repayment rows across `433,383` loans (`2009-04-10` to `2024-08-20`, zero missing dates, `0 / 435,334 = 0.000%` pre-origination payment dates).
- **Seasoned panel (`2009Q1–2019Q4`):** `130,132` loans (`€329.8M` principal) across `44` quarterly cohorts. The primary `2009Q1–2018Q4` window contains `74,293` loans (`€172.5M`) across `40` quarters (`min n_v = 38` in `2009Q1`; `N_eff = 26` in `2009Q1` and `> 1,000` from `2014Q3` onward; single-loan share `<= 0.2%` from `2014` onward).
- **Cash-flow reconciliation:** On matched loans, `sum(PrincipalRepayment + InterestRepayment + LateFeesRepayment)` in `RepaymentsData.zip` matches `PrincipalPaymentsMade + InterestAndPenaltyPaymentsMade` in `LoanData.zip` to within `€0.10` on **`99.09%`** of loans (`p1–p99` difference = `€0.00`), and the annual aggregate ratio equals **`1.000`** in every origination year `2009–2022`. Negative `InterestRepayment` rows (`33,787` rows) sum to `-€57,861` (`-0.0246%` of total interest).
- **Unmatched loans & write-offs (zero survivorship):** `14,501 / 435,334` (`3.33%`) loans in `LoanData` have no row in `RepaymentsData`. Across `2009–2022`, **`0 / 4,462`** unmatched loans had `LoanData` cumulative payments `> €1` (`1` in `2023` and `128` in `2024` due to the 1-day snapshot gap `2024-08-20` vs. `2024-08-21`). The `2017` unmatched spike (`1,131` loans, `6.31%`) consists of `1,075` `Late` loans (`896 ES`, `105 FI`, `74 EE`) plus `56` `Repaid` loans with `€0` paid. Across `2009–2019`, all `220` zero-payment loans marked `Status == "Repaid"` are **`98.6%` full principal write-offs** (`median Amount = €2,125`, `median PrincipalWriteOffs = €2,125`) closed as `"Repaid"` once remaining balance hit zero. Keeping all unmatched loans with `DIS = 0` preserves strict zero survivorship.

### 2.2 Debt-Servicing Costs (Verified vs. Unverified)
- Across `2009–2018`, `PrincipalDebtServicingCost + InterestAndPenaltyDebtServicingCost` appears on `40%–45%` of `2014–2019` loans and sums to **`8.92%`** of originated principal (`€15.4M` on `€172.5M`).
- **Verified (principal side):** On all `2009–2019` loans with `PrincipalDebtServicingCost > €10` (`N = 3,916`), the exact accounting identity
  `Amount = PrincipalPaymentsMade + PrincipalBalance + PrincipalWriteOffs + PrincipalDebtServicingCost`
  holds to within `€1` on **`99.92%`** of loans (`median error = €0.00`, **`99.97%`** on `Status == "Repaid"`, `N = 3,777`), whereas omitting `PrincipalDebtServicingCost` fails on `99.95%`. Thus `RepaymentsData` principal inflows are **verified net of principal debt-servicing costs**.
- **Unverified caveat (interest side):** `LoanData.zip` does not provide a closed-form total accrued-interest identity, so whether `InterestRepayment` is strictly net of `InterestAndPenaltyDebtServicingCost` could not be proved algebraically from the export alone.

### 2.3 Censoring, `PrincipalBalance` Trap, Collection Tail & Composition Shifts
- **Performing vs. defaulted `PrincipalBalance`:** Bondora does **not** write off defaulted principal on `Status == "Late"` loans (`20%–35%` of originated principal remains in `Late` `PrincipalBalance` 5–9 years post-origination). By contrast, performing `Status == "Current"` remaining principal (`pb_curr_pct`) is only **`0.00%–0.78%`** for `2009–2016`, **`1.74%`** for `2017`, **`3.22%`** for `2018`, **`3.88%`** for `2019`, jumping to `8.62%` (`2020`) and `16.5%–24.9%` (`2021–2022`). Therefore `NAV100` must book `PrincipalBalance` for `Status == "Current"` loans **only** (never `Late`).
- **Long collection tail:** Cash-flow-weighted mean payoff age is `1.37–1.47 yr` (`2009–2012`), `2.11–2.17 yr` (`2013–2015`), `1.75–1.87 yr` (`2016–2018`), and `1.54 yr` (`2019`). For `2013–2015` cohorts, `90.4%–91.6%` of 10-year cash arrives within 5 years, with **`8%–9%`** arriving in years 6–10 from protracted debt collection. The `WIN60` variant (truncating every loan at 60 months post-origination) removes differential right-censoring across cohorts.
- **Structural platform shifts:**
  - `2009–2012`: small Estonia-only startup era (`451–1,157` loans/yr, `€0.13M–€0.70M`/yr, median contract term `7–24` mo, realized cash TVPI `1.20–1.31`, `Rating` populated on `0%–2.8%`).
  - `2013–2019`: expansion into Finland and Spain (`2,512 -> 55,839` loans/yr, median term `36–60` mo, default incidence `55%–61%`). Realized TVPI declines monotonically across origination years (`1.32 -> 1.12 -> 1.03 -> 0.98 -> 0.92 -> 0.98 -> 0.87`; within countries: `EE` `1.38 -> 0.98`, `FI` `1.12 -> 0.86`, `ES` `0.63–0.76`).
  - `Rating` (`AA..HR`) is `100%` populated from `2013Q1` onward and matches contemporaneous model versions (`2013`: `95.1%` `V0`; `2014`: `70.6%` `V1`; `2015`: `93.5%` `V1`; `2016`: `70.7%` `V2`) rather than being retroactively overwritten. Pooled `2013–2018` default rates rise monotonically from `31.5%` (`AA`) to `77.1%` (`HR`), while TVPI drops from `1.04–1.08` (`AA–C`) to `0.83` (`HR`).

### 2.4 EUR Benchmark Factors
Built in `prep_bondora.R` (`prepared/europe_eur_factors.csv`, `1999-02` to `2026-01`):
- Ken French `Europe_5_Factors_CSV.zip` USD gross market return `R_MKT_USD = (Mkt-RF + RF)/100`, converted to EUR via exact month-end USD/EUR spot FX from FRED daily `DEXUSEU` (`R_MKT_EUR = (1 + R_MKT_USD) * (fx_{t-1} / fx_t) - 1`).
- Eurozone 3-month interbank rate from FRED `IR3TIB01EZM156N` (`RF_EUR = rate / 1200`), with `MKT_EUR = R_MKT_EUR - RF_EUR`.
- Over `2009-01` to `2024-08`: mean `RF_EUR = 0.54%/yr`, mean `MKT_EUR = 9.80%/yr` (annualized SD `14.0%`).

---

## 3. Verified Empirical Findings

All tables below come directly from `r_project/results/figures_public_bondora/*.csv` generated by `empirical/public/bondora/run_bondora_benchmark.R`.

### 3.1 One-Parameter ($\alpha = 0$) Estimates (`bondora_main_summary.csv`, EW, `NC0`, EUR Factors)

| Sub-class (Sample) | $V$ | $T_{\text{eff}}$ | $H^\ast$ | $\text{CV}$ | $L_2$ | $U_{v,0}$ | $\breve{U}_{v,H^\ast}$ (SE) | $p(\beta{=}0)$ | $p(\beta{=}1)$ | Path-IV | $p_{c_v}$ (1d/2d) | $\hat\alpha\vert_{\beta=0}$ (%/yr) |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---|---:|
| All (`09–18`) | 40 | 1.84y | 3.5y | 0.47 | +0.93 | +0.92 | **+0.81** (0.24) | 0.026 | 0.513 | +0.93 | 0.014 / 0.002 | +7.55 |
| Estonia (`09–18`) | 40 | 1.85y | 3.5y | 0.47 | +1.21 | +1.21 | **+1.11** (0.21) | 0.001 | 0.650 | +1.25 | 0.010 / 0.010 | +12.08 |
| All (`09–19`) | 44 | 1.83y | 3.5y | 0.46 | +0.88 | +0.88 | **+0.75** (0.26) | 0.044 | 0.405 | +0.84 | 0.007 / 0.001 | +6.44 |
| Estonia (`09–19`) | 44 | 1.85y | 3.5y | 0.46 | +1.18 | +1.18 | **+1.07** (0.22) | 0.002 | 0.771 | +1.18 | 0.008 / 0.001 | +10.95 |
| Estonia (`14–18`) | 20 | 2.02y | 4.0y | 0.38 | +1.25 | +1.25 | **+1.12** (0.38) | 0.018 | 0.795 | +1.14 | 0.019 / 0.003 | +8.35 |
| Finland (`14–18`) | 20 | 2.24y | 4.5y | 0.31 | -0.14 | -0.14 | **-0.22** (0.30) | 0.550 | 0.026 | -0.14 | 0.063 / 0.036 | -2.12 |
| Spain (`14–18`) | 20 | 1.57y | 3.5y | 0.50 | -1.49 | -1.51 | **-1.58** (0.21) | 0.038 | 0.046 | -1.62 | 0.008 / 0.032 | -14.43 |
| Prime AA–B (`13–18`) | 24 | 1.91y | 4.0y | 0.41 | +1.28 | +1.28 | **+1.13** (0.44) | 0.041 | 0.802 | +1.17 | <0.001 / 0.001 | +7.25 |
| Near C–D (`13–18`) | 24 | 2.05y | 4.5y | 0.37 | +1.31 | +1.31 | **+1.19** (0.41) | 0.030 | 0.705 | +1.21 | 0.002 / 0.002 | +7.75 |
| Subprime E–HR (`13–18`) | 24 | 1.99y | 4.0y | 0.36 | +0.41 | +0.40 | **+0.22** (0.44) | 0.685 | 0.165 | +0.19 | 0.010 / 0.007 | +0.33 |

*FW note:* Euro-principal-weighted (`FW`) 1D $\breve{U}_{v,H^\ast}$ estimates match `EW` within `0.01–0.13` across all ten rows (`All 09–18 FW = +0.79`, `EE 09–18 FW = +1.09`, `ES 14–18 FW = -1.68`, `Subprime FW = +0.21`).

**Lesson:** With low `CV` (`0.31–0.50`) and high average `MKT_EUR` (`9.80%/yr`), imposing $\alpha = 0$ maps realized abnormal returns directly into $\hat\beta$ (`slope_pred ~ -0.10` to `-0.13` per `1%/yr` of $\alpha$). That is why profitable Estonia gets $\hat\beta \approx +1.1$, loss-making Spain gets $\hat\beta \approx -1.6$, and Prime gets a much higher $\alpha = 0$ beta (`+1.13`) than Subprime (`+0.22`).

### 3.2 Joint 2D ($\alpha \neq 0$) `U_{v,0}` Estimates, Fixed-$b$ SEs & Cohort Time Trends (`bondora_2d_diagnostics.csv`, EW)

| Sub-class (Sample) | $V$ | $c_{\text{fb}}$ (5%) | $\hat\alpha_{2\text{D}}$ (SE) | $\hat\beta_{2\text{D}}$ (SE) | $\text{corr}(\hat\alpha,\hat\beta)$ | $\text{cor}(r, F)$ | $\text{cor}(r, t)$ | $\text{cor}(F, t)$ |
|---|---:|---:|---|---|---:|---:|---:|---:|
| All (`09–18`) | 40 | 2.62 | +4.46% (5.95%) | +0.53 (0.41) | -0.86 | +0.37 | **-0.79** | **-0.40** |
| Estonia (`09–18`) | 40 | 2.62 | +10.92% (4.44%) | +0.25 (0.29) | -0.80 | +0.26 | **-0.70** | **-0.40** |
| All (`09–19`) | 44 | 2.55 | +2.94% (5.84%) | +0.60 (0.44) | -0.86 | +0.36 | **-0.83** | **-0.38** |
| Estonia (`09–19`) | 44 | 2.55 | +9.62% (4.51%) | +0.28 (0.32) | -0.79 | +0.25 | **-0.77** | **-0.37** |
| Estonia (`14–18`) | 20 | 2.85 | +8.11% (4.04%) | +0.14 (0.51) | -0.72 | **+0.05** | **-0.88** | **-0.05** |
| Finland (`14–18`) | 20 | 2.85 | -5.50% (5.32%) | +0.61 (0.67) | -0.91 | +0.25 | **-0.79** | +0.03 |
| Spain (`14–18`) | 20 | 2.85 | -10.40% (1.60%) | -0.45 (0.37) | -0.80 | -0.36 | +0.08 | -0.13 |
| Prime AA–B (`13–18`) | 24 | 2.83 | +0.33% (4.18%) | +1.23 (0.57) | -0.70 | +0.50 | **-0.96** | **-0.44** |
| Near C–D (`13–18`) | 24 | 2.83 | -0.42% (2.24%) | +1.36 (0.46) | -0.53 | +0.59 | **-0.88** | **-0.41** |
| Subprime E–HR (`13–18`) | 24 | 2.83 | -8.42% (2.30%) | +1.42 (0.59) | -0.78 | +0.39 | **-0.59** | **-0.37** |

*FW sensitivity:* In `Spain (14–18)`, `FW` flips 2D $\hat\beta$ from `-0.45 (SE 0.37)` to `+0.15 (SE 0.52)` (`\hat\alpha = -16.39%`); in `Subprime (13–18)`, `FW` moves $\hat\beta$ from `+1.42` to `+1.74` (`SE 0.57`).

**Lessons:**
1. **Do not over-interpret the `2013–2018` grade-tier 2D betas (`1.23`, `1.36`, `1.42`):** With `SE = 0.46–0.59` and `crit_fb = 2.83`, 95% confidence intervals are `±1.3` to `±1.7` (all three tiers are statistically indistinguishable from each other, and Prime/Subprime do not reject `0` at 5%). More importantly, `cor(r, t) = -0.96` in Prime and `-0.88` in Near coincide with `cor(F, t) = -0.41` to `-0.44` over those 6 years; dropping `2013` (`14–18`) zeroes out `cor(F, t)` and drops `cor(r, F)` to `+0.05` in Estonia and `+0.25` in Finland.
2. **Direct shared-shock test ($p_{c_v} \le 0.01$ everywhere):** Rejecting zero shared cohort shocks does **not** isolate macroeconomic credit cycles here — it equally picks up the strong serial autocorrelation (`acf_pv1 = 0.61–0.91`) induced by Bondora's monotonic secular underwriting trend.

### 3.3 Horizon Sweep at $\alpha = 0$ vs. $\alpha = \hat\alpha_{2\text{D}}$ (`bondora_horizon_sweep*.csv`, EW)

| Sub-class (Sample) | $\alpha$ fixed at | $H = 0$ | $H = 1$ | $H = 2$ | $H = 3$ | $H = 4$ | $H = 6$ | $H = 8$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| All (`09–18`) | `0.00%` | +0.92 | +0.91 | +0.89 | +0.84 | +0.79 | +0.69 | +0.60 |
| All (`09–18`) | `+4.46%` ($\hat\alpha_{2\text{D}}$) | +0.53 | +0.51 | +0.48 | +0.44 | +0.39 | +0.30 | +0.21 |
| Estonia (`09–18`) | `0.00%` | +1.21 | +1.20 | +1.18 | +1.13 | +1.08 | +0.99 | +0.90 |
| Estonia (`09–18`) | `+10.92%` ($\hat\alpha_{2\text{D}}$) | +0.25 | +0.23 | +0.22 | +0.19 | +0.16 | +0.10 | +0.05 |
| Prime (`13–18`) | `0.00%` | +1.28 | +1.23 | +1.21 | +1.18 | +1.13 | +1.06 | +0.99 |
| Prime (`13–18`) | `+0.33%` ($\hat\alpha_{2\text{D}}$) | +1.23 | +1.19 | +1.16 | +1.13 | +1.09 | +1.02 | +0.95 |
| Subprime (`13–18`) | `0.00%` | +0.40 | +0.34 | +0.29 | +0.25 | +0.22 | +0.13 | +0.06 |
| Subprime (`13–18`) | `-8.42%` ($\hat\alpha_{2\text{D}}$) | +1.42 | +1.36 | +1.32 | +1.29 | +1.27 | +1.20 | +1.15 |

**Lesson:** Every series drifts monotonically downward with $H$ **both** at $\alpha = 0$ and at $\alpha = \hat\alpha_{2\text{D}}$. Because cohort returns trend strongly downward over time (`cor(r, t) = -0.59` to `-0.96`), changing the valuation horizon reweights early high-return cohorts relative to late low-return cohorts. Thus the horizon slide is confounded by non-stationarity and cannot be read as clean evidence of stationary shared-shock attenuation.

### 3.4 Robustness (`bondora_robustness_summary.csv`, `2009Q1–2018Q4`, EW)

| Variant | All: $\breve{U}_{v,H^\ast}$ (SE) | All: 2D $(\hat\alpha, \hat\beta)$ | Estonia: $\breve{U}_{v,H^\ast}$ (SE) | Estonia: 2D $(\hat\alpha, \hat\beta)$ |
|---|---|---|---|---|
| Baseline (`NC0`, EUR) | +0.81 (0.24) | (+2.6%, +0.58) | +1.11 (0.21) | (+9.7%, +0.29) |
| `NAV100_curr` (`Current` bal only) | +0.80 (0.23) | (+2.9%, +0.55) | +1.10 (0.20) | (+10.0%, +0.26) |
| `WIN60_eq5yr` (equal 5-yr window) | +0.51 (0.32) | (-0.7%, +0.57) | +0.86 (0.24) | (+7.2%, +0.28) |
| `LogLinear` deflator | +0.83 (0.24) | (+2.9%, +0.58) | +1.14 (0.21) | (+9.8%, +0.29) |
| `USD_factors` (unhedged USD) | +0.64 (0.22) | (+5.2%, +0.30) | +0.76 (0.14) | (+11.1%, +0.08) |

*Note:* Table reports the `j2d_un` (`\breve{U}_{v,H^\ast}`) 2D column from `bondora_robustness_summary.csv`.
- `NAV100_curr` and `LogLinear` move $\breve{U}_{v,H^\ast}$ by `<= 0.03`.
- `WIN60_eq5yr` strips the years 6–10 debt-collection tail (`~2.5–3.5%/yr` of realized return), pulling $\alpha = 0$ $\breve{U}_{v,H^\ast}$ down by `-0.25` to `-0.30` while leaving 2D $\hat\beta$ invariant within `0.01` (`+0.58 -> +0.57` in All; `+0.29 -> +0.28` in Estonia) — confirming that the collection tail acts almost purely as an $\alpha$ level shift.
- Unhedged `USD` factors reduce Estonia's $\breve{U}_{v,H^\ast}$ from `+1.11` to `+0.76` (FX mismatch during the 2014–2015 EUR depreciation).

### 3.5 Individual-Loan Small-$n$ Pairing (`bondora_loan_pairing.csv` & `bondora_loan_pairing_2d.csv`)

Directly samples `n = 2, 5, 20` raw individual loans per quarter without replacement (`1,000` draws at $\alpha = 0$; `500` draws at $\alpha = \hat\alpha_{2\text{D}}$ from inception 2D `U0`), evaluating exact vectorized inception $L_2$ and $U_{v,0}$ on the same drawn loans (analogue of CAS Table S.29 Panel B).

| Group ($N$ raw loans) | $\alpha$ fixed at | Full $U_{v,0}$ | $n = 2$: $L_2$ (sd) / $U_{v,0}$ (sd) | $n = 2$ $L_2$ bias | $n = 5$: $L_2$ (sd) / $U_{v,0}$ (sd) | $n = 20$: $L_2$ (sd) / $U_{v,0}$ (sd) |
|---|---:|---:|---|---:|---|---|
| All (`09–18`, `74,293`) | `0.00%` | +0.937 | +1.308 (0.28) / **+0.934** (0.42) | **+0.372** | +1.115 (0.18) / **+0.939** (0.20) | +0.982 (0.09) / **+0.932** (0.09) |
| Estonia (`09–18`, `46,671`) | `0.00%` | +1.230 | +1.436 (0.24) / **+1.207** (0.33) | **+0.206** | +1.335 (0.16) / **+1.231** (0.17) | +1.257 (0.08) / **+1.228** (0.08) |
| Prime (`13–18`, `15,664`) | `0.00%` | +1.288 | +1.506 (0.31) / **+1.319** (0.53) | **+0.218** | +1.394 (0.21) / **+1.296** (0.24) | +1.311 (0.11) / **+1.283** (0.12) |
| Subprime (`13–18`, `31,748`) | `0.00%` | +0.390 | +1.278 (0.53) / **+0.338** (0.89) | **+0.887** | +0.831 (0.35) / **+0.383** (0.40) | +0.497 (0.16) / **+0.379** (0.17) |
| All (`09–18`, `74,293`) | `+4.46%` | +0.534 | +0.919 (0.29) / **+0.530** (0.41) | **+0.385** | +0.698 (0.18) / **+0.517** (0.20) | +0.574 (0.09) / **+0.525** (0.09) |
| Estonia (`09–18`, `46,671`) | `+10.92%` | +0.247 | +0.513 (0.22) / **+0.235** (0.31) | **+0.265** | +0.358 (0.15) / **+0.241** (0.16) | +0.285 (0.07) / **+0.254** (0.07) |
| Prime (`13–18`, `15,664`) | `+0.33%` | +1.244 | +1.429 (0.31) / **+1.239** (0.53) | **+0.185** | +1.339 (0.21) / **+1.236** (0.25) | +1.276 (0.11) / **+1.248** (0.12) |
| Subprime (`13–18`, `31,748`) | `-8.42%` | +1.412 | +2.084 (0.46) / **+1.409** (1.02) | **+0.672** | +1.805 (0.37) / **+1.424** (0.48) | +1.522 (0.19) / **+1.403** (0.20) |

**Lesson:** This is the cleanest result in the Bondora exercise. Even on binary-default individual consumer loans with large idiosyncratic variance (especially Subprime, where `L2` bias reaches `+0.89` at $\alpha = 0$ and `+0.67` at $\alpha = -8.42\%$), $U_{v,0}$ eliminates the finite-pool bias cleanly at `n = 2`, and by `n = 5` its sampling SD is nearly identical to `L2` (`0.20` vs. `0.18` in All; `0.40` vs. `0.35` in Subprime at $\alpha = 0$).

---

## 4. Engineering Lessons for Future Public Datasets

1. **Large-$N$ scaling (`helper/objective.R`):** `prepare.fast()` grows `cf.unit` inside an $O(N^2)$ loop and `pad.all.units()` expands every unit over the full monthly grid, which is prohibitive for $N = 10^5$ loans. Two complementary workarounds were validated:
   - **Strictly ex-ante random micro-pooling (`prep_bondora.R`):** Partition each cohort into $K = 30$ disjoint random pools depending only on `(Vintage, LoanId)`. Because assignment is $\mathcal{W}_v$-measurable and disjoint, pools remain conditionally independent given $\mathcal{F}^{\text{pub}}$, the VYP matches the exact full-loan cohort average, and `public_cf_engine.R` runs in minutes.
   - **Vectorized `rowsum()` matrix evaluation (`run_bondora_benchmark.R` Section 3):** Precomputes the exact $N \times G$ loan-by-$\beta$ PV matrix using cumulative $\log G_t$ and `rowsum()`, enabling 1,000-draw individual-loan pairing across `74,293` loans in seconds.
2. **Quarterly-lattice Bartlett fix (`helper/public_cf_engine.R` lines 527–534):** Downstream functions (`direct.cv.diagnostics`, `fit.path.iv.1d`, `eval.linear.ar`) pass `fp$vintage` directly into `bartlett.weight`, which assumes unit cohort spacing. `run_cf_benchmark()` now rescales `fp_u$vintage` and `fp_v$vintage` by `1 / vintage_step` when `vintage_step != 1.0` so the Bartlett bandwidth $S = \lceil 1.3\sqrt{V}\rceil$ is consistently measured in cohort steps (zero-op for annual datasets).
3. **Known grid cap in `compute_fixed_beta_alpha()` (`helper/public_cf_engine.R` line 452):** The fixed-$\beta$ score-test CI search grid is currently clamped to `[-0.020, +0.010]` monthly (`[-24%, +12%]/yr`) even when `alpha_bounds = c(-0.030, 0.030)` is passed. On Bondora Estonia (`\hat\alpha|_{\beta=0} = +12.08%/yr`), this clips `fb_ci_hi_yr` at `+12.0%/yr`. Left unchanged to avoid disturbing CAS regression baselines; widen line 452 to follow `alpha_bounds` directly if high-$\alpha$ fixed-$\beta$ CIs are needed in future applications.

---

## 5. Reproduction & Privacy Boundary

- **Privacy:** Raw files in `r_project/empirical/data_in/public_datasets/bondora_repayments/` and prepared files in `prepared/` are git-ignored by `r_project/empirical/data_in/*`. Never commit borrower-level records; only aggregate summary CSVs live in `r_project/results/figures_public_bondora/`.
- **Commands** (run from `r_project/`):
  ```bash
  LANG=en_US.UTF-8 Rscript empirical/public/bondora/prep_bondora.R
  LANG=en_US.UTF-8 Rscript empirical/public/bondora/run_bondora_benchmark.R
  ```
- **Tracked outputs (`r_project/results/figures_public_bondora/`):**
  - `bondora_main_summary.csv` — 1D ($\alpha = 0$), 2D point estimates, Path-IV, direct $c_v$, fixed-$\beta$ $\alpha$ (10 specs $\times$ EW/FW)
  - `bondora_2d_diagnostics.csv` — 2D `U_{v,0}` exact Bartlett fixed-$b$ SEs, `corr(a,b)`, and cohort time-trend correlations
  - `bondora_robustness_summary.csv` — `NAV100_curr`, `WIN60_eq5yr`, `LogLinear`, `USD_factors` on `ALL` & `EE` (`09–18`, EW/FW)
  - `bondora_horizon_sweep.csv` / `bondora_horizon_sweep_2d.csv` — horizon sweeps ($H = 0\text{--}8$ yr) at $\alpha = 0$ and $\alpha = \hat\alpha_{2\text{D}}$
  - `bondora_loan_pairing.csv` / `bondora_loan_pairing_2d.csv` — raw individual-loan small-$n$ pairing at $\alpha = 0$ and $\alpha = \hat\alpha_{2\text{D}}$
