# Public Non-Traded Cash-Flow Benchmarks: Architecture & Onboarding Guide

This guide documents the **dataset-agnostic cash-flow pricing pipeline** in `r_project/`, designed so that any publicly available panel of cohort-grouped non-traded cash flows (insurance claim pools, consumer/SME loans, residential or commercial mortgages, offshore energy fields, etc.) can be analyzed, diagnosed, and compiled into publication-ready LaTeX exhibits with the **exact same econometric machinery** as the main Private Equity application.

---

## 1. Architecture Overview

| Layer | File | Responsibility | Dataset-specific? |
|---|---|---|---|
| **Core econometrics** | `helper/objective.R`, `helper/admissible.R`, `helper/fixedb.R`, `helper/inference.R`, `helper/pool_vintage.R`, `helper/jive_pathiv_extensions.R` | Monthly grid padding, `fast.unit.errors`, compact domain $\Theta$, $U_{v,H}$, $\breve{U}_{v,H}$, fixed-$b$ Bartlett inference, direct $c_v$ test, plug-in $\widehat{H}_0^\ast$, Path-IV, log-linear deflator | No (shared with main paper) |
| **Benchmark engine** | `helper/public_cf_engine.R` | Schema validator (`validate_cf_panel`), EW $\to$ (EW, FW, VYP) builder (`build_cf_panel_quad`), annual/quarterly lattice Bartlett kernel, unified estimator & diagnostic runner (`run_cf_benchmark`) | No (reusable across all datasets) |
| **Exhibit generator** | `helper/public_cf_exhibits.R` | Auto-generates a `booktabs` LaTeX table (`write_cf_main_table_tex`) and a multi-panel trade-off curve PDF + `.tex` wrapper (`write_cf_tradeoff_figure`) with git commit provenance | No (reusable across all datasets) |
| **Dataset adapter** | `empirical/prep_<dataset>.R` (e.g. `prep_cas_schedule_p.R`) | Reads raw source files under `empirical/data_in/public_datasets/<dataset>/`, applies **strictly ex-ante ($\mathcal{W}_v$-measurable)** filters, maps dates to month-ends, and writes canonical EW/FW unit & VYP CSVs | **Yes (only ~120 lines)** |
| **Dataset driver** | `empirical/run_<dataset>_benchmark.R` (e.g. `run_cas_benchmark.R`) | Declares benchmark factors, `beta_null`, `alpha_anchor`, robustness variants, calls `run_cf_benchmark()`, writes summary CSVs & `.tex`/`.pdf` exhibits to `results/figures_public_<dataset>/` | **Yes (only ~150 lines)** |

---

## 2. Canonical Cash-Flow Schema Contract

Every dataset adapter must produce an **equal-weighted (EW) unit-level** data frame containing the exact 9 columns below, validated via `validate_cf_panel(df_ew, factors)`:

| Column | Type | Contract & Econometric Requirement |
|---|---|---|
| `Fund.ID` | `character` | Unique unit identifier (`<type>_<unit_id>_<cohort>`). |
| `Date` | `Date` | Strictly **month-end** (`YYYY-MM-DD`, so `Date + 1` is day `01`) lying inside the factor calendar. Map daily/quarterly/annual events to month-end (e.g. mid-year `YYYY-06-30` for annual mid-year centroids, `YYYY-12-31` for year-end inception/terminal dates). |
| `CON` | `numeric` ($\le 0$) | Outflows per unit of inception outlay (e.g. `-1.0` at $t_i^0$, or staggered negative capital calls summing to `-1.0`). |
| `DIS` | `numeric` ($\ge 0$) | Inflows per unit of inception outlay (realized repayments, distributions, claim payouts, revenues, plus any booked terminal residual value on the final date). |
| `CF` | `numeric` | Must satisfy `CF == CON + DIS` exactly on every row. |
| `NAV` | `numeric` | Residual valuation stock at each reporting date (0 once liquidated; equals terminal residual value on the final date when booked). |
| `Vintage` | `numeric` | Calendar cohort index $y_v$: integer year (`1988, 1989, ..., 2007`) for annual cohorts (`vintage_step = 1.0`), or fractional calendar year (`2009.00, 2009.25, 2009.50, ...`) for quarterly cohorts (`vintage_step = 0.25`). All units sharing a `(type, Vintage)` must share the same cohort origin $t_v^0$. |
| `type` | `character` | Sub-class, strategy, insurance line, credit grade, or asset sector. |
| `Size` | `numeric` ($> 0$) | Strictly **$\mathcal{F}_{t_v^0}$-measurable** positive unit size (e.g., loan principal, inception reserve $R_1$, net earned premium, or project commitment, scaled to e.g. `$M` to avoid floating-point overflow in `sum(Size)^2`). |

### Sign Convention for Liabilities (e.g., Insurance Claims)
For liability streams (inflow at inception, uncertain outflows later), flip signs to `CON = -1` at inception and `DIS = +payout / base`. Because $PV_i(\theta)$ is linear in $CF$, flipping all signs leaves $PV_i^2$, $U_{v,H}$, $\breve{U}_{v,H}$, scores, and $\hat\beta(\alpha)$ strictly invariant while preserving positive inflow weights in `empirical.div.sensitivity()` (`cf.val > 0`).

### Size-Weighting (`FW`) Convention
Never pass unscaled `CF` with `sizes = fp$size` to `u.pair()`. Always generate the four files via `build_cf_panel_quad(ew_df)`, which multiplies `CF`, `CON`, `DIS`, `NAV` by `Size` in the FW unit file and computes constant-composition EW/FW VYPs via `helper/pool_vintage.R`, matching `helper/objective.R` verbatim.

---

## 3. Onboarding a New Public Dataset (4-Step Checklist)

1. **Check the raw data first:**
   - Is the outlay a transaction price? If it is an accounting value, the estimates do not measure priced risk.
   - Does the source keep only survivors? An ex-ante size filter does not repair that.
   - Compare unit sizes and payment patterns between adjacent cohorts to find breaks in definitions.
   - Compute the effective number of units (inverse Herfindahl index) before using size weights.
2. **Write `empirical/prep_<name>.R`:**
   - Place raw downloads in the git-ignored folder `empirical/data_in/public_datasets/<name>/`.
   - Enforce **ex-ante ($\mathcal{W}_v$-measurable) filters only** (e.g. minimum inception size, seasoned origination cutoff so cohorts have matured, excluding known raw-file extraction glitches). **Never filter or trim on ex-post realized returns/loss ratios**, which violates Conditions (P) and (X).
   - Where a terminal residual value exists (lag-10 unpaid reserve, remaining mortgage balance, remaining oil reserves), emit `NAV100`, `NC50` (50% haircut), and `NC0` (cash-only write-off) variants for nonparametric terminal-value robustness.
   - For large-$N$ loan-level panels ($N \gg 10^3$, where `helper/objective.R`'s `prepare.fast()` and `pad.all.units()` become slow), partition each cohort strictly ex-ante (using `(Vintage, ID)` only) into $K = 30$ disjoint random micro-pools for `run_cf_benchmark()`, and save a compact loan-level archive for vectorized `rowsum()` individual-loan small-$n$ pairing (see `empirical/prep_bondora.R` and `empirical/BONDORA_NOTES.md`).
   - Call `validate_cf_panel(ew_df, factors)` and `build_cf_panel_quad(ew_df)` to save prepared CSVs under `empirical/data_in/public_datasets/<name>/prepared/`.
3. **Write `empirical/run_<name>_benchmark.R`:**
   - Choose the matching monthly benchmark factor file (`q_factors.csv`, `ff5_factors.csv`, or `Europe_5_Factors_CSV.zip` for EUR datasets).
   - Set the dataset's economic parameters:
     - `beta_null`: `0.0` for insurance liabilities / fixed-income / consumer loans; `1.0` for equity / PE / risky real assets.
     - `alpha_anchor`: `0.0` for fair-value priced assets. For undiscounted accounting values, set `factors$RF <- 0` and keep `alpha_anchor = 0`; `-mean(RF)` is not zero discounting when the risk-free rate trends.
     - `vintage_step`: `1.0` for annual cohorts (CAS, Sodir, Preqin); `0.25` for quarterly cohorts (Bondora, Prosper, Freddie Mac). `run_cf_benchmark()` rescales `fp$vintage` by `1 / vintage_step` so downstream Bartlett HAC bandwidths $S = \lceil 1.3\sqrt{V}\rceil$ are consistently measured in cohort steps.
     - `H_override_yr = NULL` to use the Proposition 2 plug-in duration-matched horizon $\widehat{H}_0^\ast$ (rounded to half-years), plus a robustness check against a mismatched horizon (e.g., PE's `12.5` yr).
     - `do_fixed_beta = TRUE` whenever $\mathrm{CV} > 1$ (Online Supplement Remark B.8: when cross-cohort dispersion is high, $\beta$-score sets for $\alpha_{\mathrm{be}}$ are wide/one-sided while the fixed-$\beta$ abnormal-return estimator $\hat\alpha|_{\beta = \beta_{\mathrm{null}}}$ is sharply bounded).
   - Direct test: the paper evaluates it with `alpha` fixed (`U0_sqrt_1d`, `U0_p_hac_1s_1d`); the `_2d` columns use the joint fit and are a different test.
     - Path-IV: pass a `path_iv_fn` with a fixed `decay_rate`, and check other rates. The default profile is not the paper's J-curve proxy and does not reproduce its Path-IV on Preqin (L2, $U_{v,0}$, $\breve{U}_{v,12.5}$, its SE and score p-values do reproduce).
     - Report the score test of `beta = 1` next to `beta = 0`: a non-rejection means little if neither is rejected.
     - Export summary CSVs and auto-generated `.tex` / `.pdf` exhibits via `helper/public_cf_exhibits.R` into `results/figures_public_<name>/`.
4. **Document & Verify:**
   - Add `results/figures_public_<name>/` to `\graphicspath` in `2025 sdf paper/tex/additional_results.tex` and `cash_flow_pricing_complete.tex`.
   - `\input` the auto-generated `.tex` tables/figures (zero hand-copied numbers!) and compile with `pdflatex` + `bibtex`.

---

## 4. Reference Parameter Map for Ready-to-Onboard Public Datasets

All raw datasets below are already downloaded under `empirical/data_in/public_datasets/` (see its `README.md`):

| Dataset | Status | Cohort Lattice (`vintage_step`) | Benchmark Factors | `beta_null` | `alpha_anchor` | Typical $T_{\mathrm{eff}}$ / $H^\ast$ | Main Caveat to Document |
|---|---|---|---|---:|---:|---|---|
| **CAS / NAIC Schedule P** (`cas_schedule_p/`) | **Implemented** (`prep_cas_schedule_p.R`, `run_cas_benchmark.R`) | Annual 1988–2007 (`1.0`, $V=20$) | U.S. $q^5$ with `RF = 0` | `0.0` | `0.0` | 1.5–3.8 yr / 3.5–7.5 yr (EW) | Booked reserves are not prices; survivors only; `medmal` excluded (definition break at AY 2000); `PREM` unused (no expenses; `wkcomp` AY 2001 premiums corrupted) |
| **Bondora Exact Repayments** (`bondora_repayments/`) | **Implemented (archive/exploratory)** (`prep_bondora.R`, `run_bondora_benchmark.R`, [`BONDORA_NOTES.md`](BONDORA_NOTES.md)) | Quarterly 2009Q1–2019Q4 (`0.25`, $V=44$) | Europe FF5 converted to EUR (`DEXUSEU` + `IR3TIB01EZM156N`) | `0.0` | `0.0` | 1.5–2.2 yr / 3.5–4.5 yr | Kept out of paper: low `CV` (`0.31–0.50`) confounds $\alpha{=}0$ $\hat\beta$, and 5–10 yr span + secular underwriting trend (`cor(r,t) = -0.70` to `-0.96`) confound 2D $(\alpha,\beta)$ & horizon drift. Individual-loan small-$n$ pairing confirms $U_{v,0}$ bias removal (`+0.21` to `+0.89` `L2` bias at $n{=}2$). |
| **WSIB private equity funds** (`wsib_pe/`) | **Implemented, Section S.9** (`fetch_wsib.py`, `parse_wsib.py`, `prep_wsib.R`, `run_wsib_benchmark.R`) | Annual 2003–2015 (`1.0`, $V=13$; 92 buyout funds, 3–11 per vintage) | U.S. FF5 market (data to 2026-06); $q^5$ to 2024 as a check | `1.0` | `0.0` | 7.6 yr / 12.3 yr (EW buyout) | One investor's fund choices; ten quarterly reports missing between 2016-09 and 2019-03 (flows spread evenly); too few venture funds for a separate estimate |
| **Sodir NCS Oil & Gas Fields** (`sodir_ncs_fields/`) | Ready to onboard | Annual first-CAPEX 1970–2015 (`1.0`, $V \approx 30$ eligible) | Global/Europe equity + Brent oil factor | `1.0` | `0.0` | 6–10 yr / 12–18 yr | Missing field-level OPEX & Norwegian petroleum tax (gross pre-OPEX project CFs); small $n_v = 2\text{--}6$ |
| **SEC EDGAR CMBS `ABS-EE`** (`sec_cmbs_absee/`) | Ready to expand (`fetch_cmbs_absee.py`) | Quarterly/Annual 2017–2021 (`0.25`/`1.0`) | U.S. $q^5$ + 10Y Treasury/credit | `0.0` | `0.0` | 5–8 yr / 10–14 yr | Short Reg AB II history (since Nov 2016); large remaining balances (terminal NAV) for 10-yr loans |
| **Prosper U.S. P2P** (`prosper_p2p/`) | Ready to onboard | Quarterly 2005Q4–2010Q4 (`0.25`, $V=21$) | U.S. $q^5$ / FF5 | `0.0` | `0.0` | 1.5–2.0 yr / 3.0–4.0 yr | Contractual monthly amortization reconstructed up to exact `ClosedDate`/default cycle |
| **SBA 7(a) Fixed-Rate Term** (`sba_7a/`) | Ready to onboard | Annual/Quarterly FY2010–2019 (`1.0`/`0.25`) | U.S. $q^5$ / FF5 | `0.0` | `0.0` | 3–5 yr / 6–9 yr | Filter `FixedorVariableInterestInd == 'F' & RevolverStatus == 0`; contractual schedule up to `PaidInFullDate`/`ChargeOffDate` |

**Private equity and venture capital sources:** [`public_pe_sources/README.md`](public_pe_sources/README.md) lists every public source checked so far, what was rejected and why, and the open venture capital pilot.

---

## 5. Reproducing the Public Benchmarks

### CAS / NAIC Schedule P (included in `additional_results.tex`, Section S.8)

```bash
cd r_project
Rscript empirical/prep_cas_schedule_p.R
Rscript empirical/run_cas_benchmark.R
```

This writes `cas_res_summary.csv`, `cas_horizon_sweep.csv`, and `table_CAS_res_main.tex` to `r_project/results/figures_public_cas/`.

### Bondora European P2P Consumer Loans (exploratory archive; see `empirical/BONDORA_NOTES.md`)

```bash
cd r_project
LANG=en_US.UTF-8 Rscript empirical/prep_bondora.R
LANG=en_US.UTF-8 Rscript empirical/run_bondora_benchmark.R
```

This writes aggregate summary and 2D diagnostic CSVs to `r_project/results/figures_public_bondora/` (borrower-level raw and prepared files stay inside git-ignored `empirical/data_in/`).

### WSIB private equity funds (included in `additional_results.tex`, Section S.9)

```bash
cd r_project
python3 empirical/fetch_wsib.py
python3 empirical/parse_wsib.py
LANG=en_US.UTF-8 Rscript empirical/prep_wsib.R
LANG=en_US.UTF-8 Rscript empirical/match_wsib_preqin.R   # licensed Preqin export
LANG=en_US.UTF-8 Rscript empirical/run_wsib_benchmark.R
```

Source: quarterly PDF reports of the Washington State Investment Board, from its website and the Internet Archive (85 of the 95 quarter-ends from 2002-12 to 2026-06). Cash flows are changes in cumulative paid-in and distributed capital. `parse_wsib.py` checks every report against its printed totals (two misprinted totals remain: 2005-06 and 2007-09). `prep_wsib.R` checks the rebuilt flows against the printed fund IRRs (203 funds: median gap 0.14 percentage points, largest 1.55). Liquidated funds stay in the reports, so there is no survivorship within the portfolio. U.S. buyout uses WSIB's "International" label until 2010 and manager names afterwards.

This writes `wsib_main.csv`, `wsib_robustness.csv`, `wsib_pathiv.csv`, `wsib_vs_preqin.csv`, `wsib_vs_preqin_draws.csv`, `wsib_preqin_records.csv`, `table_wsib_main.tex` and `table_wsib_preqin.tex` to `r_project/results/figures_public_wsib/`. The Preqin comparison needs the licensed files and is skipped without them.
