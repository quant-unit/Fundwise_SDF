# Replication Archive: Cash-Flow Pricing of Non-Traded Assets

This anonymized archive accompanies the manuscript *"Cash-Flow Pricing of Non-Traded Assets"* and its Online Supplementary Material. Exhibit numbers with a letter (Table C.4) refer to the Online Supplementary Material ("Supplement"). The archive also includes scripts for optional extended robustness checks (numbered with the prefix S in the authors' separate Additional Results companion, which is not part of the submission). Run every command from the root of the archive (`jbes_replication/`); the empty file `.here` marks that root for the `here` package. Section 5 maps every table and figure to the script that produces it.

Runtimes below were measured on the machine that produced the paper (macOS, 12 cores, R 4.3.1), except where marked.

---

## 1. Software

- **R 4.3.1** (2023-06-16) with base/recommended packages `parallel`, `stats`, `tools`, `utils`, `grid`.
- **CRAN packages used by the Monte Carlo study and the synthetic verification:** `here` 1.0.1, `yaml` 2.3.8, `data.table` 1.14.8, `ggplot2` 3.5.2.
- **Additionally used by the empirical (licensed-data) pipeline:** `dplyr` 1.1.4, `tidyr` 1.3.1, `scales` 1.4.0, `patchwork` 1.3.1, `readxl` 1.4.3, `xtable` 1.8.4, `optimx` 2022.4.30, `foreach` 1.5.2, `doParallel` 1.0.17. (`rstudioapi` is called only when a script is sourced interactively inside RStudio.)
- **Optional, for figures:** `latex2exp` (CRAN) for `helper/plot_npvs.R` (Supplement Figure B.1); a LaTeX installation with `pgfplots` for `simulation/optimal_H_theory/figure_optimal_H_theory_AB.tex` and `figure_optimal_H_theory_C.tex` (Figure 1 and Supplement Figure B.3); Python 3.9+ with `numpy`, `scipy`, `matplotlib` for `simulation/optimal_H_theory/verify_optimal_H_regimes.py` (Supplement Tables B.2–B.3 and the Figure 1 Panel B data).

---

## 2. Data

1. **Public, included.**
   - `empirical/data_prepared_2026/q_factors.csv`: monthly U.S. $q^5$ factors (`RF`, `MKT`, `ME`, `IA`, `ROE`, `EG`) from `http://global-q.org/factors.html` (Hou, Xue, and Zhang 2015; Hou, Mo, Xue, and Zhang 2021).
   - `empirical/data_prepared_2026/ff5_factors.csv`: monthly Fama–French five factors (2×3) plus momentum (`RF`, `MKT`, `SMB`, `HML`, `RMW`, `CMA`, `MOM`) for the factor-model robustness appendix (Additional Results Section S.7). Built by `empirical/prep_ff5.R` from `F-F_Research_Data_5_Factors_2x3_CSV.zip` and `F-F_Momentum_Factor_CSV.zip` of the Kenneth R. French Data Library (`https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html`; files built from the 202609 CRSP database, downloaded November 28, 2026). To rebuild it, unzip both files into `empirical/data_in/ff_2026-11-28/`; the script checks the MD5 of the two CSVs, so a later release of the library stops it.
   - `empirical/data_prepared_2026_c/preqin_sample_funnel_North America.csv`: **aggregate** fund counts per strategy and vintage year only (no fund names, identifiers, sizes, or cash flows). The Monte Carlo designs use it to reproduce the vintage calendars.
2. **Proprietary, excluded.** Preqin fund-level cash flows (April 14, 2022 export; North American USD Buyout and Venture Capital funds, vintages through 2010) cannot be redistributed under the Preqin license. Licensed users place the raw export in `empirical/data_in/` and follow Section 4.3. No output derived from these data is included.
3. **Precomputed simulation outputs, included** (simulated data only):
   - `results/mc_step4/`: `summary.csv`, `inference_checks.csv`, `v400_studentization_diagnostic.csv`, `v400_error_moments.csv`, `appendix_d_summary.csv`, `horizon_invariance_mc.csv`.
   - `results/mc_extensions/`: `main_tables.csv`, `size_market_paths.csv` and `size_market_paths_draws.rds` (10,000 replications per design); `A1_horse_race.csv`, `A2_scale_norm_kurtosis.csv`, `A3_direct_cv_test.csv`, `A4_tier1_inference_size.csv`, `A5_functional_form.csv`, `A6_alpha0_profile_ar.csv`; `G1_feasible_unorm.csv` and `G1_feasible_unorm_draws.csv`; `G2_heterogeneity.csv` and `G2_heterogeneity_extra.csv`; `R211_jcurve_mismatch.csv`; `HG1_horizon_variants_six.csv`; `AG2_pillar3.csv` and `AG2_pillar3_draws.csv`; `AG2b_breakeven_offtruth.csv` and `AG2b_breakeven_offtruth_draws.csv`; `AG3_rperp.csv` and `AG3_rperp_draws.csv`; `BT_restricted_target.csv`, `BT_restricted_target_draws.csv`, `BT_breakeven_averaged.csv`, `BT_breakeven_endpoints.csv` and `BT_breakeven_endpoints_draws.csv`; `remark_c3_draw.csv`. The intermediate per-draw files of the G3, R211, HG1 and main-table runs are not included; Section 4.1, step 8, regenerates them in order.
   - `simulation/data_out_mc/summary.rds`, `d0/d0.rds`, `se_study/se_study.rds`; `simulation/optimal_H_theory/data/` (Figure 1 and Supplement Figure B.3 data).
   - `results/exploratory/breakeven_checks_out/`: the simulated checks of the break-even coverage result (`review_*`; Section 4.1, step 9).

---

## 3. Quick checks (no Preqin license; seconds)

Each exhibit script below rebuilds its tables from the included simulation outputs; the rebuilt tables match the paper's. Tables that need the licensed empirical results are reported as skipped.

| Command | What it does | Runtime |
| :--- | :--- | :---: |
| `LANG=en_US.UTF-8 Rscript run_synthetic_verification.R` | Builds synthetic Buyout and VC panels with the paper's vintage counts on the historical $q^5$ path. Checks the exact horizon rescaling identity (Theorem 1(a)), the $U_{v,H}$ identity (the $O(n_v)$ formula against the direct sum over distinct fund pairs, EW and FW), and the fixed-$b$ critical values 2.790 / 2.867 / 2.722. Then runs the single-factor and $(\alpha,\beta)$ estimation, Bartlett fixed-$b$ inference, $N_{\mathrm{eff}}$, and the centered AR set end to end. Writes `output/synthetic_verification_summary.csv` (deterministic). | ~11 s |
| `LANG=en_US.UTF-8 Rscript helper/test_jive_pathiv_extensions.R` | Unit tests for scale-normalized $\breve{U}_{v,H}$, optimal-proxy Path-IV / Path-CUE / Kleibergen $K$, 2D Path-IV AR, direct one-sided $c_v = 0$ test and empirical plug-in $\widehat{H}_0^\ast$, Tier-1 HC3 / null-evaluated score tests, and log-linear discounting (`helper/jive_pathiv_extensions.R`). | ~3 s |
| `LANG=en_US.UTF-8 Rscript results/jbes_main_exhibits.R` | Main Table 1 (the two-panel Monte Carlo table) and Supplement Table C.12. Main Table 2 needs the licensed results and is skipped. Writes `results/figures_bovc_us_g1/jbes_main/`. | ~3 s |
| `LANG=en_US.UTF-8 Rscript results/jbes_supp_exhibits.R` | Supplement Tables C.6–C.11, C.13 and C.14, and the wrapper of Supplement Figure B.3. Supplement Tables D.1–D.3 and Additional Results Table S.11 need the licensed results and are skipped. Writes `results/figures_bovc_us_g1/jbes_supp/`. | <1 s |
| `LANG=en_US.UTF-8 Rscript results/make_upgraded_exhibits.R` | Supplement Tables C.2, C.3 and C.5 and Additional Results Table S.2. Its other tables (Supplement C.15, D.4, D.5; Additional Results S.13) need the licensed results and are skipped. Writes `results/figures_bovc_us_g1/exhibits_v2/`. | <1 s |
| `LANG=en_US.UTF-8 Rscript simulation/mc_paper.R` | Supplement Tables B.4, C.4 and C.16, Additional Results Tables S.3–S.10 and Figure S.1, and the Panel C data of Supplement Figure B.3. Writes `results/mc_step4/paper/` and `simulation/optimal_H_theory/data/panelC_mc_regimes.csv`. | ~2 s |
| `LANG=en_US.UTF-8 Rscript simulation/mc_v400_table.R` | Additional Results Table S.1 from `results/mc_step4/v400_studentization_diagnostic.csv`. | <2 s |
| `LANG=en_US.UTF-8 Rscript simulation/one_unit_baseline.R` | The single-asset numbers of Supplement Section B.8 (Proposition B.1) and of the single-fund example in main Section 2.2: closed-form criterion targets with a simulation check, and the duration-matching horizon for one unit. Writes `results/one_unit_baseline/`. | <10 s |
| `LANG=en_US.UTF-8 Rscript results/fixedb_kv05_comparison.R` | Compares the fixed-$b$ critical values with the cubic approximation of Kiefer and Vogelsang (2005, Table 1) (Supplement Appendix C footnote). With the licensed empirical results present, it also lists the $U_{v,H}$ tests whose 5% decision would change. | ~5 s |

---

## 4. Full reproduction

### 4.1 Monte Carlo study (public data only)

Run in this order. Steps 8–9 write to `results/mc_extensions/`; their scripts take `[mode] [workers]` arguments (default `full` and 10 workers), and `smoke` runs two or three replications as a quick check. The two 10,000-replication scripts (step 8, items 6 and 7) take `[reps] [workers]` instead; with fewer than 1,000 replications they print their results and leave the included CSV files unchanged.

1. `simulation/mc_production.R`: all 72 designs of `config/mc_designs.yaml` (replication counts are in the file). Writes `simulation/data_out_mc/<design>/batch_*.rds`. **About 9.6 h wall-clock** on 12 cores.
2. `simulation/mc_targets.R`, then `simulation/mc_report.R`: computes the criterion targets and writes `simulation/data_out_mc/summary.rds` and `results/mc_step4/summary.csv`.
3. `simulation/mc_d0.R` and `simulation/mc_se_study.R` (~9 min): the Gaussian size benchmark (D0) and the SE study. `simulation/mc_inference_checks.R` (~2 min): the AR replay and the $V=400$ tail check.
4. `simulation/mc_v400_diagnostic.R` (~19 min; Additional Results Table S.1) and `simulation/mc_v400_error_moments.R` (moments of $\hat\beta-1$ in the growing-$V$ designs; reads the stored batches).
5. `simulation/mc_paper.R` and `simulation/mc_v400_table.R`: the exhibits listed in Section 3.
6. `simulation/mc_horizon_invariance.R` (~9 min): size and power of the specification tests of `helper/horizon_invariance.R` (horizon-invariance test and two-moment test) on nine Monte Carlo designs with common random numbers. Writes `results/mc_step4/horizon_invariance_mc.csv`; Panel C of Supplement Table C.1.
7. `simulation/mc_extensions.R` (~20 min): six extension suites, `A1_horse_race.csv` through `A6_alpha0_profile_ar.csv`: the unified horse race with 200 to 300 replications (Supplement Table C.5 now uses the 10,000 replications of step 8, item 7), scale-normalized $\breve{U}_{v,15}$ kurtosis (Supplement Table C.3), the direct $c_v=0$ test and the first-order shared-shock bias estimate (Supplement Table C.2), non-shared-shock inference (Additional Results Table S.2), functional-form robustness (Supplement Table C.15, Panel A), and 2D Path-IV profile-AR power (A6, not an exhibit of the current paper).
8. **Feasible two-step $\breve{U}_{v,12.5}$ and the horizon** (main Table 1; Supplement Tables C.5–C.10). Items 1–4 introduced the estimators with 200 to 300 replications per design; items 6 and 7 continue the same seeds to 10,000 and feed the tables, except Table C.7 (item 5):
   1. `simulation/mc_g1_feasible_unorm.R` (~5 min): bias, RMSE, Wald and null-score size of the feasible two-step estimator against the oracle and $U_{v,0}$ across twelve designs.
   2. `simulation/mc_g3_plugin_H.R` (a few minutes; reads the G1 draws): the plug-in horizon at the inception estimate.
   3. `simulation/mc_r211_jcurve_mismatch.R` (~2 min): deal schedules that differ from the calibration.
   4. `simulation/mc_hg1_horizon_variants.R` three times, in the modes `full` (~4 min), `d` (~6 min) and `e` (~4 min); reads the G1, G3 and R211 draws and writes `HG1_horizon_variants_six.csv`: the horizon rules, including the feasible horizon.
   5. `simulation/mc_g2_heterogeneity.R` in the modes `full` (~2 min) and `extra` (~1 min): shared shocks against vintage loading heterogeneity (Supplement Table C.7).
   6. `simulation/mc_size_market_paths.R` (~70 min with 10 workers): size of the score and Wald tests in the twelve designs of item 1, and in four Buyout designs on resampled factor paths. Writes `size_market_paths.csv` (Supplement Table C.6) and `size_market_paths_draws.rds`, whose `p.score` column gives the shares of calendar-shock draws with $p$-values as small as the Buyout ones (main Section 5.2, Supplement Section C.7).
   7. `simulation/mc_main_tables.R` (~3.8 h with 10 workers): all estimators and horizon rules in 18 designs. Writes `main_tables.csv` (main Table 1; Supplement Tables C.5 and C.8–C.10) and compares its first replications with those of items 1–4 where their files are present.
9. **The trade-off curve and the break-even sets** (Supplement Tables C.11–C.14):
   1. `simulation/mc_ag2_pillar3.R` (~55 min): the curve, local slope and break-even score sets at $\beta_0 = 1$ across eight designs. The search-edge shares in Supplement Section C.7 come from `AG2_pillar3_draws.csv`.
   2. `simulation/mc_ag2b_breakeven_offtruth.R` (~26 min): break-even score sets away from the truth, at $\beta_0 = 1.25$. In each replication, the true break-even abnormal return is the root of the trade-off curve of a noise-free twin drawn with the same seed (same factor path and deal schedule).
   3. `simulation/mc_ag3_rperp.R` (~11 min): sampling spread of $r_\perp$ and coverage of the two-dimensional sandwich interval.
   4. `simulation/mc_breakeven_targets.R` (~10 min): what the break-even score set covers (Supplement Proposition C.3 and Table C.14). Mode `restricted` rejects the true point $(\alpha_0, 1)$ with the corrected, uncorrected and null-referenced statistics (and checks the corrected one against the A-G2 draws); mode `averaged` finds the path-averaged break-even at $\beta_0 = 1.25$ and its point coverage with one-sided misses; mode `endpoints` (~4 min with 10 workers) locates the inverted set of every draw that rejects that target over $|\alpha| \le 24\%$ a year, so that Table C.14 reports sets lying wholly above or below the target directly.
   5. `results/exploratory/breakeven_coverage_checks.R` (parts `drift`, `cv`, `uncond`, `uncond_diag`, `uncond_diag2`; a few minutes each): the first-step drift of Supplement Remark C.2, the fixed-$b$ critical values under heteroskedastic vintage scores (Supplement Section C.5), and the diagnostics of the path-averaged coverage. Writes `results/exploratory/breakeven_checks_out/`.
10. `results/jbes_main_exhibits.R`, `results/jbes_supp_exhibits.R` and `results/make_upgraded_exhibits.R`: the Monte Carlo exhibits of Section 3.

**Figure 1 and Supplement Figure B.3 (Proposition 2).** Run `python3 simulation/optimal_H_theory/verify_optimal_H_regimes.py` (prints the lookup values of Supplement Tables B.2–B.3 and writes the Panel B data; not re-timed). Run `simulation/mc_paper.R` **after** it: the Python script also writes a Python-simulated Panel C file, and `mc_paper.R` overwrites it with the R Monte Carlo numbers cited in Supplement Figure B.3 and Table B.4. Then compile `simulation/optimal_H_theory/figure_optimal_H_theory_AB.tex` (Figure 1) and `figure_optimal_H_theory_C.tex` (the graphic of Supplement Figure B.3) with `pdflatex`. `Rscript simulation/optimal_H_theory/discrete_vs_continuous_H0.R` (seconds, base R) compares the continuous-time roots of Supplement Table B.2 with the roots on the estimator's monthly horizon grid (at most 0.42 months apart).

**Supplement Remark B.5.** `simulation/mc_remark_c3_draw.R` (a few seconds) evaluates the within-vintage and cross-vintage criteria on the first replication of design `optH_cross_R1_BO` at $\beta = 3.99$ and writes `results/mc_extensions/remark_c3_draw.csv`.

**Supplement Figures B.1 and B.2.** `Rscript helper/plot_npvs.R` writes `npvs2.eps` and `npvs3.eps` (Figure B.1) to the working folder. `simulation/plot_degenerate_alpha.R` (Figure B.2, written to `simulation/degenerate_alpha_grid.pdf`) reads the simulated sample of the scenario `base_case_vyp`: generate it first with `source("run_simulation_study.R"); run_simulation_study(scenario_ids = "base_case_vyp", generate_data = TRUE)` (Section 4.2). Neither figure is re-timed.

### 4.2 Comparison to Driessen, Lin, and Phalippou (2012) (Additional Results Table S.10)

The 19 rows of Table S.10 are the scenarios listed in `AD.BASE` at the top of `simulation/mc_appendix_d.R` (S1 = `base_case_zero_alpha`, ..., S10 = `big_n_v_50funds_alpha_stdv30_shifted_mkt8`, plus their `_additive` twins), defined in `config/simulation_scenarios.yaml`. Generate their simulated samples with `source("run_simulation_study.R"); run_simulation_study(scenario_ids = <those ids>, generate_data = TRUE)`, which calls `simulation/simulation_multifactor.R` and writes to `simulation/data_prepared_sim/` (about 7.3 GB). `simulation/mc_appendix_d.R` then re-estimates them with the paper's estimator (~38 min) and writes `results/mc_step4/appendix_d_summary.csv`, which is included. `simulation/mc_paper.R` builds Table S.10 from that file.

### 4.3 Empirical application (licensed Preqin data)

Run in this order:

1. `empirical/prep_preqin.R` (raw export in `empirical/data_in/`): writes the main sample `empirical/data_prepared_2026_c/` and the robustness samples `_allfunds`, `_fwmean`, `_fwdrop`. Then run `empirical/prep_nav_threshold.R` (default threshold 0.20), which writes `empirical/data_prepared_2026_c_navtrim20/`.
2. `run_empirical_study.R`: in R, `source("run_empirical_study.R"); run_empirical_study()` runs all 52 active scenarios of `config/empirical_scenarios.yaml`. From the shell, `Rscript run_empirical_study.R <scenario_id> ...` runs selected ones. Writes result caches to `results/data_out_2026-emp-c[-allfunds|-navtrim20|-ff5]/`. **About 5 h wall-clock** on 12 cores.
3. `results/analyze_empirical_results.R` (~1 min): runs `results/analyze_result.R` on every cache folder and writes the inference and cross-validation summaries that the later steps read. A folder without current results is reported and skipped. For the Fama–French results, run it a second time as `Rscript results/analyze_empirical_results.R --prefix=ff5_factors_preqin_ results/data_out_2026-emp-c-ff5`.
4. `results/export_g1_g2_tables.R`: writes the L2 and $U_{v,H}$ data files in `results/figures_bovc_us_g1/` and, through `results/plot_empirical_estimates.R`, Additional Results Figures S.3–S.5. It skips the $L_1$ tables, which are not exhibits of the paper, if the `*_l1` scenarios have no current results.
5. `results/empirical_extensions.R` (~2 min): the extended empirical diagnostics in `results/figures_bovc_us_g1/extensions/` (direct $c_v=0$ test, first-order shared-shock bias estimates, empirical plug-in $\widehat{H}_0^\ast$, optimal-proxy Path-IV and Path-CUE, scale-normalized $\breve{U}_{v,H}$ profiles, vintage-level $\hat\beta_v$ and weight decomposition, lag-0 vs. HAC SE decomposition, 2D Path-IV AR surfaces, log-linear deflator estimates, and the Buyout FW bootstrap boundary audit).
6. `results/empirical_iv.R` (IV roots, matched-vintage jackknife SEs, AR sets; Additional Results Table S.14), `results/vc_alpha_diagnostic.R`, and `results/calendar_vs_index_shac.R` (~1 min) with `results/calendar_vs_index_unorm.R` (~1 min; the two-step $\breve{U}_{v,12.5}$ tests): Additional Results Section S.5. `results/horizon_invariance_test.R` (~30 s) and `results/horizon_invariance_tables.R` (Supplement Table C.1).
7. `results/empirical_g1_score_sets.R` (~50 s): the null-score sets of the zero-abnormal-return estimators (main Table 2). `results/exploratory/P1_plugin_H_empirical.R` (~40 s): the empirical duration match of Section 3.2 and the horizon rules that main Table 2 and Supplement Figure D.1 read (`results/pillar3_exhibits.R` also checks against it). It loads function definitions from `results/empirical_g1_unorm.R`. Run on its own, that script writes `G1_empirical_unorm.csv` (the $q^5$ two-step values that Additional Results Section S.7 compares against); run as `Rscript results/empirical_g1_unorm.R ff5`, it writes `G1_empirical_unorm_ff5.csv` (the two-step headline with Fama–French factors, Section S.7). Both scripts write to `results/figures_bovc_us_g1/extensions/`.
8. `results/main_exhibits_u.R`: Supplement Figure D.1 and Additional Results Tables S.12, S.15 and S.16.
9. `results/make_upgraded_exhibits.R`: with the empirical results present, also Supplement Table C.15 (whose Panel B is empirical), Supplement Tables D.4 and D.5, and Additional Results Table S.13. (`results/plot_ar2d_figure.R` draws a two-dimensional AR figure that is not an exhibit of the current paper.)
10. `results/step5_diagnostics.R`, `results/fw_imputation_sensitivity.R`, `results/robustness_samples.R`, `results/appendix_e_cv_folds.R`, and `results/table_published_estimates.R`: Additional Results Tables S.17–S.24 and Figure S.2.
11. `results/ff5_exhibits.R` (after steps 3 and 4): Additional Results Section S.7 (Tables S.25–S.28, Figures S.6–S.8), the empirical estimates with Fama–French factors (scenarios `ff5_*` and `u_ff5_*`) next to the $q^5$ estimates. Writes `results/figures_bovc_us_ff5/`.
12. **The trade-off curve.** `results/pillar3_exhibits.R` (~1 min): the curve $\hat\beta(\alpha)$ with pointwise Wald bands, the break-even abnormal return and its null-score set, the joint fit, and the Proposition 3 diagnostics; writes `results/figures_bovc_us_g1/pillar3/pillar3_summary.csv` and `pillar3_curves.csv`. `results/pillar3_scoreset_extent.R` (~10 s): the null-score test of a unit loading beyond the abnormal-return grid, up to the $\pm 24\%$ a year bounds of $\Theta$, and the full-loading score statistic at zero abnormal return (the figures in the notes to main Table 3 and behind Section 3.4's statement that the score statistic levels off). `results/exploratory/A1_propA_check.R` (~1 min): the first-order geometry of Proposition 3 against the sample criteria. Then `results/pillar3_figure.R` (seconds): main Table 3 and Figure 2. The scripts in `results/exploratory/` load the sample with `results/exploratory/common_load.R`.
13. **Horizon, Buyout robustness and the J-curve checks.** `results/empirical_horizon_weights.R` (~1 min): the empirical duration match under net and gross flows and four vintage weightings (Supplement Table D.1). `results/empirical_buyout_robustness.R` (~6 min): the Buyout loading, score test, break-even and set lower end for the all-funds and NAV-20 samples, terminal-NAV write-downs and every single-vintage deletion (Supplement Table D.2). `results/empirical_sign_lemma.R` (~30 s): the J-curve identity and pair curvatures on Preqin (numbers in Supplement Section B.11; Additional Results Table S.11). `results/exploratory/breakeven_sensitivity.R bw` (~2 min) and `profile`: the bandwidth sensitivity of the Buyout break-even sets and the null-referenced sets (Supplement Sections C.5 and D.2).
14. `results/jbes_main_exhibits.R` (main Tables 1–2, Supplement Table C.12) and `results/jbes_supp_exhibits.R` (Supplement Tables D.1–D.3 and Additional Results Table S.11, with the Monte Carlo tables of Section 3).

Without a license, `run_synthetic_verification.R` and `helper/test_jive_pathiv_extensions.R` exercise the estimation, horizon-selection, Path-IV/CUE, and inference code on synthetic panels (Section 3).

---

## 5. Exhibit map

Supplement Tables A.1, A.2 and B.1 and Additional Remarks Table R.1 are written in the manuscript source and contain no computed results. The insurance application in the Additional Results companion (Section S.8, Table S.29) is not part of this archive.

| Exhibit | Script | Section |
| :--- | :--- | :---: |
| Main Table 1 | `results/jbes_main_exhibits.R` | 4.1 |
| Main Table 2 | `results/jbes_main_exhibits.R` | 4.3 |
| Main Table 3, Figure 2 | `results/pillar3_figure.R` | 4.3 |
| Main Figure 1 | `simulation/optimal_H_theory/figure_optimal_H_theory_AB.tex` | 4.1 |
| Supplement Figure B.1 | `helper/plot_npvs.R` | 4.1 |
| Supplement Figure B.2 | `simulation/plot_degenerate_alpha.R` | 4.1 |
| Supplement Tables B.2–B.3 | `simulation/optimal_H_theory/verify_optimal_H_regimes.py` | 4.1 |
| Supplement Figure B.3 | `figure_optimal_H_theory_C.tex`, wrapper from `results/jbes_supp_exhibits.R` | 4.1 |
| Supplement Tables B.4, C.4, C.16 | `simulation/mc_paper.R` | 3, 4.1 |
| Supplement Table C.1 | `results/horizon_invariance_tables.R` | 4.3 |
| Supplement Tables C.2, C.3, C.5, C.15, D.4, D.5 | `results/make_upgraded_exhibits.R` | 3, 4.3 |
| Supplement Tables C.6–C.11, C.13, C.14, D.1–D.3; Additional Results Table S.11 | `results/jbes_supp_exhibits.R` | 3, 4.3 |
| Supplement Table C.12 | `results/jbes_main_exhibits.R` | 3 |
| Supplement Figure D.1 | `results/main_exhibits_u.R` | 4.3 |
| Additional Results Table S.1 | `simulation/mc_v400_table.R` | 3 |
| Additional Results Tables S.2, S.13 | `results/make_upgraded_exhibits.R` | 3, 4.3 |
| Additional Results Tables S.3–S.10; Figure S.1 | `simulation/mc_paper.R` | 3, 4.2 |
| Additional Results Tables S.12, S.15, S.16 | `results/main_exhibits_u.R` | 4.3 |
| Additional Results Table S.14 | `results/empirical_iv.R` | 4.3 |
| Additional Results Figures S.3–S.5 | `results/export_g1_g2_tables.R` | 4.3 |
| Additional Results Table S.17 | `results/fw_imputation_sensitivity.R` | 4.3 |
| Additional Results Table S.18 | `results/robustness_samples.R` | 4.3 |
| Additional Results Tables S.19–S.22; Figure S.2 | `results/step5_diagnostics.R` | 4.3 |
| Additional Results Table S.23 | `results/appendix_e_cv_folds.R` | 4.3 |
| Additional Results Table S.24 | `results/table_published_estimates.R` | 4.3 |
| Additional Results Tables S.25–S.28; Figures S.6–S.8 | `results/ff5_exhibits.R` | 4.3 |

---

## 6. Directory structure

```text
jbes_replication/
├── README.md, .here
├── run_synthetic_verification.R        # quick end-to-end check (Section 3)
├── run_empirical_study.R               # empirical estimation driver (licensed data)
├── run_simulation_study.R              # simulated samples for Additional Results Table S.10 and Supplement Figure B.2
├── estim_model_optimized.R             # estimation engine of the empirical pipeline and the Table S.10 study
├── config/                             # mc_designs.yaml (Monte Carlo designs), empirical_scenarios.yaml, simulation_scenarios.yaml
├── helper/                             # estimators, Path-IV/CUE & scale-normalized extensions, Bartlett sandwich, fixed-b tables
├── empirical/                          # public q5 and Fama–French factors, aggregate funnel counts, preparation scripts
├── simulation/                         # Monte Carlo generators (core, extensions, G/HG1/AG suites), driver, analysis, exhibits; optimal_H_theory/
│   └── data_out_mc/                    # included summary.rds, d0/d0.rds, se_study/se_study.rds
├── results/                            # exhibit scripts; mc_step4/ and mc_extensions/ precomputed simulation CSVs
│   └── exploratory/                    # common_load.R, the empirical scripts that use it, and the break-even checks
└── output/                             # synthetic verification output
```
