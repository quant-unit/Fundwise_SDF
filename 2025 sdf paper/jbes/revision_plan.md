# JBES revision plan: round 3

*Created:* 2026-11-29
*Branch:* `revision-2026`, HEAD `ef3eca0`, in sync with `origin/revision-2026`. Neon's three revision commits (`cb580dc`, `74fc852`, `ef3eca0`) are pushed.
*Scope:* this plan records two mock JBES referee reviews and the decisions taken since.
- Round 1 reviewed `210a478`.
- Round 2 reviewed Neon's revision at `ef3eca0`.
- The plan also records the choice of headline estimator and everything left to do before submission.
- It replaces the "next steps" parts of `opus_55_revision_plan.md`. That file stays as the record of what Neon did.

*Companion files:*
- `opus_55_revision_plan.md` (Neon's plan and log)
- `jbes_revision_plan.md`
- `jbes_referee_revision_plan.md`

*Table numbers:* follow the compiled main text at `ef3eca0`. The empirical tables are Table 5 (`tab:u_l2_beta`, single-factor) and Table 6 (`tab:u_l2_alpha_beta`, joint α–β); Table 3 is the Monte Carlo horse race. My round-2 chat report called the empirical tables "Table 2/3", following the old numbering.
*Line numbers:* unless stated otherwise, `sdf_paper.tex:NNN` refers to `2025 sdf paper/tex/sdf_paper.tex` at `ef3eca0`, and "supplement" means `2025 sdf paper/tex/sdf_paper_online_appendices.tex` at `ef3eca0`.

---

## 0. Where we stand

Round 1 recommended major revision. Neon then fixed every text error and added a lot of substance:
- the Path-IV estimator;
- a remark on heterogeneity targets;
- the ridge combination α + βF̄;
- two-tier inference;
- a functional-form Monte Carlo;
- the scale-normalized estimator Ŭ;
- a direct test for shared shocks.

Round 2 found that the revision overcorrected. The paper now carries five estimators, two deflators and four inference procedures. About ten headline claims are contradicted by the paper's own result files (Section 3).

The authors' choice of headline is **Ŭ_{v,12.5}**, because it carries both novelties: pair products and scale-normalized duration matching. That choice is defensible on the evidence, but only after three validation gates pass (Section 2). If they fail, the fallback headline is **U_{v,0}**.

| Area | Status |
|---|---|
| Round-1 text errors E1–E10, including the blind-review leak | Fixed. One leftover nit and one internal path; see Section 4. |
| Round-1 major points M1–M8 | Mostly addressed. Five are reopened in a new form; see Section 6. |
| Headline estimator | **Decided 2026-11-29 (Q7, option b):** two-step Ŭ_{v,12.5}, kept after G1 although G1 failed as pre-registered. Disclose that the decision came after G1. G3 check: H stays fixed at 12.5. |
| Gate G2 (heterogeneity) | **Done 2026-11-29.** The direct test is a joint specification test, and VC shared shocks cannot be told apart from large β-heterogeneity. U_{v,0} and L2 overstate VC either way. |
| Inference rule | **Decided 2026-11-29 (D4, Q8):** null-score fixed-b HAC tests, with the first-step correction, for β = 0, β = 1 and lower bounds; approximate Wald intervals with the corrected HAC SE for width; full score sets in the supplement. |
| Round-2 findings R2-1 to R2-11 | Open (Section 3). G1 and G2 have settled the evidence for R2-1 and R2-2; the text changes are still to do. |
| Smaller fixes S1–S14 | Open (Section 4). |
| Clean rerun, provenance, packaging | Open (Phase 5, Section 7). |

---

## 1. Decisions

### D1. Headline estimator: Ŭ_{v,12.5} (confirmed 2026-11-29, after G1)
- **Decided by the authors on 2026-11-29.** The reason is the story: one estimator family carries both novelties.
- **Ŭ_{v,H} nests U_{v,0} at H = 0.** The paper can present a single family:
  - pair products remove idiosyncratic finite-pool noise;
  - scale-normalized compounding to the duration-matched horizon removes first-order shared-shock bias;
  - the direct test tells readers when the horizon matters.
- **Evidence for it:**
  - In the horse race (`r_project/results/mc_extensions/A1_horse_race.csv`), Ŭ_{12.5} has lower RMSE than U_{v,0} in all 8 designs where (X) holds. This includes the 3 designs without shared shocks (e.g. Buyout core 0.080 vs 0.088). Caveat: this is the oracle version, with the reference set to the true β (see G1).
  - In the data, the reference choice barely moves Ŭ_{12.5}: by 0.007–0.026 (Section 9, Table N2).
  - In the data, Ŭ is flat over 10–15 years (Section 9, Table N2).
- **Conditions:** it stays the headline only if gates G1–G3 pass. If not, the headline reverts to U_{v,0}, and horizon selection becomes theory plus diagnostics.
- **Buyout optics to weigh before locking D1.** In Buyout the direct test does not reject, yet two-step Ŭ_{12.5} gives 1.249 (EW) / 1.354 (FW).
  - FW then sits above L2 (1.224), the benchmark the paper says is biased upward.
  - The test of β = 1 is borderline under G4 Option A.
  - This is defensible if explained, since the Buyout estimates are within about one SE across criteria. Q6 records the alternative.

### D2. What the headline number means
- α ≡ 0. The single-factor estimate is a **total excess-return loading** (≈ β + α/F̄), not a pure risk exposure.
- Vintage weights q_v = 1.
- Both EW and FW columns stay. They answer different questions: the average fund versus the average dollar.
- The reference parameter is **open (Q5)**. Two-step θ_ref = β̂_{U,0} is the feasible version currently used on the data. Fixed θ_ref = (0, 1) is the version the Monte Carlo currently validates.

### D3. Main empirical table (replaces Table 5, `tab:u_l2_beta`)
- **Rows:** Buyout EW, Buyout FW, VC EW, VC FW.
- **Columns:**

| L2 (benchmark) | U_{v,0} | **Ŭ_{12.5}** (SE, 95% CI) | Path-IV (SE) | Direct test (√Û_0, p) | N_eff |
|---|---|---|---|---|---|

- **Reporting rule:**
  - If the direct test does not reject (Buyout), the headline is the answer, and Path-IV confirms it.
  - If it rejects (VC), report Ŭ_{12.5}, U_{v,0} and Path-IV as a range. Say that the data cannot tell shared shocks from vintage heterogeneity, unless G2 shows otherwise, and do not pick a point inside the range.
- The horizon-profile figure (`figure_E1_beta_profiles`) can stay in the main text as a diagnostic. The full horizon table (current Panel A) moves to the supplement.

### D4. Inference rule (decided 2026-11-29: Option B, after G1)
- **Decision (final, 2026-11-29).** The same rule applies to every series and horizon:
  - **Tests.** Tests of β = 0 and β = 1, and the 95% lower bound, come from the null-evaluated fixed-b Bartlett HAC score test with the first-step correction.
  - **Intervals.** Interval width is the Wald interval β̂ ± c_KV(b) × SE_HAC,corrected, labelled approximate. G1 shows it over-rejects under strong shared or calendar shocks (13–27%).
  - **Score sets.** The full score sets go in the supplement, stated as unbounded above.
  - **Disclosure.** Both choices (Q7 and Q8) were made after the G1 and score-set results, and the paper must say so.
  - **What the text must explain.** For Buyout, the score test rejects β = 1 (p = 0.022 EW, 0.014 FW) while the approximate Wald interval just includes it ([0.97, 1.53], [0.97, 1.73]). The reason is that the Wald interval uses the score variance at the estimate and is symmetric, while the score test uses the variance at the null value. Since the score test is conservative in the Monte Carlo, its rejection is the stronger evidence.
- The text below is the pre-G1 reasoning, kept for the record.
- **Recommendation:** one rule for every series and horizon. Use the fixed-b Bartlett HAC Wald test (S = ⌈1.3√V⌉, KV05 critical values), with no switching between tiers.
- **Alongside it:** report null-evaluated fixed-b score p-values for β = 0 and β = 1. That test has the best size in the Monte Carlo. Report p-values only, not inverted sets (see R2-8).
- **Update after G1:** the plug-in Wald test fails G1(iii) in three designs. The null-score test passes in all ten (X) designs (0.7–5.6%). The recommendation therefore moves to Option B; see Q7.

### D5. Moved to the supplement (or dropped)
- Raw U_{v,H} horizon profiles at every horizon.
- The full seven-horizon joint (α, β) table and the 2D AR figure. A compact Table 6 (α + βF̄ plus the honest ridge statement of R2-5) stays in the main text, because referees will ask why α = 0 is imposed (see Phase 3).
- The log-linear deflator.
- HC3, wild bootstrap and null-score confidence sets.
- The block bootstrap.
- Inception AR sets (P).
- Path-CUE: **drop it**, or keep one supplement line. Its RMSE is 1.5–7× Path-IV's in A1.

---

## 2. Validation gates (run before rewriting the text)

### G1. Test the feasible Ŭ in the Monte Carlo
**Problem.**
- The Monte Carlo normalizes at the true β. `fit.u.norm` defaults to `ref = c(MKT = 1)` (`r_project/helper/jive_pathiv_extensions.R:351`), called at `r_project/simulation/mc_extensions.R:98`, and every A1 design has β₀ = 1.
- The data use the two-step reference β̂_{U,0}.
- The horse-race table reports no rejection rates for Ŭ.

**Tasks.**
- [ ] Add a two-step option: for each draw, first estimate β̂_{U,0}, then fit Ŭ with `ref = β̂_{U,0}`. Keep the fixed-reference fit for comparison.
- [ ] Run every A1 design with the two-step option:
  - `core_BO`, `core_VC`, `het_time`;
  - `m4_shared`, `m4_shared2`, `m4p_shared2`, `u_vc_shared`;
  - the calendar design `cal_R3b_*`;
  - Design A′ at V = 25 and V = 100.
- [ ] Add at least one design with β₀ ≠ 1, so that the fixed reference (0, 1) is not the truth. `m7_beta2` already exists; consider also β₀ = 1.5 with shared shocks.
- [ ] Report Ŭ at H = 10, 12.5 and 15. For each, give bias, SD, RMSE, and the 5% rejection rate of the fixed-b HAC Wald test and of the null-score test.
- [ ] Check whether SEs that ignore the first step are adequate. If they are not, use a stacked or delta-method SE.
- [ ] On the data, compute two-step SEs and null-score p-values for β = 1 for Ŭ_{12.5}. So far these exist only for raw U_{v,12.5} (FW lag-0 score p = 0.097) and for the reference-1 fit.
- [ ] Add raw U_{v,12.5} and U_{v,15} as columns in the horse-race table (`results/make_upgraded_exhibits.R` → `exhibits_v2/table_mc_horse_race.tex`). They were computed but left out (R2-3).

**Proposed pass criteria** (fix these before running, not after):
- (i) Two-step Ŭ_{12.5} has |bias| ≤ 0.03 in every design where (X) holds, including the β₀ ≠ 1 design.
- (ii) Its RMSE is no worse than U_{v,0}'s in the designs without shared shocks.
- (iii) Its Wald rejection rate is:
  - ≤ 8% in the designs without shared shocks (`core_BO`, `core_VC`, `het_time`, `m7_beta2`). For comparison, U_{v,0} gets 4.6% / 6.4% in the cores.
  - ≤ 10% in the independent shared-shock designs (`m4_shared`, `m4_shared2`, `u_vc_shared`, and the new β₀ = 1.5 shared-shock design).
  - ≤ 15% in the persistent and calendar designs (`m4p_shared2`, `cal_R3b_BO`), where strong cross-vintage dependence at V = 25 is hard for a plug-in test. Report these next to the Path-IV AR test (2.7% / 6.0%) and the inception AR test (12.7% / 19.2%) in the same designs. The Path-IV numbers show the 10% bar is attainable, so 15% is a concession to plug-in Wald, not a ceiling for every test.

**If G1 fails:** the headline reverts to U_{v,0} (D1), and Ŭ is reported as a robustness check.

### G1 result (run 2026-11-29)
*Code:* `r_project/simulation/mc_g1_feasible_unorm.R` (uncommitted at the time of the run) and `r_project/results/empirical_g1_unorm.R`.
*Outputs:* `results/mc_extensions/G1_feasible_unorm.csv` (summary), `G1_feasible_unorm_draws.csv` (per draw), `G1_feasible_unorm.log`, and `results/figures_bovc_us_g1/extensions/G1_empirical_unorm.csv`.
*Reproduction check:* the script reuses A1's seeds. U_{v,0}, the oracle Ŭ_{12.5} and Path-IV reproduce A1's bias and RMSE to the reported digits; for example, `u_vc_shared` gives +0.249/0.406, −0.012/0.259 and +0.033/0.358.

**Monte Carlo: two-step Ŭ_{12.5}**

| Design | β₀ | U_{v,0} bias / RMSE | Ŭ oracle bias | **Ŭ two-step bias / RMSE** | Wald HAC (corrected) | Null-score HAC (corrected) | U_{v,0} Wald |
|---|---|---|---|---|---|---|---|
| core_BO | 1 | −0.003 / 0.088 | +0.001 | +0.001 / 0.080 | 4.0% (4.0%) | 1.0% (0.7%) | 5.3% |
| core_VC | 1 | −0.014 / 0.114 | −0.005 | −0.005 / 0.107 | 5.3% (6.0%) | 2.7% (2.3%) | 6.7% |
| het_time_BO | 1 | −0.014 / 0.084 | −0.009 | −0.009 / 0.081 | 3.7% (4.0%) | 3.7% (3.0%) | 4.0% |
| m7_beta2 | 2 | +0.001 / 0.097 | +0.002 | +0.004 / 0.094 | 7.3% (7.3%) | 1.0% (1.0%) | 7.3% |
| m4_shared | 1 | +0.038 / 0.133 | −0.002 | −0.001 / 0.114 | 5.7% (6.0%) | 1.0% (1.3%) | 7.0% |
| m4_shared2 | 1 | +0.137 / 0.251 | −0.007 | −0.007 / 0.177 | 7.0% (8.7%) | 2.3% (1.3%) | 11.0% |
| u_vc_shared | 1 | +0.249 / 0.406 | −0.012 | −0.013 / 0.268 | **12.4% (13.2%)** | 2.0% (1.6%) | 20.8% |
| b15_shared2 | 1.5 | +0.059 / 0.222 | −0.037 | **−0.040** / 0.205 | 9.7% (**11.3%**) | 1.0% (1.0%) | 8.0% |
| m4p_shared2 | 1 | +0.116 / 0.319 | −0.012 | −0.007 / 0.276 | 13.0% (13.7%) | 4.3% (3.0%) | 15.3% |
| cal_R3b_BO | 1 | +0.108 / 0.414 | +0.013 | +0.024 / 0.391 | **27.2% (26.8%)** | 6.4% (5.6%) | 32.8% |
| Design A′, V = 25 | 1 | +0.304 / 0.456 | +0.289 | +0.317 / 0.471 | 59.2% (57.6%) | 16.8% (18.0%) | 61.2% |
| Design A′, V = 100 | 1 | +0.283 / 0.308 | +0.279 | +0.296 / 0.324 | 84.0% (77.5%) | 48.0% (64.0%) | 81.5% |

**Against the pass criteria fixed before the run** (bold cells above are the failures):

- **(i) |bias| ≤ 0.03 in every design where (X) holds.**
  - Passes in 9 of 10. Fails in `b15_shared2` (−0.040; the oracle gives −0.037).
  - With β₀ = 1.5, the zero-bias horizon is shorter than 12.5 years: bias is +0.015 at 10 years and −0.112 at 15. That fits Proposition 2(i): the root shrinks as the return rate rises.
- **(ii) RMSE no worse than U_{v,0} without shared shocks.** Passes in all 4 designs (e.g. 0.080 vs 0.088).
- **(iii) Wald rejection ≤ 8% / 10% / 15%.**
  - Passes in all 4 designs without shared shocks (4.0–7.3%), in `m4_shared` and `m4_shared2`, and in `m4p_shared2` (13.7% against a bar of 15%).
  - Fails in `u_vc_shared` (13.2%), in `b15_shared2` (11.3% corrected; 9.7% uncorrected) and in `cal_R3b_BO` (26.8%).

**Verdict as pre-registered: G1 fails.** It fails (i) in one design and (iii) in three. The pre-registered fallback is the U_{v,0} headline.

**But the fallback fails the same checks by wider margins:**
- U_{v,0}'s Wald test rejects 20.8% in `u_vc_shared` and 32.8% under calendar shocks.
- Its bias is +0.04 to +0.25 in every shared-shock design.
- The failures are about plug-in Wald inference under strong shared or calendar shocks, which affects every quadratic estimator.

This decision belongs to the authors (Q7).

**Other findings:**
- **Feasible ≈ oracle in the Monte Carlo.** Bias differs by ≤ 0.011 and RMSE by ≤ 0.009. This holds even in `m7_beta2`, where the fixed reference (0, 1) is wrong (bias +0.002 fixed vs +0.004 two-step). So R2-1's reference problem is not a Monte Carlo problem. The reference's large effect in the data at H = 5 (0.2–0.4) points to vintage heterogeneity, which makes G2 more important.
- **The first-step correction is immaterial.** SE/SD is unchanged (e.g. 0.80 → 0.80 in `core_BO`), and corrected rejection rates move by ≤ 1.6 points. The uncorrected SE is adequate.
- **The null-score fixed-b HAC test controls size in all 10 designs where (X) holds** (0.7–5.6% corrected). It is conservative, often at 1–3%. It is the only procedure that would pass (iii) everywhere.
- **Ranking:**
  - Ŭ two-step beats Path-IV in RMSE in 9 of 10 (X) designs; Path-IV wins only in `core_BO`, 0.076 vs 0.080.
  - Raw U_{v,12.5} still beats Ŭ in `u_vc_shared` (0.252 vs 0.268) and `cal_R3b_BO` (0.361 vs 0.391), and ties in `m4p_shared2`.

**Data: two-step Ŭ_{12.5}** (`G1_empirical_unorm.csv`; first-step-corrected values in brackets)

| Series | Ŭ_{12.5} | SE HAC | SE iid | β = 1: Wald HAC p | β = 1: lag-0 Wald p | β = 1: null-score HAC p |
|---|---|---|---|---|---|---|
| Buyout EW | 1.249 | 0.093 [0.101] | 0.112 [0.122] | 0.058 [0.077] | 0.035 | 0.039 [0.023] |
| Buyout FW | 1.354 | 0.122 [0.136] | 0.146 [0.161] | 0.044 [0.063] | 0.024 | 0.023 [0.015] |
| VC EW | 1.323 | 0.390 [0.381] | 0.236 [0.231] | 0.509 [0.501] | 0.185 | 0.538 [0.419] |
| VC FW | 1.518 | 0.448 [0.434] | 0.273 [0.265] | 0.366 [0.352] | 0.071 | 0.451 [0.292] |

- **The two tests disagree on Buyout.** The corrected Wald test does not reject β = 1 (p = 0.077 / 0.063). The null-score test does reject (p = 0.023 / 0.015 corrected). Because the score test is conservative in the Monte Carlo (0.7–1.0% in `core_BO`), its rejection is the stronger evidence. Under a score-test rule, "Buyout's total loading exceeds 1" becomes a finding.
- **The two-step SEs differ from the reference-1 ones** used earlier in G4 (0.093 vs 0.087 for EW HAC).

### Score-set check (run 2026-11-29, after the Q7 decision)
*Code:* `r_project/results/empirical_g1_score_sets.R`. *Outputs:* `results/figures_bovc_us_g1/extensions/G1_score_sets.csv` (summary) and `G1_score_sets_grid.csv` (401-point grid over the feasible interval).

The null-score fixed-b HAC test was inverted for two-step Ŭ_{12.5}, with the first-step correction, and for U_{v,0}:

| Series | U_{v,0} 95% score set | Ŭ_{12.5} 95% score set (corrected) | p(β = 1), Ŭ_{12.5} corrected |
|---|---|---|---|
| Buyout EW | [−1.000, −0.376] ∪ [0.810, 1.472] ∪ [2.471, 3.994] | [1.048, 3.994] | 0.022 |
| Buyout FW | [−1.000, −0.451] ∪ [0.860, 1.572] ∪ [2.383, 3.994] | [1.085, 3.994] | 0.014 |
| VC EW | [−1.000, 3.994] | [−1.000, −0.313] ∪ [0.523, 3.994] | 0.41 |
| VC FW | [−1.000, 3.994] | [−1.000, −0.713] ∪ [0.461, 3.994] | 0.29 |

- **No islands for Buyout.** The far-away pieces seen for U_{v,0} do not appear for Buyout Ŭ_{12.5}: its set is one piece. VC keeps a small island at the lower edge.
- **But no upper bound.** In all four series the set runs to the box edge (3.994).
  - The Buyout p-values plateau at 0.06–0.16 for β ≥ 2 and never drop below 0.05; VC's stay at 0.23–0.41.
  - The cause: at large β the mean score and its HAC SE grow together, so the t-ratio levels off.
- **So the score rule is informative only for tests of specific values and lower bounds.** It shows that Buyout's loading exceeds about 1.05, and it rejects β = 1. It cannot bound β from above.
- **Refinement of D4, approved 2026-11-29 (Q8 a):**
  - Tests of β = 0 and β = 1, and lower bounds, come from the null-score test.
  - Interval width comes from the Wald interval with the first-step-corrected HAC SE, labelled approximate. It over-rejects only under strong shared or calendar shocks (G1). Approximate 95% intervals (fixed-b critical values 2.790 for Buyout and 2.867 for VC): Buyout EW [0.97, 1.53], Buyout FW [0.97, 1.73], VC EW [0.23, 2.42], VC FW [0.27, 2.76].
  - The full score sets go to the supplement, stating plainly that they are unbounded above.
- **R2-8 refined.** The hard-coded Buyout EW interval "[0.81, 1.48]" is the middle piece of a three-piece computed set. The FW interval "[0.85, 1.65]" matches no computed set: the middle piece is [0.860, 1.572].

### G3 check: plug-in horizon vs fixed 12.5 years (run 2026-11-29)
*Code:* `r_project/simulation/mc_g3_plugin_H.R`. It uses the same seeds as G1. *Outputs:* `results/mc_extensions/G3_plugin_H.csv`, `G3_plugin_H_draws.csv` and `G3_plugin_H.log`.

For each draw: compute the plug-in Ĥ0* from β̂_{U,0} (clipped to 5–20 years), then fit two-step Ŭ at that horizon.

| Design | β₀ | Ĥ0* median (10th–90th pct.) | Plug-in bias / RMSE | Fixed 12.5 bias / RMSE | Wald, corrected (plug-in vs fixed) | Null-score, corrected (plug-in vs fixed) |
|---|---|---|---|---|---|---|
| core_BO | 1 | 12.9 (12.3–13.5) | +0.002 / 0.080 | +0.001 / 0.080 | 4.3% vs 4.0% | 0.7% vs 0.7% |
| core_VC | 1 | 13.0 (12.4–13.7) | −0.002 / 0.109 | −0.005 / 0.107 | 6.0% vs 6.0% | 1.7% vs 2.3% |
| het_time_BO | 1 | 11.0 (10.6–11.4) | −0.010 / 0.081 | −0.009 / 0.081 | 4.3% vs 4.0% | 3.0% vs 3.0% |
| m7_beta2 | 2 | 9.6 (8.3–10.6) | +0.003 / 0.095 | +0.004 / 0.094 | 6.7% vs 7.3% | 1.0% vs 1.0% |
| m4_shared | 1 | 12.7 (11.8–13.5) | −0.001 / 0.119 | −0.001 / 0.114 | 6.0% vs 6.0% | 1.3% vs 1.3% |
| m4_shared2 | 1 | 12.3 (10.8–13.6) | +0.008 / 0.204 | −0.007 / 0.177 | 11.0% vs 8.7% | 1.0% vs 1.3% |
| u_vc_shared | 1 | 11.8 (9.7–13.8) | +0.049 / 0.364 | −0.013 / 0.268 | 21.6% vs 13.2% | 1.6% vs 1.6% |
| b15_shared2 | 1.5 | 11.3 (9.3–12.5) | +0.002 / 0.237 | −0.040 / 0.205 | 12.7% vs 11.3% | 1.0% vs 1.0% |
| m4p_shared2 | 1 | 12.4 (10.3–14.2) | +0.007 / 0.314 | −0.007 / 0.276 | 17.3% vs 13.7% | 2.3% vs 3.0% |
| cal_R3b_BO | 1 | 12.3 (9.9–14.3) | +0.036 / 0.415 | +0.024 / 0.391 | 28.0% vs 26.8% | 4.4% vs 5.6% |

- **Fixed 12.5 years wins.**
  - The plug-in removes the β₀ = 1.5 bias (−0.040 → +0.002).
  - But the estimated horizon is noisy, so RMSE rises in all five shared-shock designs (by 6–36%).
  - Wald size also gets worse (e.g. 13.2% → 21.6% in `u_vc_shared`).
  - Without shared shocks, the two are equivalent.
- **Recommendation:** keep the G3 rule (H = 12.5 fixed in advance). Report the plug-in Ĥ0* (11.5–12.3 years in the data) as corroboration. State the β₀ = 1.5 bias (−0.040) as a limitation: when the true loading is well above 1, the zero-bias horizon is shorter than 12.5 years (9.6 years at β₀ = 2).

### G2. Shared shocks versus vintage heterogeneity
**Problem.**
- Ŭ's horizon pull acts on any positive level of U_{v,0}.
- The paper's own Remark `rem:heterogeneity_target` (`sdf_paper.tex:397–406`) implies Û_0 > 0 under vintage heterogeneity, or under a wrong α = 0, even when c_v = 0.
- So both the direct test and Ŭ's VC adjustment may be reacting to heterogeneity rather than to shared shocks (R2-2).

**Tasks.**
- [ ] Add designs with vintage-varying β_v and c_v = 0. This may need a per-vintage β option in `r_project/simulation/mc_generate.R`.
  - (a) **Dot-com block:** β_v = 2 for vintages 1993–1997 and β_v = 1 otherwise, on the VC calendar.
  - (b) **Random:** β_v ~ N(1, 0.3²), independent across vintages, on both calendars.
- [ ] For L2, U_{v,0}, Ŭ_{12.5} and Path-IV, report the bias against two targets:
  - the weighted target of eq. `heterogeneity_target` (weights q_v A² J_v J_v′);
  - the simple average of β_v.
- [ ] Report the direct test's rejection rate under pure heterogeneity.
- [ ] Record √Û_0 per commitment under pure heterogeneity (deal-unit √U divided by 15), and compare it with VC's empirical 0.29–0.34. This shows whether plausible heterogeneity alone can produce VC's U level.

**How to read the results.**
- If the direct test rejects often under pure heterogeneity, call it a **specification test**, not a shared-shock test, everywhere in the paper.
- If Ŭ stays near U_{v,0}'s target, the VC story can read "shared shocks or heterogeneity".
- If Ŭ moves away, the paper must say that the VC adjustment assumes the positive U level comes from shared shocks.

### G2 result (run 2026-11-29)
*Code:* `r_project/simulation/mc_g2_heterogeneity.R`. *Outputs:* `results/mc_extensions/G2_heterogeneity.csv`, `G2_heterogeneity_draws.csv`, `G2_heterogeneity_extra.csv`, `G2_heterogeneity_extra_draws.csv` and the logs.

*Design:* each vintage's deals are re-priced exactly at their own β_v, with c_v = 0 and the payoff noise draw kept. The core seeds are used, with 300 draws per design.
- Each estimator's *own target* is the same estimator applied to a noise-free copy of the draw.
- The "J-weighted" target is the first-order formula of Remark `rem:heterogeneity_target`.
- √Û_0 is per commitment: deal units ÷ 15.

| Design | Mean β_v | J-weighted target | √Û_0 per commitment (median) | Direct test rejection, lag-0 / HAC | Own target: L2 / U_{v,0} / Ŭ_{12.5} / Path-IV |
|---|---|---|---|---|---|
| Dot-com block (1993–97 at β = 2), VC calendar | 1.217 | 1.022 | 0.048 | 8.0% / 2.7% | 1.069 / 1.080 / 1.056 / 1.038 |
| Dot-com block, BO calendar | 1.200 | 1.019 | 0.060 | 14.7% / 6.7% | 1.074 / 1.073 / 1.050 / 1.040 |
| β_v ~ N(1, 0.3²), VC calendar | 0.996 | 0.958 | 0.072 | 20.3% / 10.0% | 1.079 / 1.078 / 1.040 / 1.019 |
| β_v ~ N(1, 0.3²), BO calendar | 0.997 | 0.956 | 0.086 | 28.0% / 15.0% | 1.081 / 1.081 / 1.039 / 1.019 |
| β_v ~ N(1, 0.6²), VC calendar | 0.993 | 0.836 | 0.155 | 57.3% / 25.0% | 1.287 / 1.279 / 1.153 / 1.079 |
| β_v ~ N(1, 1.0²), VC calendar | 0.988 | 0.568 | 0.230 | 83.3% / 37.0% | 1.633 / 1.606 / 1.372 / 1.212 |

For comparison:
- **Null size of the direct test** (A3, no shocks): 4.0–4.75% lag-0 and 1.25–2.0% HAC.
- **U levels.** Data: Buyout 0.147, VC 0.29–0.34. Shared shocks (per commitment): about 0.13 at c, 0.25 at 2c, and 0.41–0.44 at σ_W = 0.50.
- **Finite-sample bias against each estimator's own target** is at most 0.042 in absolute value for U_{v,0}, Ŭ and Path-IV. L2's is +0.07 to +0.20, the variance tilt.

**Against the reading rules:**
- **The direct test responds to heterogeneity, so it is a joint specification test.**
  - It rejects 8–28% (lag-0) under modest heterogeneity and 57–83% under SD 0.6–1.0, against 4–5% under the null.
  - The paper should call it a test of "no shared shocks *and* no vintage heterogeneity", not a shared-shock test.
- **Ŭ moves under heterogeneity, so the VC adjustment rests on an assumption.**
  - Relative to U_{v,0}'s target, Ŭ_{12.5}'s target shifts by −0.02 to −0.04 under modest heterogeneity, by −0.13 at SD 0.6, and by −0.23 at SD 1.0.
  - Under the plan's rule, the paper must therefore say that Ŭ's VC adjustment assumes the positive U level comes from shared shocks. Under β-heterogeneity it is a change of target, not a bias correction.
- **The data cannot tell the two mechanisms apart.**
  - *U level.* VC's √Û_0 (0.29–0.34) needs either shared shocks between 2c and σ_W = 0.50, or β-heterogeneity with SD around 1 or more (0.23 at SD 1.0). Buyout's 0.147 fits c-scale shocks (≈ 0.13) or heterogeneity with SD ≈ 0.6 (0.155).
  - *Ordering.* Heterogeneity with SD 1.0 reproduces the VC ordering L2 ≈ U_{v,0} > Ŭ > Path-IV (1.63 / 1.61 / 1.37 / 1.21). The steps are similar to the data's: U_{v,0} → Ŭ is −0.23 (data −0.17 / −0.22), and U_{v,0} → Path-IV is −0.39 (data −0.43 / −0.55).
  - *Vintage spread.* VC's vintage-level β̂_v have SD 0.96 / 1.05 (robust: 0.77 / 0.65; 18 vintages with an estimate). Buyout's are 0.45 / 0.46. These include estimation noise, but they do not rule out a true SD of 0.6–1.0 in VC.
- **One conclusion survives under both readings: U_{v,0} and L2 overstate VC's loading.**
  - Under shared shocks, Ŭ_{12.5} and Path-IV are close to the common β (G1).
  - Under β-heterogeneity, every pooled estimator's target lies *above* the vintage-average β (by +0.09 to +0.65 at SD 0.6–1.0). Path-IV is the closest, and U_{v,0} and L2 are the farthest.
  - Either way, VC's U_{v,0} (1.49 / 1.74) and L2 (1.93 / 2.29) are too high. The plausible range lies at or below Ŭ_{12.5} (1.32 / 1.52), with Path-IV (1.07 / 1.19) the lowest pooled estimate.
- **The first-order heterogeneity formula fails at realistic dispersion.** The J-weighted target is 0.57 at SD 1.0, against own targets of 1.2–1.6. Remark `rem:heterogeneity_target` should be labelled a local approximation and not used quantitatively.
- **An economic clarification for the text.** A random, path-independent vintage shift in *abnormal performance* (α_v with mean zero) leaves (X) intact. It is a shared shock in the paper's sense, so Ŭ's correction is valid for it. Path-dependent *loading* differences (β_v) are not. That marks the dividing line between "shared shocks" and "heterogeneity".

**Consequences for the text (feed into Phase 3 and R2-2):**
- The VC paragraph presents both readings and the robust conclusion above.
- The direct test is renamed as a joint specification test.
- The abstract and intro drop "Venture Capital's shared-shock structure" in favour of "shared shocks or vintage heterogeneity".

### G3. Fix the horizon by rule before rerunning
- [ ] State H = 12.5 as the pre-specified horizon. It comes from the constant-return duration-matching root (12.65 years under static shocks).
- [ ] Present the plug-in Ĥ0* (11.5–12.3 years for β, `sdf_paper.tex:535`) as corroboration only. Choosing H from the data per series would add a pretest.
- [ ] Show 10–15 years as sensitivity in the supplement.

**Why this matters:** in the Monte Carlo, Ŭ is very sensitive to H when the U level is high. In `u_vc_shared`, bias is −0.012 at 12.5 years and −0.151 at 15; in `m4_shared2` it is −0.007 and −0.064. In the data, the profile is flat over 10–15 years. That is consistent with the data's U level being about 2.3 times smaller: VC 0.085, against `u_vc_shared`'s 44.2 in deal units, i.e. 0.196 per commitment after dividing by 15². The horizon pull scales with the U level. But a level 2.3 times lower does not by itself explain a profile about seven times flatter: from 12.5 to 15 years the data move by −0.019, against −0.139 in `u_vc_shared`. G1 and G2 should check this.

### G4. Fix the inference rule before final tables
Options:
- **A (recommended).** Fixed-b Bartlett HAC Wald, applied uniformly, plus null-score p-values for β = 0 and β = 1.
- **B.** Null-score fixed-b test as the primary method. It has the best size in the Monte Carlo (median 3.9%), but in these data its inverted sets are not intervals: their span runs from −1 to 3.994 in all four series (R2-8).
- **C.** Switching tiers according to the direct test. Not recommended: it is a pretest, and in this revision it was applied asymmetrically between Buyout and VC (R2-8).

**Consequence to accept up front.** Under A, the test of β = 1 for Buyout Ŭ_{12.5} is borderline:
- t ≈ 2.7–3.3 against a critical value of 2.79 (EW 1.249/0.087, FW 1.354/0.108).
- These SEs come from the fit with reference 1, so the two-step SE is still needed.
- The cause is the Bartlett SE dip at 10–12.5 years, which comes from negative score autocorrelation.
- Under U_{v,0} the same test clearly does not reject (t ≈ 1.25/1.38).

Choose the rule first, then report whatever it gives.

---

## 3. Round-2 findings to fix (R2-1 to R2-11)

Each entry gives the claim and its location, the evidence (all re-derivable from the named file), and the required change.

**R2-1. The Monte Carlo validates a different Ŭ from the one applied to the data.**
- *Claims:* `sdf_paper.tex:486` says fixed and two-step references are "asymptotically equivalent". `:734` says Ŭ "eliminates the hump completely". `:487` says the H0* root is unchanged.
- *Evidence:*
  - The Monte Carlo uses reference = truth (G1).
  - The supplement's own argument (supplement ~l.511) shows that first-step error drops out only under c_v = 0, or under exact duration matching in every vintage. The paper's test rejects c_v = 0 for VC.
  - Data (`figures_bovc_us_g1/extensions/B2_horizon_decomp_profiles.csv`), reference 1 vs two-step:
    - H = 5: VC EW 1.661 vs 1.449; VC FW 1.973 vs 1.579.
    - H = 12.5: differences of only 0.007–0.026.
    - With reference 1, VC keeps a hump: EW 1.493 → 1.661 (+0.17) and FW 1.742 → 1.973 (+0.23).
  - `:487` also holds only when vintage weights do not matter. In the general formula, the weights q_v(A(θ0)/A(θ_ref))² change the weighted average of the bracket.
  - Even under c_v = 0, fixed (0, 1) and two-step are both consistent, but they are asymptotically equivalent only if θ0 = (0, 1). Otherwise the vintage weights differ, and with them the asymptotic variance.
- *Fix:*
  - Run G1.
  - Replace "asymptotically equivalent" with the exact condition.
  - Make the hump claim specific to the two-step version, and report the reference-1 profile.

**R2-2. The shared-shock evidence cannot separate shared shocks from heterogeneity.**
- *Claims:*
  - `sdf_paper.tex:147` and `:389` present the test as a direct test for shared shocks.
  - `:730` says it "strongly rejects c_v = 0 in Venture Capital".
  - `:735` and the published-estimates table notes describe a "coherent bias-stripping progression" L2 → U → Ŭ → Path-IV.
  - The abstract (`:106`) and intro (`:175`) speak of "Venture Capital's shared-shock structure".
- *Evidence:*
  - Remark `rem:heterogeneity_target` itself says Û_0 > 0 under heterogeneity, and its part (i) says L2 − U is then not purely bias.
  - Weights (`extensions/B2_vintage_heterogeneity_weights.csv`):
    - Vintage 1994 carries 34.7% (EW) / 51.5% (FW) of the H = 0 Hessian weight, and its vintage β is missing.
    - The 1993–97 block carries 60.6% → 83.8% (EW) and 74.9% → 94.1% (FW) from H = 0 to H = 5.
  - The median vintage β is 0.80/0.89, against pooled U_{v,0} of 1.493/1.742.
  - Path-IV weights vintages by z_v·J_v, which gives less weight to the dot-com block.
  - Each step of the "progression" is at most about 1.3 SEs. The largest is the L2 − U gap: 0.435 with jackknife SE 0.331.
- *Fix:*
  - Run G2.
  - Call the test a joint specification test of c_v = 0, homogeneity and α = 0, unless G2 shows it rarely rejects under heterogeneity.
  - Rewrite the VC paragraph and the abstract and intro sentences as "shared shocks or heterogeneity". Drop "progression".

**R2-3. The horse-race table is selective.**
- *Claims:* `sdf_paper.tex:660` says Ŭ_{12.5} has "the lowest RMSE in all five shared-shock designs" and cuts RMSE "by 10%–28% below Path-IV". Table 1 (`:442`) says "best shared-shock RMSE". The intro (`:171`) says "lowest overall error".
- *Evidence (A1):*
  - Raw U_{v,12.5} was computed but left out of the table. It beats Ŭ_{12.5} in `u_vc_shared` (0.252 vs 0.259) and in the calendar design (0.361 vs 0.388; raw U_{v,15} gets 0.358).
  - Against Path-IV the cut is 1.2%–27.7%: `m4_shared` 0.114 vs 0.116, up to `u_vc_shared` 0.259 vs 0.358.
- *Fix:* add the raw U columns (G1), restate the claim as "near-zero bias, and lowest or tied-lowest RMSE", and correct the range to 1–28%.

**R2-4. The "always valid" inception AR set over-rejects.**
- *Claims:* `sdf_paper.tex:162` says it remains valid when (X) fails. `:424` says it remains valid under path-correlated payoffs (Design A′). Table 1 (`:446`) says "Valid even when (X) fails".
- *Evidence (A1, `NaiveIV`, rejection of the true β):*
  - Design A′: 23.2% at V = 25 and 11.0% at V = 100.
  - Calendar shocks: 19.2%.
  - Persistent 2c: 12.7%.
- *Fix:* state that the set is asymptotically valid under (P) but over-rejects at V ≈ 25 when cross-vintage dependence is strong, and quote these rates.

**R2-5. The α = 0 evidence is uninformative but described as conclusive.**
- *Claims:* `sdf_paper.tex:749` says the 2D AR region "slices tightly along the ridge" and "resolves the plug-in Wald tension". `:680` says "exact size".
- *Evidence:*
  - `A6_alpha0_profile_ar.csv`: the profile-AR test has 0% power against α₀ = +0.5%/month.
  - Null medians of min W are 0.72–1.04; the alternative's median is 3.80.
  - Empirically, Buyout min W is 3.17/3.52 (`extensions/B4_alpha_beta_ridge_ar2d.csv`), closer to the alternative.
  - The 95% set covers 40.8%/40.7% of Θ for Buyout and 65.9%/74.6% for VC.
  - Critical values: q = 2, b = 0.28 gives 15.82, verified by simulation.
- *Fix:* say that α and β are not separately identified at V ≈ 25, and that α = 0 is a normalization. Keep the honest version already in the intro (`:176`). Delete "slices tightly" and "resolves". Change "exact size" to "size 2.4–4.8%".

**R2-6. The bias bound is conservative, not tight.**
- *Claims:* `sdf_paper.tex:662` says the bound "tightly brackets actual bias". `:730` gives bias-adjusted VC values of 1.244/1.475.
- *Evidence (`A3_direct_cv_test.csv`):*
  - Bound vs true bias: 0.061 vs 0.038; 0.209 vs 0.137; 0.188 vs 0.116; 0.348 vs 0.249. The bound overstates the bias by 40–60%.
  - It was above the true bias in every design, including the no-shock cores, so "bound" is a fair word. "Tightly" is not.
- *Fix:*
  - Say "a conservative first-order bound; it exceeded the true bias by 40–60% in every shared-shock design".
  - Present the bias-adjusted VC values (1.244/1.475) as the low end of a range, not as point estimates.
- *Calibration check (verified, no change needed):*
  - `:640` matches σ_W = 0.153 to Buyout's √Û_0 ≈ 0.15, and 2c to VC's 0.29–0.34. The A3 levels are in deal units: 15 deals of size 1 per fund, while the data are per commitment. Dividing √U by 15 gives:
    - c: ≈ 0.13 (Buyout data: 0.147);
    - 2c: ≈ 0.25;
    - σ_W = 0.50: ≈ 0.41–0.44.
  - VC's 0.29–0.34 therefore lies between 2c and the high-shock design, close to 2c. The paper's wording is roughly right.
  - The bias bound itself does not depend on units: c × S / H, with c and H both in units².

**R2-7. The bootstrap diagnosis is too strong, and one case breaks the within-vintage sign argument.**
- *Claims:* `sdf_paper.tex:725` says the 4.6% boundary jumps "stem solely from vintage 1987". Theorem 2(c)(ii) (`:393`) and the supplement (~l.531–536) argue that means within a vintage stay sign-aligned.
- *Evidence (`extensions/B5_loglin_and_bootstrap_audit.csv`, `exhibits_v2/table_functional_form.tex`):*
  - With the log-linear deflator, which has no gross-return floor, Buyout bootstrap SDs are still 0.430 (EW, against 0.149 arithmetic) and 0.589 (FW, CI [1.05, 3.23]).
  - U_{1987,0}(3.99) = −7.11 is a *realized* negative pair product within one vintage. That is consistent with funds that invested before and after the October 1987 crash having opposite-sign conditional means. It is not proof, because a realized value can also be noise.
- *Fix:*
  - Soften to "mostly driven by".
  - Report the log-linear bootstrap SDs in the text.
  - Check whether the 1987 sign split follows the funds' timing relative to the crash. If it does, weaken the within-vintage argument to "typically sign-aligned; vintages that straddle a crash can violate it".

**R2-8. Inference has become a menu.**
- *Evidence:*
  - **Asymmetric choices.** Buyout gets lag-0 SEs where HAC rejects β = 1 (`:724`). VC keeps HAC where lag-0 would reject: VC FW lag-0 p = 0.0035 at H = 0 (`extensions/B3_se_iid_vs_hac.csv`). Table 5's primary SE is HAC for both.
  - **Size across 14 designs without shared shocks** (`A4_tier1_inference_size.csv`):

    | Test | Median rejection | Maximum |
    |---|---|---|
    | Bartlett Wald | 8.4% | 14.25% |
    | HC3 | 6.4% | 12.75% |
    | Null-score (HAC) | 3.9% | 9.25% |
    | Null-score (lag-0) | ≈10.5% | — |
    | iid Wald | ≈9.8% | — |
    | Wild bootstrap | ≈10.8% | — |

  - **Score sets.** `invert.u.score.set` (`r_project/helper/jive_pathiv_extensions.R:612–643`) reports the smallest and largest accepted grid points. That span is [−1, 3.994] for all four series (`B1_unified_comparison.csv`, columns `U.0.ci.scr.hac.*`).
  - **Unsourced numbers.** The "[0.81, 1.48] / [0.85, 1.65]" intervals and "t_HAC = −3.16/−3.42" are **hard-coded text** in `r_project/results/main_exhibits_u.R:211` (the Table 5 note) and repeated at `sdf_paper.tex:719`. No output file contains them: the computed lag-0 score and wild sets start at 0.848 (EW) and 0.923 (FW).
  - **Other robust sets.** The Path-IV AR set spans [−1, 3.994] for Buyout. The inception AR sets end at 3.994 in all four series.
  - **Redundant column.** `rad.raw` equals `wild.rad` in all 14 rows of A4. This is not a bug. Rademacher sign flips leave Σg² unchanged, so the studentized bootstrap t increases with the raw mean, and the two p-values coincide (`jive_pathiv_extensions.R:586` vs `:600`).
- *Fix:*
  - Apply D4 and G4.
  - Report score p-values only, or report the full sets honestly.
  - Replace the hard-coded intervals with computed ones, or delete them.
  - Drop the redundant `rad.raw` column.

**R2-9. The VC comparison with published estimates is not like for like.**
- *Claim:* `sdf_paper.tex:757` says our VC estimates lie "well below DLP12 (2.73 …)".
- *Evidence:* on the paper's own metric (`step5/table_published_estimates.tex`), DLP12's VC rate is ≈ 1.08%/month (β_eq ≈ 1.36). Our U_{v,0} VC rate is 1.18–1.38%/month, which is above it.
- *Fix:* compare implied rates, as is already done for Buyout.

**R2-10. Functional form is under-reported.**
- *Claim:* `sdf_paper.tex:689` reports only the β₀ = 1.5 buy-and-hold case.
- *Evidence (`A5_functional_form.csv`):*
  - Buy-and-hold levered equity, arguably the most PE-like payoff, biases U by −0.149 at β₀ = 1.5 and −0.348 at β₀ = 2.0. L2 is −0.295 and Path-IV −0.335 at β₀ = 2.0.
  - Under unadjusted power-law payoffs, U's bias falls from 0.185 (V = 25) to 0.035 (V = 100). A misspecification bias should not shrink like that; Path-IV stays at 0.403 → 0.393.
- *Fix:*
  - Report the β₀ = 2.0 case and say that functional-form uncertainty is the same size as the effects being estimated.
  - Explain the V = 100 rows correctly. Verified in `simulation/mc_extensions.R:363–371`: the V = 25 rows use the historical path (`path = NULL`), while the V = 100 rows resample paths i.i.d. from 1967–2021. So the drop from 0.185 to 0.035 compares two path regimes, not two values of V. Either add a V = 25 resampled-path row or say so in the table note.

**R2-11. Path-IV's Monte Carlo advantage partly reflects an instrument built from the true schedule.**
- *Evidence:*
  - The J-curve proxy uses entries uniform over 5 years and holds of 0.25–11.5 years (`sdf_paper.tex:416–421`). That is the same schedule that generates the simulated funds (`:639`).
  - The code confirms this: `build.path.instruments(..., inv.years = 5, hold.max = 11.5)` (`jive_pathiv_extensions.R:40`).
  - Only `het_time` tests a mismatch. Its vintages alternate short and long schedules: odd vintages have 2-year investment and 4-year holds, even vintages 6-year investment and 14-year holds (code in `draw_het_timing`; the comment at `mc_extensions.R:40` that says 3/6 vs 6/13 is stale). There Path-IV loses to U_{v,0} (RMSE 0.093 vs 0.084).
  - "Optimal-proxy" also overstates a fixed proxy that leaves out Chamberlain's variance weighting.
- *Fix:*
  - Add a design where every vintage departs from the proxy in the same direction, e.g. all with a 3-year investment period, or all with holds of 2–8 years. Alternating mismatches may partly cancel.
  - Rename "optimal-proxy" to "J-curve proxy".

---

## 4. Smaller fixes (S1–S14)

- [ ] **S1.** Theorem 2(c)(ii) (`:393`) is an illustration resting on one simulated draw. Its general claim (μ_v μ_w < 0 for θ ≠ θ0) is false near θ0 when the J_v share a sign. Move it to a remark; keep part (c)(i) as the theorem.
- [ ] **S2.** "Exact" is overused: `:572` (HAC "strictly required and exact"), `:680` ("exact size"), and the supplement ("asymptotically exact" for the direct test).
- [ ] **S3.** `:626`: the power range 46.7–95.7% mixes HAC and lag-0 results. Give each separately: HAC 46.7–83.0%, lag-0 53.3–95.7%.
- [ ] **S4.** `:752`: "throughout" fails for L2, which reaches −1.151. Restrict the statement to U.
- [ ] **S5.** `:270`: double negative ("subtracts the Itô drift −½…"), and k is undefined.
- [ ] **S6.** `:689`: the Itô-adjusted range "−0.031 to −0.036" leaves out Path-IV at V = 100 (−0.013).
- [ ] **S7.** Table 5 Panel A has no SE for Ŭ.
  - The B1 SEs (`Unorm.125.se.iid` / `se.hac`) belong to the reference-1 fit (Ŭ = 1.236 for Buyout EW).
  - The table reports the two-step value (1.249).
  - Compute two-step SEs (G1).
- [ ] **S8.** The supplement proof of the heterogeneity remark (~l.252) says normalization "freezes the weights … across all horizons". That holds only to first order. The scale-Jacobian term acts on μ_v(θ†)², so say so.
- [ ] **S9.** Path-CUE appears in Table 5 and the intro as an equal estimator, although its RMSE is 1.5–7× Path-IV's. Drop it or demote it (D5).
- [ ] **S10.** Provenance.
  - Every regenerated exhibit is stamped "(uncommitted changes)".
  - `table_published_estimates.tex` is stamped `210a478`.
  - Rerun from a clean committed state (Phase 5).
- [ ] **S11.** A supplement table note contains the internal path `r_project/simulation/mc_generate.R`, found by the PDF text scan of `jbes_supplement_blind.pdf`. Replace it with "replication archive".
- [ ] **S12.** LaTeX comments mention "REFEREE REPORTS" (`sdf_paper.tex:72`, `:82`, `:118`). Reword them neutrally (e.g. "STYLE RULES — DO NOT REGRESS") so the readability guardrails can stay in the source.
- [ ] **S13.** Neon's plan has inconsistent tracking: its tracker says done while every detailed checklist is unticked. Use this file as the tracker from now on.
- [ ] **S14.** Length: the supplement grew from 60 to 85 pages, and the main text is exactly 40. Proposed target: ≤ 65 pages, as a cleanliness goal rather than a hard constraint. A second reviewer says JBES does not cap the supplement and cites an 85-page supplement among `jbes/similar_papers/`; that claim is not verified, so check the current author guidelines. Because D5 moves material in, reaching 65 pages means merging or dropping overlapping Appendix D and F exhibits.

---

## 5. Where round 1 was wrong (conceded)

- **M5, the cross-vintage collapse mechanism.** Neon is right, and my "flat multi-root mean moment" explanation was wrong.
  - On the draw Neon checked, the squared mean moment is +0.54, while the cross-vintage criterion plunges to −213.5 (m = 7).
  - The cause is cross-vintage sign opposition.
  - My point that U_{v,H} is also an indefinite quadratic form still stands, and R2-7 shows a within-vintage case.
- **M1.** The direct test does test c_v = 0, as part of a joint null. A share of about 30% of the VC gap is fairer than my 57%.
- **M4.** The two-tier answer is right in principle. Under c_v = 0, cross-vintage score covariances are zero both conditionally and unconditionally.
- **M7.** The Itô nuance is fair: under no-arbitrage power claims, the average convexity wedge cancels.

---

## 6. Status of round-1 points

| Round-1 point | Status after Neon | What remains |
|---|---|---|
| M1 c_v = 0 vs own calibration | Direct test added | R2-2 (joint test), R2-6 (calibration, bound) |
| M2 α = 0 restriction | α + βF̄, ridge and heterogeneity remark added | R2-5 (description of the 2D AR test) |
| M3 horizon choice, VC hump | Decomposition and Ŭ added | R2-1 (reference), R2-2, G3 |
| M4 inference | Two tiers added | R2-8, G4 |
| M5 Prop 2(iv) | Mechanism conceded | S1, R2-7 |
| M6 missing competitor | Path-IV added | R2-11 |
| M7 functional form | MC and log-linear deflator added | R2-10 |
| M8 presentation and overclaiming | Worse: scope creep | D1–D5, Phase 3 |
| E1–E10 text errors | Fixed | S4 (a "throughout" nit), S11 (internal path) |

---

## 7. Work order

**Phase 1: decisions, no computation.**
- [ ] Confirm D1–D5.
- [ ] Answer Q1–Q5 (Section 8).
- [ ] Fix the H rule (G3) and the inference rule (G4) in writing.

**Phase 2: validation runs.**
- [ ] G1: feasible Ŭ, a β₀ ≠ 1 design, Ŭ rejection rates, raw U columns.
- [ ] G2: heterogeneity designs.
- [ ] R2-11: a J-curve mismatch design.
- [ ] R2-10: explain the V = 100 drop.
- [ ] Decision gate: if G1 fails, switch the headline to U_{v,0} before Phase 3.

**Phase 3: restructure the text around the headline.**
- [ ] Abstract, intro (`:140–176`), contributions and conclusion: one estimator family, one inference rule, and the honest VC and α statements.
- [ ] Table 1 (hierarchy, `:428–452`): correct the Ŭ and inception-AR rows (R2-3, R2-4).
- [ ] New Table 5 per D3, via `results/main_exhibits_u.R` → `main_u/table_E1_beta_jbes.tex`. Move the current Panel A to the supplement.
- [ ] Table 6 (`table_E2_alpha_beta_jbes.tex`): keep a compact main-text version (H = 0 and 12.5, with α + βF̄). Rewrite the Panel B notes per R2-5. Move the full seven-horizon version and the 2D AR figure to the supplement.
- [ ] Sections 2–4: Ŭ becomes the main estimator; U_{v,0} is its H = 0 case; Path-IV is the shared-shock-robust check.

**Phase 4: claim fixes.**
- [ ] R2-1 to R2-11, and S1 to S9.

**Phase 5: clean rerun and packaging.**
- [ ] Commit the code, then rerun every changed script from the clean commit so that no exhibit carries an "(uncommitted changes)" stamp. In the empirical pipeline, run `results/analyze_empirical_results.R` between estimation and the exhibit scripts; see the 2026-11-27 audit note.
- [ ] Regenerate `table_published_estimates.tex` (S10).
- [ ] Recompile `jbes_main_blind.pdf` (≤ 40 pages) and `jbes_supplement_blind.pdf` (target ≤ 65 pages). Require zero undefined references.
- [ ] Run a blind PDF text scan for: author names, the affiliation, `original submission`, `repaired`, `Step 4`, `Step 5`, `pipeline r`, `referee`, `r_project/`, and local paths.
- [ ] Update `jbes_cover_letter.tex`: page counts, abstract words, contributions.
- [ ] Rebuild the archive with `2025 sdf paper/jbes/build_jbes_replication.sh`, including the new scripts, and leak-scan it.
- [ ] Do a fresh adversarial referee pass on the compiled PDFs.

---

## 8. Open questions for the authors

- **Q1. Title.** Keep "Horizon Selection" in the title? Yes if Ŭ stays the headline. Reconsider if G1 fails.
- **Q2. Inference rule.** Resolved 2026-11-29: Option B (see D4 and Q7).
- **Q3. Path-CUE.** Drop it, or keep one supplement line?
- **Q4. Log-linear deflator.** Keep it as robustness only (recommended), or give it a main-text role?
- **Q5. Reference parameter for Ŭ.** Two-step β̂_{U,0}, which adapts to the data and is what the text currently reports? Or fixed (0, 1), which is simpler but is not the truth when β₀ ≠ 1? Decide after G1.
- **Q6. Pretest rule for the headline?** Report U_{v,0} when the direct test does not reject (Buyout) and Ŭ_{12.5} when it does (VC). This avoids the Buyout optics in D1, but makes the headline depend on a pretest, whose effect on size must then be reported. Not recommended by default: in the oracle Monte Carlo, Ŭ costs nothing in RMSE without shared shocks. Decide after G1.
- **Q7. After G1: keep Ŭ_{12.5} or fall back?** **Resolved 2026-11-29: option (b).** The options considered were as follows. G1 failed as pre-registered (see "G1 result"), but the fallback U_{v,0} fails the same checks by wider margins. Options:
  - (a) Follow the rule and revert to U_{v,0}.
  - (b) Keep Ŭ_{12.5} and adopt the null-score test as the inference rule (G4 Option B). Disclose that this was decided after G1, and present Wald intervals as approximate.
  - (c) Keep Ŭ_{12.5} with the Wald test and report its over-rejection under strong shocks.
  - Recommendation: (b). Before locking it, compute the null-score *set* for Ŭ_{12.5} on the data, to check whether the far-away islands seen for U_{v,0} also appear.
  - Also decide whether H should follow the plug-in Ĥ0*, given the `b15_shared2` result (G3). Checked 2026-11-29: keep H fixed at 12.5 (see "G3 check").
- **Q8. Interval rule under the score test.** **Resolved 2026-11-29: option (a).** The score sets are unbounded above (see "Score-set check"). The options considered were:
  - (a) Recommended: score tests and lower bounds, plus approximate Wald intervals with the corrected HAC SE.
  - (b) Score sets only.
---

## 9. Reference numbers (verified 2026-11-29)

### N1. Headline candidates, H = 0 and H = 12.5, α ≡ 0
Sources: `main_u/table_E1_beta_jbes.tex`, `extensions/B1_unified_comparison.csv`, `extensions/B2_horizon_decomp_profiles.csv`.

| Series | L2 | U_{v,0} (HAC SE) | 95% CI (KV) | Ŭ_{12.5} two-step | Ŭ_{12.5} ref 1 (HAC / iid SE) | Path-IV (SE) | √Û_0 (t, p) |
|---|---|---|---|---|---|---|---|
| Buyout EW | 1.283 | 1.147 (0.118) | [0.82, 1.48] | 1.249 | 1.236 (0.087 / 0.110) | 1.295 (0.159) | 0.147 (0.82, 0.253) |
| Buyout FW | 1.224 | 1.197 (0.143) | [0.80, 1.60] | 1.354 | 1.327 (0.108 / 0.142) | 1.214 (0.215) | 0.148 (0.60, 0.311) |
| VC EW | 1.925 | 1.493 (0.325) | [0.56, 2.43] | 1.323 | 1.330 (0.371 / 0.224) | 1.068 (0.268) | 0.292 (3.92, 0.007) |
| VC FW | 2.287 | 1.742 (0.342) | [0.76, 2.72] | 1.518 | 1.529 (0.411 / 0.250) | 1.188 (0.316) | 0.344 (3.96, 0.007) |

- KV critical values: 2.790 for V = 25 (Buyout) and 2.867 for V = 23 (VC U).
- N_eff(U_{v,0}): 5.3 / 8.9 / 4.5 / 4.9.

### N2. Ŭ sensitivity in the data (two-step; reference 1 in brackets)
Source: B2.

| Series | H = 5 | H = 10 | H = 12.5 | H = 15 | H = 30 |
|---|---|---|---|---|---|
| Buyout EW | 1.213 [1.204] | 1.249 [1.234] | 1.249 [1.236] | 1.233 [1.230] | 1.090 [1.111] |
| Buyout FW | 1.264 [1.253] | 1.321 [1.296] | 1.354 [1.327] | 1.346 [1.336] | 1.154 [1.185] |
| VC EW | 1.449 [1.661] | 1.356 [1.456] | 1.323 [1.330] | 1.304 [1.270] | 0.586 [0.660] |
| VC FW | 1.579 [1.973] | 1.556 [1.718] | 1.518 [1.529] | 1.508 [1.448] | 0.387 [0.366] |

### N3. Monte Carlo horse race, RMSE
Source: A1. β₀ = 1; reference 1 for Ŭ (the oracle version).

| Design | U_{v,0} | raw U_{v,12.5} | raw U_{v,15} | Ŭ_{12.5} (bias) | Ŭ_{15} (bias) | Path-IV | Inception IV AR rejection |
|---|---|---|---|---|---|---|---|
| Buyout core | 0.088 | 0.102 | 0.110 | 0.080 (+0.001) | 0.080 | 0.076 | 2.3% |
| VC core | 0.114 | 0.135 | 0.149 | 0.107 (−0.005) | 0.108 | 0.122 | 4.3% |
| Heterogeneous timing | 0.084 | 0.111 | 0.127 | 0.081 (−0.009) | 0.084 | 0.093 | 4.3% |
| Shared c | 0.133 | 0.135 | 0.140 | 0.114 (−0.002) | 0.115 | 0.116 | 5.3% |
| Shared 2c | 0.251 | 0.190 | 0.198 | 0.176 (−0.007) | 0.181 (−0.064) | 0.195 | 5.0% |
| Persistent 2c | 0.319 | 0.275 | 0.279 | 0.272 (−0.012) | 0.272 (−0.061) | 0.313 | 12.7% |
| VC high (σ_W = 0.50) | 0.406 | 0.252 | 0.268 | 0.259 (−0.012) | 0.279 (−0.151) | 0.358 | 7.2% |
| Calendar | 0.414 | 0.361 | 0.358 | 0.388 (+0.013) | 0.386 | 0.443 | 19.2% |
| Design A′, V = 25 | 0.456 | 0.356 | 0.356 | 0.425 (+0.289) | 0.422 | 0.335 | 23.2% |
| Design A′, V = 100 | 0.308 | 0.302 | 0.303 | 0.292 (+0.279) | 0.286 | 0.284 | 11.0% |

### N4. Other verified Monte Carlo numbers
- **Units.** A3 `mean.U` and `med.sqrt.U` are in deal units (15 deals of size 1 per fund). Divide U by 225, or √U by 15, to compare with per-commitment data.
- **Direct test (A3), lag-0 / HAC rejection:**
  - Size under the null: 4.0–4.75% / 1.25–2.0%.
  - Power: c 53.3% / 46.7%; 2c 95.7% / 83.0%; persistent 2c 92.3% / 77.7%; VC high 90.4% / 80.0%.
  - Plug-in Ĥ0*: 11.7–13.0 years.
- **Kurtosis (A2), V = 400:**
  - Light-tailed symmetric shocks: N_eff 52.6 (U_{v,0}), 17.8 (raw U_15), 53.3 (Ŭ_15); kurtosis 7.6 / 22.3 / 7.5.
  - Lognormal shocks: kurtosis 13.7 / 27.3 / 10.5; N_eff 29.2 / 15.0 / 37.3; Wald 8.3% / 10.7% / 7.3%.
- **Fixed-b critical values (my simulation, T = 400, 20,000 draws):**
  - q = 1: 2.790 at b = 0.28 and 2.887 at b = 0.304.
  - q = 2 Wald: 15.82 at b = 0.28 and 16.86 at b = 0.304.

### N5. Checked and correct (no action needed)
- **Arithmetic in Tables 5–6** (`table_E1_beta_jbes.tex`, `table_E2_alpha_beta_jbes.tex`).
  - α + βF̄ and β_eq are correct at every horizon (F̄ = 0.793%/month).
  - Example: Buyout EW H = 0 gives 0.605 + 0.362 × 0.793 = 0.892, so β_eq = 1.125.
- **VC 5-year hump decomposition.**
  - 70% of it (1.493 → 1.844) is reweighting.
  - The remaining +0.148 comes from the scale-Jacobian term.
  - Hessian weight of vintages 1993–97: 60.6% → 83.8%.
- **Buyout SE dip at 12.5 years (FW).**
  - HAC 0.070 vs iid 0.158 (ratio 0.45).
  - Score ACF(1) = −0.54.
  - p-values for β = 1: HAC 0.016, iid 0.115, lag-0 score 0.097.
- **Bootstrap, interior branch (Buyout FW).** SD 0.146, CI [1.023, 1.597].
- **Compiled PDFs.**
  - Main text 40 pages, supplement 85 pages, zero undefined references.
  - The PDF leak scan is clean apart from S11 and the third-person self-citation TP24, which is acceptable.

---

## 10. Verification log (2026-11-29)

Every number in this plan was rechecked against the files named next to it. The code behind each claim was read where the claim depends on how something is computed.

**Corrections to my own earlier statements** (all three were in the round-2 report or the follow-up answer):
- **Calibration (R2-6).** I said σ_W = 0.153 gives √Û_0 ≈ 0.19 and 2c gives ≈ 0.38, so VC lies between c and 2c. That was wrong: the A3 levels are in deal units, not stored ×100. Per commitment, the figures are 0.13 / 0.25 / 0.41–0.44. VC lies between 2c and the high-shock design, and the paper's calibration sentence is roughly right.
- **U-level ratio (G3).** I said the VC data's U level is about five times below `u_vc_shared`'s. It is about 2.3 times below (0.085 vs 0.196 per commitment). The flat empirical profile is therefore less fully explained than I said.
- **`rad.raw` (R2-8).** I called it a possible bug. It is redundant by construction.

**Claims strengthened by the check:**
- The score intervals quoted in Table 5 and at `:719` are hard-coded text, not computed output (R2-8).
- The V = 25 and V = 100 functional-form rows use different path regimes (R2-10).
- The J-curve proxy uses exactly the simulator's schedule (R2-11).
- The 1993–97 weights are confirmed: 60.6% → 83.8% (EW), and 74.9% → 94.1% (FW), which is stronger still (R2-2).
- The inception-IV AR rejection rate is computed over all draws at the true β (`mc_extensions.R:119–129`), so the over-rejection in R2-4 is not an artefact of draws without roots.

**Claims softened by the check:**
- The 1987 negative pair product is consistent with sign opposition within the vintage but does not prove it (R2-7).
- The bias "bound" is a fair name, since it was conservative in every design; only "tightly" is wrong (R2-6).
- Fixed and two-step references are not asymptotically equivalent unless θ0 = (0, 1), even under c_v = 0 (R2-1).

**Unchanged after the check:**
- R2-3, R2-5 and R2-9.
- All of tables N1–N3.
- Fixed-b critical values: 2.790 and 15.82 at b = 0.28.
- A4 medians: 8.4 / 6.4 / 3.9%.
- A6 numbers: 0% profile power; null medians 0.72–1.04; alternative median 3.80.

**Second review of this plan (2026-11-29).** Another agent reviewed this plan. Its transcript lists edits to `jive_pathiv_extensions.R` and this file, but git shows no change beyond the user's commit `f1b0844`. Its six points, checked:
- **Accepted:**
  - the D5 vs Phase 3 contradiction on joint (α, β), now resolved by keeping a compact Table 6;
  - stale table numbers (the empirical tables are Tables 5–6);
  - recording √Û_0 under heterogeneity in G2;
  - rewording the S12 comments instead of stripping them.
- **Accepted in part:**
  - **G1(iii) threshold split.** Adopted, but its premise was wrong. It said no V = 25 fixed-b test meets 10% under persistent or calendar shocks, yet Path-IV AR rejects only 2.7% / 6.0% there.
  - **Buyout optics.** Added to D1. Its claim that null-score p-values for Ŭ do not reject β = 1 is unverified, since they have not been computed for Ŭ; this is now a G1 task. Its pretest alternative is Q6.
  - **Supplement target.** Kept as soft. The claim that JBES has no supplement cap is unverified.

**Gate G2 (run 2026-11-29).** Results are in Section 2, "G2 result". A first attempt to add the extra designs failed (a text anchor matched twice), so the script re-ran the four standard designs. That re-run reproduced identical numbers, which confirms the script is deterministic.

**Score-set and G3 checks (run 2026-11-29).** Results are in Section 2, under "Score-set check" and "G3 check".

**Gate G1 (run 2026-11-29).** Results and verdict are in Section 2, "G1 result". The run reproduced A1's draws exactly, so the oracle columns there are checked numbers, not re-quotes.

**Not verified** (taken from the paper's own description):
- That Design A′ satisfies (P).
- That `u_vc_shared` uses the default 15 deals per fund (`mc_designs.yaml:15`, `no_deals: 15`).

---

## 11. File map

| Purpose | Path (repo-relative) |
|---|---|
| Main text | `2025 sdf paper/tex/sdf_paper.tex` |
| Supplement | `2025 sdf paper/tex/sdf_paper_online_appendices.tex`, `sdf_paper_appendix_sdf.tex` |
| MC extensions (horse race, kurtosis, direct test, inference, functional form, α AR) | `r_project/simulation/mc_extensions.R` → `r_project/results/mc_extensions/A1`–`A6*.csv` |
| Helpers (Ŭ fit, Path-IV, score sets) | `r_project/helper/jive_pathiv_extensions.R` (`fit.u.norm` l.351, `invert.u.score.set` l.612) |
| Empirical extensions | `r_project/results/empirical_extensions.R` → `r_project/results/figures_bovc_us_g1/extensions/B1`–`B5*.csv` |
| Upgraded exhibits | `r_project/results/make_upgraded_exhibits.R` → `figures_bovc_us_g1/exhibits_v2/` |
| Main empirical tables | `r_project/results/main_exhibits_u.R` → `figures_bovc_us_g1/main_u/` |
| Bootstrap and published estimates | `r_project/results/step5_diagnostics.R`, `r_project/results/table_published_estimates.R` → `figures_bovc_us_g1/step5/` |
| MC generator and designs | `r_project/simulation/mc_generate.R`, `r_project/config/mc_designs.yaml` |
| Packaging | `2025 sdf paper/jbes/build_jbes_replication.sh`, `jbes_cover_letter.tex` |
