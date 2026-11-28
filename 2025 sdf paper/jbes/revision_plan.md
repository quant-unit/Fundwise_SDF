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
| Headline estimator | Ŭ_{v,12.5} provisionally chosen; depends on gates G1–G3. |
| Inference rule | Open (G4). Recommendation in Section 1. |
| Round-2 findings R2-1 to R2-11 | Open (Section 3). |
| Smaller fixes S1–S14 | Open (Section 4). |
| Clean rerun, provenance, packaging | Open (Phase 5, Section 7). |

---

## 1. Decisions

### D1. Headline estimator: Ŭ_{v,12.5} (provisional)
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

### D2. What the headline number means
- α ≡ 0. The single-factor estimate is a **total excess-return loading** (≈ β + α/F̄), not a pure risk exposure.
- Vintage weights q_v = 1.
- Both EW and FW columns stay. They answer different questions: the average fund versus the average dollar.
- The reference parameter is **open (Q5)**. Two-step θ_ref = β̂_{U,0} is the feasible version currently used on the data. Fixed θ_ref = (0, 1) is the version the Monte Carlo currently validates.

### D3. Main empirical table (replaces Table 2)
- **Rows:** Buyout EW, Buyout FW, VC EW, VC FW.
- **Columns:**

| L2 (benchmark) | U_{v,0} | **Ŭ_{12.5}** (SE, 95% CI) | Path-IV (SE) | Direct test (√Û_0, p) | N_eff |
|---|---|---|---|---|---|

- **Reporting rule:**
  - If the direct test does not reject (Buyout), the headline is the answer, and Path-IV confirms it.
  - If it rejects (VC), report Ŭ_{12.5}, U_{v,0} and Path-IV as a range. Say that the data cannot tell shared shocks from vintage heterogeneity, unless G2 shows otherwise, and do not pick a point inside the range.
- The horizon-profile figure (`figure_E1_beta_profiles`) can stay in the main text as a diagnostic. The full horizon table (current Panel A) moves to the supplement.

### D4. Inference rule (open; decide in G4, before final tables)
- **Recommendation:** one rule for every series and horizon. Use the fixed-b Bartlett HAC Wald test (S = ⌈1.3√V⌉, KV05 critical values), with no switching between tiers.
- **Alongside it:** report null-evaluated fixed-b score p-values for β = 0 and β = 1. That test has the best size in the Monte Carlo. Report p-values only, not inverted sets (see R2-8).

### D5. Moved to the supplement (or dropped)
- Raw U_{v,H} horizon profiles at every horizon.
- Joint (α, β) fits and the 2D AR test.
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
- [ ] Add raw U_{v,12.5} and U_{v,15} as columns in the horse-race table (`results/make_upgraded_exhibits.R` → `exhibits_v2/table_mc_horse_race.tex`). They were computed but left out (R2-3).

**Proposed pass criteria** (fix these before running, not after):
- (i) Two-step Ŭ_{12.5} has |bias| ≤ 0.03 in every design where (X) holds, including the β₀ ≠ 1 design.
- (ii) Its RMSE is no worse than U_{v,0}'s in the designs without shared shocks.
- (iii) Its Wald rejection rate is ≤ 8% in the three A1 designs without shared shocks (for comparison, U_{v,0} gets 4.6% / 6.4% in the cores), and ≤ 10% in the shared-shock designs where Ŭ is claimed unbiased.

**If G1 fails:** the headline reverts to U_{v,0} (D1), and Ŭ is reported as a robustness check.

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

**How to read the results.**
- If the direct test rejects often under pure heterogeneity, call it a **specification test**, not a shared-shock test, everywhere in the paper.
- If Ŭ stays near U_{v,0}'s target, the VC story can read "shared shocks or heterogeneity".
- If Ŭ moves away, the paper must say that the VC adjustment assumes the positive U level comes from shared shocks.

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
  - **Asymmetric choices.** Buyout gets lag-0 SEs where HAC rejects β = 1 (`:724`). VC keeps HAC where lag-0 would reject: VC FW lag-0 p = 0.0035 at H = 0 (`extensions/B3_se_iid_vs_hac.csv`). Table 2's primary SE is HAC for both.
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
  - **Unsourced numbers.** The "[0.81, 1.48] / [0.85, 1.65]" intervals and "t_HAC = −3.16/−3.42" are **hard-coded text** in `r_project/results/main_exhibits_u.R:211` (the Table 2 note) and repeated at `sdf_paper.tex:719`. No output file contains them: the computed lag-0 score and wild sets start at 0.848 (EW) and 0.923 (FW).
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
  - Only `het_time` tests a mismatch. Its vintages alternate short (3/6) and long (6/13) lives (`mc_extensions.R:40`). There Path-IV loses to U_{v,0} (RMSE 0.093 vs 0.084).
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
- [ ] **S7.** Table 2 Panel A has no SE for Ŭ.
  - The B1 SEs (`Unorm.125.se.iid` / `se.hac`) belong to the reference-1 fit (Ŭ = 1.236 for Buyout EW).
  - The table reports the two-step value (1.249).
  - Compute two-step SEs (G1).
- [ ] **S8.** The supplement proof of the heterogeneity remark (~l.252) says normalization "freezes the weights … across all horizons". That holds only to first order. The scale-Jacobian term acts on μ_v(θ†)², so say so.
- [ ] **S9.** Path-CUE appears in Table 2 and the intro as an equal estimator, although its RMSE is 1.5–7× Path-IV's. Drop it or demote it (D5).
- [ ] **S10.** Provenance.
  - Every regenerated exhibit is stamped "(uncommitted changes)".
  - `table_published_estimates.tex` is stamped `210a478`.
  - Rerun from a clean committed state (Phase 5).
- [ ] **S11.** A supplement table note contains the internal path `r_project/simulation/mc_generate.R`, found by the PDF text scan of `jbes_supplement_blind.pdf`. Replace it with "replication archive".
- [ ] **S12.** LaTeX comments mention "REFEREE REPORTS" (`sdf_paper.tex:72`, `:82`, `:118`). Strip comments if source files are ever uploaded.
- [ ] **S13.** Neon's plan has inconsistent tracking: its tracker says done while every detailed checklist is unticked. Use this file as the tracker from now on.
- [ ] **S14.** Length: the supplement grew from 60 to 85 pages, and the main text is exactly 40. Proposed target: supplement ≤ 65 pages after moving and dropping material (D5).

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
- [ ] New Table 2 per D3, via `results/main_exhibits_u.R` → `main_u/table_E1_beta_jbes.tex`. Move the current Panel A to the supplement.
- [ ] Table 3 (`table_E2_alpha_beta_jbes.tex`): keep α + βF̄. Rewrite the Panel B notes per R2-5.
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
- **Q2. Inference rule.** A, B or C (G4)? The recommendation is A.
- **Q3. Path-CUE.** Drop it, or keep one supplement line?
- **Q4. Log-linear deflator.** Keep it as robustness only (recommended), or give it a main-text role?
- **Q5. Reference parameter for Ŭ.** Two-step β̂_{U,0}, which adapts to the data and is what the text currently reports? Or fixed (0, 1), which is simpler but is not the truth when β₀ ≠ 1? Decide after G1.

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
- **Arithmetic in Tables 2–3** (`table_E1_beta_jbes.tex`, `table_E2_alpha_beta_jbes.tex`).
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
- The score intervals quoted in Table 2 and at `:719` are hard-coded text, not computed output (R2-8).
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
