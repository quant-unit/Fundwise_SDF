# Response record: mock JBES referee report of 2 December 2026

Report: `jbes/jbes_referee_report_2026-12-02.pdf` (major revision, six points).
Work done 2–3 December 2026 on branch `revision-2026`.
Commits: `3290fd4` (all six points), `6106ae8` (script names, null-referenced sets), `bd0b2ca` (clean exhibit rerun) and `ef26024` (blind PDFs, README, archive).
Status: committed, **not pushed**.

Every factual claim in the report was checked against the paper, the code and the result files, and all of them are correct. The referee's Buyout reruns (leave-one-out, all-funds and NAV-20 screens) reproduce exactly with our routines.

Supplement numbers below are those of the current build: Online Supplement 68 pp., main text 35 pp.

---

## Point 1. Which break-even return the score test covers

**Referee.**
- Corollary 1 needs every vintage's score centered, which fails at pseudo-true points on the curve.
- Coverage is not stated as conditional or unconditional.
- The Table C.11 target (now C.13) is a noise-free twin.
- Power is low.
- The bandwidth S = ⌈1.3√V⌉ sits uneasily with fixed-b theory, and pool sizes trend.
- Separately: the loading is the loading of a fitted benchmark, and levered payoffs bias it.

**What we did.**
- **New Proposition C.3** (Supplement Section C.3) with Assumption C.2, mean homogeneity: score means balanced over calendar time, the first-moment companion of A5.
  - *(a) Averaged over new paths:* the corrected test the paper reports covers the population break-even asymptotically, and that break-even equals the true abnormal return when the loading is one and there are no shared shocks. Under shared shocks the proposition names the target.
  - *(b) Conditional on the realized path, no shared shocks:* a null-referenced variant (scale reference fixed at the hypothesized point (α, 1)) has asymptotically exact size for the true abnormal return under a unit loading. The paper's corrected test is exact conditionally only at α₀ = 0, which covers the Table 2 test.
- **Remark C.2** says what is not covered:
  - the first-step drift of the corrected test at α₀ ≠ 0 conditionally (formula verified to first order: correlation 0.998, slope 1.00);
  - pseudo-true break-evens conditionally;
  - finite-sample skew for path-averaged targets.
- **Finite samples** (new Table C.14, `simulation/mc_breakeven_targets.R`):

  | Design (true loading 1) | Rejection: corrected / uncorrected / null-referenced |
  |---|---|
  | V = 25, α₀ = 0, no shock | 0.8 / 1.0 / 1.2% |
  | V = 25, α₀ = 0, 2c shock | 1.4 / 2.0 / 2.0% |
  | V = 25, α₀ = 6%/yr, no shock | 2.8 / 1.8 / 1.0% |
  | V = 25, α₀ = 6%/yr, 2c shock | 3.2 / 3.0 / 2.2% |
  | V = 100, α₀ = 6%/yr, no shock | 5.2 / 5.2 / 4.0% |
  | V = 100, α₀ = 6%/yr, 2c shock | 6.4 / 7.8 / 8.4% |

  - At β₀ = 1.25, the sets cover the path-averaged break-even in **86.8%** (no shock) and 95.0% (2c) of draws.
  - The misses come from numerator–variance skew, not from centering or persistence, and almost all place the set *below* the target.
  - The error that would overstate a lower bound (a set wholly above its target) is ≤ 1.0% in every design, against 2.5% nominal.
  - **Main text (§3.4):** the formal target is the true abnormal return under a unit loading; for other loadings we use only the lower end, a one-sided bound.
- **Power:** reported next to coverage in §4.3. With 25 vintages, the test rejects a unit loading at α = 0 in 10.4% (no shock) and 5.8% (2c) of draws when β₀ = 1.25; with 100 vintages, 97.8% and 59.2%.
- **Critical values:** with heteroskedastic vintage scores on the Buyout calendar, the 95% fixed-b critical value is 2.28–2.82 across ten variance profiles, against the 2.79 used (§3.4, Supplement C.5). On Preqin, Buyout's lower ends stay at 0.41–0.76% (EW) and 0.79–1.31% (FW) a year for S ∈ {4, 7, 10, V}.
- **Economic reading:**
  - Buy-and-hold levered payoffs equal the benchmark at a unit loading, so their downward bias cannot produce β̂ > 1 from β₀ = 1 (§5.2).
  - The Table 2 notes report that neither the Condition-(P) inception moment ([0.95, 3.99] and [0.80, 3.99]) nor Path-IV (1.9 and 1.0 SE above one) rejects one, so the Buyout rejection rests on (X) and the sharper pair-product estimators (§5.2).

## Point 2. What two funds identify

**Referee.**
- (P) vs (X).
- Two funds identify a product of means, and opposing slopes can make θ₀ a local maximum.
- "Only across vintages" is too strong.
- Curvature is not the same as sampling precision.

**What we did.**
- **J-curve representation** (Supplement Section B.11; Lemma B.2, Corollary B.1, Example B.1, Remark B.2). By summation by parts, a fund's sensitivity is its expected discounted J-curve weighted by (1, F_u)/G_u.
  - In the abnormal-return direction, every fund that stays under water until it ends has a negative sensitivity, so pairs always identify α locally.
  - In the loading direction, the sensitivity equals the α-sensitivity times the depth-weighted market excess return while under water. Opposing slopes therefore need capital at work in markets of opposite average sign. This also gives the ridge slope F̄_v of Proposition 3 an interpretation.
- **Preqin** (numbers in the B.11 text; the table moved to Additional Results Table S.12 on 2026-12-03): the identity matches finite differences to 3 × 10⁻⁹ on all 815 funds.
  - Loading-direction pair curvature is negative in 2/25 Buyout vintages (1997 and 2000, where the pooled sensitivity nearly vanishes) and in 0/23 VC.
  - Within-vintage timing accounts for ≤ 22% (BO) and ≤ 41% (VC) of fund-slope dispersion. This is the referee's point; Remark B.2 concedes it and leaves timing-specific moments to future work.
- **Main text:**
  - §2.2: exit timing alone does not separate (P) and (X).
  - §3.1: a short "price of removing own squares" paragraph.
  - §3.3: the F̄_v interpretation, and "only across vintages" limited to criteria with one pooled error per vintage.
  - Proposition 3(b) is now "the best-determined combination" (curvature metric), with a sentence that sandwich and curvature agree in Buyout but not in VC.

## Point 3. The empirical horizon and the population equation

**What we did.**
- **Weights:** under a static shock, the model-consistent weights are the squared discounted *calls*.
  - Net or gross flows (gross shortens the root by 0.3–0.5 years) with equal or call-based weights: roots of 10.5–12.8 years, two-step loading within 0.023 of its 12.5-year value (Table D.1).
  - Estimated shared-shock-covariance weights lengthen VC's root to 14.7–17.9 years (loading −0.01 to −0.04).
  - Realized-distribution weights give 17.7–20.2 years (loading down by up to 0.14, inside its SE).
- **Feasible rule:** main Table 1 Panel B now reports fixed 12.5 years, a plug-in Ĥ re-estimated in every draw, and the infeasible H₀*, with bias, RMSE and size. Short VC strong shock: Ĥ gives +0.020 / 0.452 / 3.2%, against −0.379 / 0.523 / 8.0% for the fixed horizon. Baseline VC: Ĥ costs RMSE (0.364 vs 0.268). No rule dominates (Table C.10, all 16 designs).
- **Wording:** 12.5 is "fixed in advance" (§3.2, §5.1). Proposition 2's scope is stated (T_eff > 0 condition; the stationary-point caveat).

## Point 4. Separate the specification test from the bias calculation

**What we did.**
- Theorem 2(b) is split into *Test* (joint specification test) and *Bias*. The bias is now the average of vintage products, 2Ĥ₀⁻¹V⁻¹Σ U_{v,0} S_v^div, called an estimate, not a bound. The supplement proof explains why no bound exists: S_v^div changes sign on Preqin.
- **Monte Carlo** (suite A3 rerun; existing columns reproduce exactly). The new estimate is 0.99–1.09 times the actual bias under the Buyout shocks and 0.75 times under the strong VC shock, with the right sign under the null. The old product of averages overstated by 40–62% (Table C.2).
- **Preqin:** U_{v,0} minus the estimate gives 1.24 / 1.34 (BO) and 1.36 / 1.58 (VC), close to the two-step estimates 1.25 / 1.35 and 1.32 / 1.52; two different corrections agree (D.2).
- **Power:** the direct test catches the moderate Buyout shock in 47% of panels, but at that shock the two-step estimator is unbiased (−0.001), so the Buyout estimate does not rest on the non-rejection (Supplement C.6, citing Table C.6; the sentence was in §5.2 until 2026-12-03).

## Point 5. Strength and sensitivity of the Buyout result

**What we did** (`results/empirical_buyout_robustness.R`, Table D.2):
- The loading at α = 0 stays above one in every check.
- The break-even stays at 1.7–3.7% a year under every single-vintage deletion and both screens, and reaches 1.1% only if all terminal NAVs are written off.
- The formal lower bound is fragile: zero abnormal return enters the set without 1987 (both weightings) or 1991 (EW), or with NAV write-downs of 50% (EW) or 100% (FW).
- 1987 (four funds) contributes about a quarter of the score numerator; 1991 (three funds) 12–13%.
- §5.2 now says the lower bound "is the fragile part" and ends on "break-even at about two to three percent a year".
- The data are described as seasoned cash flows with booked terminal NAV (9.6% / 15.7% of value), and the selected population is named.

## Point 6. Full sets and the matched VC comparison

**What we did.**
- Table 3 prints full sets over Θ (e.g. VC EW [−24, −19.5] ∪ [−3.52, 24]), and its note explains the bound.
- The Table 2 notes give the matched VC gap 0.435 (jackknife SE 0.331) and 0.551 (0.426), against 0.194 / 0.222 from the variance trap alone; §5.2 says this. The direct-test p-value is decoupled from it.
- Size weighting is described as ω(1−ω) for pair products.

---

## Page budget (main text back to 35 pp.)
These moves keep the content but relocate it. No prose was squeezed.
- The public-SDF and disaster-collapse discussion and the GSW20 remark moved to Supplement Appendix A.
- Table 1 Panel C became Supplement Table C.12.
- Proposition 2(iii) now states the MSE limit in words; the expansion was already in B.13.
- Theorem 2(c) is stated in words.
- Two redundant sentences were cut, and the roadmap and Supplementary Materials statement were shortened.

Follow-up on 2026-12-03, after checking whether the response inflated the empirical section:
- §5 prose had grown from 668 to 861 words on the same pages (27–30). The supplement grew from 56 to 68 pp. Theory and simulation account for 9 of the 12 new pages (A+B +3, C +6) and Appendix D for 3 (6 → 9 pp.).
- The 47% power sentence moved from §5.2 to Supplement C.6.
- Table D.3 (J-curve checks on Preqin) moved to the Additional Results as Table S.12. B.11 now states the numbers that main §3.3 quotes. Old Tables D.4–D.6 are now D.3–D.5, and Additional Results tables from S.12 onward moved up by one; the README is renumbered.
- `\clearpage` before the supplement bibliography: two Appendix D tables had floated into the References.
- Main text still 35 pp.; supplement still 68 pp. (the saved half page is absorbed by float placement).

## Not done or open
- **Citations:** no new citations were added. Sun–Phillips–Jin and NAV-conservatism papers were considered and not used.
- **Supplement length:** 68 pp., above the old soft target of 65.
- **Additional Results Table E1** (not submitted) still says "c_v bound".
- **Cover letter build:** the TeX installation does not accept the `parskip` `skip=` option (pre-existing); the PDF renders.
- **Push** is left to the authors.
