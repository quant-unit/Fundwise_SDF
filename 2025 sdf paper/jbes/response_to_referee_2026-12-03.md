# Response record: mock JBES referee report of 3 December 2026 (second round, minor revision)

Report: `output/pdf/jbes_referee_report_2026-12-03.pdf` (2 pp.). It follows the 2 December report (record: `response_to_referee_2026-12-02.md`).
Status: changes made on 2026-12-03, uncommitted at the time of writing.

The report accepts the horizon, Buyout and full-set responses and asks for three corrections. Both quantitative claims were checked before editing and hold exactly.

## 1. The bias diagnostic of Theorem 2(b) can report bias when the true bias is zero

**Check.**
- The code computes the vintage sensitivity as a ratio over the same funds' realized distributions (`empirical.div.sensitivity` in `helper/jive_pathiv_extensions.R`): Σ disc. distribution × cumulative sensitivity / Σ disc. distribution. In the referee's scalar example this is the distribution duration, and the stated values 5/4, 13/8 and 7/4 follow.
- An exact enumeration with fractions gives E[PV] = 0, E[U] = 0, E[U·S] = −1/64, Hessian 169/32, and a limit of −1/169 for the diagnostic.
- Mechanism: U and Ŝ are built from the same funds, and Ŝ is a ratio, so Cov(U, Ŝ | G_v) ≠ 0 even when c_v = 0. If Ŝ were additively separable across funds, the cross term would vanish under conditional independence.

**Changes.**
- **Main Theorem 2(b):**
  - The *Bias* part now states the population displacement, 2𝓗₀⁻¹V⁻¹Σ c_v S_v^div.
  - It calls the sample analogue "a diagnostic calibrated by simulation, not a consistent estimate", because both factors come from the same funds.
  - The *Test* part is unchanged.
- **Supplement B.3 (proof of Theorem 2(b)):**
  - S_v^div weights by *expected* discounted distributions, so it is G_v-measurable; Ŝ_v^div weights by *realized* ones.
  - The decomposition E[U Ŝ | G_v] = c_v E[Ŝ | G_v] + κ_v. The diagnostic is consistent only if the κ_v average to zero.
  - The two-fund example with its exact numbers (limit −1/169 at zero displacement).
  - A construction that removes the cross term: a leave-pair-out sensitivity for n_v ≥ 3, valid under a static shock (the ratio is invariant to it). It is stated but not pursued.
- **Monte Carlo reading (Table C.2):**
  - Under the shocks, the diagnostic is 0.99–1.09 times the actual U_{v,0} bias (Buyout) and 0.75 times it (strong VC).
  - In the null designs, where the displacement is zero, it is −0.014 to −0.006, the same size as the estimator's own finite-sample bias (−0.014 to −0.006). So the cross term is small at the calibrated pool sizes.
  - The C.2 caption, column header and note now say "diagnostic" (`results/make_upgraded_exhibits.R`).
- **Elsewhere:** main §4.3, Supplement C.6 and D.2 say "diagnostic". The D.2 statement that "two different corrections agree" (Preqin 1.36 / 1.58 vs 1.32 / 1.52; Buyout 1.24 / 1.34 vs 1.25 / 1.35) now adds that the diagnostic is calibrated, not consistent.

## 2. Count the endpoints of the inverted sets (Table C.14, path-averaged rows)

**Check and rerun.** New mode `endpoints` in `simulation/mc_breakeven_targets.R` takes every draw that rejects the averaged target and evaluates the corrected test over Θ (|α| ≤ 24% a year). It uses the same seeds, first steps, statistic and critical value. The grid is 0.25 points, refined to 0.05 points on a side with no accepted value. The run first reproduces point coverage and the tail counts exactly (built-in check). Output: `results/mc_extensions/BT_breakeven_endpoints.csv` (+ `_draws.csv`).

| Averaged target | Point coverage | Lower-tail rejections | Wholly above | Wholly below | Both sides |
|---|---|---|---|---|---|
| No shared shock, 2.40% | 86.8% | 0/500 | 0/500 | 66/500 | 0 |
| Shared shock, 2.14% | 95.0% | 5/500 | 1/500 (0.2%) | 20/500 | 4/500 |

This matches the referee exactly. Draw 47 is the only set wholly above its target. Draws 134, 221, 348 and 490 accept values on both sides; for draw 134 our coarse grid finds the lower piece ending at −5.61% and the upper piece starting at +2.89%, consistent with the referee's finer −5.45% and +2.75%.

**Changes.**
- **Table C.14 Panel B** (`results/jbes_supp_exhibits.R`):
  - The column reads "Set wholly above / below target"; the averaged rows now use the measured locations, 0.0 / 13.2 and 0.2 / 4.0. Point coverage stays in its own column.
  - The note defines both columns, explains how sets are located (path-specific within ±12% a year of the target, averaged over Θ) and that rejected draws accepting values on both sides count in neither column.
  - The note adds that, with shared shocks, the noise-free twin's break-even and the conditional root of the noisy criterion can differ.
- **Supplement Remark C.2(iii):** point coverage versus set location, with the 0 and 1 of 500 and the four two-sided sets. The design-wide maximum for a set wholly above its target is now 0.8% (it was 1.0%; the 0.8% is the oracle-horizon row of Table C.13).
- **Main §4.3:**
  - "a set wholly above it … occurs in at most 0.4% of draws" (was 1.0%; 0.4% is the maximum over the C.14 designs).
  - The 86.8% / 95.0% point coverage stays visible.
  - The path-specific target is described as "each path's noise-free break-even".

## 3. Carry the assumptions and the empirical qualification into the main text

- **Main §3.4:**
  - The set averaged over new paths covers *the break-even of the population criterion*, under mean homogeneity and a fixed bandwidth ratio.
  - Under a unit loading, that break-even is the true abnormal return without shared shocks or when the duration score vanishes at the chosen horizon.
  - The conditional-path variant is now only referenced to Proposition C.3.
- **Supplement Proposition C.3(b):**
  - It now imposes E[PV_i(θ₀) | G] = 0 given the public path and *all* vintage designs.
  - A sentence after the proposition explains that Condition (X) conditions only on the own vintage's design. The stronger condition follows from (X) when, given the public path, each fund's payoff is independent of the other vintages' designs.
- **Main §3.1:** the sign claim now carries Corollary B.1's condition (expected discounted J-curve at or below zero until the fund ends). The Preqin numbers are cut to "negative in only 2 of 48 vintages".
- **Abstract** (172 words; limit 200): "buyout's fitted market loading crosses one at abnormal returns of roughly two to three percent a year, although evidence that this threshold is positive rests on early vintages and terminal valuations".
- **Conclusion:** pairing removes the bias in the independent case; duration matching offsets its first order in the correlated case "under the stated conditions".

## Page budget

The additions pushed the main text to 36 pages. Three items moved to the supplement, where their content already sits or now sits:
- the conditional-path variant of C.3, from §3.4;
- the Preqin curvature detail, from §3.1 (kept in B.11);
- the levered-payoff sentence, from §5.2 (now at the end of D.2's Buyout robustness paragraph).

The Theorem 2(b) explanation is in B.3.

**Build:** main text 35 pp.; supplement 69 pp. (+1: the B.3 example and the C.3(b) note); Additional Results 39 pp. (after the authors' move of old S.1 and the literature section to the Additional Remarks). All three have 0 errors, 0 undefined references and 0 overfull lines.

## Package

- **Blind PDFs:** rebuilt with blank metadata. The leak scan finds only the three accepted Tausch–Pietz self-citations.
- **Cover letter:** now says 69 supplement pages.
- **README:**
  - Describes mode `endpoints` (~4 min with 10 workers) and lists its two output files.
  - Additional Results numbers are re-checked against the build after the authors' restructuring. Tables and sections after the removed S.1 moved down by one; figures are unchanged; old Table S.1 is now Additional Remarks Table R.1.
- **Archive:** 168 files, leak scan clean. A fresh unzip reproduces Tables C.2 and C.14 exactly, apart from the stamp.
- **Exhibit stamps:** the regenerated exhibits read "(uncommitted changes)" until a commit and clean rerun of `make_upgraded_exhibits.R` and `jbes_supp_exhibits.R`.
