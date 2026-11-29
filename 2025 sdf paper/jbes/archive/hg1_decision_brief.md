# Decision brief: which compounding horizon should the paper use? (H-G1, Q11)

*Prepared 2026-11-29 for an outside review. Self-contained: no other file is needed to follow it.*
*Decided 2026-11-29 by the authors: option (i), fixed H = 12.5 years. Data-driven horizon selection moves to the paper's conclusion as future research (see `revision_plan.md`, Section 1A, "Pillar 2 decided"). This brief is now the record of that decision.*
*Source of every number: the result files listed in Section 12, recomputed before writing.*

---

## 1. The question

The paper's headline estimator, two-step Ŭ_{v,H}, needs a compounding horizon H (years).

The paper currently uses a fixed **H = 12.5 years**.

A simulation gate, H-G1, was run to choose a **data-driven ("plug-in") horizon rule** instead:
- Its pass criteria and run order were fixed before it ran.
- None of the four pre-registered rules passed.
- One rule added after seeing part of the results, called **(b1)**, passed in all 16 designs.

The authors must choose between:
- **(i)** the fallback fixed in advance: keep H = 12.5, state its limitation, and report a plug-in as a sensitivity check;
- **(ii)** adopting (b1) as the horizon rule, disclosed as a post-hoc refinement and confirmed on fresh simulation seeds first.

The choice does **not** change the empirical results: on the actual data, every rule gives the same estimates to within 0.019 (Section 8). It changes what the paper claims as its *method*, and how credible that claim is.

---

## 2. Background needed to follow the decision

### The setting
- **Data.** Preqin North American Buyout and Venture Capital (VC) fund cash flows, vintages up to 2010.
  - Buyout: 383 funds in 25 vintages (1985–2010).
  - VC: 432 funds in 27 vintages (1982–2010), 23 of them with at least two funds.
  - Two weightings: equal-weighted (EW) and fund-size-weighted (FW).
- **Model.** A benchmark stochastic discount factor with monthly gross deflator G_u(θ) = 1 + r_{f,u} + α + β·F_u, where F_u is the public market excess return.
- **Target.** The market loading β of the funds' cash flows, with α ≡ 0 in the headline.

### The estimator
- **Pricing error.** For fund i, the pricing error at horizon H is its inception net present value (cash flows discounted at G(θ)), multiplied by a compounding factor A_{i,H}(θ). That factor is the average compounded benchmark return over the first H months after the fund starts. At H = 0 the factor is 1.
- **Pair products, U_{v,H}.** For each vintage v, average the products e_i·e_j over pairs of *distinct* funds in v. Using distinct pairs removes each fund's own idiosyncratic noise exactly (an order-2 U-statistic, equivalent to jackknife IV). The estimator minimizes the average of U_{v,H}(β) over vintages.
- **Scale normalization, Ŭ_{v,H}.** Ŭ_{v,H}(β) = U_{v,H}(β) / A_{v,H}(β_ref)².
  - It divides by the compounding factor evaluated at a fixed reference.
  - This keeps vintage weights stable and leaves the β-dependence of the compounding intact.
  - "Two-step" means β_ref = β̂_{U,0}, the estimate at H = 0.

### Why a horizon matters: shared vintage shocks
- If all funds of a vintage share a common payoff shock (variance c_v > 0), pair products no longer have zero mean at the true β.
- The estimator then moves β to shrink the *scale* of the errors, which biases it.
- At H = 0 the bias is upward: inception values fall as β rises. In the simulations the H = 0 estimator is biased by +0.04 to +0.25 under shared shocks.
- Compounding to horizon H adds a scale term that *rises* with β, and so offsets the pull.

### Proposition 2(i) in the paper: duration matching
- The first-order score bias at the true θ0 is proportional to the average over vintages of the bracket (S̄^comp_{v,H}(θ0) − S̄^eff_v(θ0)).
  - **S^comp**, the compounding sensitivity: ∂ log A_{v,H}/∂θ, averaged over the first H months.
  - **S^eff**, the effective discounting sensitivity: under a static vintage shock, the present-value-weighted cumulative sensitivity at the fund's distribution dates.
  - Both use the cumulative sensitivity S_t(θ) = Σ_{u≤t} ∇_θ G_u / G_u. For β this is Σ F_u/G_u; for α it is Σ 1/G_u.
- **The duration-matched horizon H0\*** is the H that sets this bracket to zero on average.
  - In a constant-return benchmark, H0\* = 2·T_eff when the return rate is zero, and it **decreases in the discount rate**.
  - So a higher β, meaning more discounting, gives a shorter H0\*.
- **Proposition 2(ii).** Overlapping *calendar-time* shocks lengthen H0\*, by 2.1–2.4 years in the paper's calibration. AR(1) persistence across vintages leaves it unchanged.
- **Proposition 2(iii).** With more than one parameter, a single H cannot generally set all score coordinates to zero. The α-root and the β-root differ.

### The empirical plug-in Ĥ0\*
- Evaluate the bracket on the observed cash flows and the historical factor path at an estimate θ̂.
- Solve for H on a grid from 0.5 to 30 years in 0.25-year steps.
- In the simulations, clip the result to 5–20 years, and fall back to 12.5 years if there is no root.

### Inference
The paper's rule is a **null-evaluated score test**:
- the per-vintage score at the hypothesized β;
- studentized by a fixed-b Bartlett HAC across vintages ordered by year, with bandwidth ⌈1.3√V⌉ and Kiefer–Vogelsang (2005) fixed-b critical values;
- with a correction for estimating the reference β̂_{U,0} (stacked influence function).

Wald intervals with the corrected SE are reported only as approximate, because Wald over-rejects under shared shocks. The estimated horizon is treated as fixed in all tests.

---

## 3. What is wrong with the original plug-in, (b): the feedback loop

Variant (b) evaluates the duration bracket at the first-step estimate β̂_{U,0}. Under shared shocks:
1. β̂_{U,0} is biased **upward**: +0.137 in `m4_shared2`, +0.249 in `u_vc_shared`.
2. H0\* decreases in β, so Ĥ comes out **too short**. In `u_vc_shared` the median is 11.8 years, against 13.0 for the same VC design without shocks.
3. A horizon that is too short **under-corrects**, so the final Ŭ stays biased upward: +0.049 in `u_vc_shared`.

The correction is weakest exactly where it is most needed: the stronger the shock, the more biased the input, and the shorter the horizon. An external review flagged this before H-G1. An earlier check (G3) had measured the +0.049.

---

## 4. What (b1) is

**(b1) is one fixed-point step of (b).** It recomputes the horizon at the better estimate that (b) itself produces, then re-estimates.

**Algorithm, per data set:**
1. β̂_0 = argmin_β average over vintages of U_{v,0}(β). This is the inception pair-product estimate, which is also the normalization reference.
2. Ĥ_b = H0\*(β̂_0): the root of the duration bracket at β̂_0 (clipped to [5, 20] years; 12.5 if there is no root).
3. β̂_b = argmin_β average of Ŭ_{v,Ĥ_b}(β; reference β̂_0). This is variant (b).
4. Ĥ_b1 = H0\*(β̂_b): **the same root, now evaluated at β̂_b instead of β̂_0** (same clipping).
5. β̂_b1 = argmin_β average of Ŭ_{v,Ĥ_b1}(β; reference β̂_0). **This is variant (b1).**

**Why it works:**
- β̂_b is much less biased than β̂_0 (+0.049 against +0.249 in `u_vc_shared`; +0.008 against +0.137 in `m4_shared2`).
- So step 4 evaluates the bracket close to the truth, and the horizon lands near the shock-free duration match.
- In the simulations, (b1)'s horizon is the **same with and without shared shocks** at each deal schedule:
  - 12.7–13.0 years at the 5/11.5 schedule;
  - 8.9 years at 3/8;
  - 15.8 years at 6/14.

**What (b1) is not:**
- It is not a new estimator. The criterion (two-step Ŭ), the reference (β̂_0) and the inference (null-score test with the first-step correction) are unchanged. Only the horizon changes.
- It is not iterated to convergence. Only one step was tested.
- The normalization reference stays β̂_0. Moving it to β̂_b was not tested.

**Cost per data set:** two root-finding passes and three one-dimensional optimizations, against one and two for (b). This is negligible.

---

## 5. How H-G1 was run

### Variants
| Label | Horizon rule | Status |
|---|---|---|
| (a) | fixed 12.5 years | pre-registered |
| (b) | β-root at β̂_{U,0} (the existing plug-in) | pre-registered |
| (c) | α-root at the fixed reference (α, β) = (0, 1), pooled over vintages. It does not depend on any estimate (timing and public path only). | pre-registered |
| (d) | α-roots per vintage at (0, 1), giving each vintage its own horizon | pre-registered |
| (b1) | one fixed-point step of (b) (Section 4) | **post hoc** |

Why (c) and (d) were the pre-registered hope:
- they remove the feedback, because they don't depend on β̂;
- they would let the paper treat the horizon as non-random, which drops the question of inference with an estimated horizon.

### Pass criteria (fixed before the run)
1. |bias| ≤ 0.03 in **every** design.
2. Among the variants that pass, the lowest median RMSE ratio relative to (a).
3. Ties go to (c) before (d).
4. If none passes, use (a), state the mismatch limitation, and report (b) as a sensitivity check.

**Run order (fixed before the run and approved by the authors).** Run (c) first. Build (d), which needs new per-vintage horizon code, only if (c) fails.

### Designs: all 16 satisfy strict factor-path exogeneity

**Common to all designs:**
- simulated funds on the historical US public factor path, with quarterly cash flows to 2021;
- fund counts per vintage equal to the empirical Preqin counts;
- 15 deals per fund, with lognormal deal shocks of monthly s.d. 0.130 (Buyout shape) or 0.154 (VC shape);
- a default deal schedule of a 5-year investment period and holdings up to 11.5 years;
- true α = 0 and β = 1 unless stated.

| Design | What varies |
|---|---|
| core_BO, core_VC | no shared shock |
| het_time_BO | schedules alternate by vintage: 6/14 years in even vintages, 2/4 years in odd ones |
| m7_beta2 | true β = 2, no shock |
| m4_shared | shared vintage shock, log-s.d. 0.153 (matches Buyout's measured U level) |
| m4_shared2 | log-s.d. 0.306 (about VC's level) |
| u_vc_shared | VC shape, log-s.d. 0.50 (strong) |
| b15_shared2 | m4_shared2 with true β = 1.5 |
| m4p_shared2 | m4_shared2 with AR(1) persistence 0.6 across vintages |
| cal_R3b_BO | calendar-time shock (σ_W = 0.306, i.i.d.), shared by all vintages alive at the time |
| …_short / …_long | core_BO, core_VC, m4_shared2 or u_vc_shared with every vintage on a 3/8 (short) or 6/14 (long) schedule: a deal-schedule mismatch |

**Draws and seeds.** There are 300 draws per design, except 250 in `u_vc_shared`, `cal_R3b_BO` and `u_vc_shared_short`. The seeds are the same as in the earlier runs:
- results for (a) and (b) were read from stored draws;
- the first step reproduces those draws to 5·10⁻¹⁵;
- the new per-vintage horizon code reproduces the original functions exactly.

### Timeline (for the disclosure question)
1. Before H-G1, the G3 check showed (b)'s +0.049 in `u_vc_shared`, and the feedback was diagnosed.
2. H-G1's variants, criteria and run order were written down.
3. **(c) ran and failed in 7 designs.**
4. A diagnostic on two draws showed that the per-vintage α-roots centre on the same value as the pooled root (median 14.0–14.1 years). So (d) was expected to fail as well; it was built anyway, as the rule required.
5. **(b1) was proposed at this point, after (c)'s results and before (d)'s, and run in the same job as (d).**
6. (d) failed in 7 designs. (b1) passed in 16.

---

## 6. Results

### Bias of two-step Ŭ by horizon variant
True β is 1, except 2 in `m7_beta2` and 1.5 in `b15_shared2`. **Bold** marks the failures of the pre-registered (a) and (b). "MC SE" is the Monte Carlo standard error of the bias for (b1); the other variants' SEs differ from it by at most 0.009.

| Design | Ĥ median: (b) / (b1) / (c) | (a) 12.5 | (b) | (c) | (d) | (b1) | MC SE |
|---|---|---|---|---|---|---|---|
| core_BO | 12.9 / 12.9 / 14.1 | +0.001 | +0.002 | +0.001 | +0.001 | +0.001 | 0.005 |
| core_VC | 13.0 / 13.0 / 14.2 | −0.005 | −0.002 | −0.003 | −0.002 | −0.005 | 0.006 |
| het_time_BO | 11.0 / 11.0 / 11.6 | −0.009 | −0.010 | −0.010 | −0.007 | −0.010 | 0.005 |
| m7_beta2 | 9.6 / 9.7 / 14.8 | +0.004 | +0.003 | +0.005 | +0.004 | +0.001 | 0.005 |
| m4_shared | 12.7 / 12.9 / 14.1 | −0.001 | −0.001 | −0.011 | −0.011 | −0.003 | 0.007 |
| m4_shared2 | 12.3 / 13.0 / 14.2 | −0.007 | +0.008 | −0.048 | −0.045 | −0.008 | 0.012 |
| u_vc_shared | 11.8 / 12.8 / 14.2 | −0.013 | **+0.049** | −0.115 | −0.109 | +0.005 | 0.024 |
| b15_shared2 | 11.3 / 11.6 / 14.6 | **−0.040** | +0.002 | −0.099 | −0.104 | −0.007 | 0.014 |
| m4p_shared2 | 12.4 / 12.9 / 14.1 | −0.007 | +0.007 | −0.043 | −0.043 | −0.005 | 0.018 |
| cal_R3b_BO | 12.3 / 12.7 / 14.0 | +0.024 | **+0.036** | +0.001 | −0.005 | +0.029 | 0.026 |
| core_BO_short (3/8) | 8.9 / 8.9 / 10.1 | −0.001 | −0.001 | −0.002 | −0.001 | −0.002 | 0.005 |
| core_BO_long (6/14) | 15.9 / 15.8 / 16.8 | −0.008 | −0.005 | −0.006 | −0.006 | −0.006 | 0.004 |
| core_VC_short (3/8) | 8.9 / 8.9 / 10.2 | −0.006 | −0.007 | −0.008 | −0.005 | −0.007 | 0.006 |
| m4_shared2_short (3/8) | 8.4 / 8.9 / 10.1 | **−0.163** | +0.007 | −0.063 | −0.051 | −0.011 | 0.014 |
| m4_shared2_long (6/14) | 14.8 / 15.8 / 16.8 | +0.029 | +0.003 | −0.034 | −0.034 | −0.012 | 0.010 |
| u_vc_shared_short (3/8) | 7.9 / 8.9 / 10.2 | **−0.379** | +0.020 | −0.144 | −0.113 | −0.028 | 0.030 |
| **Designs with \|bias\| > 0.03** | | 3 | 2 | 7 | 7 | **0** | |
| **Max \|bias\|** | | 0.379 | 0.049 | 0.144 | 0.113 | 0.029 | |
| **Median RMSE ratio to (a)** | | 1.000 | 1.025 | 0.986 | 0.986 | 1.006 | |
| **Max null-score size (5% nominal)** | | 8.0% | 4.4% | 6.0% | 7.6% | 4.8% | |

### RMSE and test size for the three serious candidates
"Score" and "Wald" are rejection rates at the truth, at 5% nominal, both with the first-step correction.

| Design | RMSE (a) / (b) / (b1) | Score size (a) / (b) / (b1) | Wald size (a) / (b) / (b1) |
|---|---|---|---|
| core_BO | 0.080 / 0.080 / 0.080 | 0.7 / 0.7 / 0.7% | 4.0 / 4.3 / 4.3% |
| core_VC | 0.107 / 0.109 / 0.105 | 2.3 / 1.7 / 2.0% | 6.0 / 6.0 / 6.0% |
| het_time_BO | 0.081 / 0.081 / 0.080 | 3.0 / 3.0 / 3.0% | 4.0 / 4.3 / 4.3% |
| m7_beta2 | 0.094 / 0.095 / 0.094 | 1.0 / 1.0 / 1.3% | 7.3 / 6.7 / 6.7% |
| m4_shared | 0.114 / 0.119 / 0.119 | 1.3 / 1.3 / 1.3% | 6.0 / 6.0 / 6.0% |
| m4_shared2 | 0.177 / 0.204 / 0.203 | 1.3 / 1.0 / 1.3% | 8.7 / 11.0 / 11.7% |
| u_vc_shared | 0.268 / 0.364 / 0.375 | 1.6 / 1.6 / 2.4% | 13.2 / 21.6 / 22.4% |
| b15_shared2 | 0.205 / 0.237 / 0.240 | 1.0 / 1.0 / 1.0% | 11.3 / 12.7 / 13.0% |
| m4p_shared2 | 0.276 / 0.314 / 0.315 | 3.0 / 2.3 / 3.0% | 13.7 / 17.3 / 17.7% |
| cal_R3b_BO | 0.391 / 0.415 / 0.417 | 5.6 / 4.4 / 4.8% | 26.8 / 28.0 / 27.6% |
| core_BO_short | 0.090 / 0.090 / 0.090 | 1.7 / 1.7 / 1.7% | 4.7 / 4.7 / 5.0% |
| core_BO_long | 0.072 / 0.074 / 0.072 | 3.0 / 1.7 / 1.7% | 4.0 / 3.3 / 3.3% |
| core_VC_short | 0.109 / 0.109 / 0.110 | 1.3 / 1.3 / 1.3% | 5.7 / 7.3 / 7.3% |
| m4_shared2_short | 0.257 / 0.245 / 0.243 | 2.0 / 1.3 / 1.7% | 13.7 / 10.7 / 10.3% |
| m4_shared2_long | 0.169 / 0.183 / 0.179 | 1.7 / 1.7 / 1.7% | 10.0 / 14.3 / 15.0% |
| u_vc_shared_short | 0.523 / 0.452 / 0.477 | 8.0 / 3.2 / 4.8% | 29.3 / 19.7 / 22.1% |

**(b1)'s horizon is well behaved.** Clipping to [5, 20] years binds in at most 0.8% of draws, except 5.2% in `u_vc_shared_short`. There is no root in at most 1.2% of draws. Ŭ hits the parameter bound in at most 0.4% of draws.

---

## 7. What the results mean

### 1. As pre-registered, no rule passes
- (a) fails under schedule mismatch (−0.163 and −0.379) and at β = 1.5 (−0.040).
- (b) fails through the feedback in `u_vc_shared` (+0.049), and in `cal_R3b_BO` (+0.036).
- The registered fallback is therefore (a), with (b) as the sensitivity check.

### 2. Why the timing-only rules (c) and (d) fail
- At β = 1 the α-root is 1.0–1.4 years *longer* than the β-root (14.1 against 12.9 years in `core_BO`). The exception is `het_time_BO`, at 0.6 years. The gap is 3.0 years at β = 1.5 and 5.2 years at β = 2.
- A horizon that is too long over-corrects: bias −0.034 to −0.144 in the seven designs with strong shared shocks. The weak-shock `m4_shared` gives −0.011.
- (d)'s median per-vintage horizon is within 0.1 years of (c)'s in every design. So the problem is the *direction* of the bracket, not pooling.
- The shared-shock bias acts through the β-score, which weights each month by F_u/G_u. The α-bracket weights each month by 1/G_u. On the historical path the two give different roots, exactly as Proposition 2(iii) implies.
- **Lesson: the duration match must be computed in the direction of the parameter being estimated, so it unavoidably depends on an estimate of that parameter.** Any β-direction plug-in has to deal with the feedback. (b1) is the simplest way to do that.
- (c) and (d) have the lowest RMSE (median ratio 0.986), but only because they trade bias for variance. The criteria rule that out.

### 3. (b1)
- It passes in all 16 designs: maximum |bias| 0.029, null-score size at most 4.8%.
- Paired on the same draws in `u_vc_shared`, (b1) minus (b) is −0.044 with a paired SE of 0.004. This is a precise improvement, not noise.
- It keeps (b)'s robustness to schedule mismatch, where (a) fails badly.
- **Cost:** RMSE 4–40% above (a) in the shared-shock designs when the schedule matches (`u_vc_shared`: 0.375 against 0.268). The estimated horizon is noisy and co-moves with the estimation error. Under mismatch, (b1)'s RMSE is 6–9% below (a)'s in the two shared-shock short designs and 6% above in `m4_shared2_long`. Against (b), it is about the same, except worse in `u_vc_shared_short` (0.477 against 0.452).
- **Inference:** the null-score test ignores the horizon's estimation error and still holds size. So no bootstrap over the plug-in step is needed for the paper's inference rule.
- Corrected Wald size is poor under shared shocks for every variant (up to 29%). This problem is already known, and it is why the paper's inference rule is the score test.

### 4. Monte Carlo noise in the 0.03 criterion
- The MC SE of the bias is 0.024–0.030 in `u_vc_shared`, `cal_R3b_BO` and `u_vc_shared_short`.
- In `cal_R3b_BO`, every variant's bias (−0.005 to +0.036) is within 1.5 MC SEs of zero. (b)'s failure (+0.036) and (b1)'s pass (+0.029) there cannot be told apart by noise alone.
- Failures that clearly exceed noise:
  - (a) at β = 1.5 (3.4 MC SEs) and under the short-schedule mismatches;
  - (b) in `u_vc_shared` (2.1 MC SEs, and 12 paired SEs away from (b1));
  - (c) and (d) in the seven strong-shock designs (at least 2.8 MC SEs each).

### 5. `cal_R3b_BO` may be a structural, not random, problem for every β-plug-in
- The plug-in uses the *static*-shock form of the bracket.
- Proposition 2(ii) says overlapping calendar shocks lengthen the optimal horizon by 2.1–2.4 years.
- (a), (b) and (b1) all sit at 12.3–12.7 years there, and all are biased upward (+0.024 to +0.036). (c) and (d) sit at 14.0 years and are unbiased.
- So (b1) probably under-corrects slightly under calendar shocks. Its +0.029 is likely partly real.

---

## 8. Preqin: the choice does not move the empirical results

Two-step Ŭ by horizon rule, recomputed on the data. "Score p" is the null-score p-value for β = 1; "Wald p" uses the corrected HAC SE.

| Series | Ĥ (years): (b) / (b1) / (c) / (a) | Ŭ: (b) / (b1) / (c) / (a) | Score p: (b1) / (a) | Wald p: (b1) / (a) |
|---|---|---|---|---|
| Buyout EW | 11.50 / 11.13 / 12.48 / 12.5 | 1.251 / 1.252 / 1.249 / 1.249 | 0.031 / 0.023 | 0.086 / 0.077 |
| Buyout FW | 11.57 / 11.05 / 12.72 / 12.5 | 1.343 / 1.338 / 1.357 / 1.354 | 0.028 / 0.015 | 0.089 / 0.063 |
| VC EW | 12.25 / 12.81 / 12.92 / 12.5 | 1.325 / 1.321 / 1.320 / 1.323 | 0.419 / 0.419 | 0.501 / 0.501 |
| VC FW | 11.50 / 12.27 / 12.97 / 12.5 | 1.531 / 1.521 / 1.514 / 1.518 | 0.293 / 0.292 | 0.352 / 0.352 |

- Across the rules, Ŭ moves by at most 0.019, and every data-driven horizon lies between 11.0 and 13.0 years.
- The qualitative Buyout result is the same under every rule: the score test rejects β = 1 (p = 0.015–0.031), and the corrected Wald test does not (p = 0.060–0.089).
- For context, the H = 0 estimates are β̂_{U,0} = 1.15 and 1.20 for Buyout (EW and FW), and 1.49 and 1.74 for VC.
- The paper's direct test finds no shared shocks in Buyout and strong ones in VC.

---

## 9. The options

### (i) The registered fallback: fixed H = 12.5
- **What the paper says:** H = 12.5 is the duration-matched horizon for this data. Every data-driven duration match lands at 11.0–13.0 years. A fixed horizon is not a general rule: with different deal schedules it over- or under-corrects (supplement table). A plug-in is reported as a sensitivity check.
- **For:**
  - It is the pre-registered outcome, so there is no post-hoc step.
  - It is the simplest option and the most precise when the schedule matches.
  - It needs no estimated-horizon discussion.
  - The paper already says the plug-in "corroborates H = 12.5".
- **Against:**
  - It is not a method a reader can carry to other data: they would have to compute a plug-in anyway, and the plain plug-in (b) has the feedback problem.
  - It weakens one of the paper's three main contributions, which promises "duration matching with a plug-in horizon".
  - It fails at β = 1.5 (−0.040) and badly under schedule mismatch.
- **Sub-choice:** the registered sensitivity check is (b). Using (b1) as the sensitivity check instead would itself be a small post-hoc change.

### (ii) Adopt (b1), after a confirmation run on fresh seeds
- **What the paper says:** H is set by duration matching (Proposition 2(i)), evaluated at a preliminary estimate. Because the inception estimate is biased upward under shared vintage shocks, which shortens the matched horizon, the horizon is updated once at the horizon-corrected estimate. A disclosure sentence follows: the one-step update was adopted after simulations showed that the inception-based plug-in inherits the first-step bias (supplement table).
- **For:**
  - It is the only rule unbiased across schedules, shock levels and β = 1.5, with a valid score test.
  - It delivers the pillar's promise of a data-driven duration match.
  - It fixes a mechanism that was diagnosed *before* the gate, rather than being found by search.
  - It adds about three sentences to the method section and one supplement table.
  - It changes nothing empirically.
- **Against:**
  - It is post hoc: five variants were tried and the one that passed is adopted (a forking-paths concern), which the confirmation run is meant to address.
  - RMSE is 4–40% higher than (a) when the schedule happens to match.
  - It is a one-step rule, not a converged fixed point, which looks ad hoc to some readers.
  - It is probably slightly biased under calendar shocks (Section 7, point 5).

### (iii) Not recommended
- (b) as the headline, with its feedback stated as a limitation: it fails beyond noise in `u_vc_shared`.
- Further variants: the converged fixed point, a β-root at a fixed β = 1 reference, a calendar-shock bracket. These run straight into the paper's scope guard: one in, one out; at most 40 pages; no new machinery.

---

## 10. The confirmation run under option (ii), and its known risk

**Proposed design** (to be fixed *before* running):
- fresh seeds (offset from all earlier runs);
- the same 16 designs;
- (a), (b) and (b1) computed on the same new draws;
- 1,000 draws in the three designs whose MC SE exceeded 0.02 (`u_vc_shared`, `cal_R3b_BO`, `u_vc_shared_short`), and 300 elsewhere;
- an unchanged criterion: |bias| ≤ 0.03 in all 16 designs;
- if (b1) fails, fall back to (i).

The run takes roughly 10–15 minutes.

**Known risk.** In `cal_R3b_BO`, (b1)'s bias is +0.029 ± 0.026, and Proposition 2(ii) suggests a real positive bias there. Even with 1,000 draws (MC SE ≈ 0.014), the confirmation could fail in that one design for a structural reason that also affects (a) (+0.024). Two ways to handle it, which must be chosen *before* running:
- **strict:** any failure means fall back to (i);
- **scoped:** treat the calendar-shock design as outside the plug-in's derivation (it uses the static-shock bracket), report its bias as a stated limitation, and apply the 0.03 criterion to the other 15 designs.

---

## 11. Questions for the reviewer

1. Given the disclosure and a fresh-seed confirmation, is adopting the post-hoc (b1) acceptable? Or should the pre-registered fallback (i) stand, given that the empirical results are identical either way?
2. Is a one-step update principled enough to state as the rule, or would a referee expect the converged fixed point?
3. For the confirmation: strict or scoped treatment of the calendar-shock design?
4. Is a 4–40% RMSE cost when the schedule matches an acceptable price for unbiasedness under schedule mismatch and β ≠ 1?
5. Should the normalization reference stay at β̂_{U,0}, or move to the updated estimate?
6. Does anything in Sections 6–7 change the reading of the evidence?

**Constraints the answer has to respect:**
- the main text has a hard limit of 40 pages;
- the paper is a blind JBES submission;
- the inference rule is fixed as null-score tests with approximate Wald intervals;
- the headline estimator is fixed as two-step Ŭ;
- the paper has three pillars: pair products, duration matching with a plug-in horizon, and what pooled cash flows identify about risk.

---

## 12. Files (repository-relative)

| What | Path |
|---|---|
| H-G1 simulation (modes `full` = (c), `d` = (d) and (b1)) | `r_project/simulation/mc_hg1_horizon_variants.R` |
| H-G1 summary, all five variants | `r_project/results/mc_extensions/HG1_horizon_variants_all.csv` |
| H-G1 draws | `r_project/results/mc_extensions/HG1_horizon_variants_draws.csv` ((c)), `HG1_horizon_variants_d_draws.csv` ((d), (b1)) |
| Stored draws for (a) and (b) | `r_project/results/mc_extensions/G1_feasible_unorm_draws.csv`, `G3_plugin_H_draws.csv`, `R211_jcurve_mismatch_draws.csv` |
| Preqin, four horizon rules | `r_project/results/exploratory/P1_plugin_H_empirical.R` → `r_project/results/figures_bovc_us_g1/extensions/P1_plugin_H_empirical.csv` |
| Proposition 2 and the plug-in paragraph | `2025 sdf paper/tex/sdf_paper.tex`, around lines 470–535 |
| Full revision tracker | `2025 sdf paper/jbes/revision_plan.md`: Section 1A (horizon rule), Section 2 ("H-G1 result"), Section 8 (Q11) |

**Loose end (does not affect the decision).** The manuscript says the Preqin α-root is 12.0–12.4 years. Recomputed at the reference (0, 1), it is 12.48–12.97 years. The manuscript's evaluation point is undocumented, so the claim needs reconciling in the text revision.

---

## 13. Update after the outside review (2026-11-29)

An outside review of this brief raised two points the brief had missed: there was no Path-IV comparison, and the β-root at the fixed reference β = 1, labelled **(e)**, had been set aside without being tested. Both were then checked on the same seeds (`r_project/results/mc_extensions/HG1_horizon_variants_six.csv`).

**RMSE across the 16 designs** (best in bold; full table in `revision_plan.md`, Section 2, H-G1 addendum):

| Design | (a) 12.5 | (b1) | (e) β-root at 1 | Path-IV | (e) bias |
|---|---|---|---|---|---|
| core_BO | 0.080 | 0.080 | 0.079 | **0.076** | +0.001 |
| core_VC | 0.107 | **0.105** | 0.108 | 0.122 | −0.004 |
| m4_shared2 | 0.177 | 0.203 | **0.175** | 0.195 | −0.015 |
| u_vc_shared | 0.268 | 0.375 | **0.261** | 0.358 | −0.039 |
| b15_shared2 (β₀ = 1.5) | **0.205** | 0.241 | 0.209 | 0.228 | −0.080 |
| m4p_shared2 | 0.276 | 0.315 | **0.275** | 0.313 | −0.015 |
| cal_R3b_BO | 0.391 | 0.417 | **0.384** | 0.443 | +0.021 |
| m4_shared2_short | 0.257 | 0.243 | **0.207** | 0.300 | −0.022 |
| m4_shared2_long | 0.169 | 0.179 | **0.150** | 0.166 | −0.020 |
| u_vc_shared_short | 0.523 | 0.477 | **0.392** | 0.560 | −0.048 |

**Summary:**

| Rule | Designs with \|bias\| > 0.03 | Max \|bias\| | Median RMSE ratio to (a) | Beats Path-IV in RMSE (9 shared-shock designs) |
|---|---|---|---|---|
| (a) fixed 12.5 | 3 | 0.379 | 1.000 | 8 of 9 |
| (b1) | 0 | 0.029 | 1.006 | 3 of 9 (ratio 0.81–1.08) |
| (e) β-root at 1 | 3 | 0.080 | 0.992 | 9 of 9 |
| Path-IV | 2 | 0.082 | 1.106 | — |

**Reading:**
- No rule dominates. The adaptive horizon (b1) is unbiased, but its noise moves with the estimation error, and it gives up Ŭ's precision edge over Path-IV.
- (e) has the tightest horizon (10th–90th percentile about 0.6 years) and the best RMSE. It is biased where its reference is wrong (−0.080 at β₀ = 1.5) and under strong shocks (−0.039 and −0.048). The paper's VC data, with β̂ about 1.3–1.5 and strong shocks, sit close to the β₀ = 1.5 design.
- On Preqin, all five rules give Ŭ within 0.020. (e) gives horizons of 12.00, 12.26, 13.99 and 14.15 years, and Ŭ of 1.250, 1.351, 1.314 and 1.511.
- **Revised recommendation: option (i)**, with no confirmation run and no pre-registration language in the paper.
  - The headline uses H = 12.5, presented as the data's duration match: every data-based root lies between 11.0 and 14.2 years, and Ŭ is flat across them.
  - A supplement table reports (a), (b1), (e) and Path-IV across the designs, as the documented trade-off.
- **Corrections to the review itself:**
  - Its Path-IV table left out the designs where (b1) beats Path-IV.
  - Its predicted −0.04 bias for (e) at β₀ = 1.5 is in fact −0.080.
  - The chance that an exactly unbiased rule fails the gate by noise is about 60%, not 70%.
