# Second mathematical read of the JBES revision

13 December 2026 · revision `d1afb50` · [Main paper](../../tex/cash_flow_pricing_paper.tex) (M) · [Supplement](../../tex/online_supplement.tex) (S)

**The central results now read much more convincingly. I would keep the present structure.** The new Table 1 addresses the distinction between an expected-score root and a timing rule. The Buyout paragraph at M735–739 shows how to report fragility briefly and precisely. The remaining substantive edits fit in existing sentences and assumptions.

## 1. One numerical correction to the off-truth simulation

**M684, S1356–1361, tables included at S1460–1461.** Point coverage checks out. The classification of a set as *wholly above* its target depends on how far the search extends. `simulation/mc_ag2b_breakeven_offtruth.R` lines 125–129 search only 12 annual percentage points either side of the noise-free target. The second table discloses this restriction. The first table and discussion use language about the entire set.

I replayed all 66 rejected draw–horizon combinations, verified their original target-test probabilities and searched the side previously classified as empty on a 0.05-point annual grid from the relevant boundary of $[-24,24]$ toward the target. Six of eight “wholly above” classifications change. All six **accept −24%** as well as a point above the target. For example, with 100 vintages, shared shocks, fixed 12.5 years and seed 344, the target is 1.964%, the first accepted grid point in the narrow search is 2.264%, and the test at −24% gives $p=.0792$.

| Shared-shock design | Previously wholly above | Full-domain grid | Seeds newly accepting both sides |
|---|---:|---:|---|
| 25 vintages, fixed 12.5 | 1/500 | 0/500 | 82 |
| 25 vintages, timing rule | 1/500 | 0/500 | 82 |
| 100 vintages, fixed 12.5 | 2/500 | 0/500 | 344, 490 |
| 100 vintages, timing rule | 4/500 | 2/500 | 221, 344 |

Neither no-shock row changes. Counts wholly below are unchanged on this grid. The separate path-averaged exercise uses a different search and retains its own counts. The correction strengthens the lower-bound evidence. It leaves both point coverage and the Preqin estimates unchanged.

**Suggested change.** Use the same full-domain search for both exercises, include the endpoints explicitly and update both exhibits from their generators. Keep the point-coverage numbers. The fixed-rule sentence at M684 could simply end with “Across the fixed-horizon designs, the set lay wholly above its target in at most one draw out of 500.” That maximum includes the separate averaged-target exercise. For the timing rule the largest observed rate is 0.4%. A grid can miss narrow intervals, so describe this as a numerical check.

The last note at S1461 correctly explains that removing the common shock can change the target. Drop “the path-conditional population target” after the noise-free twin definition in the table at S1460. The expected noisy pair product contains a covariance term that the twin removes.

Reproduce with [recheck_sets.R](recheck_sets.R) from `r_project` using `LANG=en_US.UTF-8 Rscript '../2025 sdf paper/jbes/math_review/recheck_sets.R'`. It reads stored aggregate simulation outputs, regenerates the selected seeds and leaves the archive unchanged.

## 2. One remaining conditional limit argument

**S1007, 1088, 1100 and 1259–1263.** A3 now gives the local calendar block needed for mixing. For the conditional central limit theorem, it allows the whole vintage record to depend jointly on the vintage's innovations and the other design variables in that block. Fund independence given $\mathcal G_v$ and individual centering given the larger $\mathcal G$ do not imply that off-diagonal scores are centered given $\mathcal G$.

Here is a short test of the implication, for the author only. Let $X_v$ be a private random sign and $Y_{v+1}$ an independent random sign encoded in next year's design. Take independent sequences, two unit investments and one-period payoffs $1+aX_v$ and $1+aX_vY_{v+1}$, with $0<a<1$. Conditional on the current design alone the two innovations are independent. Conditional on all designs each still has zero mean. But with $G=1+\theta$, at $\theta_0=0$,

$$
E[U_{v,0}(0)\mid\mathcal G]=a^2Y_{v+1},\qquad
E[s_{v,0}(0)\mid\mathcal G]=-2a^2Y_{v+1}.
$$

The latter term need not disappear after summation and division by $\sqrt V$. The conditional score CLT at the structural parameter requires a centering assumption at that scale.

**One-line repair at S1088.** “Conditional on the public path and all vintage designs, assume the funds' cash-flow vectors are independent and their pricing errors are centered at $\theta_0$.” S1259 essentially says this already. Use “assume further” there in place of “so that”. A weaker alternative is conditional independence across vintages and direct conditional centering of each vintage score. The unconditional mixing result is separate.

## 3. Restated proofs

- **Fitted reference (M458–459, S780–783).** The distinction is now correct. The $-0.012$ illustration needs the true rate zero and the two valuation dates 0 and 1 to be reproducible. The shortest consistency argument uses the derivative envelope to bound the uniform difference between the fitted and fixed-reference sample objectives by $O_p(1)|\hat b-b^\dagger|=o_p(1)$. Then invoke the uniform law at $b^\dagger$. This avoids having to assume a joint deterministic limit for every possible reference.
- **Direct test (S396–412).** The new level-process assumption, uniform plug-in expansion and population small-shock derivative are correct. In S406 write the denominator as $\sqrt{\hat\Omega_U(b)}$ and explicitly inherit the sparse calendar gaps and fixed bandwidth ratio. In M433, 637 and 667 call it “the one-sided test based on the fitted criterion level”. Writing just $\widehat U_0>0$ looks like a rejection rule and omits studentization.
- **Infill (S533–553).** The weighted Jensen step now works. The $O(1/n_v)$ aside in S535 uses the common conditional variance of Theorem 1(c). With heterogeneous variances the displayed proof establishes vanishing by a maximum-weight bound. The simplest edit is to delete the rate aside or explicitly attach it to the common-variance case.
- **Profile geometry (M553–564, S943–955).** Restrict the inverse-metric variance claim in (c) to $s_F^2>0$ as in (b). Use “the interior local minimizing branch through $\theta_0$” for the implicit-function argument. The global profile agrees locally under separation of the minimizer at $\alpha_0$. The curvature at one point alone cannot exclude another minimizing branch. In S1252 require that the stationary point be the minimizing one.
- **Other changes.** The restricted all-pairs result, continuous MSE expansion, overlap qualification in Proposition 2(ii), one-payoff minimum argument, fixed-bandwidth sequence and centering of partial sums resolve the main objections. In S805 explicitly assume existence of the limiting mean $g_H$ for heterogeneous vintages. S214's last sentence should refer to a fund's revalued error under (X). A fund-level moment cannot price its individual deals separately.

## 4. Preserve readability by replacing a few sentences

A few sentences in the introduction still make claims that the revised sections have narrowed. I would do one pass from the results back to the introduction. These are substitutions, with no additional section or new footnotes.

| Lines | Suggested edit |
|---|---|
| M193–194 | End the first sentence at “even in large pools”. The distant-cohort result can wait for Theorem 2(c). End the next sentence with “The fitted level of the pair product provides a joint test for shared shocks and parameter heterogeneity.” Leave the bias diagnostic to M424. |
| M199–202 | “The matching horizon is roughly twice effective cash-flow duration in the constant-return benchmark. To limit the influence of market histories with unusually high returns, we normalize each cohort's compounding factor at the inception estimate. Under path exogeneity, Path-IV supplies a second pricing moment that remains valid with shared shocks and requires no horizon choice.” This also avoids asserting global MSE optimality and exact equality of feasible weights at truth. |
| M216, 621 | Replace the size claim with the specific result in M689, or leave the result to that section. A short version is “The score test rejects the true loading infrequently in most designs, with higher rejection rates under strong calendar shocks.” |
| M315 | Change “at every horizon” to “at inception for every holding period $T$”. $H$ and $T$ have different roles. |
| M398 | “The criterion is a weighted order-two U-statistic that omits each fund's own square.” For a common conditional mean and independent funds its conditional expectation is $A_{v,H}^2\mu_v^2$. The current sentence omits the scale factor and the assumptions. Theorem 2 already supplies the exact formula. |
| M482, 503 | Say “in the continuous-time, constant-return benchmark” and “unique zero-score horizon”. Begin M503 with “In our simulations”. The loading-direction counterexample in S706 explains why the sign can change on other paths. |
| M514–518, 708 | “Under a static cohort shock, the relevant sensitivity weights payment dates by expected discounted distributions. We approximate it with realized positive net flows and average the resulting gaps equally across vintages.” Then “We hold the horizon at 12.5 years throughout and use the timing rule as a check.” Delete the second “in advance” in M708. This describes the actual procedure without suggesting a stronger chronology than the analysis record establishes. |
| M523, S572–577 | “We construct the instrument from public returns and the vintage origin.” The observed origin depends on private cash-flow dates. Include $t_v^0$ in the information set at S575, or state that the origin is held fixed. This leaves validity under (X) intact. |
| M575 | “Normalization largely preserves this dispersion in the data.” The exact equality in part (e) requires the reference to equal the truth. |
| M735–739 | Keep the concise paragraph. I would end M736 at “a year”. The preceding sentence already explains the crossing, and the next two explain its sensitivity. |

In S748, leave the generic dimension argument and cut “unless ... collinear”. Noncollinearity still permits coincident zeros. At M266 and S177 use “for any stopping time $\tau$” to cover a random valuation origin. No additional discussion is needed.

## 5. Numerical cross-checks and scope

- **Empirical estimates.** [The independent empirical calculation](checks.py) still reproduces all four loadings, the break-even crossings and the direct tests. With the December origin, Buyout's two-sided probabilities are about .054 and .038. The equal-weighted lower endpoint moves just below zero. This is now reported clearly.
- **Table 1.** Using [the expected-loss integration](duration.py), I also minimized the expected criterion at the actual rounded windows. At 150, 151, 98, 97, 182 and 134 dates, in the order of `population_match.csv`, I obtain loadings 0.99905, 1.00040, 0.99983, 0.99802, 0.99961 and 1.49966. The largest displacement from the generating loading is 0.00198. The largest absolute ratio of simulated mean score to Monte Carlo standard error is 1.58. In S1418 and the detailed table note, “almost entirely sampling bias” handles the small rounding contribution.
- **Independent target draws.** Replaying seeds 10001–12000 reproduces the two interpolated targets, 2.35536% and 2.15005% annually. The 500 separate coverage draws give 446 and 475 acceptances. `simulation/mc_breakeven_targets.R` lines 91–93 compute the target's Monte Carlo error holding the estimated reference fixed. For a joint calculation replace the draw-level score $G_j$ at the root by $G_j-(G_b/H_0)F_j$, where $F_j$ is that same draw's inception score at the estimated first-step target. Divide the resulting standard deviation by $\sqrt{2000}|G_\alpha|$. The errors change from 0.01572 and 0.02417 to 0.01578 and 0.02440 annual percentage points. Both still print as 0.02.
- **Path-IV.** The stored root-count output supports the new discussion, including 19.64% multiple sign changes with mixed schedules. Say “the grid search finds” for the frequencies. The grid detects sign changes, and `optimize` is a numerical fallback. The largest absolute change in bias after dropping fallbacks is 0.00706. “About 0.007” fits S580 better than a strict bound.

I checked the current sources, generated tables, stored simulation outputs and the targeted computations above. I did not rerun every 10,000-draw design or rebuild submission materials. This note and the diagnostic script are separate from the manuscript and production code.
