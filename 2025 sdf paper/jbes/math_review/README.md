# Mathematical review for a JBES submission

12 December 2026 · source revision `0135bad` · [Main paper](../../tex/cash_flow_pricing_paper.tex) (M) · [Online supplement](../../tex/online_supplement.tex) (S)

**I would revise before submission.** I reproduce all four headline loadings, the break-even crossings and the direct-test statistics. One reasonable change in the valuation origin reverses the 5% decision for equal-weighted Buyout. The Path-IV simulation table also counts some fallback minimizers as roots. The highest-priority theoretical revisions concern what the duration benchmark measures, global identification of Path-IV, feasible normalization and the null distribution of the direct test.

The strongest mathematical results survive. With a common valuation date, the pooled variance decomposition and off-diagonal identity are correct. I get the same duration-score derivative, continuous constant-return formula and bounds, sign of the first-step correction, and local curvature formulas under regularity. The Bartlett bridge expression in S1096–1100 agrees with [Kiefer and Vogelsang (2005), case (iii)](https://kiefer.economics.cornell.edu/newasym2.pdf). The problems below concern the scope of the results, several missing proof steps and the interpretation of the calculations.

Line numbers refer to the two TeX sources. Code and result paths are relative to `r_project/`. Rates in the tables are simple annual percentages, $1200\alpha$ for monthly decimal $\alpha$.

## 1. The valuation origin changes a headline conclusion

**M236, 261–300, 400–407, 721–740. S107, 135, 177–217, 1435–1448, 1478.**

M289 defines $PV_i$ at the fund's own first investment. M281 and the factorization in M405 need a common vintage date. In the actual estimation, the common date is the earliest record for the strategy and vintage. Of the 383 Buyout and 432 VC funds, 286 and 313 respectively start later. See `helper/objective.R` lines 28–39 and 71–77 and `results/exploratory/common_load.R` lines 4–8.

Keep $t_i^0$ for the fund's first investment, introduce $o_v\leq\min_i t_i^0$ for the valuation origin, and use throughout the pooled analysis

$$
PV_{vi}^{(o)}(\theta)=\frac{\Psi_{t_i^0}(\theta)}{\Psi_{o_v}(\theta)}PV_i^{\rm own}(\theta),
\qquad \bar\epsilon_{i,H}=A_{v,H}^{(o)}PV_{vi}^{(o)}.
$$

This distinction affects estimation. Moving the origin changes the discount multipliers and the forward window. I re-estimated **both steps** using the previous December 31 alternative already discussed in the supplement, holding the sample, 150-date window rule, seven-year Bartlett lag and inference procedure fixed. The $p$-values below use the project's R calibration for the two-sided corrected score test of $\beta=1$ at $\alpha=0$. The endpoints are from inversion of that test.

| Buyout origin | Weights | Loading | $p$ | Break-even (%/yr) | Lower end (%/yr) |
|---|---|---:|---:|---:|---:|
| First record | Equal | 1.2488 | .0231 | 2.339 | +0.405 |
| Previous Dec 31 | Equal | 1.2277 | **.0542** | 2.183 | **−0.043** |
| First record | Fund size | 1.3537 | .0153 | 3.194 | +0.792 |
| Previous Dec 31 | Fund size | 1.3089 | .0378 | 2.892 | +0.180 |

**Report both conventions** in the robustness table and qualify the headline claim. The substantive point estimates are similar. The evidence for a positive lower bound depends on the convention for equal weights. There is no need to choose an origin by its significance.

The origin also enters the probability argument. Conditioning on the first order statistic of otherwise independent schedules can induce dependence. If two independent funds each start early or late, conditioning on an early minimum rules out both starting late while either can still start late. Conditional independence of the full cash flows given $\mathcal G_v$ therefore needs justification. Independent payoff innovations can still center the products at the truth in the simulation. One clean route is to condition on the whole timing design where justified, allow fund-specific conditional means away from the truth and assume aggregate identification. State separate exogeneity requirements for selection, fund sizes and timing. A predetermined date resolves the minimum issue alone.

Carry the stopping-time and integrability conditions of S177–217 into Proposition 1. To order (P) and (X) by iterated expectations, specify nested information sets or use the public inception information common to both. The private acquisition filtration can contain information absent from $\mathcal G_v$. Fund-level (X) alone does not price every latent deal separately.

### A smaller, independent indexing discrepancy

M281 and S135 include dates $0,\ldots,12H$. `helper/objective.R` lines 6–16, 246–256 and 270–274 use $m=\max(1,\mathrm{round}(12H))$ dates starting at zero, ending at $m-1$ before the cap. The caller converts years to months. At 12.5 years that gives 150 dates versus 151 in print. `simulation/one_unit_baseline.R` lines 31–38 uses the inclusive convention. Specify one convention and identify interpolated roots on the monthly grid.

| Series | Loading, 150 dates | Loading, 151 dates | Break-even, 150 dates (%/yr) |
|---|---:|---:|---:|
| Buyout equal | 1.248801 | 1.248941 | 2.33890 |
| Buyout size | 1.353654 | 1.354542 | 3.19403 |
| VC equal | 1.322982 | 1.322365 | 3.39174 |
| VC size | 1.518155 | 1.517358 | 5.58137 |

With 151 dates the Buyout lower ends are 0.412% and 0.808%. Both rejections survive.

## 2. The simulation's “infeasible match” estimates a different quantity

**M462–520, 675–679. S558–625, 1381–1390, 1456–1460.** See `simulation/mc_main_tables.R` lines 48–60 and `helper/jive_pathiv_extensions.R` lines 465–518.

The score identity follows by differentiating $D^\top\Sigma D$ and using symmetry. For heterogeneous conditional means replace the squared mean in S558–563 by the pair-weighted mean product. Its derivative still vanishes at the truth under (X).

With a static mean-one shock and common expected discounted distributions $d_v$, the population loading score at the truth is proportional to the average expectation of

$$
q_v\left(\frac{A_{v,H}(\theta_0)}{A_{v,H}(0,b^\dagger)}\right)^2
\operatorname{Var}(W_v\mid\mathcal G_v)d_v^2
\left(\bar S^{\rm comp}_{v,H}-S^{\rm div}_v\right),
$$

where $b^\dagger$ is the inception first-step limit. $S^{\rm div}_v$ uses expected discounted distributions. With different schedules the cross-fund products and their sensitivities enter. The simulation's `Ubet` instead uses realized positive net flows, a ratio estimated within vintage, equal weights on gaps, and a grid crossing with interpolation or clipping. It recomputes this quantity on the same draw. Supplying the true loading leaves all these differences in place. In `b15_shared2` the reference for that timing rule is still 1 with truth 1.5. When the pair covariance is identically zero the population score at truth vanishes at **every** horizon. Calendar shocks require the overlap kernel.

### Independent integration of the static-shock designs

I held the historical factor path, vintage counts and end cap fixed and integrated over entry, holding times and shocks. The table compares the reported medians of the timing proxy with roots of the **expected score for this finite calendar**. The first root column fixes the normalizer at the truth. The next uses the minimizer of the expected inception loss. The last column minimizes the expected normalized loss at 12.5 years using that second reference. The roots interpolate adjacent monthly scores.

| Strategy | $\sigma_W$ | Entry/hold (yr) | True loading | Proxy median (yr) | Root, truth ref. | Root, first-step ref. | Target at 12.5 |
|---|---:|---|---:|---:|---:|---:|---:|
| Buyout | .306 | 5 / 11.5 | 1 | 12.9 | 12.43 | 12.46 | 0.9991 |
| VC | .500 | 5 / 11.5 | 1 | 12.9 | 12.55 | 12.59 | 1.0053 |
| Buyout | .306 | 3 / 8 | 1 | 8.9 | 8.20 | **8.16** | 0.8218 |
| VC | .500 | 3 / 8 | 1 | 8.9 | 8.13 | **8.06** | 0.5616 |
| Buyout | .306 | 6 / 14 | 1 | 15.7 | 15.09 | 15.14 | 1.0452 |
| Buyout | .306 | 5 / 11.5 | 1.5 | 13.9 at 1 | 11.16 | 11.15 | 1.4655 |

The integration handles the random origin explicitly. On the event that all $15n_v$ entries occur at or after quarter $j$, the deal schedules remain independent conditional on that event and the common shock. For expected present values of distributions $d$ and outlays $k$ per deal, the conditional off-diagonal product is $(d-k)^2+(\exp(\sigma_W^2)-1)d^2$. Subtract adjacent probability-weighted tail events **at the same valuation date** to isolate each possible minimum. Sum over minima and vintages. [duration.py](duration.py) also checks the derivative against finite differences.

These calculations support 12.5 years for the baseline. A root of an expected score, a median of draw-specific roots and the expectation of a two-step estimate with a random pilot are three different objects. The table does not estimate an unconditional limit over new market histories. **Relabel the simulation rule as an empirical timing proxy evaluated at a supplied loading.** To isolate higher-order estimation bias, add a fixed expected-score root for each design, check the population minimum there and compare against that benchmark. The current comparison cannot attribute the residual bias entirely to higher-order effects.

## 3. Three claims that fail in small examples

### Path-IV can have two population roots

**M522–527, 669. S526–547, 1112, 1375, 1385.** The one-period uninstrumented lemma is correct. In that example an instrument proportional to $-F/G_{\rm ref}$ gives strict sign alignment. Extending the conclusion to cumulative returns fails even with the exact derivative instrument.

Let the true loading be 1, the risk-free rate zero, the initial outlay one and the payoff $R_d(1)N$, with $E[N\mid d]=1$. Two equally probable paths have

$$
R_d(\beta)=(1+0.1\beta)(1-d\beta),\qquad d\in\{0.08,1/13\}.
$$

Let $z_d=-R'_d(1)/R_d(1)$ and $m(\beta)=E[z_d(R_d(1)/R_d(\beta)-1)]$. Then $m(1)=0$ and $m'(1)=E[z_d^2]>0$. But $m(1.5)=7.16\times10^{-6}$ and $m(2)=-7.84\times10^{-6}$. The second root is **1.823379**, well inside the feasible domain. Individually the paths have different second roots, 1.5 and 2, so the expected squared conditional mean has a unique zero. For the quarterly proxy, place both nonzero monthly moves within one quarter after all proxy entries, with zeros elsewhere. Each proxy interval spans both moves or neither, giving the same instrument up to a common positive multiplier.

Replace the uniqueness claim by moment validity under (X), a local rank condition and a separate global separation or root-selection condition. In S1112 require $\mathcal G_v$-measurability as well as a bounded block. $Z_y$ includes latent shocks. At S541 nearby cash flows **can** invalidate instruments. Persistence alone cannot prove every function of those cash flows is correlated.

In `helper/jive_pathiv_extensions.R` lines 152–170 the algorithm prefers the root near 1 and can fall back to minimizing a squared moment. Report frequencies of no roots, multiple roots and fallback, especially with simulated truth 1. **The table note at S1413 is contradicted by saved simulations.** It says the algorithm finds a root in every draw of Panels A and B (`results/make_upgraded_exhibits.R` line 106). I replayed selected extreme estimates with the project's estimator, checked the returned values against the archived draws and scanned the moment again at 2,001 points. These are selected examples and give no frequency estimate.

| Design | Seed | Stored estimate | Solver outcome |
|---|---:|---:|---|
| VC core | 4742 | 3.548536 | Squared-moment fallback, moment −3.24827 |
| Buyout calendar | 7339 | 3.401374 | Squared-moment fallback, moment −1.04475 |
| Buyout persistent | 9595 | 3.302406 | Squared-moment fallback, moment −0.02810 |
| VC high shock | 3433 | 3.374628 | Two roots, 3.374628 and 3.512933 |
| A′, 25 vintages | 4423 | 0.219415 | Two roots, 0.219415 and 3.946332 |

[roots.R](roots.R) reproduces these cases. `simulation/mc_main_tables.R` lines 67–71 keep the Path-IV estimate even for fallback and discard no-root inception IV estimates. Disclose the differing rules when comparing bias and RMSE. The AR statistic at a prespecified loading remains computable in either case. On the four empirical panels I found one Path-IV sign change apiece. The Buyout AR $p$-values at 1 are about .0507 and .3185, consistent with M723.

**Design A′ also needs a selection qualification.** For its i.i.d. monthly resampling, the single-month expected ratio is
$E[G_1^{1.615}/G_\beta]/E[G_1^{.615}]$ for the 2c specification (`config/mc_designs.yaml` lines 119–121).
On the factor file it equals one at 1 and 3.11093. An independent $k$-month holding period raises this ratio to the $k$th power, retaining both roots. `simulation/mc_driver.R` lines 129–157 selects the smaller root. Consistency here needs that ordering and a stable rule. Condition (P) establishes validity.

### Exact conditional unbiasedness need not survive a fitted reference

**M399, 459–460, 578. S744–756, 926, 1267–1274.** For an exogenous reference, common conditional mean and zero cross-fund covariance, the raw conditional expectation is $A^2\mu_v^2$. The general expression uses pair-weighted mean products. A same-sample reference leaves the own squares deleted algebraically but can correlate with the remaining products.

Take one vintage with two independent funds, unit outlays and payoffs $1+\epsilon_i$, each $\epsilon_i=\pm1/2$ equiprobable. Set $G=1+\beta$, $\beta_0=0$ and $A=1+\beta/2$. Minimize
$U_0=(\epsilon_1-\beta)(\epsilon_2-\beta)/(1+\beta)^2$
on $[-0.75,1]$. The pilot is $-1/2$ for two lows, $1/2$ for two highs and $-1/4$ for a mixed pair. Enumerating the four outcomes gives

$$
E[\breve U(0)]=-0.0121542,\qquad
E[\partial_\beta\breve U(0)]=0.296599.
$$

Keep the exact expectation result for a fixed or appropriately exogenous reference. For the feasible version use joint uniform convergence in the candidate and pilot, pilot consistency, and the corrected score $s_H-G_b\mathcal H_0^{-1}s_0$. The minus sign in S752 is right. Concentrate the uniqueness requirement in S746 on the aggregate objective. Equal inception weights require the reference to equal the truth. Raw reweighting can move the coefficient of variation in either direction.

### Longer overlap-weighted duration can shorten the loading match

**M495, 505. S660–672.** The overlap identity for calendar time is valid for the stated linearization and positive denominator. Its implication for the loading root needs an additional restriction.

Give each fund two equally sized deals starting at 0 and exiting at 1 and 2. Let $r_f=\beta_0=0$ and take factor moves $(.06,-.02,.052,-.034,0,\ldots)$. The cumulative loading sensitivities at dates 0 through 4 are $(0,.06,.04,.092,.058)$. Static exit weights are $(1/2,1/2)$. Independent additive calendar innovations give an overlap matrix proportional to $\left(\begin{smallmatrix}1&1\\1&2\end{smallmatrix}\right)$ and weights $(2/5,3/5)$. Thus $T_{\rm eff}$ rises from 1.5 to 1.6, while the effective loading sensitivity falls from .050 to .048. Including date zero, the compounding averages through dates 4 and 3 are .050 and .048 respectively. **The matching endpoint falls from 4 to 3.**

Restrict the direction claim to a benchmark with sensitivity proportional to elapsed time and a monotone matching map. For mean-one lognormal shocks with underlying log covariance $\Gamma$, use $\exp(\Gamma)-1$ for level covariance. In M495 include the S658 premise $c_{v,w}\ne 0$ for the deduction $c_v>0$. Positive semidefiniteness alone allows zero rows.

## 4. The direct specification test needs a level-process limit

**Theorem 2(b), M421–425, 434, 640. S386–393, 990, 1341–1346.** State (X) explicitly where $\mu_v(\theta_0)=0$ is used. A5 imposes partial-sum homogeneity on the **score**. The test studentizes the **level** $U_{v,0}$.

To see the distinction, reuse the previous one-period $U_0$ with independent symmetric $\epsilon_i=\pm\sqrt{v_i}$. The expected Hessian at zero is 2. Score variance is $v_1+v_2+4v_1v_2$, level variance is $v_1v_2$. With $(v_1,v_2)=(1/4,1/4)$ or $(1/16,11/20)$, score variance is always $3/4$, while level variance is $1/16$ or $11/320$. Alternate independent vintages of the two kinds in blocks each dominating the previous sample. A5's score limits hold. The average level variance has no limit.

**Proof repair.** For equal vintage weights under the joint null require the corresponding level variance homogeneity and moment conditions, or directly assume

$$
V^{-1/2}\sum_{v\leq\lfloor rV\rfloor}U_{v,0}(\theta_0)
\Rightarrow\sqrt{\Omega_U}\,W(r),\qquad 0<\Omega_U<\infty .
$$

With a regular interior fit, the plug-in difference in this process is bounded uniformly by the maximum scaled partial score times $\|\hat\theta-\theta_0\|$, plus $O_p(\sqrt V\|\hat\theta-\theta_0\|^2)$. Both terms are $o_p(1)$ by score centering, tightness and root-$V$ consistency. Apply the same sparse-gap Bartlett argument to the fitted levels. Use $\sqrt V\bar U/\sqrt{\hat\Omega_U}$ with the one-sided critical value. Positivity alone is insufficient. Require a joint full-rank limit for the stacked test at S1341.

Minimizing the numerator does not order the studentized statistics. Describe finite-sample conservatism as a simulation result. The $O_p(1/V)$ improvement in the level in S388 applies around a regular population minimum and can be order one under fixed alternatives.

**Displacement in S390.** The sample score cannot simply be replaced by its conditional expectation in an expansion of the random estimator. Retain the centered score or state a population perturbation result. For $c_v(\theta)=\lambda c_{0v}(\theta)$ with a static shock, fixed signal and nonsingular signal Hessian on the same weighting scale, implicit differentiation gives

$$
\theta^\dagger(\lambda)-\theta_0
=2\lambda\mathcal H_{\rm signal}^{-1}
E[q_v c_{0v}(\theta_0)S_v^{\rm div}(\theta_0)]+o(\lambda).
$$

If conditioning on all vintages, require the relevant moments given that larger information set. Keep the same-funds diagnostic caveat in S393. A rejection remains a joint specification finding. I reproduce the reported direct statistics in table order above as 0.820, 0.603, 3.915 and 3.959, with one-sided $p$ approximately .253, .311, .0069 and .0065.

## 5. Identification and break-even inference

**Cross-cohort pairing, M427–433 and S758–770.** The proof covers averaging all ordered pairs outside a fixed exclusion band. Say so in the theorem. The count removed is $O((m+1)V)$ including the diagonal. Assume that the mean function has a uniform limit $g_H$ and $g_H(\theta_0)=0$ by (X) or by (P) at inception. Otherwise the Hessian includes $2g_H\nabla^2g_H$. A fixed-lag average converges to a lagged product moment. For example, take mean errors $X_v^\top\Delta$ with $X_v=Z_v+Z_{v-1}$ and i.i.d. centered vectors $Z_v$ of identity covariance. The lag-one expected product is $\|\Delta\|^2$, of full curvature rank. Thus the proof gives a precise result for the specified all-pairs estimator. The scalar example establishes *possible* multiplicity.

**Within-cohort identification, M419, 439 and S381, 454–464.** Call the rank condition regular quadratic identification. A flat quartic can still identify locally. Under proportionality assume continuity of the multipliers at truth and the requisite integrability, or impose positive definiteness directly on the expected weighted off-diagonal products of fund Jacobians. The empirical product of fitted fund slopes is a useful diagnostic. It omits residual-times-second-derivative terms of the sample Hessian. Interpreting “2 of 48” as a count of negative population curvatures also assumes away sampling noise and shared dependence.

**Geometry, M555–580 and S900–945.** Require $s_F^2>0$ for the inverse metric, an interior local minimizer with positive loading curvature for the implicit function, and global separation for statements about the best fit. A unique interior stationary point alone could be a maximum. Require a crossing in the domain. At S945 the two first-order formulas also coincide if $\beta^\ast=1$. At M435 even mean-zero random $\alpha_v$ can shift the mean compounded payoff by Jensen's inequality.

**Break-even claims, M623–628, 735–740 and S1213–1228, 1357.** I found one sign-changing score root in each panel over $[-24,24]$ percent per year. Each corresponds numerically to a minimizing profile at loading one. The fitted curve is not globally decreasing. For example, Buyout EW rises from 1.8568 at −15% to 1.8890 at −11%, and FW from 1.8492 at −15% to 1.9127 at −9.75% (`results/figures_bovc_us_g1/pillar3/pillar3_curves.csv`). A verified single crossing with the right sign suffices for the directional interpretation.

The VC sets, refined inside the admissible annual box, are approximately

- Equal weights $[-24,-19.36]\cup[-3.52,24]$.
- Size weights $[-3.70,24]$.

The lower endpoint of the **whole** EW set is −24%. The reported −3.5% starts the component containing zero. The −19.5% grid value is compatible with the refined edge. Say that a set reaches the search boundary where applicable. Compact $\Theta$ rules out literal unboundedness.

For any covered scalar target, $\{\alpha_{\rm be}\in C\}\subseteq\{\inf C\leq\alpha_{\rm be}\}$. This gives at least the point-coverage probability for the lower bound using the full set, with an explicit convention for empty sets. It gives no simultaneous band for $\beta(\alpha)$. At M738 I would write “Under the maintained specification, inversion gives lower bounds of 0.4% and 0.8% per year for the criterion's break-even return.” To identify structural abnormal return additionally requires a unit true loading and the centering conditions in S1223. Keep the distinction between averaging over paths and conditioning on this path. At M626, “asymptotically valid conditional on the path under the additional assumptions” describes S1224 accurately.

## 6. Other appendix repairs

1. **Random weights in the infill lemma, S513–523.** In part (b), Jensen bounds $E[(\sum_i\omega_i X_i)^p]$ by $E[\sum_i\omega_i X_i^p]$. Random weights can favor high conditional moments. A uniform unconditional bound for each named fund does not bound this expression. Require a uniform conditional bound, a bound on the weighted moment itself, or $\omega_i\leq C/n$ with deterministic counts. In (a) make the conditional supremum uniform along the infill sequence.

   A counterexample for (b) uses $p=8r$, $n=\lceil k^p\rceil$ and a uniformly random subset of $k$ funds. Share half the total weight equally among the selected and half among the others. All invest one. The selected pay $k$ with probability $1/(2k)$ and $k/(2k-1)$ otherwise, independently given the design. Others pay one. Every conditional mean is one. Every named fund has bounded unconditional $p$th moment because its selection probability is $k/n$. Yet $h\to0$ and the idiosyncratic variance of the weighted payoff tends to $1/8$. The lemma allows heterogeneous conditional variances.

2. **Calendar dependence, S968–972, 1022, 1053–1069.** Bounded lifetime bounds when a cash flow occurs. Require the whole cash-flow vector, schedule, origin, selection and weights to be generated by a uniformly bounded calendar block and the stated innovations. Include any offset of the origin from $y_v$ in the block length. State interiority and convergence to nonsingular conditional Hessian and variance limits in the conditional CLT. Make all-design centering and conditional independence explicit as at S1224–1228.

3. **Fixed bandwidth and first-step centering, M595, 617–636 and S1159–1167, 1193–1255, 1307–1314, 1354.** For the coverage theorem take $S_V/V\to b>0$. Literally fixing $S$ or using the implemented square-root rule gives a different asymptotic sequence. Keep S1354's finite-sample qualification. MH controls partial sums of means by $o(\sqrt V)$ at the root. It does not imply per-vintage centering. At S1240 derive the first-step expansion directly by the FOC, Hessian convergence, MH and the bound in S1247. M595 assumes more. Correct the heading S1231 and the last sentence S1255. At S1312 a nonzero finite-sample $D_V$ does not imply a nonpivotal limit. If $\sup_r|D_V(r)|\to0$ along the path, the drift disappears. State that pivotality is not guaranteed without further restrictions.

4. **Duration and MSE, M132, 198–201, 483–505 and S335, 583–625, 689–736.** Separate the continuous uncapped result from the integer grid. A score zero gives stationarity, and the MSE argument needs a simple zero of the *minimizer's bias*. Confirm a minimum and global separation when claiming optimality. For the one-payoff example this is easy. Write $Q_H=A_H^2(z-1)^2+\sigma_N^2(A_H z)^2$. The positive sum $A_H z$ is convex in $x$ and its derivative is zero at a match. Both terms then attain their minima at truth. For S729 assume $B_0,\mathcal V$ locally twice continuously differentiable and apply the implicit function theorem to the MSE first-order condition in $1/V$ before expanding. Its derivative in $H$ at the root is $2B_0'(H_0^\ast)^2>0$. Use the corrected long-run variance for the two-step estimator. Higher-order sampling bias needs the extra conditions of S689–706. Noncollinearity does not exclude accidental vector cancellations (S714). S335's monotonicity in $H$ fails for signed loading sensitivities, and staggered outlays alone do not prove the joint-bias sign.

5. **Lognormal claims, M316, S340–364, 786.** Specify Gaussian log increments for the random-walk illustration and require $N>0$, $E|\log N|<\infty$ for a finite geometric mean calculation. The $s^2$ bias holds for every holding period $T$ at inception. A sample average of lognormals is generally not lognormal. Use Jensen for the sign and a controlled expansion for the order. The generator (`simulation/mc_generate.R` lines 209–216) uses yearly log variance $12\log(1+\sigma^2)$. This gives single-deal biases 20.11 and 28.13 percentage points and 20-deal, 10-year biases 2.80 and 5.78 points. S362 uses the nearby calibration treating $\sigma$ as monthly log volatility. Label that approximation or align it. The generator can also book entry and exit in the same quarter. Distinguish economic dates in M243 from recorded dates when applying the model.

## 7. Monte Carlo claims to reconcile before submission

- **Define the null in each column.** M624, 691 and S1402 compare a test of the criterion target with the structural loading. At a fixed horizon with shared shocks these may differ, as the expected-score calculations above show. Report “rejection at the generating loading” and separately evaluate size at the criterion target. Selection of $\hat H$ needs its own argument for formal inference.
- **Label the coverage range in M683–686.** In `results/mc_extensions/AG2_pillar3.csv` the shared-shock, 6% annual, 100-vintage design gives 89.4% corrected Wald and 93.6% score coverage at fixed 12.5 years, versus 91.6% and 95.0% for `Horacle`. S1394 already flags 89.4%. For the fixed rule across the eight rows the ranges are **89.4–96.4% and 93.6–99.2%**. The table marks the two substitutions with double daggers. Give the fixed-rule range in the main text alongside the mixed range. In the table note, equality of the score target with the true abnormal return under unit loading also requires score centering.
- **Separate target estimation and coverage draws.** S1321 and `simulation/mc_breakeven_targets.R` lines 75–87 use the same 500 seeds to estimate the path-averaged target and evaluate coverage. Near-zero average scores are partly mechanical. Use a larger independent reference simulation, report target Monte Carlo error, then evaluate on fresh draws. A noise-free twin strips away shared covariance and can have a different target from the expected noisy criterion. Retain the 86.8% off-truth coverage caveat.
- **Qualify the “less than 4%” sentence at M724.** S1405 gives 3.8% and 2.3% on the historical path, 5.1% and 3.7% on resampled paths. Keep the direct test diagnostic. In `results/mc_extensions/size_market_paths.csv` historical calendar shocks give 9.22% rejection overall and 11.40% among draws passing the direct test. A nonrejection is weak protection against misspecification.
- **Correct design notes.** The note to main Table 1 assigns the Buyout calendar to all rows. VC has 27 vintages, 23 pair-eligible, and includes 1982. Check M651's 1985 start and distinguish the 20-fund A′ panel from the 15-fund baseline. Update the scripts that generate the tables.

## Reproduction and limits

Run from the repository root with NumPy, pandas and the project R dependencies available.

```sh
cd r_project
export LANG=en_US.UTF-8
python3 -B '../2025 sdf paper/jbes/math_review/checks.py'
python3 -B '../2025 sdf paper/jbes/math_review/duration.py'
Rscript '../2025 sdf paper/jbes/math_review/roots.R'
```

[checks.py](checks.py) builds cash-flow values and analytic derivatives from the prepared equal-weight file, applies sizes separately, refits the pilot, forms corrected scores and inverts the tests. It skips the empirical panels without the licensed file. It uses independent Gaussian quadratic-form integration for approximate $p$-values and the project's cutoffs for interval edges. The independently calculated critical values for 25, 23 and 27 vintages are 2.789, 2.865 and 2.722. Small differences from the R simulation do not change the decisions above. Grids plus bisection detect sign changes and can miss tangencies. [duration.py](duration.py) needs the public factor series and aggregate sample counts. The R check replays five selected seeds and compares against stored estimates when available. These scripts do not write fund data.

This review covers the supplied theoretical arguments, selected implementation paths, headline fits and reported simulation outputs. I did not rerun the full Monte Carlo archive, audit upstream data preparation or independently verify every external theorem citation. No manuscript, estimation code or source data were changed.
