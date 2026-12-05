# Other papers, second pass: concepts for atomic economic units (Additional Remarks R.4)

Scanned 2026-12-04, working-paper versions only. The scan covered the concepts, main results and the passages relevant to atoms; it is not a full reading. The first pass (2026-12-01, `summary.md`) judged these papers against the JBES paper. This pass judges them against R.4 and the three candidate v2 results:

- **A (memoryless atoms):** a common cocycle across staggered entries prices exactly the units whose loading depends on the public state only.
- **B (pool as universal portfolio):** the pool's value-weighted loading is a posterior mean that drifts with the sign of E[F/G(β̄)].
- **C (moment theorem):** an n-period pool payoff depends on the loading mixture only through its first n moments.

## Inventory

- 30 PDFs. Two are scans without a text layer (Galai–Masulis, BGN) and one opens with a JSTOR cover (Berk); they were read from rendered pages.
- **Mislabeled:**
  - `FamaSchwert1977.pdf` is Fama–Schwert, *Asset Returns and Inflation*. We need Fama (1977), *Risk-adjusted discount rates and capital budgeting under uncertainty*, JFE 5.
  - `Myers-1977.pdf` is Myers, *Determinants of Corporate Borrowing*. It is useful, since it treats growth options as calls, but it is not Myers–Turnbull (1977, JF), *Capital budgeting and the CAPM: good news and bad news*.
- **Identified:** `paper93.pdf` is Cover (1991), *Universal Portfolios*. `ssrn_id1483287` is Galai–Masulis (1976).
- **Added later the same day:** Cover–Ordentlich (1996, scanned), Johnstone (2015 wp, on Fama's 1977 risk-class ratio) and Kardaras–Platen (2010 wp, on the Dybvig–Ingersoll–Ross theorem). See "Third batch" at the end.
- **Still missing (if R.4 or v2 cites them):**
  - Fama (1977) and Myers–Turnbull (1977). Both are already cited in R.4 item 4; Johnstone reproduces only Fama's one-period ratio, not his multi-period conditions.
  - Dybvig–Ingersoll (1982), the source of "CAPM prices primitives right but options on them wrong" (via Da–Guo–Jagannathan).

## Verdicts by cluster

### 1. Universal portfolios and market selection — the home of B

| Paper | Key idea | For atoms |
|---|---|---|
| Cover (1991) | Universal portfolio = wealth-weighted average of constant-rebalanced portfolios (CRPs); its growth rate matches the best CRP in hindsight, pathwise | A static pool of constant-β atoms *is* a Cover universal portfolio over the two-asset (market, bond) CRP family, with a discrete prior and leverage allowed. β̄_u is Cover's b̂_{u+1}. |
| Cuchiero–Schachermayer–Wong (2016) | Universal portfolios over state-dependent portfolio maps; the wealth-weighted average is a posterior mean; under ergodic Markov dynamics, universal = best-in-class = numéraire growth | Portfolio maps are our memoryless atoms (A). The posterior-mean reading of B is theirs (after Wong). |
| Berk (1966) | Under misspecification, the posterior concentrates on the parameters that maximize E log likelihood | With G(β) as pseudo-likelihood, the pool concentrates on argmax_j E log G(β_j). |
| Blume–Easley (1992); Evstigneev–Hens–Schenk-Hoppé (2009) | Market selection by expected log growth; the Kelly rule survives | Our drift sign E[F/G(β̄)] = d/dβ E log G at β̄, which is zero at Kelly leverage. |
| Blume–Easley (2006) | In incomplete markets, payoff functions matter and selection can fail | Unpriced idiosyncratic noise still lowers E log growth (volatility drag), so noisy atoms lose value share on the typical path. "Unpriced" does not mean "irrelevant for pool composition." |

**Verdict:** B is not new mathematics. Present it as a recognized identity (Cover; CSW; Berk), not as our theorem. What can be new is the cash-flow translation and the three-measure result below.

### 2. Long-horizon valuation — the home of A

| Paper | Key idea | For atoms |
|---|---|---|
| Hansen–Scheinkman (2009), Hansen (2012 BFI) | Multiplicative functionals; Perron–Frobenius factorization; equity = bundle of holding-period returns on dated cash flows | The cocycle N_β is a multiplicative functional, and memoryless atoms are multiplicative functionals of the public Markov state (HS09 Def. 3.3 examples). |
| Hansen–Scheinkman (2012, 2016) | Term structure of risk prices for growth-rate exposures; long-term measure; *transient* misspecification shares long-term risk prices | Idea, not a result: classify benchmark mispricing of an atom (manufactured IV α) as transient (eigenfunction ratio) or permanent (martingale component). |
| Borovička–Hansen–Hendricks–Scheinkman (2011); Borovička–Hansen (2012) | Shock-exposure and shock-price elasticities by horizon | A pool's exposure elasticity rises with horizon, because expected payoffs tilt toward high-β atoms (result 1 below). |
| Hansen–Heaton–Li (2005) | Long-run cash-flow risk = exposure of the martingale component | Vocabulary. |
| Borovička–Stachurski (2020) | Prices exist and are unique iff the growth-adjusted pricing operator has spectral radius < 1 | Relevant only to perpetual populations (firms), not to finite-life pools. Low priority. |

**Verdict:** the class in A is Hansen–Scheinkman's. None of these papers asks which multiplicative functionals a *common* cocycle prices across staggered entry dates, or how pools aggregate. That is the part of A worth keeping, and it must be proven.

### 3. Timing atoms — strips and duration

| Paper | Key idea | For atoms |
|---|---|---|
| Lettau–Wachter (2005 wp) | Firms are life-cycle *shares* of one aggregate dividend (Σ s_i = 1) and differ only in timing; the value premium is a duration effect | Timing is a second atom axis next to exposure; R.4 item 4 already cites LW07. |
| van Binsbergen–Brandt–Koijen (2012 wp) | Short-maturity dividend strips have CAPM β < 1 but higher expected returns and Sharpe ratios | The α of a linear benchmark varies with maturity. |
| Gormsen–Lazarus (2023 wp) | Within a firm, CAPM α on single-stock dividend strips falls with maturity; characteristics drop out once maturity is controlled; they check that the aggregate pattern is not a composition effect | Their "composition effect" is our aggregation drift; they rule it out for the market. |
| Ang–Liu (2004 wp) | With time-varying betas, premia and rates, the right discount rate is a term structure, not a compounded constant (Jensen terms) | Direct support for Q1: constant-rate discounting is the special case. |

**Critical point for R.4 and the JBES paper:** our cocycle has a constant per-period α. vBBK and Gormsen–Lazarus report a CAPM α that falls with cash-flow maturity. This evidence is contested: Gormsen–Lazarus themselves note that the slope of raw expected returns is debated (citing Bansal, Miller, Song and Yaron), and, from memory and not read here, Boguth, Carlson, Fisher and Simutin argue that small pricing errors bias measured strip returns. If the finding holds, a constant-β, constant-α atom cannot be the full story for strips. Finite-life pools pay short- to medium-duration cash flows, so a maturity-dependent α is a live alternative. At minimum R.4 should say so; a check of α by cash-flow maturity bucket is possible later.

### 4. Real options and corporate atoms — the home of the alphabet

| Paper | Key idea | For atoms |
|---|---|---|
| Galai–Masulis (1976) | Equity = call on firm assets; β_E = N(d1)(V/S) β_V | The leverage letter: loading = elasticity × underlying loading. |
| Myers (1977) | Growth opportunities are calls whose value depends on discretionary investment; debt overhang | The growth-option letter; exercise is the owner's decision, so the payoff depends on a policy, not only on the state. |
| Carlson–Fisher–Giammarino (2004) | Constant revenue β, yet firm β = revenue β × [assets-in-place share + growth share × option elasticity + operating-leverage term V_F/V] | Exactly our letters: linear, convex (growth option), fixed cost (a < 0 in the segment rule). Our segment rule generalizes their decomposition. |
| Berk–Green–Naik (1999, scanned) | Firm = birth–death population of projects; projects satisfy the CAPM, the stock does not | Our pool is static; real pools are populations in which atoms are born and die. Not yet modelled. |
| Da–Guo–Jagannathan (2012 wp) | Project β recovered by orthogonalizing stock β on real-option proxies; the CAPM works for projects. Cites Dybvig–Ingersoll (1982) and Hansen–Richard (1987): the CAPM prices primitive assets right but options on them wrong | This *is* the manufactured-α phenomenon. Our contribution is its sign (cor:r_alphabet) and its multi-period accrual. |
| Krüger–Landier–Thesmar (2015 wp) | A single firm-wide discount rate leads to underinvestment in safe divisions and overinvestment in risky ones; measured by division β minus firm β | Division-minus-firm β is our dispersion Cov_w(β). The multi-period twist is ours: a pooled β that is right at inception is wrong later (drift identity). |
| Babenko–Boguth–Tserlukevich (2016) | β is invariant to idiosyncratic shocks iff V = f(x)g(y); additive growth options dilute β | The idiosyncratic version of our drift identity: β̄ moves with Cov_w(β, idiosyncratic shock). |

**Verdict:** the letters are standard corporate finance. What R.4 adds:

1. The sign of IV α for each letter under a linear benchmark.
2. The path dependence across periods.
3. The population (pool) of atoms as the level of aggregation.

The R.4 table should cite CFG04 and Galai–Masulis next to BGN99.

### 5. Peripheral

- Jarrow (2023): his traded-part-plus-unpriced-error split is our Channel 3.
- Hansen–Renault (2009); Boudry et al.; Huss–Zimmermann: no atom content beyond `summary.md`.
- Fama–Schwert (1977): irrelevant.

## What the scan does to A–C

- **A:** the class is known (HS multiplicative functionals; CSW portfolio maps; Babenko separability for the idiosyncratic half). The staggered-entry pricing criterion is not in these papers. Keep it, framed as a translation plus an identification statement.
- **B:** a known identity. Cite Cover / CSW / Berk / Blume–Easley and keep only what is new (result 1 below).
- **C:** the expansion Π_u (R_f + βF_u) = Σ_m β^m R_f^{n−m} e_m(F_1, …, F_n) is elementary, and its use is **not new**. Cover–Ordentlich (1996, Section VI, eqs. 120–124) write two-asset wealth as S_n(b) = Σ_l b_1^l b_2^{n−l} X_n(l) and the universal wealth as Σ_l X_n(l) C_n(l), with C_n(l) = ∫ b_1^l b_2^{n−l} dμ(b). The universal wealth therefore depends on the prior only through its first n mixed moments. They use this to compute the universal portfolio, not to discuss identification.

  The economic reading is in none of these papers:

  - one period identifies only the mean loading;
  - n periods identify at most n moments of the loading mixture;
  - two atoms (Gauss quadrature) reproduce 7-year pool payoffs within 0.2%.

  This identification reading is still the strongest candidate for something genuinely new, but C must cite Cover–Ordentlich for the algebra.

## New results from the scan, checked numerically

**1. Three measures, three long-run atoms.**

Setting: the Panel A economy (r_f 3%, μ_F 7%, σ 16%, monthly), 100,000 paths per row, equal-weight static pools. Script: `/private/tmp/claude-501/s/041498882522/scratchpad/atoms/triad_check.py` (scratch; seed 20261204).

| Pool | Horizon | Pool-numéraire Q: E[β̄] | P: β of the expected payoff | P: median β̄ | P: mean β̄ |
|---|---|---|---|---|---|
| (0.5, 2.0), start 1.25 | 7y | 1.250 | 1.511 | 1.398 | 1.385 |
| | 30y | 1.243 | 1.936 | 1.771 | 1.681 |
| | 100y | (1.426, MC weights degenerate) | 2.000 | 1.995 | 1.957 |
| (2.0, 4.0), start 3.00 | 7y | 2.998 | 3.446 | 2.947 | 2.951 |
| | 30y | 3.003 | 3.968 | 2.770 | 2.849 |
| | 100y | 2.976 | 4.000 | 2.329 | 2.666 |

What the table shows:

- **Under the pool-numéraire measure, β̄ is a martingale.** This is exact by algebra, since every N_β is a traded strategy and E[M_T N_j(T)] = 1. The simulation agrees at 7 and 30 years; at 100 years the importance weights degenerate.
- **Under P, the β of the expected payoff rises toward the largest β** whenever the premium is positive, because E N_j = (R_f + β_j E F)^n.
- **Under P, the typical path drifts toward the atom with the highest E log G**, which is the atom nearest Kelly leverage. Kelly leverage is about 2.7 here: E[F/G] changes sign between β = 2.70 and 2.75, and the continuous-time value is μ/σ² = 2.73.
- **When a pool straddles Kelly leverage, the β of the expected payoff and the β of the typical pool move in opposite directions.** For the (2.0, 4.0) pool at 30 years they are 3.97 and 2.77.
- **Candidate, not tested:** the pseudo-true value of a pooled moment estimator follows the expectation-weighted object, not the typical pool.

**2. Further ideas, not checked:**

- **Populations of atoms (BGN).** Since projects are born and die, the firm (or any pool) is a population of atoms, not a fixed portfolio. Deaths triggered by value act as state-dependent rebalancing that could offset the drift; births add new atoms at the current state.
- **Volatility-drag selection under unpriced noise** (Blume–Easley 2006; Babenko).
- **Transient versus permanent manufactured α** (HS 2016).

## Third batch (added 2026-12-04, later)

| Paper | Key idea | For atoms |
|---|---|---|
| Cover–Ordentlich (1996), *Universal Portfolios with Side Information*, IEEE Trans. Inf. Theory 42 (scanned) | Universal portfolio over *state-constant* rebalanced portfolios: the weight b(y) depends on a finite side-information state y. Regret is about (k(m−1)/2) log n for k states and m assets. Section VI computes the universal portfolio from the polynomial expansion of wealth in b. | Two links. (i) State-constant portfolios are the discrete-state version of memoryless atoms (A): a pool of memoryless atoms is a universal portfolio with side information. (ii) Section VI is the algebra of C (see above). |
| Johnstone (SSRN 2634248, c. 2015), *When Are Investment Projects in the Same Risk Class?* | Fama (1977): in the CAPM, two payoffs have the same discount rate iff they have the same ratio Cov(X, V_M)/E[X]. Perfectly correlated payoffs y = a + bx share a risk class only if a = 0: fixed costs or safe cash change the discount rate. "Penny dreadfuls": a failing project's discount rate rises mainly because its mean payoff falls. The certainty-equivalent form charges a dollar risk penalty that does not depend on the mean. | (i) The one-period type of an atom is Fama's ratio, a payoff-space characterization. (ii) Johnstone's y = a + bx is our affine letter V = a + bS: correlation does not define the type, the constant a does. (iii) **Aggregation:** Fama's ratio of a pool, Σ_j Cov_j / Σ_j E_j, is the *expected-payoff-weighted* average of the atoms' ratios, while return β aggregates with value weights. At horizon n the pool's risk class is the average of the atoms' horizon-n ratios weighted by E N_j(n), the same weights as in the β of the expected payoff (result 1), and these weights tilt to high-β atoms as n grows. (iv) Certainty-equivalent penalties add across atoms; risk-adjusted discount rates do not. This supports writing the theory in payoff space (price = discounted cash flows) and treating return-based rates as derived. |
| Kardaras–Platen (2010 wp), *On the Dybvig–Ingersoll–Ross Theorem* | Without arbitrage, long-maturity yields never fall; for finite maturity T, earlier long rates can exceed later ones by at most order 1/T. Uses only the existence of a positive supermartingale deflator (numéraire-portfolio approach). | Shared mechanism, stated as an analogy only: a long-horizon expectation over a mixture is dominated by an extreme component, and *which* extreme depends on the measure. Under a pricing measure, bond prices average discount factors and the long yield goes to the lowest rate. Under P, a pool's expected payoff averages compound factors, so (1/n) log E[pool payoff] rises with n toward the top atom (a power-mean fact, checked). That rise is the expected-future-value side of the Weitzman–Gollier debate, not Weitzman's side; see the audit section. Their numéraire-portfolio setting matches our reciprocal-benchmark deflator. Moderate relevance: a framing citation. |

**Net effect of the third batch:**

- **C** loses its algebraic novelty (cite Cover–Ordentlich) and keeps its identification reading.
- **A** gains a second known counterpart (side-information universal portfolios).
- **The three-measure result** gains a one-period anchor: Fama's ratio aggregates with expected-payoff weights.

## Audit of borrowed claims (2026-12-04, after the user's warning on Weitzman 1998)

Published and working-paper results can be wrong. Status of every claim in this file that rests on someone else's work:

- **checked:** I verified it by algebra or simulation;
- **read:** I read it in the paper but did not check it;
- **second-hand:** cited through another paper;
- **memory:** not read in this scan;
- **contested:** disputed in the literature.

| Claim | Source | Status |
|---|---|---|
| Static pool of constant-β atoms = Cover universal portfolio; β̄_u = Cover's b̂_{u+1} | Cover (1991) | checked (algebra: same wealth-weighted average) |
| Universal wealth depends on the prior only through its first n moments | Cover–Ordentlich (1996), eqs. 120–124 | read in the scan, and checked (binomial expansion) |
| Drift sign E[F/G(β̄)] = d/dβ E log G; Kelly leverage ≈ 2.70 in Panel A | ours, after Blume–Easley / EHS | checked (derivative; simulation) |
| Posterior-mean reading; universal = best-in-class = numéraire growth under ergodic Markov dynamics | Cuchiero–Schachermayer–Wong | read |
| Posterior concentrates on argmax E log likelihood under misspecification | Berk (1966) | read (assumptions page and the statement), proof not checked |
| Selection by log growth; failure in incomplete markets | Blume–Easley (1992, 2006); EHS (2009) | read (abstracts and key passages) |
| β invariant to idiosyncratic shocks iff V = f(x)g(y) | Babenko et al. (2016) | checked (β independent of y ⇔ ∂²log V/∂x∂y = 0) |
| β_E = N(d1)(V/S)β_V | Galai–Masulis (1976) | checked (instantaneous elasticity, Itô) |
| Firm-β decomposition into assets in place, growth options, operating leverage | Carlson–Fisher–Giammarino (2004) | read in fragments; my paraphrase of the formula is **not** checked against their equation |
| CAPM prices projects right but options on them wrong | Dybvig–Ingersoll (1982), Hansen–Richard (1987) via Da–Guo–Jagannathan | DI82 **read** 2026-12-05 (`2352701.pdf`): Thm 1, in a complete market mean-variance pricing of all assets with an unbounded market return implies arbitrage (deep out-of-the-money calls get negative prices); Section IV, it remains valid for primary assets. Hansen–Richard not read. |
| Same risk class iff same Cov(X, V_M)/E[X] | Fama (1977) via Johnstone; Fama (1977) **read** 2026-12-05 | One-period ratio confirmed (Fama eqs. 2–8). Also checked in general form: for any SDF M, P/E[X] = E[M] + Cov(M, X)/E[X]. The pool aggregation with expected-payoff weights is also checked. |
| Multiplicative functionals, Perron–Frobenius, transient misspecification, shock elasticities, stability exponent | Hansen–Scheinkman; Borovička et al.; Borovička–Stachurski | read (definitions and statements) |
| Long yields never fall; order-1/T refinement | Dybvig–Ingersoll–Ross (1996) via Kardaras–Platen | read (statement) |
| Strip α falls with maturity | vBBK; Gormsen–Lazarus | read; **contested** (see the critical point in section 3) |
| Firms as life-cycle dividend shares; time-varying discount-rate term structure | Lettau–Wachter; Ang–Liu | read |
| Single firm-wide discount rate distorts division investment | Krüger–Landier–Thesmar | read (empirical) |

### Weitzman (1998) and Szekeres (2020), read and checked

Script: `/private/tmp/claude-501/s/041498882522/scratchpad/atoms/wg_check.py` and `wg_check2.py`.

**Weitzman's proposition is correct mathematics.**

- The certainty-equivalent discount factor is A(t) = Σ p_j a_j(t), with rate R(t) = −A′/A = Σ_j w_j(t) r_j and weights w_j ∝ p_j a_j(t). The weights concentrate on the lowest rate, so R(t) → min r_j.
- His equation (23), dR/dt = −Σ_j w_j (r_j − R)², is checked numerically.
- Its economic content rests on a choice the paper asserts but does not derive: value a date-t dollar by averaging scenario *discount factors* with the probabilities p_j, in date-0 units. Footnote 5 assumes a small project uncorrelated with the state, which does not settle this. Footnote 6 extends the result to martingale rates without proof.

**Szekeres's arithmetic is correct, but his conclusion does not hold in a market.**

- Reproduced: Weitzman's present value of 1,000 at t = 100 is 28.2625 (A = 0.028263), and his "correct" value is 11.8695 (1/E[e^{rt}]).
- His "correct" value is defined by requiring that it compound back to the future value in expectation. That is the expected-future-value criterion, so the argument assumes what it sets out to prove.
- In a market where the rate scenario is revealed just after date 0, no arbitrage requires P(T) = Σ_j q_j e^{−r_j T} with one positive state-price vector q for all maturities. Weitzman's A(T) has this form, with q = p.
- Szekeres's prices, applied with the same p at every maturity, do not. State prices implied by his 10- and 50-year prices (0.242, 0.804) misprice his 1-year bond (0.9997 vs 0.9607) and his 100-year bond (0.0175 vs 0.0119). That is an arbitrage by the finite-state fundamental theorem. The same holds for Gollier's (2004) expected-future-value curve with physical probabilities, which is the same curve.

**Careful verdict.**

- **For market prices:** averaging discount factors is right, but under state prices q, not physical probabilities p.
- **The limit is robust:** the long yield goes to the lowest possible rate whenever that scenario has a positive state price.
- **The path is not robust:** how fast the rate declines depends on q.
- **For social discounting** (no market), the choice between averaging discount and compound factors is normative. In the user's library folder `QF Library/Pricing/SDFs & Kernels/NPV NFV/` I read the abstracts (not the proofs) of:
  - Gollier–Weitzman (2010) and Gollier (2010): with optimized, flexible consumption the two criteria coincide and the long rate declines to its lowest value;
  - Freeman (2010): the expected-future-value rule can reject projects that raise expected utility, so Weitzman is right in his economy;
  - Traeger (2013): rising and falling rates mean different things and can coexist;
  - Szekeres (2018, 2020): dissent.

  Their consistent-consumption resolution matches the single-pricing-measure verdict above. Status: read (abstracts).

**For our work.** Our deflator is a pricing kernel, so the market reading applies.

- The "β of the expected payoff" in result 1 averages compound factors under P. It describes expected cash flows, not prices, and must not be presented as a pricing statement.
- The pool-numéraire result is the pricing object.
- **The JBES appendix already contains this gap, in pricing-kernel form** (checked after the user pointed to it; script `/private/tmp/claude-501/s/041498882522/scratchpad/atoms/wedge_check.py`).
  - Online Supplement Lemma `lem:deal_level_timing`(3) and Theorem `thm:finite_pool`(b) show the following. Under inception pricing (P), the discounted error has mean zero, but the error compounded forward to H > 0 (the paper's m^NFV, net future value) has mean b_{v,H} = Cov(A_{v,H}, PV_v | F_{t_v^0}).
  - That is Szekeres's eq. (10)–(12) and the Pazner–Razin / Gollier expected-future-value gap. Plugging in Weitzman's claim (pay 1 at t = 100, price A, so E[PV] = 0) gives b = Cov(compound factor, PV) = −1.3811, exactly Szekeres's covariance column.
  - The paper takes the arbitrage-consistent side: its pricing restriction is stated at inception (discounting with the deflator, H = 0), and forward compounding is centered only under (X).
  - (X) is exactly the condition that removes the gap. In Weitzman's example (X) fails maximally: the pricing error is a function of the rate path alone.
- **Atoms give a mechanism for b_{v,H}** (checked, Panel A, 200,000 paths). Take a static 50/50 pool of β = 0.5 and β = 2.0 atoms with one payoff at 7 years. Its discounted payoff is a function of the factor path, so (X) fails at any common θ. (P) holds at β = 1.25 with α = 0.28% a year, and then b_H = +0.0027, +0.0101, +0.0215, +0.0383 at H = 1, 3, 5, 7 (standard errors ≤ 0.0006).
  - At the Kelly deflator (β = 2.69, α = 0), b_7 = −0.77. Here (P) holds only approximately in the simulation (E[PV] = −0.005, s.e. 0.002), because the Kelly β is estimated from simulated draws.
  - The sign of the wedge therefore depends on where on the (P) ridge θ_0 sits: compounding with a benchmark below the pool's drifting effective loading gives b > 0; compounding with one above it gives b < 0.
  - A pool rebalanced to fixed weights is pathwise the benchmark (R.4 prop (c)), so (X) holds and b = 0.
  - **Corrected 2026-12-04 (my earlier wording overclaimed).** Heterogeneous constant loadings violate fund-level (X) only in some configurations. Checked exactly on all paths of a two-point market (script `/private/tmp/claude-501/s/041498882522/scratchpad/atoms/x_claim_check.py`), deals (0.5, 2.0) with equal cost weights:
    - held over the same single period: (X) holds exactly at β = 1.25 (one-period exact aggregation);
    - rebalanced to fixed weights: (X) holds exactly;
    - held statically over the same two periods: (X) fails at every common (α, β) (grid min of the largest path error 2.7e-3);
    - one-period deals at different dates: (X) fails (5.1e-2).

    Proof sketch for the static case (common holding period n ≥ 2, positive weights, common α): the pathwise identity Σ w_j Π_u (c + β_j F_u) = Π_u (c′ + β F_u) is an identity of multilinear polynomials once each F_u has two support points. The constant, F_1 and F_1F_2 coefficients force c′ = c, Σ w_j β_j = β and Σ w_j β_j² = β², so Var_w(β) = 0. With different α_j the same argument leaves only the knife-edge in which every atom is a deterministic multiple of the benchmark.

    The main text (lines ~282–283) mentions loading drift only for additive or option-like payoffs; the user decided this does not go into the main text.
- **Pazner–Razin (1975), JF 30(3), 875–877 (JSTOR page range; Szekeres gives 875–878): read and checked.**
  - Risk-neutral investor, random cost of capital r, fixed payoffs. One period: 1 + r* = 1/E[1/(1+r)] < E[1+r] = 1 + r**, so the expected-present-value criterion is more investment-promoting.
  - Checked: a project with zero expected present value has expected future value B_1 Cov(1+r, 1/(1+r)) < 0. This is Lemma `lem:deal_level_timing`(3) in the special case where δ is random only through the discount rate.
  - They do **not** say which criterion is correct ("equally likely, on a priori grounds"). Cite them for the gap only, not for a verdict.
  - Draft 1 (supplement paragraph after Lemma B.1) was inserted. Draft 2 (main-text sentence on constant heterogeneous loadings) was rejected by the user. It was also not 100% true: it inferred a fund-level (X) failure from a deal-level one, which is false for same-period one-period deals and for rebalanced pools.

## Universal-portfolio direction, first pass (2026-12-04)

Decision first: the expected-present vs expected-future value topic is treated as already solved. It gets one paragraph citing Pazner–Razin (PR75) after the proof of Lemma B.1 in the Online Supplement (inserted; supplement and blind copy rebuilt, 69 pp.) and nothing in the main text.

**Already in our papers (single unit).** Additional Remarks `prop:r_numeraire` item 2 (Long 1990; Platen–Heath 2006) and Online Supplement `lem:multiple_roots`: at α = 0 the reciprocal deflator prices every traded portfolio iff β = β_GOP, and the mean pricing moment of one unit has a second root at the growth-optimal loading.

**What the pool view adds.** Script: `/private/tmp/claude-501/s/041498882522/scratchpad/atoms/up_check.py`. Panel A economy; Kelly loading β* = 2.703.

1. **Three measures are three Bayesian regimes.**
   - With Q^j the measure under which atom j is the numéraire (dQ^j/dP = N_j/N_*, with P the growth-optimal portfolio's own measure in this economy), the pool-numéraire measure is the prior mixture Q^pool = Σ_j w_j Q^j (exact identity).
   - Under Q^pool, β̄ is the posterior mean and a martingale, so by Doob it converges to an atom drawn with probability w_j.
   - Under P the pool behaves as a misspecified Bayesian (Berk) and concentrates on the atom nearest Kelly in E log G.
   - The expected payoff tilts to the highest β.
   - Check at 30 years, pool (0.5, 2.0): under Q^{0.5}, 27.3% of mass has β̄ < 0.75 (2.8% under Q^{2.0}); under Q^{2.0}, 29.4% has β̄ > 1.75 (3.2% under Q^{0.5}); under P, 53.2% has β̄ > 1.75. Learning is slow.
2. **The (P)-root of a heterogeneous pool moves with the horizon.**
   - Under iid periods the inception moment at α = 0 is exactly Σ_j w_j (1 + (β_j − β) g(β))^n − 1, with g(β) = E[F/(R_f + βF)]. MC check at n = 84, β = 1.6: −0.0575 (formula) vs −0.0577 (MC).
   - Besides the common GOP root, the structural root equals the mean loading at one period (algebra), then:
     - pool (0.5, 2.0): 1.259 / 1.321 / 1.390 / 1.496 / 1.736 at 1 / 7 / 15 / 30 / 100 years;
     - pool (2.0, 4.0): 2.996 / 2.975 / 2.950 / 2.915 / 2.831;
     - pool (0.5, 1.0, 2.0): 1.172 / 1.219 / 1.276 / 1.372 / 1.634.
   - **Conjecture** (heuristic argument plus the two cases, not proven): the root converges to β* projected onto [min β_j, max β_j].
   - Meaning: for a heterogeneous pool, the cash-flow estimand is a horizon-dependent pseudo-true loading pulled toward the growth-optimal loading, not the inception value-weighted loading.
3. **Identification by horizon.** Pathwise, (1/n) log X_n ≥ max_j [(1/n) log N_j(n) + (1/n) log w_j] (trivial). Long horizons reveal the best atom ex post; one period reveals only the mean (result C).
4. **Ideas, not checked:**
   - births and deaths as a fixed-share universal portfolio (Herbster–Warmuth, from memory);
   - the growth-optimal-deflated pool value as a test martingale (Ville, e-values), giving a loading-free test of zero α. Caveats: it needs the true conditional growth-optimal portfolio, interim NAVs are unobserved, and funds share factor paths.

## Definition, types and populations, second pass (2026-12-04, general setting)

User: i.i.d. results are not useful; think general. Status of the first pass above: items 1 (Berk part), 2 and the Kelly value 2.703 need i.i.d. periods and are **illustrations only**. Everything below holds path by path or under no-arbitrage alone, unless tagged. Script: `atoms_defn_check.py` in this folder (copy of the scratch script; runs in ~15 s, numpy only).

**Proposed definition (axioms; derived by me, proof sketches only).** Write a type's value per dollar from birth s as V_{s,t} = N_{s,t} ε_{s,t}, N = projection on the public path (without loss of generality).
- A1 ageless: survivors and newborns of a type are perfect substitutes per dollar, N_{s,u} = N_{s,t} N_{t,u}.
- A2 SDF-free public part: kernel G_u = N_{u-1,u} minus a predictable α_u costs one under every public SDF and every distribution (`prop:r_arith_unique`, conditional form).
- A3 death-policy invariance: E[ε_{s,τ}] = 1 for every bounded stopping time τ of the owner's filtration.
- A1–A3 iff V_{s,t} = Π(R_{f,u} + α_u + β_u'F_u) · ε_{s,t}, with (α_u, β_u) predictable and common to all units of the type alive at u, and ε a mean-one martingale.
- Corollary, irreducibility (pathwise): a static pool with birth weights w is ageless over horizon N iff m_p = m_1^p for p ≤ N (moments of the loading distribution). Nonnegative weights fail at N = 2; signed weights with J types fail by N = J. Checked: signed (−0.222, 1.122, 0.100) on β = (0, 1, 3), cocycle error 8.9e-16 at horizon 2, 0.023 at horizon 3.
- Corollary, exactness (sketch): under (X), one deflator prices every population whatever its birth schedule iff all units share its kernel.

**Type counts (checked; ranks at n = 1..6).**
- Constant loadings: n+1 dimensions (k = 1), C(n+k,k) (k factors).
- Calendar-varying loadings: 2^n (all multilinear path functions).
- Gauss: ⌈(n+1)/2⌉ types reproduce any static population (checked earlier, quad_exact.py).
- Under (P), the conditional numeraire prices every self-financing strategy in expectation. Exact enumeration, two-regime Markov market, n = 6: E[N/N*] = 1.000000000000 for constant, state-dependent, static pool, levered, life-cycle and own-memory units. Kelly loading is 4.084 (regime 0) and −1.412 (regime 1).
- The second root of E[N_1/N_c] = 1 drifts by horizon: 4.084, 3.267, 2.768, 2.429, 2.184, 2.002 (h = 1..6). So "second root = constant Kelly" is i.i.d.-specific.
- α/β at one horizon with constant R_f: the pool depends only on b_j = β_j/(R_f+α_j) and weights w_j(R_f+α_j)^n. Identity error 1.3e-15; horizon 3 vs 5 differ by 6.7e-3.

**Populations (checked unless tagged).**
- Price equation with growth × survival fitness, births and transmission: exact, error 4.4e-16. `eq:r_atom_drift` is its selection term; the segment rule abγ²S^γ/Φ² equals Var_w with weights (a/Φ, bS^γ/Φ) and loadings (0, γ) (algebra).
  - Price (1970): bibliographic data checked (DOI 10.1038/227520a0, Nature 227(5257):520–521); the selection/transmission reading is memory.
  - Bayes = replicator (Shalizi 2009; Harper 2009) — memory.
- Cover–Ordentlich (1996) bound (d/(2n)) log(n+1) + (k/n) log 2, d = k(m−1), for every sequence: **read** (p. 348, abstract and main result).
  - Dirichlet(1/2) prior (eq. 21), universal wealth (eq. 24), side-information wealth as a product over states (eq. 29), bound (33), Theorem 2 / eq. (36) with the Gamma form: **read** on rendered pp. 352–353 (2026-12-04).
  - Reduction to a loading interval [a,b] via the synthetic assets N(a), N(b): my algebra.
  - Arcsine prior, 400 path-interval cases: max(regret − bound) = −1.65 (Python). R script section 7: max(regret − log Gamma bound) = −1.498; max(regret − [½ log(n+1) + log 2]) = −1.637.
- Pool loading vs clip(realized Kelly), three-regime path, prior on [0, 4]: 2.547 vs 2.538 (n = 6,000); 2.463 vs 2.462 (n = 120,000).
  - Learning is slow: 1/sqrt(curvature) = 0.78–0.81 at n = 720 monthly periods.
  - The R script (section 8) uses a different three-regime path; its numbers (e.g. 3.796 vs 4.000 at n = 720, 2.231 vs 2.231 at n = 120,000, prior on [0, 4]) are the ones in the tex.
- Births = fixed share: w' = (1−λ) Bayes(w) + λμ (exact algebra; R error 2.4e-17). Herbster–Warmuth (1998): bibliographic data checked (dblp, Machine Learning 32(2):151–178); that their fixed share spreads the share uniformly is memory.
  - **Corrected 2026-12-04.** The direction of the births effect is not robust. Python (regime switch, 2%/month births) gave closed 1.398, open 1.181; an R run of a similar design gave closed 0.920, open 1.385. Births pull the composition toward the birth composition and recent posteriors, so the open-versus-closed ordering depends on the path. The tex states only the exact identity and μ_t ≥ λ_t μ; the numeric illustration was dropped.

## Validation pass, 2026-12-05: Fama (1977), Myers–Turnbull (1977), Dybvig–Ingersoll (1982)

The originals were supplied as `0304-405x%2877%2990027-7.pdf`, `2326764.pdf` and `2352701.pdf`, and all three were read in full from the text layer. No R.4 result changes. The citations were accurate, and five small edits were made in `additional_remarks.tex`.

- **Fama (1977), JFE 5, 3–24.**
  - Multiperiod CAPM. The value of a cash flow is its expected value discounted at deterministic risk-adjusted rates, one per period. The risk comes from martingale revisions of the expected value (eqs. 10–12, 32, 36).
  - A single rate needs constant R_F and market price of risk, and the same cov(ε_τt, R_M) for every τ and every t (pp. 16–20).
  - p. 20: this invariance "could be taken as the definition of the 'type' of an activity". **Credited in the strips bullet.** It is a second-moment version of a constant-kernel atom shared by all strips.
  - p. 21: firm β is the value-weighted average of its cash-flow betas. Added to the citation for prop:r_atom_aggregation(a).
  - p. 22: firm betas can change through the mix of activities even when each activity's beta is stationary. **This is a qualitative precedent for the selection drift**; credited before eq:r_atom_drift.
- **Myers–Turnbull (1977), JF 32, 321–333.**
  - A single rate exists only if η = 1 (random-walk expectations), T = 1 or T = ∞ (p. 329).
  - Beta depends on remaining life, growth and η, and later periods' betas differ for finite T (p. 325, Table 1). This is a life-cycle compound, kind (i); credited there.
  - A composite's beta is the value-weighted average of its components' betas (eq. 21).
  - With two constant-β components, the composite's beta falls with life because PV weights tilt to the low-β stream (Table 2). This is the pricing-measure counterpart of the P-measure tilt toward high β noted under Kardaras–Platen; it is not used in the tex.
  - Growth options make stock β overstate asset β (p. 332). Footnote 20 notes that Brennan found options can be safer than their underlying, so the sign is model-dependent; R.4's table signs hold in the Black–Scholes economy only.
- **Dybvig–Ingersoll (1982), J. Business 55, 233–251.**
  - Thm 1 and Section IV as in the audit table above.
  - Cited as the theoretical root of the DGJ12 sentence in the alphabet paragraph.
  - Not added elsewhere. Its contrast between linear and positive deflators fits the positivity trilemma (cor:r_trilemma), but the user asked for minimal change.

### Hansen (2012), Econometrica 80, 911–967 (`41493841.pdf`), read 2026-12-05

The published version of the "Hansen (2012 BFI)" row in the first table. Read: Sections 1–2 and 4, 6.1–6.3, 6.5–6.6 and 9 in full; Sections 3, 5, 7 and 8 skimmed.
- Multiplicative functional: M_{t+τ}/M_t is a time-invariant function of the Markov path on [t, t+τ] (p. 917, footnote 4). Hansen uses them because they make the valuation operators a semigroup, the "law of iterated values" (Definition 6.1, pp. 934–935). With frictionless trading at all dates, no-arbitrage enforces this structure (p. 934). That parallels the remark under Axiom A2; not added there.
- Factorization M_t = exp(ρt) M̂_t e(X_0)/e(X_t), eq. (20). It matches R.1.3 item 5 up to the sign of ρ, so no change was needed there.
- p. 940 (§6.5): "a return to equity ... can be viewed as a bundle or portfolios of holding-period returns on cash flows with alternative payout dates", citing Lettau–Wachter (2007) and Hansen–Heaton–Li (2008). The first table's paraphrase is confirmed.
- Long-run rates are not means of local rates (p. 930), and ρ(SG) ≠ ρ(S) + ρ(G) (p. 928). This is consistent with the horizon drift of the second root in prop:r_one_or_all; not cited there.
- **Edit made:** one sentence after the discussion of prop:r_atom_char, crediting HS09 and Hansen (2012). It says that I1 makes the spanned value a multiplicative process, which is a multiplicative functional when the kernel is a time-invariant function of a Markov state. Bib key Hansen12 was added.
- The R.4 sentence does not claim that the literature never asks the aggregation question. It only says that this is the question here.

