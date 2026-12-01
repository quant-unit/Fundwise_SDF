# Other papers: what matters for "Cash-Flow Pricing of Non-Traded Assets"

Read on 2026-12-01: abstract, introduction, key sections and conclusion of all ten PDFs; Jarrow (2023) in full. Updated the same day after the authors' follow-up questions (see "Status" and the second look at the long-horizon papers below). Franzoni, Nowak and Phalippou (2012), which Huss and Zimmermann discuss, was already in our bibliography.

## Status (2026-12-01)
- **Jarrow (2023) and Hansen–Renault (2010), combined**: new Supplementary Results subsection S.1.2, "Unpriced noise and moment-based estimation". Because S.1.2 is new, the old S.1.2–S.1.4 are now S.1.3–S.1.5.
- **Babenko et al. (2016)**: two sentences in main Section 2.2, after Conditions (P) and (X).
- **New bibliography entries:** Jarrow23, HR10, HS82 (Hansen–Singleton 1982), HJ97 (Hansen–Jagannathan 1997), BBT16.
- **Not cited:** Boudry et al., Huss–Zimmermann, and the five long-horizon papers.

## Bottom line

| Paper | What it does | Connection to our paper | Verdict |
|---|---|---|---|
| Jarrow (2023), *The No-arbitrage Pricing of Non-traded Assets*, Annals of Finance 19(3) | Unique no-arbitrage price of a non-traded payoff when its hedging error is unpriced | The pricing-theory counterpart of our Condition (X) and of the mean-one multiplicative deal noise | **Real. Now in S.1.2.** |
| Hansen and Renault (2010), *Pricing Kernels and Stochastic Discount Factors* (Encyclopedia of Quantitative Finance) | Pricing-kernel basics; estimating SDF parameters by GMM and the Hansen–Jagannathan distance | Places our criteria (squared loss, pair products, Path-IV) inside standard SDF estimation | **Real. Now in S.1.2.** |
| Babenko, Boguth and Tserlukevich (2016, *JF*), *Idiosyncratic Cash Flows and Systematic Risk* | A loading stays constant under idiosyncratic shocks only if cash flows are multiplicative | Justifies our multiplicative deal model and names the channel when it fails | **Real but narrow. Now in main §2.2.** |
| Boudry, Liu, Mühlhofer and Torous (2019 wp), *Using Cash Flow Dynamics to Price Thinly Traded Assets* | Predicts yields of thinly traded CMBS from cash-flow dynamics (rolling panel VAR) | Same data situation (good cash flows, rare prices); estimates prices, not risk | Peripheral. At most one citation. |
| Huss and Zimmermann (2018, *Schmalenbach Bus. Rev.*), *The Pricing of Liquidity Risk in Buyout Funds* | Time-series regressions for **listed** buyout funds; funding liquidity is priced | A listed-vehicle beta for the literature map; a liquidity story for the Buyout break-even | Peripheral. Mostly distraction. |
| Hansen and Scheinkman (2009, *Econometrica*), *Long-Term Risk: An Operator Approach* | Perron–Frobenius factorization of multiplicative functionals; long-run risk-return trade-off | One narrow technical link to the stochastic duration match (see below) | Distraction for this paper; remark-level link for the follow-up |
| Hansen and Scheinkman (2012, *Finance Stoch.*), *Pricing Growth-Rate Risk* | Term structure of risk prices for growth-rate exposures | None beyond the above | **Distraction** |
| Hansen and Scheinkman (2016 wp), *Stochastic Compounding and Uncertain Valuation* | Long-term measure, recovery, horizon-specific misspecification | None beyond the above | **Distraction** |
| Hansen (2012, BFI wp), *Risk Pricing over Alternative Investment Horizons* | Dynamic value decomposition, shock elasticities, "value-based duration" | Vocabulary only | **Distraction** |
| Borovička, Hansen, Hendricks and Scheinkman (2011, *JFEC*), *Risk-Price Dynamics* | Shock-exposure and shock-price elasticities by investment horizon | None | **Distraction** |

## The three papers we now use

### 1. Jarrow (2023): a no-arbitrage foundation for Condition (X)
- **His result (Theorem 3).** Split a non-traded payoff into its traded part E^P[C | traded-asset path] and a hedging error. If the hedging error is unpriced (his Assumption 3) and the traded assets complete the market for path-measurable payoffs (his Assumption 2), the unique price is the risk-neutral value of the traded part. His appendix derives "unpriced" from diversifiability in a large cross-section (Merton 1976; Ross 1976).
- **His private-equity example** is our deal model. The payoff is a traded payoff times a mean-one lognormal multiplier, C = S_T · exp(α(S_T) − ½η² + ηZ). At α = 0 its price is S_0. (He writes β for the idiosyncratic volatility, not a market loading.)
- **How S.1.2 uses it:**
  - Condition (X) is the statistical side of his split.
  - His assumption makes the traded part the price.
  - The orthogonality E[e(Y − Y^F)] = 0 in S.1.4 is the linear-projection version of his condition.
  - Diversification makes noise unpriced, but not harmless for squared-loss estimation; that is the finite-pool trap.
- **What differs:** he takes the conditional law as known and assumes the traded market is complete. We estimate the traded part's loading and abnormal return from cash flows and need no completeness.

### 2. Hansen and Renault (2010): where our criteria sit in SDF estimation
- **Their Section 8:** a conditional pricing restriction becomes unconditional moments once payoffs and prices are scaled by instruments. These moments are estimated by GMM (Hansen and Singleton 1982), or by the Hansen–Jagannathan (1997) distance, whose weight does not depend on θ.
- **How S.1.2 uses it:**
  - Both routes square a sample average of pricing errors, so own noise enters with weight 1/V.
  - With z ≡ 1 the squared average identifies one direction only (our Theorem 2(c)); public-path instruments restore full rank (our Path-IV).
  - Squared loss averages per-cohort squares, so own noise enters with weight one: the trap in GMM language.
  - Pair products drop own noise like GMM and keep per-cohort curvature A²JJ' like squared loss.
- **Algebra checked by hand:** GMM criterion g′Wg with g = V⁻¹Σ z_v PV_v has own-noise terms of order 1/V. With z ≡ 1 the limit is (Σ μ_v)², whose Hessian (ΣJ_v)(ΣJ_v)′ has rank one. E[U_v] = A²μ_v² gives the Hessian Σ A²J_vJ_v′.

### 3. Babenko et al. (2016): why multiplicative noise matters for a constant loading
- **Their result:** firm beta is invariant to idiosyncratic shocks only when profits are the product of idiosyncratic and systematic shocks. With additive components, operating leverage or growth options, a good idiosyncratic history lowers beta.
- **How main §2.2 uses it:** our multiplicative deal shocks keep each deal's loading constant. Additive or option-like payoffs make loadings drift with each deal's own performance. Differences that do not average out within cohorts are among the departures the direct test (Theorem 2(b)) detects.
- **Wording kept deliberately narrow.** Loading differences *within* a cohort that average out do not push the inception pair product up; with mean-zero deviations they push it down. So the sentence claims detection only for differences that survive at cohort level.

## Peripheral

### 4. Boudry et al. (2019)
- **What it is:** CMBS bonds, which are thinly traded but have transparent cash flows; not property-level real estate. A dynamic Gordon model with a "self-propagating" rolling panel VAR predicts about 75,000 monthly cash-flow yields between trades.
- **Findings:** cash-flow news drives CMBS prices. Cash-flow-only predictions explain about 20% of out-of-sample transaction yields, 29% with discount-rate variables, and beat matrix prices.
- **Fit with our paper:** it targets price levels, not risk loadings. It fits the S.2 future-work item "designs that combine cash flows with occasional transaction prices", and CMBS could join CLO equity in the introduction's list of assets.
- **Action:** at most one citation.

### 5. Huss and Zimmermann (2018)
- **What it is:** returns of *listed* buyout vehicles. Funding liquidity (innovations in the high-yield spread) is priced with a premium of about 3–7% a year, and controlling for it drives alpha to zero. Their CAPM beta for listed buyout is 1.22.
- **Two possible uses:**
  - A listed-vehicle point for the literature map: it is close to our Buyout loadings at zero abnormal return, 1.25 (EW) and 1.35 (FW).
  - An economic reading of our Buyout break-even abnormal return (2.3–3.2% a year): an omitted funding-liquidity premium of that size could be the "abnormal return" that brings the loading to one.
- **Caveats:** listed vehicles are not LP cash flows, and our benchmark needs a *traded* excess return, which funding liquidity is not.
- **Also of note:** their account of Franzoni, Nowak and Phalippou (2012) is pooling plus IRR. Deals are pooled by start month and betas come from cross-sections of IRRs, which target the geometric mean (our Proposition S.2.1(b)).
- **Action:** possibly one row in the literature map. A liquidity factor is a follow-up-paper idea.

## The five long-horizon papers: second look, focused on horizon and holding period

Our Proposition 2 ties the optimal compounding horizon to the timing of the cash flows: H* solves τ̄(H; r) = T_eff, roughly twice the effective duration of the noisy payoffs, with T_eff < H* < min(2T_eff, T_eff + 1/r). I looked for anything in the five papers that sharpens or extends this link.

**One genuine but narrow link: the stochastic duration match.**
- With stochastic benchmark returns, the Online Supplement's stochastic illustration (proof of Proposition 2(i); last column of Table B.2) solves τ̄_stoch(H) = T_eff. The weights in τ̄_stoch are E[R_s R_t], expected products of the compounded benchmark at two valuation dates.
- For s ≤ t, E[R_s R_t] = E[R_s² · E(R_t/R_s | F_s)]. These are expectations of multiplicative functionals, exactly the objects whose long-horizon behavior Hansen–Scheinkman (2009) characterize through a principal eigenvalue and eigenfunction.
- With i.i.d. lognormal returns this collapses to two growth rates, η₁ = r_arith for R and η₂ = 2r_arith + σ² for R². Then E[R_s R_t] = exp(η₂s + η₁(t − s)), which is the formula the supplement uses (checked).
- With a Markov benchmark (predictable returns, stochastic volatility), the H–S factorization would replace these constants with principal eigenvalues. Through the eigenfunctions, the duration-matched horizon would then depend on the market state at the cohort's origin. The comparative statics of Proposition 2(i) suggest that vintages born in high-expected-return states compound faster and get a shorter H*; that is a conjecture, not checked.
- The holding-period link itself (T_eff) is untouched. The eigenvalues only change how fast the compounding weights grow, i.e. the "1/r" part of the bound.

**Limits of the link.**
- It applies to squared loss and raw U, whose weights are A²(θ0) ∝ ∫∫ R_s R_t. For the headline Ŭ with θ_ref = θ0, the weights are q_v and the root condition involves the expected *pathwise* ratio S̄_comp = ∫ t R_t / ∫ R_t, not expected products. The H–S machinery does not carry over directly.
- The paper's numbers do not need it: the empirical plug-in uses realized paths, and the Monte Carlo resamples returns i.i.d.

**Vocabulary only.**
- Hansen (2012) calls the eigenvalue adjustment a value-based measure of a cash flow's duration. Our T_eff is likewise value-weighted, and the 1/r in our bound is the value-based duration of exponential compounding weights. Analogy, nothing to import.
- The "holding-period returns on cash-flow strips" discussion (Lettau–Wachter; Hansen–Heaton–Li) concerns how risk prices vary with *payout date* for an economy-wide SDF. In our framework, compounding rescales a cohort's whole present value by A_{v,H} (Theorem 1(a)); it does not reweight cash flows by payout date. So the term structure of risk prices does not map onto our H.

**Still distraction for this paper:**
1. They study the public-kernel branch our paper does not estimate.
2. Their "horizon" is the payoff's investment horizon, while our H is a valuation date for fixed cash flows.
3. For our payoff class, Ψ_t·∏G_u ≡ 1 pathwise, so horizon-dependent public risk prices drop out.

**Verdict.** A state-dependent duration match for predictable benchmark returns is a sensible remark for the follow-up paper on data-driven horizon selection. **Decided 2026-12-01 (authors): left entirely for the follow-up; no pointer in this paper or its supplements.**
