# What *Cash-Flow Pricing of Non-Traded Assets* Can Learn from *Econometrica*

All 35 PDFs in `../other_papers/` were screened and the strongest candidates were read in depth (introductions, theorem/section architecture, simulations, empirical sections, and conclusions). The **7 most instructive papers** were moved into this folder. They were selected along two axes:

1. **Econometrica craft & gravitas:** How top papers elevate a technical statistical trap into a landmark methodological statement—opening with broad economic stakes, structuring clean "what is / is not identified" boundaries, separating intuition from proofs, and closing with authoritative guidance.
2. **Direct methodological & domain overlap:** Missing-price financial data, weak/partial identification, Anderson–Rubin / null-score test inversion, fixed-$b$ HAR random scaling, CU-GMM pathology in asset pricing, non-adaptivity of data-driven tuning, and long-horizon SDF econometrics.

---

## Quick Overview

| # | Paper | Primary Overlap with Our Paper | Top Lesson to Borrow |
|---|---|---|---|
| 1 | **De Ridder, Grassi & Morzenti (2026)** | Inferring structural objects from financial data without prices; diagnosing standard-estimator bias | **Our closest rhetorical twin:** staccato high-stakes opening, serene "what IS vs. IS NOT identified" framing, and explicit practitioner verdict |
| 2 | **Armstrong & Kolesár (2018)** | Finite-sample bias-aware inference; impossibility of data-driven tuning uniformly beating fixed rules *(Kolesár is JBES Joint Editor)* | Numbered 4-step **Practical Implementation** recipe; reframing fixed rules (our $H = \bar{D}$) as transparent strength, not a limitation |
| 3 | **Noack & Rothe (2024)** | Anderson–Rubin test inversion vs. fragile delta-method/Wald CIs under weak identification | Normalizing wide/one-sided inverted confidence sets (our VC break-even sets) as *honest uncertainty*; dedicated contrast vs. Wald |
| 4 | **Gospodinov, Kan & Robotti (2017)** | Asset-pricing SDF estimation; CU-GMM breakdown under rank deficiency / weak identification | Surgical 16-page authority; plain-English intuition paragraph *before* formal theorems; directly supports why our Path-CUE fails and why our direct $\widehat{U}_0$ / null-score tests matter |
| 5 | **Gupta & Seo (2023)** | Fixed-$b$ HAR random scaling (Kiefer–Vogelsang / Sun 2014) + null-imposed correction in dependent time series | Justifying fixed-$b$ scaling via finite-sample failure of consistent LRV estimators; showing side-by-side how robust p-values overturn naive empirical conclusions |
| 6 | **Kaji (2021)** | Weak identification in semiparametric models; underlying regular parameters vs. weakly regular coordinates | Deep conceptual framing for our Proposition 3 ($r_\perp = \alpha + m_F\beta$ as the regular parameter vs. weakly identified $(\alpha,\beta)$); owning weak ID as a *feature of the data*, not the estimator |
| 7 | **Christensen (2017)** | Nonparametric SDF econometrics over long investment horizons + empirical asset-pricing illustration | Gold-standard Econometrica SDF architecture: early "Scope of the Analysis" subsection so caveats stay contained and never dilute the main narrative |

---

## Paper-by-Paper Takeaways

### 1. De Ridder, Grassi & Morzenti (2026) — *The Hitchhiker's Guide to Markup Estimation: Assessing Estimates From Financial Data*
*File:* `Econometrica - 2026 - De Ridder - The Hitchhiker s Guide to Markup Estimation  Assessing Estimates From Financial Data.pdf` (*Econometrica* 94(1), 137–168)

- **Why it fits our paper:** This is our closest structural and rhetorical twin. Standard markup methods require firm-level prices, yet economy-wide data come from financial statements that lack prices. They analytically derive the exact bias of standard estimators, separate what financial data *can* reliably identify (cross-firm dispersion and trends) from what they *cannot* (average levels), validate in a calibrated quantitative simulation, and confirm empirically.
- **What we can learn (Craft & Gravitas):**
  - **Opening rhythm (p. 137):** Three short, universal sentences explaining why the economic object matters across the discipline, followed by a blunt pivot: *"Yet neither prices nor marginal costs are observed in data sets at macroeconomists' disposal."* Our Introduction opens directly on non-traded assets; borrowing one crisp opening beat on *why pricing risk and abnormal returns beyond public markets matters broadly* would elevate gravitas immediately.
  - **Serene authority over prior debates (pp. 138–141):** Rather than sounding combative against De Loecker & Warzynski (2012) or Bond et al. (2021), they clarify *exact conditions* under which prior claims hold vs. overreach. Useful tone benchmark for how we position our finite-pool trap relative to Driessen, Lin & Phalippou (2012) and published PE beta estimates in §5.
  - **Simple closed-form toy model with explicit roadmap to generality (p. 144):** They justify starting with Cobb–Douglas in one clean sentence (*"allows us to keep the argument as transparent as possible and to derive clear closed-form solutions"*) while pointing in one sentence to translog/multi-input extensions in the Supplement. Mirrors our single-asset opening (§2.2) and log-linear deflator check.
  - **Decisive practitioner guidance in the Conclusion (pp. 165–166):** Explicitly tells readers *when* financial data suffice and *when* they do not, followed by a brief, non-defensive caveats paragraph.

### 2. Armstrong & Kolesár (2018) — *Optimal Inference in a Class of Regression Models*
*File:* `armstrong2018.pdf` (*Econometrica* 86(2), 655–683)

- **Why it fits our paper:** Aside from Michal Kolesár being a **Joint Editor of JBES**, this paper establishes a deep parallel to our Section 3.2 horizon result: over centrosymmetric convex classes, **data-driven tuning/bandwidth selection cannot uniformly beat fixed a priori rules** without sacrificing coverage or imposing strong extra structure. That echoes our simulation finding that no feasible data-driven horizon selector uniformly outperforms fixed duration-matched compounding ($H = \bar{D}$).
- **What we can learn (Craft & Method):**
  - **Concrete running case *before* general theory (Section 2 → Section 3):** They explain the entire statistical mechanism on sharp RD first, then lift it to general functional classes. Reinforces our decision to lead with the single-asset arithmetic-vs-geometric mirror image before the full panel theorems.
  - **Numbered "Practical Implementation" recipe (Section 2.2, pp. 663–664):** A crisp 4-step practitioner checklist followed by short `Remark` blocks for variance choices and estimation-vs-inference trade-offs. We could optionally add a tight 4-step "Implementation Summary" box/paragraph at the end of §3 (or keep it echoed in the Conclusion's closing discipline).
  - **Turn fixed-rule transparency into a virtue (pp. 656, 662):** Frame our fixed duration-matched horizon $H = \bar{D}$ not as an apology for lacking an adaptive selector, but as a *transparent, sample-anchored rule* that avoids pre-testing and overfitting distortions—while citing the data-driven horizon challenge cleanly as future work.

### 3. Noack & Rothe (2024) — *Bias-Aware Inference in Fuzzy Regression Discontinuity Designs*
*File:* `Econometrica - 2024 - Noack - Bias%E2%80%90Aware Inference in Fuzzy Regression Discontinuity Designs.pdf` (*Econometrica* 92(3), 687–711)

- **Why it fits our paper:** Our closest **inference-architecture** twin. They replace fragile delta-method / Wald confidence intervals with **Anderson–Rubin-style test inversion** that stays uniformly valid ("honest") under weak identification and irregular support, while proving **asymptotic equivalence** to delta-method CIs when identification is strong (Theorem 3). This directly parallels our Section 3.4 choice of **null-evaluated fixed-$b$ score inversion** over plug-in Wald intervals along the $(\alpha, \beta)$ ridge.
- **What we can learn (Craft & Method):**
  - **Normalize wide or unbounded confidence sets as *honest* uncertainty (Section 4.2, Theorem 2, p. 693):** They explicitly characterize non-interval/half-line CSs as *"a natural description of uncertainty in settings in which the data clearly suggest that [one component] is non-zero, but cannot rule out..."* Directly models how we should frame our wide Venture Capital break-even sets in §5—as a **diagnostic triumph**, not an empirical disappointment.
  - **Two-beat contrast against standard Wald/DM inference (Section 5):** First exhibit the exact remainder term causing standard CIs to break down under weak identification (5.1); then state the equivalence under strong identification (5.2). Useful structural reference for §3.4 (Corollary 1).
  - **Explicitly motivate empirical prevalence early (Footnote 1, p. 687):** A compact empirical fact showing how often applied studies hit the failure mode. Similar in spirit to mapping published PE studies onto our Figure 2 ridge.

### 4. Gospodinov, Kan & Robotti (2017) — *Spurious Inference in Reduced-Rank Asset-Pricing Models*
*File:* `gospodinov2017.pdf` (*Econometrica* 85(5), 1613–1628)

- **Why it fits our paper:** Directly in **empirical asset pricing / SDF econometrics**, this 16-page *Econometrica* Note proves that **continuously updated GMM (CU-GMM)** specification tests collapse under rank deficiency / weak factor correlation—failing to reject even arbitrarily misspecified models because the scale-invariant objective exploits near-null directions. This provides direct theoretical context for why our **Path-CUE** explodes in RMSE under weak $\alpha$–$\beta$ separation, and why our **non-invariant direct dependence test ($\widehat{U}_0 > 0$)** and **null-evaluated score tests** avoid CU-GMM's traps.
- **What we can learn (Craft & Method):**
  - **Intuition paragraph *before* the matrix algebra (p. 1615):** Begins *"To gain some intuition for the results to follow..."* and explains the exact rank-deficiency pathology in one crisp paragraph before introducing orthonormal projections or Wishart eigenvalues. A great template for keeping §2–§3 transparent to general JBES readers.
  - **Two-tier theorems (Theorem 1 general bound vs. Theorem 2 sharp limit):** Presents the robust general result under minimal assumptions first, then the exact closed-form distribution under sharper structure.
  - **High-gravitas concluding universalization (p. 1621):** *"It is important to stress that this is not an isolated problem limited to a particular sample, test assets, and asset-pricing models."* Worth keeping in mind for our scope positioning beyond private equity.
  - **Potential citation check:** Worth considering a concise citation in §3/§4 when discussing why continuously updated weighting (Path-CUE) degrades under near-collinear asset-pricing moments.

### 5. Gupta & Seo (2023) — *Robust Inference on Infinite and Growing Dimensional Time-Series Regression*
*File:* `Econometrica - 2023 - Gupta - Robust Inference on Infinite and Growing Dimensional Time%E2%80%90Series Regression.pdf` (*Econometrica* 91(4), 1333–1361)

- **Why it fits our paper:** Modern *Econometrica* treatment of **fixed-$b$ HAR random scaling** (building on Kiefer & Vogelsang 2002; Sun 2014; Lazarus et al. 2018) paired with a **null-imposed correction** in dependent time series. Directly parallels our Section 3.4 fixed-$b$ Kiefer–Vogelsang null-score test for short, overlapping-cohort panels.
- **What we can learn (Craft & Method):**
  - **Motivating fixed-$b$ scaling empirically rather than purely asymptotically (Section 4.2, p. 1340):** Explicitly cites Monte Carlo evidence that consistent LRV plug-in estimators fail badly in finite samples, making fixed-$b$ random scaling a practical necessity rather than a theoretical nicety.
  - **The "bites even in moderate samples" rhetorical bridge (p. 1333):** Explicitly bridges asymptotic pathology to everyday applied sample sizes (*"While the [distortion] is revealed by our... asymptotics, it can contaminate inference even in... moderate [settings]. Such specifications are ubiquitous in practice."*). Mirrors how our finite-pool trap and short-panel HAR issues bite in realistic PE/private-market cohorts.
  - **Side-by-side empirical overturning (Section 7, Tables I–II):** Cleanly contrasts naive vs. robust p-values on a canonical empirical dataset (Hamilton 2003), highlighting exactly which published rejections survive and which do not.

### 6. Kaji (2021) — *Theory of Weak Identification in Semiparametric Models*
*File:* `Econometrica - 2021 - Kaji - Theory of Weak Identification in Semiparametric Models.pdf` (*Econometrica* 89(2), 733–763)

- **Why it fits our paper:** Provides the deepest semiparametric foundation for our **Proposition 3 (Identification geometry of pooled cash-flow pricing)**. Kaji shows that whenever a structural parameter is weakly identified ("weakly regular"), consistent/equivariant estimation is impossible *as a property of the model itself*, yet there always exists a **minimal sufficient underlying regular parameter** that captures all identifiable information—and *estimation* and *inference* decouple sharply (no pivotal estimator exists, yet pivotal tests do).
- **What we can learn (Craft & Method):**
  - **Elevated conceptual language for Proposition 3:** In our cash-flow model, $(\alpha, \beta)$ is weakly identified along the ridge, whereas the duration-weighted expected-return combination $r_\perp = \alpha + m_F\beta$ is the sharply identified regular parameter. Framing Proposition 3 explicitly as *separating the model's sharply identified regular combination from its weakly identified split* gives §3.3 genuine *Econometrica* depth.
  - **Own impossibility as a property of the data, not the estimator (Section 2.2, p. 740):** Emphasizes that weak identification is *"not a characteristic of a specific estimation method—[it is] a direct consequence of the characteristic of the model."* This reinforces why our trade-off curve and break-even bounds are the *right* scientific object for short cash-flow panels, not a fallback.

### 7. Christensen (2017) — *Nonparametric Stochastic Discount Factor Decomposition*
*File:* `christensen2017.pdf` (*Econometrica* 85(5), 1501–1536)

- **Why it fits our paper:** A gold-standard *Econometrica* benchmark for **SDF econometrics over long investment horizons**, connecting asset-pricing theory, nonparametric estimation, simulations, and an empirical asset-pricing illustration.
- **What we can learn (Craft & Architecture):**
  - **Positioning econometrics as the bridge from asset-pricing theory to data (pp. 1501–1502):** Opens by framing the paper as providing the *empirical framework* that operationalizes a core pricing restriction without imposing tight parametric laws on underlying dynamics.
  - **Contain caveats cleanly in one "Scope of the Analysis" subsection (Section 2.2, p. 1506):** Instead of sprinkling defensive qualifications across the Introduction and theory sections, Christensen states scope and boundary conditions once, cleanly and early, then writes the rest of the paper with full confidence.
  - **Ambitious, concrete future-research close (p. 1530):** Summarizes theoretical contributions in plain English, then closes with three structured extensions that widen the paper's domain rather than shrinking it.

---

## Cross-Cutting "Econometrica Gravitas" Lessons for Our Manuscript

If we ever do a final polish pass (for JBES or a future top-general/finance submission), five concrete craft moves stand out across these 7 papers:

1. **Raise the opening stakes by one notch (De Ridder et al. 2026; Christensen 2017):** Open with 2–3 short, universal sentences on why empirical asset pricing has been limited to traded prices—and why unlocking risk measurement from observed cash flows expands asset pricing to non-traded wealth—*before* introducing benchmark deflators and DLP (2012).
2. **Frame weak identification & wide CIs as an *honest discovery of what the data contain* (Kaji 2021; Noack & Rothe 2024; De Ridder et al. 2026):** Present our Proposition 3 ridge ($r_\perp = \alpha + m_F\beta$) and Venture Capital's wide break-even sets with total authority: the boundary between what cash flows identify and what they leave open is a *feature of the data-generating process*, and honest test inversion makes that boundary visible instead of hiding it behind fragile Wald intervals.
3. **Frame fixed duration matching ($H = \bar{D}$) as transparent discipline, not an approximation compromise (Armstrong & Kolesár 2018; Noack & Rothe 2024):** Echo Kolesár's core insight—explicit, structurally anchored tuning beats noisy data-driven rules that break finite-sample coverage.
4. **Add a 1-sentence intuition hook before key theorems and keep caveats contained (Gospodinov et al. 2017; Christensen 2017):** Ensure every major theorem/proposition is preceded by its 2–3 sentence plain-English mechanism, and keep scope limitations gathered cleanly rather than scattered.
5. **Consider a crisp 4-step "Recommended Empirical Protocol" summary (Armstrong & Kolesár 2018):** Our Conclusion's final sentence already states the four steps verbally (*pair → test dependence → duration-match → report honest inverted trade-off*); surfacing that as a compact numbered protocol at the end of Section 3 would make the paper immediately actionable for applied researchers.

---

## Note on the 28 Papers Left in `../other_papers/`

All remaining 28 PDFs were screened and intentionally left in `../other_papers/` to keep this folder focused:

- **Notable runners-up (worth knowing, but lower marginal value than the 7 moved):**
  - *Schorfheide, Song & Yaron (2018)* (`schorfheide2018.pdf`): Strong macro-finance paper contrasting cash-flow-only vs. cash-flow-plus-price estimation under measurement error, but heavily parametric Bayesian particle-MCMC LRR filtering.
  - *Chen & Santos (2018)* (`chen2018.pdf`): Landmark Le Cam / Hilbert-space theory of local overidentification (Remark 2.1 notes a partially identified model can still be refutable—a neat philosophical link to our $\widehat{U}_0$ test), but too abstract-functional-analytic as a writing model.
  - *Auerbach (2021)* (`1903.09679v3.pdf`): Uses pairwise matching on network adjacency columns (kernel nearest-neighbor differencing rather than cross-product U-statistic variance removal); arXiv preprint without inference or application.
  - *He, Sinha & Sun (2024)* (`Econometrica - 2024 - He...`): Clean 2×2 literature-positioning table in Section 1, but domain (two-sided matching without transfers) is unrelated.
  - *Chesher & Rosen (2017)* (`chesher2017.pdf`) & *Navjeevan, Pinto & Santos (2026)* (`Econometrica - 2026 - Navjeevan...`): Random-set and Abadie-kappa IV identification theory; no close methodological or rhetorical overlap.
- **Out-of-scope pure theory / unrelated applied domains (22 papers):** Auctions & mechanism design (`Atakan 2021`, `Olszewski 2026`, `du2018.pdf`, `Liu 2025`, `Buchholz 2025`), contracts & screening (`Dütting 2024`, `Watson 2024`, `Frick 2026`), GE / macro / search / spatial / behavioral discounting (`10.3982@ECTA13880.pdf`, `10.3982@ECTA14713.pdf`, `Alvarez 2023`, `Kaas 2026`, `beissner2019.pdf`, `Eden 2023`, `chambers2018.pdf`, `OptimalDiscounting.pdf`, `fb5002f2-...pdf`, `Chen 2026`, `nber_w24867.pdf`), and unrelated applied micro/networks/genetics (`Boucher 2024`, `Azevedo 2026`, `jha2019.pdf`).
