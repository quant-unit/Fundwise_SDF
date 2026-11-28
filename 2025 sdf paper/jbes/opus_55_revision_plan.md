# Opus 5.5 Referee Review — Substantive Revision Plan & Tracker

*Created:* 2026-11-28  
*Target journal:* *Journal of Business & Economic Statistics* (JBES; financial econometrics track)  
*Baseline commit:* `210a478` (branch `revision-2026`)  
*Companion plans:* `2025 sdf paper/jbes/jbes_referee_revision_plan.md`, `2025 sdf paper/jbes/jbes_revision_plan.md`  
*Philosophy:* **No cosmetic patches.** Use Opus 5.5's critique to execute six genuine methodological, empirical, and expositional upgrades that make the paper structurally airtight for JBES.

---

## 0. Audit Summary & Strategic Positioning

### Independent Audit Verdict on Opus 5.5's Report
Every mathematical, simulation, and empirical claim in Opus 5.5's report was audited directly against `sdf_paper.tex`, `sdf_paper_online_appendices.tex`, `mc_designs.yaml`, `summary.csv`, `horizon_invariance_mc.csv`, and live R diagnostics on the Preqin panel and Monte Carlo generator.

- **Verified 100% correct (must address substantively):**
  - All 10 items in *Errors and inconsistencies* (including the critical blind-review leak on Supplement line 148 and internal labels `Step 4`/`Step 5`/`pipeline r5`/`repaired estimator`).
  - **Major 1 (Shared shocks vs. T7):** Preqin data directly reject $c_v = 0$ in VC ($\widehat{U}_0(\hat\beta_{U,0}) = +0.0850$ EW, $t_{\mathrm{HAC}} = 3.92$, $19/23 > 0$; $+0.1185$ FW, $t_{\mathrm{HAC}} = 3.96$, $19/23 > 0$; $PV_v$ lag-1 ACF $= 0.712/0.685$). Buyout's mean $U_{v,0}$ is small ($+0.0215/+0.0219$, $t_{\mathrm{HAC}} = 0.82/0.60$), yet $PV_v$ ACF(1) $= 0.480/0.687$ (1999–2003 boom).
  - **Major 2 ($\alpha = 0$ & ridge):** Buyout joint $U_{v,0}$ gives $\hat\alpha = 0.605\%$/mo ($t = 4.17$ EW) / $0.568\%$ ($t = 2.96$ FW); the well-identified combination is $\hat\alpha + \hat\beta \bar{F} = 0.892\%$/mo (SE $0.104\%$, implied $\beta_{\mathrm{eq}} = 1.125$) EW and $0.916\%$/mo (SE $0.113\%$, implied $\beta_{\mathrm{eq}} = 1.155$) FW. Line 685 compares $\alpha = 0$ Buyout betas to joint-$(\alpha,\beta)$ literature estimates (DLP12, ACGP18).
  - **Major 3 (VC 5-year hump & horizon calibration):** Live Fix-$A$ decomposition of VC EW $U_{v,H}$ shows 70% of the $+0.499$ hump (`1.493 -> 1.992`) is pure $A_{v,5}^2$-reweighting (`1.493 -> 1.844`) as 1993–1997 Hessian weight jumps from `60.6%` to `83.8%` (1994 alone reaches `53.8%`); the remaining 30% (`+0.148`) comes from negative $U_{1994,0} = -0.393$ flipping the Scale-Jacobian sign. Same mechanism drives Buyout's 30-yr rise (`1.147 -> 1.309`).
  - **Major 4 (Inference cracks):** Under T7 + A3, $\operatorname{Cov}(s_v(\theta_0), s_w(\theta_0)) = 0$ even unconditionally. Buyout's 10/12.5-yr SE collapse (`0.072`/`0.070`, triggering $p_1 = 0.016$ in BO FW) is caused by sample score ACF(1) $= -0.49/-0.54$ slashing Bartlett HAC to $0.45\times$ the i.i.d. SE (`0.154`). Size outside the two cores reaches `9.0–16.4%` (`w_V25_n15` = `9.4%`). The BO FW block-bootstrap anomaly (`SD = 0.590`, `4.6%` hitting `3.994`) is caused by vintage 1987 ($n = 4$) hitting $U_{1987,0}(3.99) = -7.113$ at the Oct-1987 $\underline{G} = 0.08$ floor.
  - **Major 6 (Missing linear path-IV competitor):** Condition (X) implies $\mathbb{E}[h(\mathcal{F}^{\mathrm{pub}}) PV_v(\theta_0)] = 0$, which is immune to both $h_v \sigma_\nu^2$ and $c_v, c_{v,w}$ and works for $n_v = 1$.
  - **Major 7 (Functional-form dependence of (X)):** On 1985–2021 monthly $q^5$ returns over 7-yr windows, $\prod(1+r_f)^{1-\beta}(1+R_m)^\beta / \prod(1+r_f+\beta F_u)$ averages `1.020` ($\beta=1.2$), `1.065` ($\beta=1.5$), and `1.187` ($\beta=2.0$, SD `0.062`).
  - **Major 8 (Exposition & overclaiming):** Theorem 1 (8 parts) and Proposition 2 (~45 lines) are dense with nested caveats; claims like "eliminates" and "restores exact identification" overstate finite-sample scope.

- **Where Opus 5.5 is wrong, overstated, or misses a nuance (do NOT adopt blindly):**
  1. **Major 5 (Proposition 2(iv) finite-$V$ collapse):** Opus 5.5's claim that the 77.6–100% boundary collapse of $\widetilde{U}_{0,m}^{\mathrm{cross}}$ in Table AS6 Panel C comes from a flat multi-root mean moment is **false**. On `optH_cross_R1_BO` draw 1 at $\beta = 3.99$, $(V^{-1}\sum PV_v)^2 = +0.543$, while `U.cross` plunges to `-34.3` ($m=0$), `-208.2` ($m=5$), and `-213.5` ($m=7$) vs. `U.eq = +784.7`. The true distinction from $U_{v,H}$ is **within-vintage sign alignment** (shared factor path keeps $\boldsymbol{\mu}_v(\beta) \propto \mathbf{1}$ in the unique positive eigenspace) vs. **cross-vintage sign opposition** (different factor paths across vintages project $\boldsymbol{\mu}(\beta)$ directly onto $M_m$'s negative eigenspace, amplified as $m$ removes same-era positive squares).
  2. **Major 1 ("T7 is untestable" & 57% VC bias figure):** T7 *is* directly testable via $\widehat{U}_0(\hat\theta)$ ($t_{\mathrm{HAC}} = 3.92/3.96$ in VC). Also, $\sigma_W = 0.50$ in `u_vc_shared` was calibrated to *total* VC cross-vintage PV SD (`0.44`/`0.54`), overstating pure $c_v$: actual $\sqrt{\widehat{U}_0(\hat\beta_{U,0})} = 0.292$ EW / $0.344$ FW ($\approx 2c = 0.306$, where $U_{v,0}$ bias is `+0.123–0.143`, ~30% of `0.435`, not 57%).
  3. **Major 4 (Role of HAC):** 1D fixed-$b$ Bartlett HAC *is* strictly required and exact for the AR test under Condition (P) alone (where $PV_v$ has `ACF(1) = 0.48–0.71`), for Path-IV/CUE under $c_{v,w} \neq 0$, and under GP follow-on persistence across vintages (where $c_v = 0$ within vintage can coexist with $\operatorname{Cov}(s_v, s_w) \neq 0$ across vintages).
  4. **Major 7 (No-arbitrage convexity adjustment):** Continuous-time no-arbitrage pricing of $S_T^\beta$ subtracts $-\frac{1}{2}\beta(\beta-1)\bar\sigma^2 T$ from fair payoffs, leaving only realized-variance fluctuations (`SD ~6%`); the full `18.7%` mean gap arises under unadjusted power claims or buy-and-hold levered equity.

### Hard Constraints (JBES Submission Standards)
- Main manuscript (`jbes_main_blind.pdf`): target **$\le 40$ double-spaced pages** (ideally 36–39 pp. via tighter prose and split theorems).
- Abstract: **$\le 200$ words**, zero overclaiming.
- Blind review: **zero** mentions of `original submission`, `repaired`, `Step 4`, `Step 5`, `pipeline r5`, or revision history anywhere in main text, supplement, captions, or figure/table headers.
- Reproducibility: every number in text and tables generated from tracked R scripts and logged commits; replication archive (`build_jbes_replication.sh`) kept in sync.

---

## 1. Master Workstream Tracker

| ID | Workstream | Addresses | Primary Targets | Status |
| :---: | :--- | :--- | :--- | :---: |
| **WS0** | Blind-review leak purge & mechanical errors/nits | Errors 1–10 | `sdf_paper.tex`, `sdf_paper_online_appendices.tex`, `mc_paper.R`, `main_exhibits_u.R` | `[x]` |
| **WS1** | Unified JIVE vs. Optimal-Proxy Path-IV / CUE / AR horse race | Major 6, 8 | `helper/jive_pathiv_extensions.R`, `simulation/mc_extensions.R`, `results/empirical_extensions.R`, `sdf_paper.tex` | `[x]` |
| **WS2** | Scale-normalized $\breve{U}_{v,H}$, direct $c_v = 0$ test, empirical $H_0^\ast$, bias bounds & vintage heterogeneity | Major 1, 3 | `helper/jive_pathiv_extensions.R`, `results/main_exhibits_u.R`, `results/make_upgraded_exhibits.R`, `sdf_paper.tex` | `[x]` |
| **WS3** | Two-tier inference overhaul (conditional CLT + null score / HC3 vs. AR/HAC) & BO FW 1987 audit | Major 4 | `helper/jive_pathiv_extensions.R`, `simulation/mc_extensions.R`, `results/step5_diagnostics.R`, `sdf_paper.tex`, Appendix D | `[x]` |
| **WS4** | Joint $(\alpha,\beta)$ ridge $\alpha + \beta\bar{F}$, 2D AR test of $\alpha = 0$, heterogeneity target & benchmark table | Major 2 | `results/main_exhibits_u.R`, `results/plot_ar2d_figure.R`, `results/table_published_estimates.R`, `sdf_paper.tex` | `[x]` |
| **WS5** | Functional-form robustness: power-law / log-linear deflator & buy-and-hold leverage | Major 7 | `helper/jive_pathiv_extensions.R`, `simulation/mc_extensions.R`, `results/empirical_extensions.R`, `sdf_paper.tex`, Appendix B/D/F | `[x]` |
| **WS6** | Theory restructuring (Theorems 1–2, Prop. 2, repaired cross-cohort sign opposition), positioning & readability | Major 5, 8 | `sdf_paper.tex`, `sdf_paper_online_appendices.tex`, `sdf_paper_appendix_sdf.tex`, `jbes_cover_letter.tex` | `[x]` |
| **WS7** | End-to-end table/figure rebuild, LaTeX compile, blind-review `pypdf` audit, 40-pp. budget & archive sync | All | `jbes_main_blind.pdf`, `jbes_supplement_blind.pdf`, `jbes_cover_letter.pdf`, `jbes_replication.zip` | `[x]` |

---

## 2. Detailed Workstream Plans & Checklists

### WS0 — Critical Blind-Review Leak Purge & Mechanical Fixes
*Addresses: Errors 1–10. Execute first (or verify zero regressions in WS7) so no draft accidentally leaks submission history.*

- [ ] **E1 (Critical blind-review leak):** Remove all prior-submission and internal pipeline artifacts:
  - `2025 sdf paper/tex/sdf_paper_online_appendices.tex`: line 148 `(repaired Lemma~1(3) of the original submission)`; lines 18, 888 `repaired estimator`; lines 18, 885, 888 `pipeline r5`; lines 17, 619, 867, 869, 893 `Step 4` / `Step 5`.
  - `r_project/simulation/mc_paper.R` & `r_project/results/mc_step4/paper/table_AS6_optimal_H_regimes.tex`: remove `Step~4` from caption (line 8) and notes (line 72).
  - Run repo-wide regex audit on compiled `.tex` and `.pdf` text (`pdftotext`) for `Step 4|Step 5|pipeline r|repaired|original submission|referee|R1|R2`.
- [ ] **E2 (Shock-scale labels):** Standardize shock-scale naming across `mc_designs.yaml`, `sdf_paper.tex` (lines 574, 587), `table_AS3_alpha_beta.tex`, `table_AS6_optimal_H_regimes.tex`, and Supplement:
  - Define explicitly how $c = 0.153$ was calibrated (matching Buyout empirical $\sqrt{\widehat{U}_0(\hat\beta_{U,0})} \approx 0.15$), call $\sigma_W = 0.306$ **$2c$ (VC-level $\sqrt{\widehat{U}_0}$)** consistently (never "Buyout-scale"), and call $\sigma_W = 0.50$ **high / VC-total-dispersion stress test**.
- [ ] **E3 (Target shift vs. bias at line 589):** Report the displayed Table AS3 biases (`-0.074` / `-0.191`) in `sdf_paper.tex` (or display both bias and target shift explicitly) so every text number matches its referenced table cell.
- [ ] **E4 (Line 681):** Fix `"as \hat\beta climbs above 2.0"` — EW $U_{v,15}$ is `1.810` (FW is `2.065`; both exceed `2.0` at $H = 30$: `2.169`/`2.327`).
- [ ] **E5 (Line 682):** Specify that `"-0.49% to -0.81%/mo"` refers specifically to $U_{v,H}$ (FW $U_{v,2.5}$ is `-0.489%`, EW $U_{v,30}$ is `-0.809%`; L2 reaches `-1.151%`).
- [ ] **E6 (Spell out VYP):** Define `vintage-year portfolio (VYP)` on first use in `sdf_paper.tex` (currently undefined at line 243).
- [ ] **E7 (Missing VC L2−$U$ SEs in Table 2 Panel B):** Print the matched-vintage jackknife SEs already computed in `r_project/results/figures_bovc_us_g1/iv_comparison_rows.csv` (`0.331` EW, `0.426` FW) in `main_exhibits_u.R` -> `table_E1_beta_jbes.tex` and `table_iv_comparison.tex`.
- [ ] **E8 (Supplement line 833 fixed-$b$ SE/SD ratio):** Explain that $\mathrm{SE}/\mathrm{SD} \in [0.64, 0.72]$ with nominal size is the expected consequence of $\mathbb{E}[\sqrt{\Xi_1(b)}] < 1$ under fixed-$b$ Bartlett inference (not a contradiction).
- [ ] **E9 (Lemma C.1(a) global-$\alpha$ identification note):** State explicitly in `sdf_paper.tex` (§2.2 / Theorem 2) and Supplement Lemma C.1(a) that when only one fund has a cash flow at $t_v^0$, $\mathbb{E}[U_{v,0}(\alpha,\beta)] \to 0$ as $\alpha \to +\infty$ even under T7, so global identification of $\alpha$ at $H = 0$ relies on the compact box $\Theta$ (or $H > 0$ coercivity).
- [ ] **E10 (Nits):**
  - Line 587: replace `"halves \hat\alpha RMSE"` with `"cuts \hat\alpha RMSE by a factor of 2.4"` (`0.00474 -> 0.00198`).
  - Line 545: report exact replication counts across all designs (13 designs at 1,000 reps, 39 at 500, 20 at 250 — or updated counts after WS1–WS5).
  - Unify notation throughout main text & supplement: $\omega_{v,i}$ (never $w_{v,i}$) and $T^{\max}$ (never $T_{\max}$).

---

### WS1 — Unify Estimation Around Within-Cohort JIVE vs. Optimal-Proxy Path-IV / CUE / AR
*Addresses: Major Comment 6 (missing natural competitor) & Major Comment 8 (classical lineage & econometric contribution).*

**Core econometric insight:**
Under Condition (X), $\mathbb{E}[PV_v(\theta_0) \mid \mathcal{G}_v] = 0$, Chamberlain's (1987) optimal instrument is $J_v(\theta_0) = \mathbb{E}[\nabla_\theta PV_v(\theta_0) \mid \mathcal{G}_v]$.
- **L2 VYP** uses own-cohort $\nabla_\theta PV_v(\theta)$ (biased by both $h_v \sigma_\nu^2$ and $c_v$).
- **$U_{v,0}$** is **within-cohort nonlinear JIVE** (Angrist–Imbens–Krueger 1999; Honoré–Powell 1994; Kline–Saggio–Sølvsten 2020): peer funds' derivatives $\nabla_\theta PV_i(\theta)$ instrument fund $j$'s error $PV_j(\theta)$, exploiting exact cohort cash-flow timing to kill $h_v \sigma_\nu^2$ while retaining $c_v$.
- **Optimal-Proxy Path-IV ($z_v^{\mathrm{J}} \in \mathcal{F}^{\mathrm{pub}}$):** Construct a purely $\mathcal{F}^{\mathrm{pub}}$-measurable Chamberlain proxy from a deterministic J-curve (or leave-cohort-out average deal schedule):
  $$z_v^{\mathrm{J}}(\theta_{\mathrm{ref}}) := -\mathbb{E}_{(a,b)\sim\text{J-curve}}\!\left[D_{t_v^0, a}(\theta_{\mathrm{ref}})\, S_{a,b}(\theta_{\mathrm{ref}}) \,\middle|\, \mathcal{F}^{\mathrm{pub}}\right].$$
  Because $z_v^{\mathrm{J}}$ uses no realized fund cash flows, $\mathbb{E}[z_v^{\mathrm{J}} PV_v(\theta_0)] = 0$ is **exact for any $n_v \ge 1$ under arbitrary $c_v > 0$ and $c_{v,w} \neq 0$** (zero horizon tuning!), breaks the growth-optimal root of $z_v = 1$, and yields overidentified GMM/CUE + fixed-$b$ AR/Kleibergen $K$-tests with $Z_v = (1, z_v^{\mathrm{J}})$ (and $Z_v = (z_v^{\mathrm{J},\alpha}, z_v^{\mathrm{J},\beta})$ for joint $(\alpha,\beta)$).

**Implementation checklist:**
- [ ] **Design & implement `PathIV` and `PathCUE` / `PathAR` estimators** in `r_project/helper/` and `r_project/simulation/mc_driver.R`:
  - Test sensitivity to J-curve specification (stylized uniform deals $I=5, h\in[0.25,11.5]$ vs. simple 5-yr call / 4–10 yr exit vs. leave-one-block-out empirical age profile $\bar\phi_\ell^{(-v)}$) and to adding a realized-variance instrument $z_v^{\mathrm{var}}$ (testing overidentification & functional-form misspecification).
  - Implement continuously-updated GMM (CUE) point estimate, centered fixed-$b$ overidentified AR confidence set ($q = 2$), and Kleibergen (2005) $K$-statistic (or fixed-$b$ score/LM set) for both single-factor $\beta$ and joint $(\alpha, \beta)$.
- [ ] **Run Monte Carlo horse race** (updating `mc_designs.yaml` + `summary.csv`):
  - Compare `L2.vyp`, `U.eq` ($H=0$), `U.norm` ($\breve{U}_{v,H^\ast}$, WS2), `PathIV` (1-moment $z_v^{\mathrm{J}}$), and `PathCUE/AR` ($Z=(1, z_v^{\mathrm{J}})$) across:
    1. `core_BO` & `core_VC` ($c_v = 0$, fixed timing) + **new heterogeneous-timing design** (vintages have varying deal durations/investment paces, showcasing where JIVE $U_{v,0}$'s exact timing beats fixed J-curve `PathIV` in efficiency!).
    2. Shared shocks (`m4_shared`, `m4_shared2`, `m4p_shared2`, `u_vc_shared`, and calendar shocks `R3b`) — showing `PathIV/CUE` has zero $c_v$ bias vs. $U_{v,0}$ and $\breve{U}_{v,H^\ast}$'s bias–variance trade-off!
    3. Path-correlated shocks (`Design A'`, where (X) fails and only (P) holds) — showing *both* $U_{v,H}$ and `PathIV` fail, leaving only inception-measurable AR ($z_v = 1$) valid!
- [ ] **Run empirical Preqin suite** (`r_project/results/empirical_iv.R` / new script):
  - Report `PathIV` ($z_v^{\mathrm{J}}$), `PathCUE` ($Z=(1, z_v^{\mathrm{J}})$), overidentification test ($J$-stat / AR non-emptiness), and 95% AR sets for BO/VC (EW & FW) alongside L2, $U_{v,0}$, $\breve{U}_{v,H^\ast}$, and $z_v = 1$ AR.
  - Verify and document the clean VC bias-stripping progression already previewed in prototype: L2 (`1.93/2.29`) $\to$ $U_{v,0}$ (`1.49/1.74`) $\to$ $\breve{U}_{v,12.5}$ (`1.33/1.53`) $\to$ `PathIV` (`1.13/1.29`) / `PathCUE` (`0.88/0.96`).
- [ ] **Write theoretical subsection** in `sdf_paper.tex` formalizing the Chamberlain / JIVE connection and the complete identification hierarchy (Condition (P) $\subset$ Condition (X) + $c_v \neq 0$ $\subset$ Condition (X) + $c_v = 0$) in a crisp summary table.

---

### WS2 — Scale-Normalized Horizon Compounding $\breve{U}_{v,H}$, Direct $c_v = 0$ Test, Empirical $H_0^\ast$ & Vintage Heterogeneity
*Addresses: Major Comment 1 (calibration vs. T7 contradiction) & Major Comment 3 (calibrated horizon & VC 5-yr hump).*

**Core methodological upgrades:**
1. **Scale-normalized horizon compounding:**
   $$\breve{U}_{v,H}(\theta) := \left(\frac{A_{v,H}(\theta)}{A_{v,H}(\theta_{\mathrm{ref}})}\right)^2 U_{v,0}(\theta), \qquad \theta_{\mathrm{ref}} = (0, 1) \text{ (or } \hat\theta_{U,0}\text{)}.$$
   Preserves T7 exact identification, Lemma C.1(b) $\alpha$-coercivity, and Proposition 2(i)'s exact duration-matching score root $H_0^\ast$, while keeping vintage weights $\approx 1$ near $\theta_0$—killing the $A_{v,H}^8$ kurtosis blow-up (Appendix D.3) and slashing the VC 5-year dot-com hump by 66% (`1.992 -> 1.661` EW; `2.290 -> 1.973` FW) and Buyout 30-year drift (`1.309 -> 1.111`).
2. **Direct test of T7 ($c_v = 0$) and shared-shock bias bounds:**
   - Because $\mathbb{E}[U_{v,0}(\theta_0)] = \bar{c}$ (and minimizing over $\theta$ makes $\widehat{U}_0(\hat\theta)$ slightly conservative), test $H_0: \bar{c} = 0$ directly via $\widehat{U}_0(\hat\theta)$ (and report `PV_v` lag-1 ACF and within-vintage ICC).
   - Compute a **first-order calibrated shared-shock bias adjustment / bound** directly from $\hat{c} = \max(0, \widehat{U}_0(\hat\theta))$ and empirical effective duration $\widehat{S}_v^{\mathrm{eff}}$: $\widehat{\Delta\beta}_{\mathrm{shared}} \approx -\hat{\mathcal{H}}_0^{-1} \cdot \big(-2 \hat{c}\,\widehat{\bar{S}}^{\mathrm{eff}}\big)$.
3. **Empirical / plug-in duration matching $\widehat{H}_0^\ast$:**
   - Evaluate Proposition 2(i)'s exact score equation (using additive $S_{v,t} = \sum F_u/G_u$ for $\beta$ and $\sum G_u^{-1}$ for $\alpha$) directly on the empirical cash-flow covariance structure (under static-$W_v$ and calendar-$e_u$ covariance assumptions) to produce data-grounded $\widehat{H}_0^\ast$ for Buyout and VC separately (both $\alpha$ and $\beta$), rather than transferring an $\alpha$-only constant-return root.

**Implementation checklist:**
- [ ] **Implement $\breve{U}_{v,H}$ (`U.norm.eq`, `U.norm.fw`)** in `r_project/simulation/mc_driver.R`:
  - Evaluate in MC across `core_BO`, `core_VC`, `m4_shared`, `m4_shared2`, `m4p_shared2`, `u_vc_shared`, `optH_*`, and the $V = 25\text{--}1{,}600$ studentization ablation (`mc_v400_diagnostic.R`)!
  - Check specifically whether $\breve{U}_{v,15}$ eliminates the $A_{v,15}^8$ kurtosis / $N_{\mathrm{eff}}$ collapse in Table AS7 (`Channel 2`) and improves RMSE + finite-$V$ size over raw $U_{v,15}$ across Regimes 1–3b!
  - Check also the **sample-truncation ($T^{\max}$) asymmetry** for post-1992 vintages: verify whether comparing a common uncapped window (or truncating $H$ symmetrically / tracking vintage-specific $\mathcal{T}_{v,H}$) alters $\breve{U}_{v,H}$.
- [ ] **Implement direct $c_v = 0$ test & bias bound** in `r_project/results/horizon_invariance_test.R` and `r_project/simulation/mc_horizon_invariance.R`:
  - Compute MC size and power of the direct one-sided test of $\widehat{U}_0(\hat\theta) > 0$ (both i.i.d. and fixed-$b$ HAC) across `core_BO`, `core_VC`, `s_core_BO/VC`, `m4_shared`, `m4_shared2`, `m4p_shared2`, and `u_vc_shared` (expecting dramatically higher power than the 8.4%–33.2% horizon-invariance test!).
  - Report calibrated bias bounds for Buyout and VC in Table 2 Panel B alongside the L2−$U_{v,0}$ gap (making plain that $U_{v,0}$ removes the $O(h_v)$ idiosyncratic term only, and quantifying the remaining $c_v$ term transparently).
- [ ] **Build vintage-level heterogeneity & Fix-$A$ ($U_{v,H}$) diagnostic exhibit** in `r_project/results/step5_diagnostics.R`:
  - Compute vintage-level $\hat\beta_v$, $PV_v(\hat\beta_{U,0})$, $U_{v,0}(\hat\beta_{U,0})$, implied Hessian weights $w_v(H) \propto A_{v,H}^2 J_v^2$ at $H \in \{0, 5, 12.5, 15, 30\}$, and `Fix-A U_{v,H}` vs. `Full U_{v,H}` vs. `Scale-normalized \breve{U}_{v,H}` for both Buyout and VC (EW & FW).
  - Add a clean main-text or prominent Supplement exhibit diagnosing the VC 5-year hump (1993–97 weight jump `60.6% -> 83.8%` + negative $U_{1994,0}$) and Buyout's 30-year drift (early $n_v = 2\text{--}3$ negative $U_v$).
- [ ] **Compute empirical plug-in $\widehat{H}_0^\ast$** (both static-$W_v$ and calendar-$e_u$) for single-factor $\beta$ and joint $(\alpha, \beta)$ directly on Preqin Buyout and VC cash-flow timing + historical $q^5$ paths, and compare against the constant-return lookup table.
- [ ] **Update Table 2 (`table_E1_beta_jbes.tex`) labeling & prose:** Remove misleading "under T7" stars on VC where the direct test rejects T7 ($p < 0.01$); reframe raw $U_{v,H}$ profiles as specification diagnostics and report $\breve{U}_{v,H^\ast}$ + `PathIV/CUE` + calibrated $c_v$ bounds transparently.

---

### WS3 — Two-Tier Inference Overhaul & Buyout FW Bootstrap Resolution
*Addresses: Major Comment 4 (zero autocovariance under T7, size outside cores, BO FW bootstrap disagreement, 10/12.5-yr SE collapse).*

**Core architectural shift:** Match the inference theory to the actual DGP instead of forcing a single mismatched lag-7 Bartlett Wald test everywhere.
- **Tier 1 (Under T7 + A3 — independent vintages conditional on $\mathcal{F}^{\mathrm{pub}}$):**
  - Prove explicitly that $\mathbb{E}[s_v(\theta_0) \mid \mathcal{F}^{\mathrm{pub}}, \mathcal{W}] = 0$ and cross-vintage conditional independence imply $\operatorname{Cov}(s_v(\theta_0), s_w(\theta_0)) = 0$ **both conditionally and unconditionally** ($\Lambda_H$ is strictly diagonal!).
  - Replace/complement the unconditional mixing CLT for $U_{v,H}$ under T7 with a clean **conditional-on-path CLT** (independent non-identical vintages; no mixing assumption, matches the fixed-path Monte Carlo directly!).
  - Replace plug-in Bartlett Wald as the primary T7 test with **null-evaluated score inversion** (which eliminates plug-in leverage shrinkage $\mathrm{Corr}(\hat\beta-\beta_0, \widehat{\mathrm{SE}})$!) and/or **wild score / Rademacher bootstrap** (or HC2/HC3 + $t_{V-1}$ / leave-one-vintage-out jackknife).
- **Tier 2 (Under cross-vintage dependence — Condition (P) AR, Path-IV/CUE with $c_{v,w} \neq 0$, T8 sensitivity, or GP follow-on persistence):**
  - Keep **1D fixed-$b$ Bartlett HAC** (`Corollary 1`) right where cross-vintage dependence is genuinely present ($PV_v$ ACF(1) $= 0.48\text{--}0.71$!).
  - Note explicitly the GP-persistence extension (same GP across vintages $\implies$ $c_v = 0$ within vintage can coexist with $\operatorname{Cov}(s_v, s_w) \neq 0$ across vintages), and report vintage score ACF(1) as a cheap diagnostic (Buyout $0.01\text{--}0.04$ at $H=0$, VC $0.28\text{--}0.40$).

**Implementation checklist:**
- [ ] **Evaluate Tier-1 inference across ALL non-shared-shock MC designs** (`core_BO`, `core_VC`, `m1_thin`, `m1_wide`, `m2_early`, `m2_late`, `m3_sigma`, `m5_*`, `m7_beta2`, `w_V25_n15`, `h_V25_n5/n20`, `v_V25/100/400`, `s_core_BO/VC`):
  - Compare rejection rates at 5% across:
    1. Current Bartlett fixed-$b$ Wald ($S = 7$).
    2. Lag-0 EHW / HC2 / HC3 sandwich ($t_{V-1}$).
    3. Leave-one-vintage-out jackknife ($t_{V-1}$).
    4. **Null-evaluated score test (lag-0 with $t_{V-1}$ or wild score bootstrap)** — inverted to form a **score confidence set**!
    5. Wild / multiplier score bootstrap (e.g., Mammen or Rademacher weights on vintage scores $s_v(\beta_0)$ — handles heavy skewness and unequal $n_v$ heteroskedasticity directly!).
  - Pick the inference method that achieves **genuinely calibrated size ($\approx 4\text{--}7\%$) across ALL non-shared-shock designs** (including `w_V25_n15`, `m2_early/late`, `m3_sigma`, and FW `s_core`), not just the two exact cores!
- [ ] **Evaluate Tier-2 inference under shared/persistent shocks** (`m4_shared`, `m4_shared2`, `m4p_shared/2`, `R3a`, `R3b`, `u_vc_shared`):
  - Compare `PathIV/CUE` fixed-$b$ AR sets, $z_v = 1$ fixed-$b$ AR sets, and $\breve{U}_{v,H^\ast}$ fixed-$b$ score sets.
  - Lead empirical inference reporting with **identification-robust confidence sets** (score set for $U_{v,0}$ under T7; Path-IV/CUE AR set under (X) with $c_v \neq 0$; inception AR set under (P) alone).
- [ ] **Document & resolve the Buyout 10/12.5-yr SE dip and $p_1 = 0.016$:**
  - Show side-by-side `SE_iid` vs. `SE_HAC` and score `ACF(1)` across horizons for Buyout (`ACF1 = -0.49/-0.54` at 10–12.5 yr slashes Bartlett SE from `0.154` to `0.070`, creating the spurious $p_1 = 0.016$ rejection under BO FW while `SE_iid` rises monotonically!).
- [ ] **Document & resolve the BO FW 4-yr block bootstrap disagreement (`SD = 0.590`, `[1.036, 3.994]`):**
  - Remove `"not examined further"` from `step5_diagnostics.R` / `table_block_bootstrap.tex`.
  - Show explicitly that vintage 1987 ($n = 4$) hits $U_{1987,0}(3.99) = -7.113$ at the Oct-1987 gross-return floor $\underline{G} = 0.08$, so bootstrap draws oversampling 1985–88 create a spurious negative minimum on the upper boundary `3.994`.
  - Report: (i) share of draws hitting `3.994` (`4.6%`), (ii) interior-branch bootstrap SD & CI vs. all-draws, and (iii) verification that under the **log-linear / power-law deflator (WS5)** (no $\underline{G} = 0.08$ singularity!), the BO FW block bootstrap is clean and unimodal!

---

### WS4 — Defend or Free $\alpha$: Identified Ridge $\alpha + \beta\bar{F}$, 2D AR Test of $\alpha = 0$, Heterogeneity & Benchmarks
*Addresses: Major Comment 2 (fixing $\alpha = 0$, Buyout $t = 4.17$, ridge re-interpretation, like-for-like benchmarks, heterogeneity pseudo-true target).*

**Implementation checklist:**
- [ ] **Compute and report the well-identified total-return / discount-rate combination** $\hat\alpha + \hat\beta\bar{F}$ (and implied $\alpha = 0$ equivalent beta $\hat\beta_{\mathrm{eq}} = \hat\beta + \hat\alpha/\bar{F}$) with standard errors across horizons in `step5_diagnostics.R` and Table 3 (`table_E2_alpha_beta_jbes.tex`):
  - Already verified at $H = 0$ for Buyout $U_{v,0}$: `0.892%/mo` (SE `0.104%`, $\hat\beta_{\mathrm{eq}} = 1.125$, SE `0.131`) EW; `0.916%/mo` (SE `0.113%`, $\hat\beta_{\mathrm{eq}} = 1.155$, SE `0.143`) FW.
  - Compute the same for VC at $H = 5, 12.5, 15$ yr (and VC without 1993–97 at $H = 0$) and for $\breve{U}_{v,H}$.
- [ ] **Run a formal identification-robust 2D AR / profile-AR test of $H_0: \alpha = 0$** (both via Path-IV $Z = (1, z_v^{\mathrm{J}})$ and via $U_{v,0}$ 2D null-evaluated score set):
  - Compute exact fixed-$b$ $q = 2$ critical values for $W_2(1)^\top \Xi_2(b)^{-1} W_2(1)$ (already implemented in `helper/fixedb.R` or via 100k draws) and plot the **2D 95% AR confidence region in $(\alpha, \beta)$-space** for Buyout and VC (replacing or augmenting the uncalibrated contour plot `figure_S5_alpha_beta_contours.pdf`!).
  - Test $H_0: \alpha = 0$ cleanly by checking whether the horizontal line $\alpha = 0$ intersects the 2D 95% AR set (our prototype gave $\min_\beta W_{\mathrm{PathIV}}(0, \beta) = 2.59$ BO EW and `2.17` BO FW, well inside the 95% AR set—reconciling why the fragile Wald $t = 4.17$ does not survive identification-robust inference!).
  - Also test in MC what the finite-$V$ size of the 2D AR test of $\alpha = 0$ is under `core_BO`, `core_VC`, `m4_shared`, `m4_shared2`, and `u_vc_shared`.
- [ ] **Derive the heterogeneity pseudo-true target** in `sdf_paper.tex` (§2.2 / §3) and Supplement Appendix C:
  - Show that under vintage-varying $\theta_v = (\alpha_v, \beta_v)$ (or misspecified $\alpha = 0$ when $\alpha_0 \neq 0$), to first order $U_{v,H}$ targets $\theta_H^\dagger \approx \big(\sum_v q_v A_{v,H}^2 J_v J_v^\top\big)^{-1} \sum_v q_v A_{v,H}^2 J_v J_v^\top \theta_v$, and L2 and $U_{v,H}$ target different pseudo-true values so $\mathrm{L2} - U$ is no longer purely "finite-pool bias".
- [ ] **Make the published-estimates comparison (`sdf_paper.tex` line 685 & `table_published_estimates.tex`) strictly like-for-like:**
  - Add an explicit column or annotation showing **implied total excess discount rate $\alpha + \beta\bar{F}$** (and clearly flagging which published betas are estimated with $\alpha = 0$ vs. free $\alpha$, e.g., DLP12 BO $\beta = 1.31$ with $\alpha = -0.41\%$/mo; ACGP18 BO $\beta = 1.22\text{--}1.32$ with $\alpha \approx +4\%$/yr).
  - Frame single-factor $\alpha = 0$ estimates consistently throughout the abstract, intro, and §5 as **total excess-return benchmark loadings** ($\approx \beta + \alpha/\bar{F}$), not pure CAPM risk exposures independent of abnormal performance.

---

### WS5 — Functional-Form Robustness: Power-Law / Log-Linear Deflator & Buy-and-Hold Leverage
*Addresses: Major Comment 7 (Condition (X) is a functional-form assumption; ~18% gap under power-law payoffs).*

**Implementation checklist:**
- [ ] **Add a sharp theoretical discussion** in `sdf_paper.tex` (§2.1–2.2) and Supplement Appendix B:
  - State clearly that Condition (X) requires payoffs to compound with the monthly-rebalanced arithmetic benchmark $\prod(1 + r_{f,u} + \alpha + \beta^\top F_u)$.
  - Show the exact second-order log-expansion gap $-\frac{\beta(\beta-1)}{2}\sum F_u^2$ relative to a log-linear / power-law payoff $\prod(1+r_{f,u})^{1-\beta}(1+R_{m,u})^\beta$, distinguishing (a) unadjusted power-law / buy-and-hold levered deals (~18.7% average gap at $\beta = 2$ over 7 yr) from (b) no-arbitrage Itô-adjusted power claims (where the average drift cancels and only stochastic realized-variance fluctuations $\sum F_u^2 - \bar\sigma^2 T$ remain, ~6% SD).
  - Highlight the structural trade-off between the **arithmetic DLP12 deflator** (exact traded-portfolio optional-stopping SDF bridge in Appendix B without lognormality, but requires bounded factor support & gross-return floor $\underline{G} > 0$) and the **log-linear / power-law deflator** $G_u^{\mathrm{log}}(\theta) = (1+r_{f,u})\exp(\alpha + \beta \log\frac{1+R_{m,u}}{1+r_{f,u}})$ (strictly positive on all of $\mathbb{R}^p$, no A1 bounded-support restriction, no Oct-1987 $\underline{G} = 0.08$ singularity!).
- [ ] **Add two compact Monte Carlo misspecification designs** (`mc_generate.R` + `mc_designs.yaml`):
  - `mis_power_b15` & `mis_power_b20`: true deals follow power-law payoffs (both with and without Itô convexity adjustment, or buy-and-hold levered equity $\max(0, \beta R_{a,b}^m - (\beta-1) R_{a,b}^f)$), estimated using (i) arithmetic DLP12 $U_{v,0}$ / L2 / PathIV and (ii) log-linear $U_{v,0}^{\mathrm{log}}$.
  - Quantify the exact misspecification bias (comparing $V = 25$ vs. $V = 100$) and show how the log-linear deflator recovers truth when payoffs are power-law.
- [ ] **Add empirical log-linear deflator robustness table/subsection** (new R script, Supplement Appendix F or new Appendix G + concise summary in §5):
  - Estimate $U_{v,H}^{\mathrm{log}}$, L2$^{\mathrm{log}}$, `PathIV`$^{\mathrm{log}}$, and 4-yr block bootstrap for BO and VC (EW & FW), single-factor and joint $(\alpha, \beta)$.
  - Verify and highlight what prototype testing already showed: lower criterion value in all four series (`BO EW 1.233`, `BO FW 1.299`, `VC EW 1.475`, `VC FW 1.722`), **complete elimination of the $\underline{G} = 0.08$ boundary and the BO FW 1987 bootstrap explosion**, and stability of all qualitative conclusions.

---

### WS6 — Theory Restructuring, Corrected Proposition 2(iv), Positioning & Readability Overhaul
*Addresses: Major Comment 5 (Proposition 2(iv) rewrite) & Major Comment 8 (dense presentation, overstated claims, U-statistic lineage).*

**Implementation checklist:**
- [ ] **De-bloat and restructure the main theorems in `sdf_paper.tex`:**
  - **Theorem 1 (Finite-Pool Variance Trap and Horizon Factorization for Squared Loss):** Combine T1–T6 cleanly into 3–4 crisp statements (Exact horizon factorization; Mean preservation under (X) vs. compounding wedge under (P); Finite-$n_v$ variance decomposition & inception tilt; Horizon gradient decomposition: Fix-$A$ vs. Scale-Jacobian). Move secondary algebraic caveats to Remarks / Supplement.
  - **Theorem 2 (Within-Cohort Pair-Product JIVE $U_{v,H}$, Shared Shocks, and Cross-Cohort Impossibility):**
    - State plainly upfront that $U_{v,H}$ is the classical unbiased order-2 U-statistic / leave-one-out quadratic form for $\mu_v^2$, interpretable here as within-cohort nonlinear JIVE for $\mathbb{E}[PV_v(\theta_0)\mid\mathcal{G}_v]=0$.
    - Part (a) (ex-T7): eliminates $O(h_v)$ idiosyncratic variance bias for $n_v \ge 2$ under (X), $c_v = 0$, and sign-aligned means; highlight the **positive-eigenspace / sign-alignment mechanism**.
    - Part (b) (ex-T8): under $c_v \neq 0$, retains $c_v$ (leading directly to the unbiased $\bar{c}$ test via $\widehat{U}_0(\hat\theta)$!).
    - Part (c) (**Repaired ex-Prop. 2(iv)**): Prove cross-cohort pair impossibility properly—(i) asymptotic rank-1 collapse to $(\mathbb{E}[\bar\epsilon_{v,H}])^2$ for $p \ge 2$ (and multi-root behavior for $p = 1$); AND (ii) **finite-$V$ indefiniteness driven by cross-vintage sign opposition**: acknowledge explicitly that *both* within-vintage and cross-vintage pair matrices have zero trace and negative eigenvalues, then prove why within-vintage sign alignment ($\boldsymbol{\mu}_v \propto \mathbf{1}$) keeps the signal in the positive eigenspace whereas cross-vintage factor-path variation creates opposite-sign $\mu_v(\beta)\mu_w(\beta) < 0$ that projects the deterministic signal onto $M_m$'s negative eigenspace (driving `U.cross(3.99)` to `-213.5` while `U.eq(3.99) = +784.7`)!
  - **Proposition 1 (Duration-Matching Horizon Selection and Scale-Normalized Compounding $\breve{U}_{v,H}$):**
    - Clean statement of duration-matching score root $H_0^\ast$ (general score + constant-return corollary + bounds), introducing **scale-normalized $\breve{U}_{v,H}$** to separate duration-matching score cancellation from $A_{v,H}^2$ vintage reweighting and $A_{v,H}^8$ kurtosis inflation.
    - Move the dense technical sub-qualifications (opposing-sign timing counterexample, $O(V^{-1})$ deterministic drift rate $\gamma_1(H)/V$, ties across multiple roots) out of the proposition body into short, clean Supplement remarks!
  - **Proposition 2 & Corollary 1 (Two-Tier Inference):**
    - Tier 1: Conditional-on-path CLT (independent non-identical vintages, diagonal variance, null-evaluated score / wild bootstrap under T7 + A3).
    - Tier 2: 1D increasing-domain mixing CLT + fixed-$b$ Bartlett AR/CUE/score asymptotics where cross-vintage dependence exists (Condition (P), Path-IV under $c_{v,w} \neq 0$, GP persistence).
- [ ] **Reframe positioning & prose for crisp JBES readability:**
  - Audit every sentence with 3+ parentheticals in `sdf_paper.tex` and split or trim.
  - Replace overstated claims across Abstract, Intro, §4, §5, and Conclusion:
    - `"eliminates finite-pool bias"` $\to$ `"eliminates idiosyncratic ($O(h_v)$) variance bias"`.
    - `"restores exact identification"` $\to$ `"removes within-cohort idiosyncratic bias under conditional independence ($c_v = 0$)"`.
    - `"drop-in"` $\to$ `"tuning-free $O(n_v)$"` (paired honestly with shared-shock tests and linear path-IV comparators).
  - Rebalance the empirical headline: stop selling the modest Buyout move or noisy VC L2−$U$ gap ($t \approx 1.3$) as a miracle fix; instead highlight the **sharp diagnostic payoff**—how combining $U_{v,0}$ (JIVE), $\breve{U}_{v,H^\ast}$, Path-IV/CUE, the direct $c_v = 0$ test, $\alpha + \beta\bar{F}$, and AR sets cleanly separates (i) Buyout's tight, robust total-return loading (`1.13–1.30` across estimators and deflators, though $\alpha$ vs. $\beta$ remains ridge-confounded) from (ii) VC's massive shared-shock structure (direct $c_v$ test $t = 3.9$, shifting VC downward from L2 `1.93/2.29` $\to$ $U_{v,0}$ `1.49/1.74` $\to$ $\breve{U}_{v,12.5}$ `1.33/1.53` $\to$ Path-IV `1.13/1.29`, with wide AR uncertainty).
- [ ] **Update `jbes_cover_letter.tex`** to reflect the unified JIVE / Path-IV / $\breve{U}_{v,H}$ / two-tier inference / functional-form contributions accurately.

---

### WS7 — End-to-End Verification, Blind-Review Audit & Submission Packaging
*Addresses: Full reproducibility, zero-drift numbers, JBES page limit, and clean blind PDFs.*

- [ ] Re-run all affected R scripts cleanly from a clean git state and commit generated CSVs/TeX tables with matching commit hashes (no `(uncommitted changes)` stamps in final `.tex` tables).
- [ ] Compile `sdf_paper.tex` (`jbes_main_blind.pdf`), `sdf_paper_appendix.tex` (`jbes_supplement_blind.pdf`), `jbes_titlepage.pdf`, and `jbes_cover_letter.pdf` cleanly with zero undefined references (`??`), zero overfull-hbox disasters, and clean bibliography.
- [ ] **Hard checks:**
  - `jbes_main_blind.pdf` page count $\le 40$ pages.
  - Abstract word count $\le 200$ words.
  - Blind-review audit on `pdftotext jbes_main_blind.pdf` and `pdftotext jbes_supplement_blind.pdf`: zero hits for author names, affiliations, `original submission`, `repaired`, `Step 4`, `Step 5`, `pipeline r5`, `referee`, or local paths.
  - Cross-check every single quoted number in `sdf_paper.tex` and `sdf_paper_online_appendices.tex` against the regenerated CSVs and `.tex` tables.
- [ ] Sync `build_jbes_replication.sh` and rebuild `jbes_replication.zip` (including the new Path-IV, $\breve{U}_{v,H}$, direct $c_v = 0$ test, score/wild-bootstrap inference, and log-linear deflator scripts + synthetic verification script).
- [ ] Perform a fresh adversarial referee pass on the final compiled PDFs before submission.

---

## 3. Recommended Execution Order & Decision Gates

To avoid rework across code and prose, execute in **four disciplined phases** with explicit verification gates:

1. **Phase A — Computational Core (WS1, WS2, WS3, WS5 code & MC):**
   - Implement and test in R: (i) `PathIV` / `PathCUE` / `PathAR` ($z_v^{\mathrm{J}}$ + 2D AR for $(\alpha,\beta)$), (ii) scale-normalized $\breve{U}_{v,H}$ (including Table AS7 $V = 25\text{--}1{,}600$ kurtosis/studentization check!), (iii) direct $c_v = 0$ test & empirical plug-in $\widehat{H}_0^\ast$, (iv) Tier-1 inference (null-evaluated score + wild score bootstrap across all non-shared-shock designs), and (v) power-law / buy-and-hold leverage MC + Preqin log-linear deflator check.
   - **Gate A:** Confirm in MC that: (a) $\breve{U}_{v,H}$ fixes Channel-2 kurtosis blow-up and improves shared-shock RMSE; (b) Tier-1 inference holds 4–7% size across *all* non-shared-shock designs (including `w_V25_n15`, `m2`, `m3`, `s_core`); (c) the JIVE ($U_{v,0}$) vs. $\breve{U}_{v,H^\ast}$ vs. `PathIV/CUE` horse race delivers clear, illuminating trade-offs.
2. **Phase B — Empirical Exhibit Generation (WS1–WS5 Preqin tables & figures):**
   - Regenerate all main and supplement empirical tables/figures (`main_exhibits_u.R`, `empirical_iv.R`, `step5_diagnostics.R`, `horizon_invariance_test.R`, `table_published_estimates.R`, plus the new vintage-heterogeneity / log-linear / 2D-AR exhibits).
   - **Gate B:** Verify all empirical numbers, SEs (including VC L2−$U$ jackknife SEs), BO FW 1987 diagnosis, and 10/12.5-yr SE comparison are internally consistent across CSVs and `.tex`.
3. **Phase C — Theory & Manuscript Overhaul (WS0 + WS6):**
   - Rewrite `sdf_paper.tex` and `sdf_paper_online_appendices.tex` cleanly around the new structure (split Theorems 1–2, crisp Proposition 1 with $\breve{U}_{v,H}$, corrected sign-alignment vs. sign-opposition cross-vintage proof, two-tier inference, honest positioning, zero leaks, unified notation).
   - **Gate C:** Check readability, page count ($\le 40$ pp.), abstract ($\le 200$ words), and 1-to-1 numeric fidelity.
4. **Phase D — Final Audit & Packaging (WS7):**
   - Clean git commit, final PDF builds, blind-review `pdftotext` audit, replication archive rebuild, and final referee sanity check.

---

## 4. Progress & Decision Log

- **2026-11-28 (Baseline `210a478`):** Completed full audit of Opus 5.5 review and ran exploratory Preqin + MC diagnostics confirming:
  - Direct $c_v = 0$ test: VC EW $t_{\mathrm{HAC}} = 3.92$ ($19/23 > 0$, $\sqrt{\bar{U}} = 0.292$), VC FW $t_{\mathrm{HAC}} = 3.96$ ($19/23 > 0$, $\sqrt{\bar{U}} = 0.344$); BO EW $t_{\mathrm{HAC}} = 0.82$, BO FW $t_{\mathrm{HAC}} = 0.60$, but $PV_v$ ACF(1) $= 0.480/0.687$.
  - VC 5-yr hump (`1.493 -> 1.992`): `Fix-A U` accounts for `+0.351` (`1993–97` weight jumps `60.6% -> 83.8%`), negative $U_{1994,0} = -0.393$ accounts for `+0.148`. Scale-normalized $\breve{U}_{v,H}$ slashes hump by 66% (`1.493 -> 1.661` EW; `1.742 -> 1.973` FW) and cures Buyout 30-yr drift (`1.309 -> 1.111`).
  - BO FW block-bootstrap 4.6% hits at `3.994` traced to vintage 1987 ($U_{1987,0}(3.99) = -7.113$ at $\underline{G} = 0.08$).
  - BO 10/12.5-yr SE dip traced to score ACF(1) $= -0.49/-0.54$ slashing Bartlett SE to $0.45\times$ `SE_iid` (`0.070` vs. `0.154` in BO FW).
  - `optH_cross_R1_BO` draw 1 disproved Opus 5.5's Major 5 flat-moment claim: `(mean PV)^2 = +0.543` at $\beta = 3.99$ while `U.cross` plunges to `-213.5` via cross-vintage sign opposition (`1986–87` deeply negative vs. `1993–2010` positive) vs. `U.eq = +784.7`.
  - Optimal-proxy J-curve `PathIV` ($z_v^{\mathrm{J}}(1)$) gave unique interior roots in all 4 series (`BO 1.311/1.255`, `VC 1.129/1.286`; 2-mom CUE `BO 1.100/1.000`, `VC 0.880/0.960`); linear 2D AR at $\alpha = 0$ gave $W = 2.59$ (BO EW) / $2.17$ (BO FW), non-rejection of $\alpha = 0$.
  - Power-law / log-linear deflator lowered $U_{v,0}$ criterion in all 4 series (`BO 1.233/1.299`, `VC 1.475/1.722`) and removed the $\underline{G} = 0.08$ boundary completely.
  - Created `2025 sdf paper/jbes/opus_55_revision_plan.md`.

- **2026-11-28 (Completed all phases A–D, WS0–WS7):**
  - **Phase A (`r_project/results/mc_extensions/A1..A6`):**
    - `A1_horse_race.csv`: Scale-normalized $\breve{U}_{v,12.5}$ beats $U_{v,0}$ even at $c_v=0$, beats fixed-proxy `PathIV` under heterogeneous deal timing (`0.081` vs `0.093`), and achieves the lowest RMSE across ALL five shared/calendar shock designs (`|bias| <= 0.013`); `PathIV` eliminates $c_v$ bias without horizon tuning (`0–0.4%` root loss); under Design A$'$ ($V=100$), all quadratic & path-instrumented methods stay biased (`+0.27`–`+0.31`), leaving only Condition-(P) $z_v=1$ consistent (`-0.045`).
    - `A2_scale_norm_kurtosis.csv`: At $V=400$ LightSym, $\breve{U}_{v,15}$ restores $N_{\mathrm{eff}}$ from `17.8` (raw $U_{v,15}$) to `53.3` (matching $U_{v,0}$'s `52.6`) and kurtosis from `22.3` to `7.5` (matching `7.6`), completely eliminating Channel-2 $A_{v,15}^8$ blow-up.
    - `A3_direct_cv_test.csv`: Direct one-sided test of $\widehat{U}_0(\hat\theta) > 0$ holds `4.0–4.8%` lag-0 (`1.3–2.0%` HAC) null size and delivers `53.3–95.7%` lag-0 (`46.7–83.0%` HAC) power across $c$, $2c$, persistent $2c$, and VC-scale shocks; empirical static bias bound tightly brackets true bias; plug-in $\widehat{H}_0^\ast = 11.7\text{--}13.0$ yr.
    - `A4_tier1_inference_size.csv`: Across all 14 non-shared designs, lag-0 HC3 dominates plug-in Bartlett Wald (median `6.4%` vs `8.4%`), and null-evaluated fixed-$b$ score testing delivers the strongest overall protection (median `3.9%`, $\le 7.4\%$ in 13/14 designs).
    - `A5_functional_form.csv`: Unadjusted power-law ($\beta_0=2$) biases arithmetic $U_{v,0}$ by `+0.185` (`V=25`) and `PathIV` by `+0.403`, whereas log-linear $U_{v,0}^{\mathrm{log}}$ hits `+0.000` (`RMSE 0.066/0.036`); under It\^o-adjusted no-arbitrage power claims, arithmetic $U_{v,0}$ / `PathIV` show minimal bias (`-0.031/-0.032` at `V=25`, `-0.036/-0.013` at `V=100`).
    - `A6_alpha0_profile_ar.csv`: 2D Path-IV AR holds `2.4–4.8%` pointwise size across all 5 null designs; at $\alpha_0 = +0.50\%/\text{mo}$, pointwise AR at `(0,1)` has `99.6%` power while profile-AR along $\alpha=0$ has `0.0%` power (median $\min W = 3.80$, matching empirical Buyout `3.17/3.52`).
  - **Phase B (`r_project/results/figures_bovc_us_g1/{extensions,exhibits_v2,main_u,step5}`):** Regenerated all main & supplement exhibits including upgraded Table 2 (Panel A with `SE_HAC`, `SE_iid`, two-step $\breve{U}_{v,H}$; Panel B with matched VC jackknife SEs `0.331/0.426`, direct $c_v=0$ test, bias bounds, $\widehat{H}_0^\ast$, `PathIV`/`PathCUE`, $N_{\mathrm{eff}}$, AR), Table 3 (with $\hat\alpha+\hat\beta\bar{F}$, $\hat\beta_{\mathrm{eq}}$, 2D Path-IV AR test), Figure 3 (`raw U`, `scale-normalized U`, `L2`, `Path-IV`), 2x2 `figure_ar2d_alpha_beta.pdf`, like-for-like `table_published_estimates.tex`, and 9 new Supplement tables.
  - **Phase C & D (`sdf_paper.tex`, `sdf_paper_online_appendices.tex`, `sdf_paper_appendix_sdf.tex`, `jbes_cover_letter.tex`, `jbes_replication.zip`):**
    - `jbes_main_blind.pdf`: **40 pages** ($\le 40$), **196-word abstract** ($\le 200$), `0` undefined refs/cites, `0` overfull hboxes $> 15$ pt, `0` blind-review leaks.
    - `jbes_supplement_blind.pdf`: **85 pages**, `0` undefined refs/cites, `0` blind-review leaks.
    - `jbes_cover_letter.pdf`: **2 pages**.
    - `jbes_replication.zip`: **109 files**, blind leak scan clean.
