# Revision plan: full record as of 2026-11-29 (archived)

> **This is a frozen copy.** It is the full `revision_plan.md` as it stood on 2026-11-29, before the plan was slimmed to the working version. It keeps the original section numbers (0–12), so references such as "Section 2, H-G1 result" or "Q11" in the working plan, the memory notes and the commit messages point here. Gate results, the round-1 history, the verification log and the full Q1–Q14 discussion live only in this file. Do not edit it; update `../revision_plan.md` instead.

---

# JBES revision plan (the single tracker)

*Branch:* `revision-2026`. *Last updated:* 2026-11-29.
- *Commits so far, all pushed:*
  - Neon's revision: `cb580dc`, `74fc852`, `ef3eca0`;
  - this plan and gates G1–G3: `f1b0844`, `bd2b89b`;
  - R2-11, direction A and the storyline: `98e40ea`;
  - the third-review fixes and the scope guard: `35c7c68`;
  - H-G1: `5ea71d6`;
  - Q11/Q12 decisions, the (e) run and the folder clean-up: `8b9dafb`, `ed95cfd` (by the authors).
- *Uncommitted at this update (2026-11-29):*
  - the Proposition A draft and its check (`tex/drafts/`, `A1_propA_check.R`);
  - A-G2, A-G3 and the r_⊥ validation (`mc_ag2_pillar3.R`, `pillar3_exhibits.R`, `pillar3_figure.R`, `mc_ag3_rperp.R` and their outputs);
  - step 6 (P1 headline rule, R2-8, R2-10);
  - the step-7 exhibit build (`jbes_main_exhibits.R`, `jbes_supp_exhibits.R`, the Proposition 2 figure split, regenerated `exhibits_v2/`, `main_u/` and `step5/` files);
  - the plan edits since `ed95cfd`.
- *Not ours:* `2025 sdf paper/tex/subproject_rules.md` shows as deleted in the working tree (noticed 2026-11-29). It was read but not modified in this session, so ask the authors before committing or restoring it.
- The paper text is unchanged since `ef3eca0`.

*Scope:* this plan records the mock JBES referee rounds on this paper, the decisions taken since, the validation runs and everything left to do before submission.

*Document map (`2025 sdf paper/jbes/`):*

| File | Role |
|---|---|
| `revision_plan.md` | **This tracker. Read "Read first" and Section 0A before anything else.** |
| `jbes_revision_recipe.md` | Editorial guide for the Phase 3 rewrite: structure, length budget, and the abstract and introduction moves. The benchmark JBES papers it cites are in `similar_papers/`, and its links point there (repaired 2026-11-29 after the move). How it fits this plan: Section 1A, "Fit with the editorial recipe". |
| `jbes_cover_letter.tex` / `.pdf` | The cover letter; update it in Phase 5. The `.tex` is the only source. |
| `build_jbes_replication.sh`, `jbes_replication/`, `jbes_replication.zip` | The replication package; rebuild it in Phase 5. |
| `archive/` | Superseded plans and records, kept for provenance; do not edit. Contents: `opus_55_revision_plan.md` (Neon's plan and log), `jbes_revision_plan.md`, `jbes_referee_revision_plan.md` (checklist for referee rounds 1–3, all items closed), `jbes_referee_response_decisions.md`, `jbes_fit_analysis.md` (JBES fit benchmark, 26 Nov), `jbes_cover_letter.md` (stale markdown copy of the letter), `hg1_decision_brief.md` (record of the Q11 decision), and the three referee-report PDFs. |

*Table numbers:* follow the compiled main text at `ef3eca0`. The empirical tables are Table 5 (`tab:u_l2_beta`, single-factor) and Table 6 (`tab:u_l2_alpha_beta`, joint α–β); Table 3 is the Monte Carlo horse race. My round-2 chat report called the empirical tables "Table 2/3", following the old numbering.
*Line numbers:* unless stated otherwise, `sdf_paper.tex:NNN` refers to `2025 sdf paper/tex/sdf_paper.tex` at `ef3eca0`, and "supplement" means `2025 sdf paper/tex/sdf_paper_online_appendices.tex` at `ef3eca0`.

---

## Read first: current state (2026-11-29)
*This block summarises everything that is decided and open. Sections 0–12 hold the detail and the record. Where older text conflicts with this block or with Section 0A, this block and 0A win.*

**Locked decisions**

| Topic | Decision | Detail |
|---|---|---|
| Headline estimator | Two-step Ŭ_{v,H}, with reference β̂_{U,0} | D1 |
| Horizon | Fixed H = 12.5 years, presented as the data's duration match. "Empirical plug-in duration matching" stays as a **short paragraph in Section 3** and serves as the data check. Data-driven horizon selection is **one plain future-research mention in the conclusion**, with no details. | 1A, "Pillar 2 decided"; Q11 |
| Inference | One-dimensional fixed-b Bartlett HAC only. Null-score tests for β = 0, β = 1 and lower bounds, at α = 0 and along the curve; the latter give the break-even α (Q10). First-step-corrected Wald intervals, labelled approximate. No QLR. | D4; 0A |
| Storyline | Three pillars in one main section: (1) pair products; (2) optimal-horizon theory; (3) what is identified | 1A |
| Pillar 3 | The precise combination r_⊥ = α + m_F·β, the trade-off curve β(α), and the α at which β = 1 | 1B |
| Scope | Section 0A is binding: one in, one out; main text near the 40-page cap, with **pleasant readability ahead of compression**; no gate language in the paper; detail goes to follow-up papers | 0A |
| Cuts | QLR and the CHT framing, Europe, T4/T5, feasible plug-in rules and T1/T2, direction B, I6, I7, Path-CUE (Q3); the log-linear deflator is supplement robustness only (Q4) | 0A |
| Title | **Keep the current title** (decided 2026-11-29) | Q1 |

**Done** (evidence in Section 2): G1, the score sets, G2, G3, R2-11, H-G1 with its addendum, A-G0 and P1.

**Next steps, in order** (Section 7). Everything up to step 7 happens **before the rewrite**, so that the text is written once, against final numbers.
1. **Commit** the current state.
2. **Proposition A (A-G1; theory, no computation).** *Done 2026-11-29: drafted, proved and verified (Section 1B, A-G1; `tex/drafts/prop_A_draft.tex`); your review is pending.* State it as it will appear in Section 3.3: the precise combination r_⊥, the trade-off slope −1/F̄*, the correlation −1/√(1+CV²), the α ≡ 0 projection, and the break-even α. Write the proof for the supplement. This also fixes exactly which formulas A-G2 checks.
3. **Run A-G2.** *Done 2026-11-29: all binding criteria pass in all 8 cells, so pillar 3 goes in the main text (Section 1B, "A-G2 result").* *The criteria were fixed on 2026-11-29 (Section 1B, A-G2): binding B1 (curve recovery within 0.03) and B2 (break-even CI non-coverage ≤ 7.5%); reported D1–D5; 500 draws per cell; the mismatched (α0 = +0.5%, 2c) cells also evaluated at H0\*(θ0).* The cells: α0 ∈ {0, +0.5%/month} × {no shocks, 2c}, Buyout calendar, V = 25 and V = 100.
   - Learn from H-G1: choose enough draws that the MC SE is well below the tolerance, or state the tolerance relative to the MC SE.
   - Report the results as a validation exhibit, not as a gate in the paper.
4. **A-G3: empirics for pillar 3.** *Done 2026-11-29 (Section 1B, "A-G3 result"): the Buyout break-even α is 2.3–3.2% a year, with β = 1 rejected for α below 0.4–0.8%; draft Table 6 and figure built. Q13 settled: r_⊥ in the text only.*
   - The joint Ŭ_{12.5} fit for each series, checking that VC's fit is interior.
   - The curve β̂(α) with pointwise corrected-Wald bands.
   - The break-even α with its null-score CI.
   - r_⊥, Table 6, and the trade-off figure with the published CAPM points (Q10).
5. **A-G4: decided by the fixed rule after A-G2 (2026-11-29): main text.** A-G3 still supplies the content: Table 6, the figure, and the break-even sets.
6. **Smaller computations the text needs.** *Done 2026-11-29: the headline duration match is 11.0–12.8 years; the R2-7 timing check traced the 1987 sign split to inception dates straddling the crash; the R2-8 and R2-10 generators are fixed (tables regenerated in step 7).*
   - the duration match at the headline Ŭ_{12.5} estimate per series, for the Section 3 plug-in paragraph;
   - the R2-7 timing check (does 1987's negative pair product follow the funds' timing around the crash?);
   - R2-8: replace the hard-coded intervals in the Table 5 note (`main_exhibits_u.R:211`) with computed ones, or delete them;
   - R2-10: add a note that the V = 100 functional-form rows use resampled paths (no new run).
7. **Build the final exhibits from scripts,** so the rewrite cites final numbers. *Done 2026-11-29 (Section 7, "Exhibit build").*
   - Main text: the three-panel Monte Carlo table, Table 5 (with the duration-match note), Table 6, the trade-off figure, and the Proposition 2 figure (Panels A–B).
   - Supplement: the horizon-profile figure, the H-G1 direction-specificity numbers, the R2-11 schedule table with the H0*(θ0) column, and the published-estimates table with the S10 fixes.
8. **Phase 3: rewrite the text once,** following the outline in Section 1A and the editorial recipe, with readability first and the length near 40 pages.
9. **Phase 4: claim fixes:** R2-1 to R2-11 and S1 to S14, as text.
10. **Phase 5: clean rerun and packaging.**
    - Rerun from a committed tree.
    - Compile the blind PDFs and run the leak scan.
    - Update the cover letter, rebuild the replication archive, and do a fresh adversarial referee pass.

**Open questions** (Section 8): none. Q1 and Q10–Q14 were all decided on 2026-11-29.

**Refinements after the pillar-3 runs** (Section 1A): the Buyout break-even statement becomes the empirical takeaway; the ridge explains only part of the published disagreement; identification strength is local (ρ dropped from Table 6); Theorem 2(c)(ii) moves to the supplement.

**Draft Table 6** (seven columns): β̂ at α = 0; the local slope; the break-even α; its score set; the joint minimum. It sits in `pillar3/table_pillar3.tex` and fits the page.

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

The authors chose **two-step Ŭ_{v,12.5}** as the headline estimator (D1), with a score-test rule for the α ≡ 0 slice (D4). The validation runs are done:
- G1: feasible Ŭ;
- G2: heterogeneity;
- G3 and R2-11: the horizon;
- the score-set check.

All their results are logged in Section 2.

On 2026-11-29 the authors adopted **direction A** (Section 1B), which asks what pooled cash flows identify about risk. Later the same day they decided A is **one pillar of a streamlined storyline**, not the frame (Section 1A). The three pillars, together in one main section, are:
1. the U estimator (pair products);
2. **optimal-horizon theory**: duration-matched compounding, with the headline at H = 12.5 years, this asset class's duration match (decided 2026-11-29, Q11; data-driven horizon selection moves to the conclusion);
3. what is identified: the precise direction, the trade-off curve β(α), and the α at which β = 1.

The estimators and all gate results stay. **The headline horizon is fixed at 12.5 years**, presented as the data's duration match (Section 1A, "Pillar 2 decided"). Feasible plug-in rules are not part of this paper. On Preqin, every horizon rule gives Ŭ within 0.020.

A third, external review on 2026-11-29 found errors in the pillar-3 algebra and in the QLR scripts, and flagged scope creep. **Section 0A records the fixes and the binding scope rules.**

| Area | Status |
|---|---|
| Round-1 text errors E1–E10, including the blind-review leak | Fixed. One leftover nit and one internal path; see Section 4. |
| Round-1 major points M1–M8 | Mostly addressed. Five are reopened in a new form; see Section 6. |
| Headline estimator | **Decided 2026-11-29 (Q7, option b):** two-step Ŭ, kept after G1 although G1 failed as pre-registered. Disclose that the decision came after G1. **Horizon: fixed at 12.5 years** (decided 2026-11-29, Q11), the data's duration match: every β-direction root on Preqin lies between 11.0 and 14.2 years, and Ŭ moves by at most 0.020 across them. No feasible plug-in dominated in H-G1, so data-driven selection moves to the conclusion (Section 1A, "Pillar 2 decided"). |
| Gate G2 (heterogeneity) | **Done 2026-11-29.** The direct test is a joint specification test, and VC shared shocks cannot be told apart from large β-heterogeneity. Among the mechanisms that reproduce VC's U level, U_{v,0} and L2 lie above the target. A dot-com-block pattern moves pooled targets *below* the vintage mean, but cannot reproduce the U level (corrected 2026-11-29; Section 0A, item 9). |
| Inference rule | **Decided 2026-11-29 (D4, Q8):** null-score fixed-b HAC tests, with the first-step correction, for β = 0, β = 1 and lower bounds; approximate Wald intervals with the corrected HAC SE for width; full score sets in the supplement. Plus the break-even α with its null-score CI (pillar 3; defined by the β-score in Q10). **QLR sets are dropped** (Section 0A). |
| Round-2 findings R2-1 to R2-11 | Open (Section 3). G1, G2 and R2-11 have settled the evidence for R2-1, R2-2 and R2-11, but the text changes are still to do. Direction A absorbs R2-5. |
| Smaller fixes S1–S14 | Open (Section 4). |
| Clean rerun, provenance, packaging | Open (Phase 5, Section 7). |
| R2-11 (J-curve and schedule mismatch) | **Done 2026-11-29.** Path-IV is valid under mismatch and only loses precision. A fixed horizon fails when deal schedules differ. The duration match at the true loading removes about 87% of that bias, which is the transportability evidence for pillar 2 (Section 1A, "Pillar 2 decided"). |
| Storyline (Section 1A) | **Decided 2026-11-29:** three pillars in one streamlined main section (U, optimal-horizon theory, what is identified). Q9 resolved; current title kept (recommended, Q1). |
| Direction A, pillar 3 (Section 1B) | **Adopted 2026-11-29; all gates done the same day.** A-G1: Proposition A drafted, proved and verified (the authors' review is pending). A-G2: all binding criteria pass in 8 cells. A-G3: empirics, Table 6 and the figure. Q13/Q14: r_⊥ and ρ in the text only. **A-G4: pillar 3 goes in the main text.** |
| Horizon theory, pillar 2 (Section 1A) | **Slimmed 2026-11-29 (Section 0A):** one gate, H-G1, compares four horizon variants. T4 and T5 are cut. P1 check done: Ĥ0* moves ≤ 0.8 years along the ridge. **H-G1 run 2026-11-29:** no pre-registered variant passes. The timing-only α roots (c) and (d) over-correct; the post-hoc (b1) passes in all 16 designs. Decision Q11 is open; Preqin is unaffected (Ŭ within 0.020). After an outside review, the β root at the fixed reference (e) was also run: it is efficient but biased at β₀ = 1.5 and under strong shocks. **Decided 2026-11-29 (Q11): fixed 12.5;** pillar 2 is the optimal-horizon theory (Proposition 2, reorganised), with data-driven selection in the conclusion. |
| New ideas I1–I7, B, C (Section 11) | Their status is in the Section 1B table: I1 and I2 absorbed or adopted; I3 and I4 repurposed; I5 moved into the pillar-2 agenda (T3); I7 deferred; I6 and B dropped; C partly absorbed. |

---

## 0A. Scope guard and third review (2026-11-29; authoritative)

*Why this section exists.* Round 2's main criticism was scope creep. On 2026-11-29 a third review (another AI model) audited this plan and the new scripts, and the authors agreed that "the creep risk is real". **Where older text below conflicts with this section, this section wins.**

### Scope rules
- **One in, one out.** No new estimator, inference object or exhibit without removing one.
- **Page budget.** The main text stays ≤ 40 pages, and the authors expect to stay near 40. **Readability comes before compactness** (authors, 2026-11-29): do not compress prose until it reads oddly just to save a page. Each pillar gets one theory statement, one main-text Monte Carlo exhibit and one main-text empirical exhibit.
- **No internal process language** in the manuscript (gates, "pre-registered", "post-hoc"). The paper reports the Monte Carlo fully, failures included: the β₀ = 1.5 bias, and Wald size under strong and calendar shocks. It justifies its choices by that evidence and by the comparison with U_{v,0}. It must not present simulation-driven choices as fixed in advance.
- **Notation** (CV_w, r_⊥, F̄*, Ĥ0*) stays out of the abstract, the introduction and the conclusion.

### Final scope

| Pillar | Theory | Main-text Monte Carlo | Main-text empirics |
|---|---|---|---|
| 1. Pair products (U) | Theorems 1–2 | finite-pool bias (existing core table) | L2 vs U_{v,0} (Table 5) |
| 2. Optimal-horizon theory (duration matching) | Proposition 2, reorganised as the theory of the optimal horizon, plus a transportability remark | fixed 12.5 vs the duration match at the true loading, across deal schedules and shock levels (panel 2 of the Monte Carlo table) | Table 5's U_{v,0}-vs-Ŭ_{12.5} columns, plus the Section 3 plug-in paragraph. The horizon-profile figure goes to the supplement (Q12). |
| 3. What is identified | Proposition A: r_⊥, the valley slope −1/F̄*, the correlation formula | curve recovery and band coverage (A-G2, 6–8 cells) | Table 6 (pillar-3 summary) and one trade-off figure with the published estimates overlaid |

**Inference:** fixed-b Bartlett HAC, one-dimensional problems only.
- Null-score tests for β = 0 and β = 1 on the α ≡ 0 slice.
- The break-even α, where β̂(α) = 1, with a CI from inverting the null-score test of β = 1 at each fixed α (Q10).
- First-step-corrected Wald intervals, for the slice and pointwise along the curve.

### Cut from this paper
- **QLR / criterion-based sets and the Chernozhukov–Hong–Tamer framing.** They are invalid in 2D. In 1D, the corrected sets nearly equal the Wald intervals: Buyout [0.960, 1.522] and [0.973, 1.709], against Wald [0.97, 1.53] and [0.97, 1.73].
- **The Europe data** and cross-market identification.
- **T4** (MSE-optimal horizon; Proposition 2(iii) already covers it) and **T5** (now the two-sentence P1 check).
- **Feasible plug-in horizon rules and T1/T2** (consistency and inference with an estimated horizon). Moved to the conclusion as future research on 2026-11-29 (Q11). The H-G1 code and outputs stay in the repository as the starting point for that work.
- **The full A-G2 grid;** 6–8 cells remain.
- **Out of the main text:** direction B, I6, I7, Path-CUE and the log-linear deflator (supplement at most).

### Third review: verified and accepted
1. **The precise combination is α + m_F·β (minimum variance), not α + F̄*·β.**
   - With H ∝ [[1, m_F], [m_F, m₂]]: Var(α̂ + γβ̂) ∝ 1 + (γ − m_F)²/s_F².
   - The combination α + F̄*·β is constant along the valley floor. Its variance is (1 + CV²) times larger: 2.19 and 2.60 for Buyout, 1.22 and 1.23 for VC.
   - Fixed in Section 1B.
2. **The raw condition number (83,244–99,743) is a unit artifact.** The scale-free number (1+|ρ|)/(1−|ρ|) is 5.2 and 4.3 for Buyout, 20.3 and 19.4 for VC. `A0_ridge_check.R` now reports both, with the raw one marked "do not report".
3. **F̄_v is a deflator-adjusted excess return.**
   - Over 1985–2021 at β = 1.147, F_u/G_u averages 0.552%/month against F_u's 0.793. That drag of 0.24 ≈ β·E[F²] = 0.234.
   - Cash-flow weighting lowers it further, to 0.27–0.32 in Buyout.
   - Fixed in Section 1B.
4. **The QLR scripts lacked the first-step correction.**
   - Corrected, no Buyout QLR set excludes β = 1. The corrected QLR at β = 1 is 5.75 / 6.39 against 7.78 at 12.5 years, and 5.53 / 5.71 at the plug-in.
   - The claim that QLR "reconciles the score–Wald tension" was wrong.
   - The scripts (`I2_qlr_sets.R`, `P1_plugin_H_empirical.R`) now report both versions. QLR is dropped.
5. **2D QLR with c_KV² is not pivotal,** because H and Ψ are not proportional, and the Chernozhukov–Hong–Tamer framework targets set-identified models. Ours is point-identified but weakly conditioned. Dropped.
6. **The β-based plug-in Ĥ0*(β̂_{U,0}) has a feedback loop.**
   - H0* falls as β rises, and β̂_{U,0} is biased upward under shared shocks. So Ĥ comes out too short and the correction too weak.
   - In G3's `u_vc_shared`, bias is +0.049 against −0.013, and RMSE 0.364 against 0.268.
   - The horizon rule is therefore **not locked to this variant**; H-G1 chooses among four (Section 1A).
7. **"Buyout's loading exceeds 1" rests on one test.**
   - Only the score test rejects (p = 0.029 / 0.022 at the plug-in).
   - The corrected Wald test (p = 0.084 / 0.079), the corrected QLR, U_{v,0} (p ≈ 0.3) and Path-IV do not.
   - Recast as **borderline**, which bridges to pillar 3: an abnormal return of about 2–3% a year brings β to 1.
8. **A self-normalized score test cannot reject when one vintage dominates.** For a score vector (M, 0, …, 0), |t_iid| = 1 for every M and V. That sharpens the explanation of the unbounded score sets near the October 1987 pole (see "Score-set check").
9. **G2 overstated one result.**
   - "Every pooled estimator's target lies above the vintage-average β" is false for the dot-com designs: mean 1.217 / 1.200 against targets of 1.04–1.08.
   - The direction depends on the heterogeneity pattern. Corrected in "G2 result".
   - "U_{v,0} and L2 overstate VC either way" holds only among mechanisms that reproduce VC's U level.
10. **Internal contradictions** (horizon rule in Sections 1B and 2, inference rule D4 vs Section 1A, table bloat): fixed in this update.
11. **R2-7** (whether vintage 1987's negative pair product follows fund timing around the crash) is still pending; it stays in Phase 4.

### Third review: not accepted (with reasons)
- **That the first-step correction in the null-score test is a "trap" because it uses g0 at b̂0.** Plugging in the first step's estimated influence g0(b̂0) is standard, and the corrected score test kept size ≤ 5.6% in all ten (X) designs (G1). The correction stays. The Buyout result is fragile for other reasons (item 7).
- **Removing all disclosure.** The scope rule above takes the middle ground: no gate narrative, but no pretence that simulation-driven choices were fixed in advance.

---

## 1. Decisions

### D1. Headline estimator: two-step Ŭ at H = 12.5 years, the data's duration match (confirmed 2026-11-29 after G1; horizon settled by Q11 the same day)
- **Under the three-pillar storyline (Section 1A):**
  - Two-step Ŭ stays the headline estimator, at H = 12.5 years. *(Briefly the plan made the plug-in Ĥ0* the rule; H-G1 and Q11 reversed that on 2026-11-29.)*
  - It also serves as the criterion over (α, β) for pillar 3 (E-A1 to E-A3).
  - The 12.5-year text below records the decision as first taken.
- **Decided by the authors on 2026-11-29.** The reason is the story: one estimator family carries both novelties.
- **Ŭ_{v,H} nests U_{v,0} at H = 0.** The paper can present a single family:
  - pair products remove idiosyncratic finite-pool noise;
  - scale-normalized compounding to the duration-matched horizon removes first-order shared-shock bias;
  - the direct test tells readers when the horizon matters.
- **Evidence for it:**
  - In the horse race (`r_project/results/mc_extensions/A1_horse_race.csv`), Ŭ_{12.5} has lower RMSE than U_{v,0} in all 8 designs where (X) holds. This includes the 3 designs without shared shocks (e.g. Buyout core 0.080 vs 0.088). Caveat: this is the oracle version, with the reference set to the true β (see G1).
  - In the data, the reference choice barely moves Ŭ_{12.5}: by 0.007–0.026 (Section 9, Table N2).
  - In the data, Ŭ is flat over 10–15 years (Section 9, Table N2).
- **Conditions (pre-G1; superseded by Q7 (b)):** it stays the headline only if gates G1–G3 pass. If not, the headline reverts to U_{v,0}, and horizon selection becomes theory plus diagnostics.
- **Buyout optics to weigh before locking D1.** In Buyout the direct test does not reject, yet two-step Ŭ_{12.5} gives 1.249 (EW) / 1.354 (FW).
  - FW then sits above L2 (1.224), the benchmark the paper says is biased upward.
  - The test of β = 1 is borderline under G4 Option A.
  - This is defensible if explained, since the Buyout estimates are within about one SE across criteria. Q6 records the alternative.

### D2. What the headline number means
- **Under the three-pillar storyline: complemented, not superseded.** The α ≡ 0 estimate stays a main result, read as one point on the trade-off curve (E-A2). The identified direction and the α at which β = 1 are reported next to it. The bullets below remain valid.
- α ≡ 0. The single-factor estimate is a **total excess-return loading** (≈ β + α/F̄), not a pure risk exposure.
- Vintage weights q_v = 1.
- Both EW and FW columns stay. They answer different questions: the average fund versus the average dollar.
- The reference parameter is **open (Q5)**. Two-step θ_ref = β̂_{U,0} is the feasible version currently used on the data. Fixed θ_ref = (0, 1) is the version the Monte Carlo currently validates.

### D3. Main empirical table (replaces Table 5, `tab:u_l2_beta`)
- **Under the three-pillar storyline: split into two tables** (revised after the third review; Section 1A, "Main exhibits"). Table 5 keeps only the α ≡ 0 estimators: the columns below, with Ŭ at 12.5 years (Q11). Table 6 becomes the compact pillar-3 summary, and one trade-off figure is added.
- **Rows:** Buyout EW, Buyout FW, VC EW, VC FW.
- **Columns:**

| L2 (benchmark) | U_{v,0} | **Ŭ_{12.5}** (SE, 95% CI) | Path-IV (SE) | Direct test (√Û_0, p) | N_eff |
|---|---|---|---|---|---|

- **Reporting rule:**
  - If the direct test does not reject (Buyout), the headline is the answer, and Path-IV confirms it.
  - If it rejects (VC), report Ŭ_{12.5}, U_{v,0} and Path-IV as a range. Say that the data cannot tell shared shocks from vintage heterogeneity, unless G2 shows otherwise, and do not pick a point inside the range.
- The horizon-profile figure (`figure_E1_beta_profiles`) can stay in the main text as a diagnostic. The full horizon table (current Panel A) moves to the supplement.

### D4. Inference rule (decided 2026-11-29: Option B, after G1)
- **Under the three-pillar storyline (revised after the third review, Section 0A):** this rule stays for the α ≡ 0 slice. It is extended by pointwise corrected-Wald bands along the trade-off curve and the break-even α with its null-score CI (Q10). QLR sets are dropped.
- **Decision (final, 2026-11-29).** The same rule applies to every series and horizon:
  - **Tests.** Tests of β = 0 and β = 1, and the 95% lower bound, come from the null-evaluated fixed-b Bartlett HAC score test with the first-step correction.
  - **Intervals.** Interval width is the Wald interval β̂ ± c_KV(b) × SE_HAC,corrected, labelled approximate. G1 shows it over-rejects under strong shared or calendar shocks (13–27%).
  - **Score sets.** The full score sets go in the supplement, stated as unbounded above.
  - **Disclosure.** Both choices (Q7 and Q8) were made after the G1 and score-set results, and the paper must say so.
  - *Numbers in this bullet are at H = 12.5, the headline horizon (Q11).*
  - **What the text must explain.** For Buyout, the score test rejects β = 1 (p = 0.022 EW, 0.014 FW) while the approximate Wald interval just includes it ([0.97, 1.53], [0.97, 1.73]). The reason is that the Wald interval uses the score variance at the estimate and is symmetric, while the score test uses the variance at the null value. Since the score test is conservative in the Monte Carlo, its rejection is the stronger evidence.
- The text below is the pre-G1 reasoning, kept for the record.
- **Recommendation:** one rule for every series and horizon. Use the fixed-b Bartlett HAC Wald test (S = ⌈1.3√V⌉, KV05 critical values), with no switching between tiers.
- **Alongside it:** report null-evaluated fixed-b score p-values for β = 0 and β = 1. That test has the best size in the Monte Carlo. Report p-values only, not inverted sets (see R2-8).
- **Update after G1:** the plug-in Wald test fails G1(iii) in three designs. The null-score test passes in all ten (X) designs (0.7–5.6%). The recommendation therefore moves to Option B; see Q7.

### D5. Moved to the supplement (or dropped)
- **Under the three-pillar storyline:** the joint (α, β) material returns to the main text only as Table 6 (the pillar-3 summary) and the trade-off figure; the old seven-horizon joint table stays in the supplement (Section 1A). The 2D Path-IV AR figure stays out. Every other item below stands.
- Raw U_{v,H} horizon profiles at every horizon.
- The full seven-horizon joint (α, β) table and the 2D AR figure. A compact Table 6 (α + βF̄ plus the honest ridge statement of R2-5) stays in the main text, because referees will ask why α = 0 is imposed (see Phase 3).
- The log-linear deflator.
- HC3, wild bootstrap and null-score confidence sets.
- The block bootstrap.
- Inception AR sets (P).
- Path-CUE: **drop it**, or keep one supplement line. Its RMSE is 1.5–7× Path-IV's in A1.

---

## 1A. Streamlined storyline: three pillars in one main section (decided 2026-11-29)

*Decision (authors, 2026-11-29; resolves Q9 as a third option).* Direction A is **one important aspect** of cash-flow pricing, not the organizing frame. The current storyline stays: the U estimator, plus optimal-horizon theory (since Q11, 2026-11-29: the theory of the optimal horizon, with data-driven selection in the conclusion). A joins them, and the three work together in **one streamlined main section**. Section 1B holds the detail for pillar 3.

### The storyline in one paragraph
Pricing a non-traded asset from pooled cash flows meets three obstacles in turn:
1. Fund-level noise interacts with nonlinear discounting and biases squared-NPV estimation, whatever the number of vintages. **Pillar 1: within-vintage pair products (U)** remove that bias with as few as two funds per vintage.
2. Shocks shared by a vintage survive pairing. **Pillar 2: optimal-horizon theory.** Compounding to the duration-matched horizon offsets their first-order bias. The optimal horizon is the duration match of the asset class's cash flows, measured in the direction of the loading: about twice the effective cash-flow duration, shorter when discount rates are high. For Preqin it is about 12.5 years. Scale normalization keeps vintage weights stable. How to *select* the horizon from data efficiently is left to future work (conclusion).
3. Even without bias, cash flows identify risk only partly. **Pillar 3: what is identified.** One combination, α + m_F·β, is better determined than either parameter, the more so the steeper the ridge (Proposition A; illustrated in the text, no SE, per Q13). β is separated from α only through cross-vintage variation in realized market paths. So results are reported as the trade-off curve β(α) and the break-even α at which β crosses 1, with its score set (Table 6 and the figure). *(Updated 2026-11-29 after A-G3 and Q13/Q14.)*

### How the pillars work together (with evidence)
- **Pillar 1 → 2.** U removes the idiosyncratic term at *every* horizon (Theorem 2), so the horizon can be chosen for shared shocks alone.
- **Pillar 2 ↔ 3, weights.** Raw compounding reweights vintages by A², which weakens identification (correlation −0.99 at 15 years in the supplement). Scale normalization keeps the H = 0 weights and keeps identification strength. *Tested in A-G2 (D3): Ŭ/U_{v,0} CV ratio 0.99–1.08 at α0 = 0, while raw compounding cuts CV by 28–44%.* Identification strength itself is local (Section 1A refinements).
- **Pillar 2 ↔ 3, the horizon.** The data's duration match depends on the discount-rate level, not on the α/β split.
  - *Evidence (P1 check, `extensions/P1_plugin_H_empirical.csv`):* moving from the α = 0 fit to the joint fit on the ridge shifts Ĥ0* by at most 0.8 years. For Buyout EW it goes 11.50 → 12.25 while β falls from 1.15 to 0.36; for VC the shift is ±0.1.
  - Ŭ is flat over 10–15 years in the data (N2).
  - So pillar 2 is robust to pillar 3's weak direction.
- **Pillar 3 reads pillars 1–2.** The α ≡ 0 estimate is one point on the curve, and the identified direction is the precise object.
- **One inference machinery.** Fixed-b HAC on one-dimensional problems:
  - null-score tests for specific values (β = 0 and β = 1, at α = 0 and along the curve, which gives the break-even α; Q10);
  - first-step-corrected Wald intervals, for the slice and pointwise along the curve.

  QLR sets are dropped (Section 0A).

### Pillar 2 decided (2026-11-29, Q11): optimal-horizon theory; data-driven selection moves to the conclusion
*Authoritative. The two subsections after this one ("Horizon rule", "Toward an optimal-horizon theory") are the superseded record of how the decision was reached.*

**Decision (authors).**
- The headline horizon is fixed at **H = 12.5 years**, presented as the duration match for this asset class's cash-flow timing.
- Feasible data-driven horizon selection (plug-in rules) is not part of this paper.
  - **"Empirical plug-in duration matching" stays as a short paragraph in Section 3** (authors, 2026-11-29). It is the data check that corroborates 12.5.
  - The conclusion gives data-driven horizon selection **one plain future-research mention, with no details**, following JBES practice (authors, 2026-11-29).
- **Why:**
  - No feasible rule dominated in H-G1 (Section 2, "H-G1 result" and its addendum).
  - The empirical results do not depend on the choice: Ŭ is within 0.020 across five rules.
  - Space is limited, and the fundamental result is the characterisation of the optimal horizon, not a particular estimator of it.

**What pillar 2 establishes: the theory of the optimal horizon.** All of it is already in Proposition 2. It is reorganised, with no new proofs.
1. **Characterisation (2(i)).** The shared-shock score bias of Ŭ_{v,H} is proportional to the duration gap between compounding and cash flows, measured in the direction of the loading. The optimal horizon H0* closes that gap. Scale normalisation leaves H0* unchanged.
2. **Closed form and comparative statics (2(i), constant-return benchmark).**
   - H0* solves τ̄(H0*; r) = T_eff. At r = 0, H0* = 2·T_eff.
   - It is bounded: T_eff < H0* < min(2·T_eff, T_eff + 1/r).
   - It falls with the discount rate, and therefore with β, and rises with the effective cash-flow duration.
   - Rule of thumb: compound for about twice the effective cash-flow duration, less when discount rates are high.
3. **Dependence structure (2(ii)).** H0* is invariant to AR(1) persistence across vintages and lengthened by overlapping calendar shocks.
4. **Direction (2(iii)).** With several parameters, one H cannot zero every score coordinate, so the root is specific to the parameter.
   - Evidence from H-G1: on the historical path, the α root lies 1.1–1.3 years above the β root at the true loading (0.6 with mixed schedules; supplement table `table_supp_direction.tex`). Compounding to the α root over-corrects β under strong shocks (−0.034 to −0.144).
   - In the paper: one sentence, with the numbers in the supplement.
5. **Optimality (2(iii)).** The MSE-optimal horizon converges to H0* as V grows (local expansion). This is what makes H0* *the* optimal horizon.
6. **Transportability (new remark; a corollary of 1–2, no new proof).** H0* is a property of the asset class's cash-flow timing and loading, not a universal constant. A horizon tuned to one deal schedule over- or under-corrects for another.

**Monte Carlo exhibit (main text, one compact table): fixed 12.5 years against the infeasible duration match H0\*(θ0).**
- H0\*(θ0) is the β root at the true loading, computed from each draw's cash-flow timing. Only β₀ = 1 designs are used, where H-G1 variant (e) equals it.
- Source: `results/mc_extensions/HG1_horizon_variants_six.csv` (variant `e` vs `a`).

| Design (schedule) | H0\*(θ0) median | Bias: fixed / H0\* | RMSE: fixed / H0\* |
|---|---|---|---|
| core_BO (5/11.5) | 12.9 | +0.001 / +0.001 | 0.080 / 0.080 |
| m4_shared2 (5/11.5) | 12.9 | −0.007 / −0.015 | 0.177 / 0.175 |
| u_vc_shared (5/11.5) | 12.9 | −0.013 / −0.039 | 0.268 / 0.261 |
| core_BO (3/8) | 8.9 | −0.001 / −0.002 | 0.090 / 0.090 |
| m4_shared2 (3/8) | 8.9 | −0.163 / −0.022 | 0.257 / 0.207 |
| u_vc_shared (3/8) | 8.9 | −0.379 / −0.048 | 0.523 / 0.392 |
| core_BO (6/14) | 15.7 | −0.008 / −0.006 | 0.072 / 0.071 |
| m4_shared2 (6/14) | 15.7 | +0.029 / −0.020 | 0.169 / 0.150 |

- The duration match moves with the deal schedule (8.9, 12.9 and 15.7 years).
- In the short schedule it removes about 87% of the fixed horizon's bias.
- Across all β₀ = 1 designs its RMSE is never more than 0.001 above the fixed horizon's (`core_VC`: 0.108 vs 0.107).
- Under strong shocks it leaves a residual over-correction of 0.02–0.05. This comes from higher-order terms beyond the first-order duration match; the paper must state it.

**Empirical exhibit.** The horizon profile of Ŭ on Preqin (`figure_E1_beta_profiles`), marking the data's duration match.
- Evaluated at loadings between β = 1 and the inception estimate, the β roots lie between 11.0 and 14.2 years.
- Across them Ŭ moves by at most 0.020, and Ŭ is flat over 10–15 years.
- Table 5 reports Ŭ at 12.5.
- *Computed 2026-11-29:* the β root at the headline Ŭ_{12.5} estimate is 11.14 / 11.01 / 12.82 / 12.31 years. Ŭ at those horizons is within 0.017 of the 12.5-year values.

**Section 3 paragraph, "Empirical plug-in duration matching" (short; it stays in Section 3).**
- **Content:**
  - Proposition 2's bracket, evaluated on the observed cash flows and the historical factor path, gives the data's duration match.
  - At the headline estimate it is **11.14 (Buyout EW), 11.01 (Buyout FW), 12.82 (VC EW) and 12.31 (VC FW) years**, a single root in each series (computed 2026-11-29; rule "beta root at headline 12.5 estimate" in `P1_plugin_H_empirical.csv`). At loadings between β = 1 and the inception estimate it lies between 11.0 and 14.2 years.
  - Ŭ is flat across that range (within 0.020), which corroborates H = 12.5.
  - One clause may say that the match depends on the loading, which is why it serves as a check rather than as the estimator's horizon.
- **Drop** the α-root figure (12.0–12.4 years). The root is direction-specific (item 4), and it does not match the recomputed 12.48–12.97 at (0, 1).

**Conclusion: short and simple, with no details** (authors, 2026-11-29; JBES practice; the editorial recipe allows half a page to a page in two short paragraphs).
- Keep the existing future-research sentence (`sdf_paper.tex:776`), which already names "fully data-driven horizon selection". At most, tighten its wording.
- No mechanisms, no numbers, no plug-in variants.
- *(The longer draft paragraph proposed earlier on 2026-11-29 is withdrawn. Its points, the feedback of an inception-based plug-in and the reference and noise trade-off, stay in the archived brief and in Section 2 as notes for a follow-up paper.)*

**Cut from the paper (kept in the repository for the follow-up work):**
- the feasible plug-in variants (b), (b1), (c) and (d), and (e) used as a feasible rule;
- the H-G1 pass/fail framing;
- G3's plug-in comparison;
- T1/T2;
- the plug-in column of the R2-11 table, which the H0\*(θ0) column replaces.

**Manuscript changes this implies (for Phases 3–4):**
- The paragraph "Empirical plug-in duration matching" (`sdf_paper.tex:532–535`) stays, kept short, as described above, without the α-root claim.
- Remove "plug-in horizon" language from the abstract and introduction.
- The title's "Horizon Selection" still fits: it is the theory of the optimal horizon.
- The replication package needs only the H0\*(θ0) column: mode `e` of `mc_hg1_horizon_variants.R`, or a slim exhibit script.

### Horizon rule (revised 2026-11-29, then refined after the third review) — *superseded by "Pillar 2 decided" above; kept as the record*
- **The method:** a plug-in duration-matched horizon, computed once from each series' data before estimating Ŭ. The specific variant is chosen by **H-G1**, from four candidates:
  - (a) fixed 12.5 years (the oracle in the calibrated designs);
  - (b) the β-based root Ĥ0*(β̂_{U,0}), the current plug-in;
  - (c) a timing-only root of the **α-duration bracket** at the fixed reference θ_ref = (0, 1), pooled over vintages;
  - (d) the same root **per vintage**, H_v.
- **Why not (b) as it stands.** It has a feedback loop (Section 0A, item 6): H0* falls as β rises, and β̂_{U,0} is biased upward under shared shocks, so Ĥ comes out too short. In G3's `u_vc_shared` the bias is +0.049 and the RMSE +36%.
- **Why (c) and (d) are promising.**
  - They do not depend on β̂_{U,0}.
  - The α-sensitivity Σ G_u(0,1)⁻¹ rises in every vintage, so each vintage's root is unique. The β-sensitivity can fall in crash vintages.
  - If the chosen variant depends only on timing and the public path, T1 and T2 shrink to a short remark.
- **Why a plug-in at all.** A fixed horizon fails when deal schedules differ from the calibration: bias −0.16 and −0.38 in R2-11, against +0.007 and +0.020 for the β-based plug-in. The cost is some precision when a fixed horizon happens to be right: RMSE 6–36% higher in G3.
- **H-G1 pass criteria (fixed now, before the run).**
  - The chosen variant keeps |bias| ≤ 0.03 in every (X) design, including the R2-11 schedule-mismatch designs.
  - Among the variants that do, it has the lowest median RMSE relative to the oracle fixed horizon.
  - Ties go to the simpler variant: (c) before (d).
  - If no variant passes, the paper uses (a) with the R2-11 limitation stated, and (b) as a sensitivity check.
- **H-G1 run order and scope (fixed 2026-11-29, before the run; approved by the authors).**
  - (c) runs first. It needs no new code: `empirical.H0.star(ff, c(MKT = 1), param = "Alpha")`.
  - (d) needs per-vintage horizons in the U code, which is new code. It is built **only if (c) fails the bias criterion**. If (c) passes, it is adopted without building (d); this is a scope choice under Section 0A, not a claim that (d) would do worse.
  - (a) and (b) are not rerun. Their draws come from `G1_feasible_unorm_draws.csv`, `G3_plugin_H_draws.csv` and `R211_jcurve_mismatch_draws.csv`, on the same seeds.
  - Designs: the 10 (X) designs of G1 and G3, plus the 6 R2-11 designs. The two `X_fails` designs (`pd_V25_2c`, `pd_V100_2c`) are left out because the criteria do not use them.
  - Same handling as G3: Ĥ is clipped to [5, 20] years, with a fallback to 12.5 if there is no root.
  - The RMSE ratio uses the RMSE of (a) as the denominator in every design, including the R2-11 designs, where 12.5 is not the oracle.
- **H-G1 outcome (run 2026-11-29; detail in Section 2, "H-G1 result").**
  - No pre-registered variant passes. (a) fails under schedule mismatch and at β₀ = 1.5; (b) fails in `u_vc_shared` (feedback) and, within Monte Carlo noise, in `cal_R3b_BO`; (c) and (d) over-correct under strong shared shocks, because the α-bracket root is 1.0–1.4 years longer than the β root at β₀ = 1 (more at β₀ > 1).
  - The registered fallback is (a) fixed 12.5, with the R2-11 limitation stated and (b) as sensitivity.
  - A post-hoc variant, (b1) (one fixed-point step of (b)), passes in all 16 designs and recovers the shock-free horizon. It costs 4–40% RMSE when the schedule matches.
  - On Preqin all rules give the same answer (Ŭ within 0.019).
  - An outside review added (e), the β root at the fixed reference β = 1, and a Path-IV comparison. (e) is efficient but biased at β₀ = 1.5 (−0.080) and under strong shocks; (b1) loses its precision edge over Path-IV. No rule dominates.
  - **Which rule the paper states is decision Q11 (Section 8).** The revised recommendation is (i).
- **Preqin, with variant (b), the β-based plug-in, for now:**

  | Series | Ĥ0* (years) | Ŭ at Ĥ0* (fixed 12.5) | Corrected HAC SE | Score p, β = 1 | QLR set |
  |---|---|---|---|---|---|
  | Buyout EW | 11.50 | 1.251 (1.249) | 0.106 | 0.029 | [0.985, 1.509] |
  | Buyout FW | 11.57 | 1.343 (1.354) | 0.141 | 0.022 | [0.998, 1.672] |
  | VC EW | 12.25 | 1.325 (1.323) | 0.383 | 0.42 | [0.186, 2.321] |
  | VC FW | 11.50 | 1.531 (1.518) | 0.443 | 0.29 | [0.174, 2.733] |

  - The headline moves by at most 0.013.
  - The fixed 12.5 years becomes a sensitivity check.

### Toward an optimal-horizon theory (pillar 2 agenda, slimmed 2026-11-29) — *superseded by "Pillar 2 decided" above; H-G1 done, T1/T2 cut*
- **H-G1 (the only new gate for pillar 2).**
  - Compare variants (a)–(d) above in the 10 (X) designs of G1 and the six R2-11 designs, reusing the G1 and R2-11 seeds. Run order and scope are fixed above.
  - Report bias, RMSE, and the size of the corrected Wald and null-score tests.
  - Pass criteria as above.
- **T1 / T2 (consistency of the plug-in; inference with an estimated horizon).**
  - If the chosen variant depends only on timing and the public path, these become one remark: the horizon is then a function of observables that do not involve the estimated loading, and its estimation error is ignored at first order.
  - Otherwise, add a bootstrap over the plug-in step. That would be the only extra inference object.
  - *H-G1 update:* no timing-only variant passes, so the first branch is gone. But the null-score test holds size with the estimated (b1) horizon in all 16 designs (≤ 4.8%), so the second branch can be a remark backed by that Monte Carlo, with no bootstrap, if Q11 picks (b1).
- **Cut** (Section 0A): T4 (MSE-optimal horizon; Proposition 2(iii) already covers it) and T5 (now the two-sentence P1 check).

### Streamlined paper outline
1. **Introduction.** The public-versus-private valuation opening, a plain-language bridge to cash-flow pricing, then three questions with three answers (the recipe's framing). One estimator family, one horizon rule, one way to read the result.
2. **Model and the finite-pool trap** (Theorem 1).
3. **Estimating risk from pooled cash flows: the main section.**
   - 3.1 Pair products (Theorem 2).
   - 3.2 The optimal horizon: duration-matched compounding (Proposition 2 reorganised as items 1–5 of "Pillar 2 decided", plus the transportability remark).
   - 3.3 What is identified (Proposition A, Section 1B), and how 3.1–3.2 affect it.
   - 3.4 Inference: fixed-b HAC null-score tests and first-step-corrected Wald intervals, all one-dimensional.
4. **Monte Carlo.** One compact exhibit per pillar:
   - finite-pool bias;
   - fixed 12.5 vs the duration match H0*(θ0) across deal schedules and shock levels;
   - the ridge and the curve's coverage.
5. **Empirics.**
   - L2 vs U: the finite-pool effect.
   - Ŭ at 12.5 years, the data's duration match: shared shocks in VC.
   - The trade-off curves and the break-even α with its score set (Table 6 and the figure); r_⊥ as an illustration in the text.
   - Shared shocks vs heterogeneity in VC.
   - The literature map.
6. **Conclusion:** short and simple, with one future-research sentence that includes data-driven horizon selection.

Everything else goes to the supplement (D5).

### Main exhibits (revised 2026-11-29 after the third review)
- **Table 5: the α ≡ 0 estimators only.** One row per series (Buyout EW and FW, VC EW and FW), with five or six columns:
  - L2;
  - U_{v,0};
  - Ŭ at 12.5 years, with its corrected Wald interval and the score p for β = 1;
  - Path-IV;
  - the direct test.

  The note gives the data's duration match per series.
- **Table 6: a compact pillar-3 summary,** four rows (one per series), all in % a year (spec fixed by Q10):
  - ~~r_⊥ with SE~~ (removed by Q13; point estimate in the text);
  - ~~the first-order correlation ρ~~ (removed by Q14: it is local; CV and ρ appear in the text as an illustration at α = 0);
  - the joint minimum (α̂, β̂);
  - β̂(0), equal to Table 5;
  - the local slope dβ/dα at α = 0, per +1% a year;
  - the break-even α (where β̂(α) = 1) with its null-score CI.
- **One figure:** the trade-off curves β(α) with pointwise corrected-Wald bands, marking the α ≡ 0 points and overlaying the published estimates. This merges E-A2 and E-A5.
- **To the supplement (Q12 (1), 2026-11-29):** the horizon-profile figure, marking the data's duration-match range (11.0–14.2 years). The Section 3 plug-in paragraph carries its message in the main text.
- **Main-text float budget (Q12 (1)):**
  1. one Monte Carlo table with three panels, one per question: finite-pool bias; fixed 12.5 vs H0*(θ0) across schedules; curve recovery and band coverage (A-G2);
  2. Table 5;
  3. Table 6;
  4. the trade-off figure with the published points;
  5. the Proposition 2 geometry figure (Panels A–B; Panel C to the supplement).
  - Table 1 is folded into the text (Q12 (2)).
- **Pillar 2 Monte Carlo:** fixed 12.5 against H0*(θ0) across schedules, as panel 2 of the three-panel Monte Carlo table (table in "Pillar 2 decided").
- **To the supplement:** the old joint (α, β) table (seven horizons).

### Fit with the editorial recipe (checked 2026-11-29)
*Source: `jbes_revision_recipe.md`.*

**Verdict: compatible.** The recipe's structure is this plan's storyline in reader-facing words. Six points line up, one target sharpens the scope guard, and three choices need a decision (Q12).

**Where they agree:**

| Recipe | Plan |
|---|---|
| Three questions, in the same order in methods, Monte Carlo and application: (1) what within-vintage pairing fixes; (2) when duration matching helps; (3) what short vintage panels say about market exposure and abnormal performance separately | Pillars 1–3, in the same order (outline above) |
| Fixed 12.5 and a plug-in in **one** duration-matching subsection; one primary specification in the application; full horizon grids in the supplement | Q11: the headline at 12.5, and "Empirical plug-in duration matching" as a short paragraph in Section 3 |
| Inference as a compact final methods subsection | 3.4: one-dimensional fixed-b HAC only |
| One primary Monte Carlo exhibit per question, with question-based headings | "One compact exhibit per pillar" |
| Limitations that change the reading stay beside the text | Buyout borderline; heterogeneity vs shared shocks; first-order residual of the duration match; calendar shocks |
| Conclusion: two short paragraphs, at the level of interpretation | Short conclusion with no details (authors, 2026-11-29) |

**Targets adopted from the recipe** (no conflict; they sharpen Section 0A):
- **Length (revised by the authors, 2026-11-29):** the working length is **near the 40-page cap**, not the recipe's 30–34 pages. Pleasant readability matters more than saving a page, so the text is not compressed until it becomes stilted. The recipe's section budgets below are a guide to proportions, not targets.
- **Section budgets (proportions, scaled to about 40 pages):**

  | Section | Pages |
  |---|---|
  | Introduction | 4–5 |
  | Model and methods | 12–14 (including Proposition A's statement) |
  | Monte Carlo | 5–6 |
  | Application | 6–7 |
  | Conclusion | ½–1 |

- **Abstract:** one paragraph of 120–150 words, in five moves. The current abstract is about 136 words by a rough count.
- **Wording:** the introduction poses three *questions* (the recipe's framing) rather than "three obstacles".
- **The two-fund example:** used once in full, with callbacks at the exhibits.
- **The estimator and inference inventories:** merged into one account of how the main analysis is done.

**Three choices for the authors (Q12):**
1. **Main-text float budget.**
   - The draft has about nine main-text floats: Table 1, the Proposition 2 figure, four Monte Carlo exhibits, the horizon-profile figure, and Tables 5 and 6. The plan's exhibit list would keep about nine.
   - The recipe's rules ("give every exhibit a job"; "if two exhibits do the same job, keep the one that is easier to read"; full horizon profiles in the supplement) and the benchmark papers point to about **five or six**.
   - Proposal:
     - **(i)** one Monte Carlo table with three panels, one per question, replacing four Monte Carlo floats;
     - **(ii)** Table 5 (α ≡ 0 estimators; its U_{v,0}-vs-Ŭ columns are pillar 2's empirical exhibit);
     - **(iii)** Table 6 (pillar 3);
     - **(iv)** the trade-off figure with the published points;
     - **(v)** the Proposition 2 geometry figure (Panels A–B, with Panel C to the supplement).
   - The Preqin horizon-profile figure moves to the supplement; the Section 3 plug-in paragraph carries its message.
2. **Table 1 (the estimator-hierarchy table, `tab:criteria_comparison`).** **Decided 2026-11-29: fold it into the text,** as one account of how the main analysis is done.
3. **How the conclusion ends.** **Decided 2026-11-29: end on cash-flow pricing itself, not on a private-equity question.**
   - JBES is a methods journal, and the application is an illustration. The recipe's "next economic question" follows Massacci. Harding et al. instead close by revisiting the assumption that matters for their method, and that is the better model here.
   - **Paragraph 1:** return to the valuation problem and say what the approach adds, in the order of the three questions.
     - Pairing removes the finite-pool bias.
     - Duration-matched compounding offsets shared-shock bias, and the right horizon is set by the cash flows' duration.
     - Cohort cash flows identify one combination of market exposure and abnormal return precisely; the split comes only from variation in realized market paths across cohorts.
   - **Paragraph 2:**
     - State the scope: an illustration on North American Buyout and VC, and the same tools for any pooled or cohort-grouped cash flows (private credit, infrastructure, real assets, private companies).
     - Give one plain future-research sentence (data-driven horizon selection, time-varying exposures).
     - Close on the general lesson: remove the idiosyncratic noise you can, test for the shared shocks that remain, offset what pooling cannot diversify, and report what the cash flows identify.
   - No PE-specific risk-versus-skill question, no numbers, no mechanisms.

**What this changes in this plan once Q12 is decided:**
- "Main exhibits" above (the horizon-profile figure and the Monte Carlo exhibits);
- Section 0A's "one main-text empirical exhibit per pillar", which for pillar 2 becomes Table 5's U_{v,0}-vs-Ŭ comparison.
- *Done 2026-11-29:* the Phase 3 items on Table 1 and the conclusion are updated (choices 2 and 3).
- *Done 2026-11-29:* choice 1 is decided (five or six floats; the horizon profile goes to the supplement). "Main exhibits" above and Section 0A are updated.

### Refinements after the pillar-3 runs (2026-11-29)
*Source: A-G1 to A-G3, the Q13 validation and step 6 (Section 1B; Section 3, R2-7/R2-8).*
- The three pillars, the headline estimator, the horizon rule (fixed 12.5) and the one-dimensional inference rule **all stand**.
- Three findings change what the paper claims; the rest are local fixes.

**What the paper claims: three changes.**
1. **Pillar 3 now gives the paper its clearest empirical statement.**
   - *Buyout:* the market loading exceeds one unless the abnormal return is at least about half a percent a year (score-set lower bound 0.41% EW, 0.79% FW). The break-even point estimate is 2.3–3.2% a year.
   - This replaces the "Buyout β > 1 is borderline" framing: the score–Wald tension at α = 0 becomes a clean statement conditional on α.
   - *VC:* a unit loading is consistent with any abnormal return above about −3.5% a year; a loading above one needs a clearly negative abnormal return.
   - Where it goes: in words in the abstract (its one scoped empirical sentence), the introduction and the conclusion; with numbers in Sections 3.3 and 5.
2. **The ridge explains only part of the disagreement among published estimates.**
   - At their own α, DLP12 (Buyout and VC) and Boyer et al. lie outside our bands. Only ACGP18 (same vendor, value-weighted) lies inside our FW band.
   - So the text must **not** say published betas differ just because they assume different abnormal returns.
   - The correct statement: part of the disagreement is the α assumption (movement along the curve), part is sample and vendor (the level of the curve). The figure shows both.
3. **Identification strength is local.**
   - CV, and with it ρ, changes with the evaluation point because discounting is nonlinear (the Jacobians move, not the Ŭ weights). Buyout: 1.19/1.49 at α = 0 against 0.71/0.84 at the joint minimum. VC: 0.42/0.41 against 0.68/0.75.
   - "The loading is separable in Buyout but barely in VC" therefore holds at zero abnormal return, not at the joint minima, where the two strategies look alike.
   - The robust (one-dimensional, validated) evidence for the Buyout–VC contrast is the width of the bands and of the break-even score sets.
   - Consequences: the Proposition A draft's data paragraph is reworded (done 2026-11-29); Table 6's ρ column is dropped (Q14, 2026-11-29).

**Pillar 3: further refinements.**

4. **r_⊥ stays theory plus a point illustration** (Q13). The Monte Carlo also shows *how much* better it is determined: its sampling spread is 0.57–0.74 times that of α̂, as Proposition A(b) implies, √(1/(1 + 1/CV²)) at CV ≈ 0.7–0.9.
   - Wording: "pinned down more precisely than the abnormal return, the more so the steeper the ridge". Not "precisely" in absolute terms.
5. **First-order conversions are local.** At α0 = 6% a year, the α ≡ 0 projection moves β by only 69–82% of α0/F̄* (A-G2, D5). So these are first-order approximations and must be labelled as such, or replaced by values read off the curve:
   - the Table 5 note's "total excess-return loading ≈ β + α/F̄";
   - the published-estimates table's implied α + βF̄;
   - Table 6's old β_eq.
6. **Under shared shocks, the curve far from α = 0 inherits a small duration-mismatch bias** (A-G2: −0.045 at α0 = 6% a year with 2c).
   - This belongs in the VC discussion and the figure note.
   - Buyout shows no shared shocks (direct test), so its curve is unaffected.

**Pillar 1: one refinement.**

7. **Theorem 2(c)(ii)** says means are sign-aligned within a vintage and opposed across vintages. S1 found its general claim false, and R2-7 found a realized counterexample from inception dates straddling a crash.
   - Recommendation: keep 2(c)(i), the rank-1 collapse, in the theorem; move (ii) to a supplement remark worded "typically sign-aligned; vintages whose funds start on either side of a crash can violate it".
   - This also shortens Section 3.1.

**Text errors already found** (Phase 4): `sdf_paper.tex:719` repeats the old hard-coded intervals and wrongly says the score tests never reject β = 1.

### Title
The current title, "Cash-Flow Pricing of Non-Traded Assets: Finite-Pool Identification, Horizon Selection, and Inference", covers all three pillars. Identification now spans both the finite-pool result and the identification of risk. **Decided 2026-11-29: keep it** (Q1).

---

## 1B. Pillar 3 in detail: what pooled cash flows identify about risk (direction A, adopted 2026-11-29)

*Status:* the authors chose direction A on 2026-11-29. They rejected two alternatives: a "cost of capital" headline (it repackages pooled IRR/PME) and the cross-strategy "hidden common risk" programme (B).

Later the same day they decided that A is **pillar 3 of the streamlined storyline (Section 1A)**, not the paper's organizing frame. That resolves Q9 as a third option. Where this section speaks of "under A", read "with pillar 3 added".

### Thesis
LP cash flows identify one direction of risk precisely and the other only weakly.
- With a benchmark deflator, each vintage's cash flows pin down the combination α + β·F̄_v. Here F̄_v = J_{v,β}/J_{v,α} is a **deflator-adjusted** excess return, accumulated to each cash-flow date and weighted by the vintage's *signed* discounted cash flows. F_u/G_u averages 0.552%/month over 1985–2021 at β = 1.147, against 0.793 for F_u; the drag of 0.24 ≈ β·E[F²]. Cash-flow weighting lowers it further.
- β can be separated from α only through *cross-vintage variation* in F̄_v. With about 25 overlapping vintages that variation is limited.
- The data therefore deliver three things:
  1. a precisely identified direction;
  2. a trade-off curve β(α);
  3. informative statements about β only under stated limits on α.
- The paper's estimators make this identified set estimable without finite-pool bias (pair products) and without first-order shared-shock bias (duration matching). Scale normalization should keep the cross-vintage weighting that identification needs (to be tested in A-G2).

### Why it is not IRR
IRR and PME summarise an average return. They cannot say how much of it is compensation for risk. Direction A answers three questions they cannot:
- how much LP cash flows can say about risk versus abnormal return;
- where that information comes from (which vintages, which market episodes);
- what assumption on α a statement about β requires, e.g. "β > 1 if and only if α < x% a year".

### Results to establish
**A1. Local identification and the ridge (first order).**
- *Definitions:* let J_v = ∂μ_v/∂(α, β) at θ0 and define the vintage ridge slope F̄_v := J_{v,β}/J_{v,α}.
- *Hessian:* the U_{v,0} Hessian is H = Σ_v w_v J_{v,α}² (1, F̄_v)′(1, F̄_v). It has rank 2 only if F̄_v varies across vintages.
- *Correlation:* the Hessian-implied correlation is corr(α̂, β̂) = −1/√(1 + CV_w²), where CV_w is the J_{v,α}²-weighted coefficient of variation of F̄_v.
- *Trade-off slope:* the curve β(α) has slope dβ/dα = −E_w[F̄_v]/E_w[F̄_v²].
- *Most precisely determined combination (corrected 2026-11-29; Section 0A, item 1):* r_⊥ := α + m_F·β, with m_F := E_w[F̄_v]. In general Var(α̂ + γβ̂) ∝ 1 + (γ − m_F)²/s_F².
- *Combination constant along the valley floor:* α + F̄*·β, with F̄* := E_w[F̄_v²]/E_w[F̄_v] = 1/|slope|. Its variance is (1 + CV²) times that of r_⊥.
- *Values:*
  - F̄* = 0.696 / 0.709 (Buyout EW / FW) and 0.826 / 0.847 (VC EW / FW), in %/month;
  - the scale-free condition number (1+|ρ|)/(1−|ρ|) is 5.2 / 4.3 for Buyout and 20.3 / 19.4 for VC.
  - Never report the raw-unit condition number.
- *First evidence (A-G0, `results/figures_bovc_us_g1/extensions/A0_ridge_check.csv`, at α = 0 and β = β̂_{U,0}):*

  | Series | F̄_v mean (%/month) | F̄_v SD | CV_w | Implied corr(α̂, β̂) | Slope dβ/dα (per 1%/month) |
  |---|---|---|---|---|---|
  | Buyout EW | 0.317 | 0.347 | 1.09 | −0.675 | −1.437 |
  | Buyout FW | 0.273 | 0.345 | 1.27 | −0.620 | −1.410 |
  | VC EW | 0.679 | 0.317 | 0.47 | −0.906 | −1.210 |
  | VC FW | 0.689 | 0.330 | 0.48 | −0.902 | −1.180 |

  - F̄_v ranges over roughly [−0.23, 1.11] in Buyout and [−0.33, 1.96] in VC.
  - The formula −1/√(1 + CV²) reproduces the Hessian-implied correlation exactly.
  - The supplement's sandwich-based correlation at H = 0 is −0.78 to −0.81 for Buyout. That has the same sign and is somewhat stronger, because the sandwich is not the inverse Hessian.
  - VC's α and β are much less separable than Buyout's (CV_w 0.47 vs 1.1–1.3).
- *Note for Table 6:* its β_eq = β̂ + α̂/F̄ uses the sample mean F̄. For the α ≡ 0 *projection*, the right normalization is the valley quantity F̄*. For the *precise combination* it is m_F.

**A2. Misspecified α ≡ 0.**
- To first order, β† ≈ β0 + α0·E_w[F̄_v]/E_w[F̄_v²]. The weights are estimator-specific, so different estimators cross α = 0 at different β. This links to I4 and explains part of the gaps between estimators.
- *First evidence:* for Buyout EW, the joint U_{v,0} fit (α̂ = 0.605%/month, β̂ = 0.362) and the α ≡ 0 fit (1.147) differ by 0.785 in β. A2 predicts 0.605 × 1.437 = 0.869. The observed slope is −1.30 (EW) and −1.33 (FW), against predicted −1.44 and −1.41.

**A3. Identified set and bounds.**
- Under |α| ≤ ᾱ, β lies on the corresponding segment of the curve. To first order that is β(0) ± ᾱ × |slope|.
- Exact statements come from the criterion itself: β̂(α) at each fixed α, with pointwise corrected-Wald bands, and the break-even α with its null-score CI (Q10). *(Replaces the earlier proposal of 2D QLR sets in the Chernozhukov–Hong–Tamer sense, which the third review showed to be inappropriate; Section 0A.)*
- *Example:* Buyout EW, with ᾱ = 2% a year (0.167%/month), gives β(0) ± 0.24.

**A4. What breaks the ridge.** Anything that raises CV_w:
- vintages with very different realized market paths, such as those straddling the crashes of 1986–88, 1997–2002 and 2006–08;
- more vintages;
- regions with different market paths. Europe files exist, but this is **out of scope for this paper** (Section 0A).

Estimator weights also matter:
- Raw horizon compounding reweights vintages by A² and lowers CV_w. That fits the supplement's correlation of −0.99 at H = 15.
- Scale normalization keeps the H = 0 weights and with them the identification strength. *Confirmed in A-G2 (D3) and Proposition A(e).*

**A5. Shared shocks and heterogeneity.**
- Shared shocks shift the level of the identified direction (the bias of U_{v,0}). Ŭ at the duration-matched horizon removes that shift to first order (G1).
- β-heterogeneity turns the curve into a band (G2). Report results under both readings.

### Estimands and exhibits
- **E-A1.** The minimum-variance combination r_⊥ = α + m_F·β. *Point estimate in the text only, no SE (Q13, 2026-11-29).*
- **E-A2 (headline figure).** The trade-off curve β̂(α) over an α grid, with pointwise first-step-corrected Wald bands. Each fixed α is a one-dimensional problem. Its α = 0 point is the current single-factor estimate.
- **E-A3 (decided by Q10).** The **break-even α**, α_be, where β̂(α) = 1: the root of the β-score g_β(α, 1) = 0, not argmin_α Q(α, 1).
  - First order: α_be ≈ F̄*·(β̂(0) − 1), about 2.1% (EW) and 3.0% (FW) a year for Buyout.
  - Inference: invert the one-dimensional null-score test of β = 1 at each fixed α. At α = 0 it is Table 5's test. At β = 1 the deflator stays far from the October 1987 pole (G ≈ 0.78), so the set should be bounded; to be confirmed in A-G3.
  - No α grid in the table (Q10).
- **E-A4.** Identification diagnostics: CV_w and the implied correlation, *in the text only, at zero abnormal return, with the "local" caveat (Q14, 2026-11-29)*; the condition number is dropped. The leave-vintage-block-out influence on the curve (I3) is not pursued (Section 0A scope).
- **E-A5.** A literature map: published (α, β) pairs placed against our curves. The text must say that sample differences shift levels, not only positions on the curve.

### Estimation and inference
*Revised 2026-11-29; Section 0A.*
- **Criterion:** two-step Ŭ over (α, β), at H = 12.5 years (Q11). U_{v,0} and L2 serve as comparisons.
- **Inference:** one-dimensional only.
  - The curve uses pointwise first-step-corrected Wald bands at each fixed α.
  - The α ≡ 0 slice keeps D4's rule.
  - The break-even α comes from inverting the null-score test of β = 1 at each fixed α, using the β-score (Q10).
  - No 2D QLR, and no Chernozhukov–Hong–Tamer framing.

### Gates for direction A
- **A-G0 (done 2026-11-29).** First-order check on the data. Results are in the A1 table; code `results/exploratory/A0_ridge_check.R`.
- **A-G1. Theory.** *Drafted and verified 2026-11-29* (`2025 sdf paper/tex/drafts/prop_A_draft.tex`, which compiles standalone: Part 1 is the main-text block for Section 3.3, Part 2 the supplement proof).
  - **Proposition A** ("Identification geometry of pooled cash-flow pricing") has five parts:
    - (a) the curvature decomposition Q(θ0+Δ) = κ[(Δα + m_F Δβ)² + s_F² Δβ²]; the Hessian is nonsingular if and only if s_F² > 0;
    - (b) r_⊥ = α + m_F·β minimizes the curvature-metric variance of α + γβ, and ρ = −sign(m_F)/√(1+CV²);
    - (c) the trade-off curve passes through θ0 with slope −1/F̄*; α + F̄*β is constant along it, with variance (1+CV²) times that of r_⊥;
    - (d) the α ≡ 0 projection β†(0) = β0 + α0/F̄*; the break-even α (β†(α_be) = 1, the β-score), with β0 > 1 ⟺ α0 < α_be and α_be ≈ F̄*(β†(0) − 1);
    - (e) **new:** with θ_ref = θ0, Ŭ_{v,H} has the inception weights at every H, so the geometry of (a)–(d) is the same as U_{v,0}'s; raw U_{v,H} reweights by A² and changes CV.
  - **Remark A.1** covers two caveats: (i) shared shocks add curvature proportional to c_v, so slope and break-even α are computed from the estimated curve; (ii) the α-score at β = 1 differs from α_be by (s_F²/m_F)(β* − 1), so it is not reported.
  - **Algebra check:** all closed forms were confirmed on a random exact quadratic (decomposition, correlation, argmin at m_F, slope, variance ratio, projection, break-even, α-score difference).
  - **Data check** (`results/exploratory/A1_propA_check.R` → `extensions/A1_propA_check.csv`; first-order predictions from J_v with criterion-specific weights, compared with the actual sample criteria):

    | Series | Ŭ_{12.5} local slope: estimated / first order | Break-even α (% a year): profile root / first order | CV: U_{v,0} / Ŭ_{12.5} / raw U_{v,12.5} |
    |---|---|---|---|
    | Buyout EW | −1.243 / −1.401 | 2.34 / 2.13 | 1.09 / 1.19 / 0.61 |
    | Buyout FW | −1.268 / −1.315 | 3.19 / 3.23 | 1.27 / 1.49 / 0.71 |
    | VC EW | −1.155 / −1.195 | 3.39 / 3.24 | 0.47 / 0.42 / 0.27 |
    | VC FW | −1.125 / −1.152 | 5.58 / 5.40 | 0.48 / 0.41 / 0.25 |

    - For Ŭ, the first-order slope is within 2–11% of the estimated curve's local slope, and the first-order break-even α within a quarter of a point a year (largest gap 0.21). For U_{v,0} the slope gap is 13–21%.
    - Raw compounding cuts CV by 43–48%. Scale normalization keeps it within −14% to +17% of U_{v,0}'s. The reference is β̂_{U,0}, not θ0, so Ŭ's weights are not exactly q_v in the sample.
    - **The correlation from the sample Hessian differs from the first-order ρ.** The gap is up to 0.18 in Buyout, and in VC Ŭ it is −0.70 against −0.92: shared-shock curvature (Remark A.1(i)), plus residual terms at α = 0.
    - Hence **Table 6's "implied correlation" is defined as Proposition A's first-order ρ = −1/√(1+CV²)** at the Ŭ weights, labelled "first-order identification strength". It is neither the sample-Hessian nor the sandwich correlation.
    - The scale-free condition number is a monotone function of ρ, so it can go to a table note.
  - The authors still need to review the draft before it goes into Section 3.3 (Phase 3).
- **A-G2. Monte Carlo: specification and criteria FIXED 2026-11-29, before any A-G2 run.** The earlier proposal is superseded. In the paper this is a validation exhibit (panel 3 of the Monte Carlo table), never a gate.
  - **Cells (8).** All have β0 = 1, σ = 0.130 a month (Buyout), 15 deals per fund, and a 5-year investment period with holdings up to 11.5 years.

    | Factor | Levels |
    |---|---|
    | True abnormal return α0 | 0 or +0.5%/month (6% a year) |
    | Shared vintage shock (log-s.d.) | 0 or 0.306 ("2c") |
    | Panel | V = 25: the Buyout calendar (`mc.data.shape("BO")`, 383 funds, 1985–2010) on the historical path. V = 100: consecutive vintages 1906–2005, 15 funds each (Buyout's average pool), on factor paths resampled i.i.d. from 1967–2021 (as `v_V100_*`). |

  - **Draws:** 500 per cell, seeds 1–500 in every cell.
    - Precision: the MC SE of a bias is at most 0.18/√500 ≈ 0.008 (the worst G1 RMSE among comparable cells), and of a 95% coverage rate about 1 point.
    - Built-in check: the cells (α0 = 0, no shock, V = 25) and (α0 = 0, 2c, V = 25) are the G1 designs `core_BO` and `m4_shared2`. For seeds 1–300, Ŭ at α = 0 must reproduce G1's `Utwo.H125` to numerical precision.
  - **Estimator, as decided in Q10/Q11.**
    - First step: β̂_{U,0} at α ≡ 0. The reference is θ_ref = (0, β̂_{U,0}), fixed across α.
    - Two-step Ŭ_{v,12.5}, profiled over β at each fixed α.
    - Tests: the first-step-corrected fixed-b HAC test, and the null-score test of β = 1 at fixed α.
  - **Design fact (measured before fixing the criteria; four draws per cell; no estimates looked at).**
    - The duration match at the truth, H0*(θ0), is 12.6–13.2 years (V = 25) and 11.6–12.5 years (V = 100) at α0 = 0.
    - At α0 = +0.5%/month it is 11.7–12.2 and 10.9–11.6 years: about a year shorter, as Proposition 2 predicts for a higher discount rate.
    - So in the two (α0 = +0.5%, 2c) cells the fixed 12.5 is a mismatched horizon. Those cells are **evaluated twice:** at 12.5 (reported as the horizon-transportability effect) and at the infeasible H0*(θ0) (the β root at θ0), which tests pillar 3 with a matched horizon.
  - **Binding criteria (decide A-G4).** In each cell, using H0*(θ0) in the two mismatched cells:
    - **B1 (curve recovery):** |mean(β̂(α0)) − β0| ≤ 0.03.
    - **B2 (break-even inference):** the null-score test of β = 1 at α = α0 rejects in at most 7.5% of draws. Since α_be = α0 when β0 = 1 (Proposition A(d)), this is exactly non-coverage of the break-even CI.
  - **A-G4 rule (replaces the earlier one):**
    - If B1 and B2 pass in all 8 cells, Section 3.3 (Proposition A), the trade-off figure and the break-even statement go in the main text.
    - If either fails in a **no-shock** cell, the pillar-3 machinery itself fails. Proposition A becomes a short remark and the curve goes to the supplement.
    - If they fail **only in 2c cells**, pillar 3 stays in the main text, with the shared-shock failure stated next to the figure as a limitation (VC has shared shocks).
  - **Reported, with consequences fixed now:**
    - **D1, band coverage:** coverage of the pointwise corrected-Wald band at α0 (approximate by D4). If it is below 85% in a cell, the figure note says so.
    - **D2, slope accuracy:** the median ratio of the estimated curve's local slope at α0 (central difference ±0.05%/month) to the first-order −1/F̄*. The first order uses each draw's vintage-pool J_v at θ0 with Ŭ weights. If the median falls outside [0.85, 1.15] in any cell, Remark A.1(i) quotes the Monte Carlo range instead of "within 2–11%".
    - **D3, scale normalization (Proposition A(e)):** the medians of CV(Ŭ)/CV(U_{v,0}) and CV(raw U_{v,12.5})/CV(U_{v,0}), all from J_v at θ0 with their own weights.
      - Prediction: about 1 for Ŭ in the α0 = 0 cells, where θ_ref ≈ θ0, and below 1 for raw U.
      - If Ŭ's ratio falls outside [0.8, 1.2] in an α0 = 0 cell, part (e) gets a finite-sample qualifier in the text.
      - In the α0 = +0.5% cells θ_ref ≠ θ0, so the ratio is reported only.
    - **D4, break-even estimate:** the bias of α̂_be (the profile root of β̂(α) = 1) against α0, the CI length, and the share of bounded CIs. The CI comes from inverting the score test on a grid of α0 ± 1%/month in steps of 0.025%/month.
    - **D5, α ≡ 0 projection (Proposition A(d)):** in the α0 = +0.5% cells, mean β̂(0) against β0 + α0/F̄*(θ0).
  - **Runtime** (measured): one criterion evaluation takes 0.5–0.8 ms at V = 25 and 2.3 ms at V = 100. About 1,000 evaluations per draw gives an estimated 10–15 minutes on 10 workers.
- **A-G2 result (run 2026-11-29; `simulation/mc_ag2_pillar3.R` → `results/mc_extensions/AG2_pillar3.csv`, `AG2_pillar3_draws.csv`; logs gitignored).**
  - **Built-in checks pass:** β̂_{U,0} and Ŭ at α = 0 reproduce G1 to 5·10⁻¹⁵; the profile optimizer agrees with `fit.u.norm` to 6·10⁻⁸.
  - **All binding criteria pass in all 8 cells** (500 draws each; MC SE of the bias 0.002–0.008).

    | Cell (α0 %/month, shock, V) | Horizon | B1 bias of β̂(α0) (RMSE) | B2 score rejection at (α0, 1) | D1 Wald coverage | D2 slope ratio | D3 CV ratio Ŭ/U0; raw/U0 |
    |---|---|---|---|---|---|---|
    | 0, none, 25 | 12.5 | −0.002 (0.080) | 0.8% | 96.0% | 1.002 | 0.99; 0.72 |
    | 0, 2c, 25 | 12.5 | −0.013 (0.177) | 1.4% | 91.4% | 0.968 | 1.04; 0.70 |
    | 0.5, none, 25 | 12.5 | −0.003 (0.084) | 2.8% | 96.4% | 1.009 | 1.20; 0.69 |
    | 0.5, 2c, 25 | **H0\*(θ0), 11.9** | **−0.027** (0.190) | 3.0% | 91.0% | 0.994 | 1.20; 0.68 |
    | (same cell) | 12.5 (transportability) | −0.045 (0.191) | 3.2% | 91.2% | 1.001 | 1.22; 0.67 |
    | 0, none, 100 | 12.5 | +0.001 (0.035) | 4.0% | 93.2% | 1.001 | 1.00; 0.60 |
    | 0, 2c, 100 | 12.5 | −0.022 (0.092) | 5.2% | 91.8% | 0.967 | 1.08; 0.59 |
    | 0.5, none, 100 | 12.5 | +0.001 (0.039) | 5.2% | 92.6% | 1.005 | 1.20; 0.57 |
    | 0.5, 2c, 100 | **H0\*(θ0), 11.5** | **−0.014** (0.099) | 5.0% | 91.6% | 0.970 | 1.21; 0.59 |
    | (same cell) | 12.5 (transportability) | −0.044 (0.106) | 6.4% | 89.4% | 0.982 | 1.23; 0.56 |

  - **The A-G4 outcome under the fixed rule: pillar 3 goes in the main text** (Section 3.3 with Proposition A, the trade-off figure, and the break-even statement).
    - The closest call is (0.5, 2c, 25) at H0\*(θ0): −0.027 against 0.03, about 0.4 MC SEs inside the bar.
  - **The reported checks, with their pre-fixed consequences.**
    - D1: band coverage is 89.4–96.4%, never below 85%, so the figure note needs no coverage warning.
    - D2: the slope ratio is 0.967–1.009, inside [0.85, 1.15], so Remark A.1(i) stands. The MC slope at the true α is within 3.3% of the first order.
    - D3:
      - In the α0 = 0 cells, Ŭ/U0 is 0.99–1.08, inside [0.8, 1.2], so Proposition A(e) needs no finite-sample qualifier.
      - Raw compounding cuts CV by 28–44% in every cell.
      - In the α0 = +0.5% cells, θ_ref ≠ θ0 and Ŭ/U0 is 1.20–1.23 (reported only).
    - **D4, the break-even estimate.**
      - Its error is −0.48 to +0.01% a year (median −0.48 to +0.00). The curve crosses 1 within ±12% a year in at least 97.4% of draws; it crosses more than once in at most 3.8%.
      - The median CI length is 3.9–6.3% a year at V = 25 without shocks, 13–16% with 2c, 1.2% at V = 100 without shocks and about 4% with 2c.
      - **The score set is often unbounded below.** It reaches the α0 − 12%-a-year edge in 14–47% of draws, against 1–18% at the upper edge. The exception is V = 25 with 2c at α0 = 0, which reaches both edges about equally (47% and 48%).
      - 6–15% of sets have several pieces. This mirrors the β score sets, which are unbounded above (Q8). Coverage is unaffected, because B2 measures the full set.
    - **D5, the α ≡ 0 projection.** At α0 = 6% a year the actual shift β̂(0) − β0 is 82% (V = 25) and 69% (V = 100) of the first-order α0/F̄* in the no-shock cells. The curve flattens away from α0, while its local slope at α0 matches the first order (D2).
      - Consequence: Proposition A(d)'s projection formula is local. The text says so, and Table 6 reads values off the estimated curve, as decided.
  - **Transportability (pillar 2), as anticipated.** At fixed 12.5 the curve at α0 = 6% a year under 2c is biased by −0.045 (V = 25) and −0.044 (V = 100), against −0.027 and −0.014 at the matched horizon. The paper can say that, under shared shocks, the curve far from α = 0 inherits a small duration-mismatch bias. On Preqin the duration match moves by at most 0.8 years along the ridge (P1).
  - **Implementation fix.** The first run's break-even root used secant steps, which diverged in 1–7 V = 100 draws (values up to +564% a year).
    - It was replaced by a bracketed search along the curve over α0 ± 12% a year, followed by uniroot.
    - The rerun reproduces every other column exactly (difference 0). The first log is kept as `AG2_pillar3_run1_secant.log`.
  - **Proposed for A-G3 (reporting the break-even set).** Report the full score set as in Q8, which may be one-sided or have islands, and highlight its connected piece containing α̂_be.
    - The informative end for Buyout is the lower end of that piece: β = 1 is rejected in favour of β > 1 for α below it.
    - When the A-G3 code is written, add a check of the main piece's coverage on the V = 25 cells. The MC stored only the full set's bounds.
- **A-G3 result (run 2026-11-29).**
  - **Files.**
    - `r_project/results/pillar3_exhibits.R` computes everything and writes `results/figures_bovc_us_g1/pillar3/pillar3_summary.csv` and `pillar3_curves.csv`.
    - `r_project/results/pillar3_figure.R` draws `figure_tradeoff.pdf` and writes the draft `table_pillar3.tex`.
  - **Checks:** β̂(0) equals Table 5 to 5·10⁻⁸, the score p-value of β = 1 at α = 0 matches exactly, and the Wald p-value matches to 9·10⁻⁸ (against `P1_plugin_H_empirical.csv`, fixed-12.5 rows).

    | Series | β̂ at α = 0 | Local slope per +1% a year (first order) | Break-even α (% a year) | Break-even score set (% a year) | ρ at α = 0 (at joint min.) | Joint minimum (α % a year, β) | r_⊥ (% a year) [sandwich SE] |
    |---|---|---|---|---|---|---|---|
    | Buyout EW | 1.249 | −0.104 (−0.117) | 2.34 | [0.41, 9+] | −0.64 (−0.82) | (6.64, 0.53) | 9.8 [0.7] |
    | Buyout FW | 1.354 | −0.106 (−0.110) | 3.19 | [0.79, 9+] | −0.56 (−0.77) | (5.81, 0.70) | 9.4 [1.0] |
    | VC EW | 1.323 | −0.096 (−0.100) | 3.39 | [−3.52, 9+] | −0.92 (−0.83) | (−4.55, 1.75) | 6.0 [2.4] |
    | VC FW | 1.518 | −0.094 (−0.096) | 5.58 | [−3.70, 9+] | −0.92 (−0.80) | (−5.11, 1.97) | 6.4 [2.6] |

  - **The headline (Buyout).** The curve crosses a unit loading at an abnormal return of 2.3% (EW) or 3.2% (FW) a year.
    - The score test rejects β = 1 in favour of β > 1 for every abnormal return below 0.4% (EW) or 0.8% (FW) a year.
    - So Buyout's loading exceeds one unless its abnormal return is at least about half a percent a year, and the point estimate puts the break-even at 2–3%.
    - The set is bounded below and runs past the +9% grid limit above. It is one piece in all four series, so the "main piece" rule proposed after A-G2 has no bite here.
    - The Monte Carlo add-on for main-piece coverage was therefore skipped (Section 0A); coverage equals B2's, which passed.
  - **The headline (VC).** A unit loading is consistent with the data for any abnormal return above about −3.5% a year. A loading above one is supported only with a clearly negative abnormal return.
  - **All four joint fits are interior,** VC included. The joint minima sit far along the ridge: high α and low β in Buyout, low α and high β in VC.
  - **Identification strength depends on where it is evaluated** (a new finding).
    - Proposition A's CV is 1.19/1.49 (Buyout) at α = 0 but 0.71/0.84 at the joint minimum; for VC it is 0.42/0.41 against 0.68/0.75.
    - The Jacobians drive this, not the Ŭ weights: with unit weights Buyout EW's CV is 1.28 at α = 0 against 0.57 at the joint minimum.
    - The cause is nonlinear discounting: each vintage's ridge slope F̄_v depends on θ.
    - Proposition A is local, so the text must say that identification strength is parameter-dependent. The draft Table 6 reports ρ at α = 0 (Table 5's point) and gives the joint-minimum values in the note.
  - **r_⊥ is fragile** (decision Q13).
    - Its sandwich SE is two-dimensional and not validated in the Monte Carlo.
    - For VC the sandwich correlation of (α̂, β̂) is *positive* (+0.44/+0.69), although the curvature correlation at the joint minimum is negative (−0.64/−0.51). The 2D score covariance on 23 vintages rotates the ellipse.
    - m_F itself depends on the evaluation point (Buyout EW: 0.49%/month at the joint minimum, 0.30 at α = 0), so "the" precise combination is local too.
  - **Published points against our pointwise (approximate) bands, at each study's own α.**
    - Outside: DLP12 Buyout (1.31, below our 1.69–1.78), Boyer et al. (1.775, above our 1.25–1.35), and DLP12 VC (2.73, just above the FW upper band, 2.70).
    - ACGP18, the same vendor and a value-weighted PME, lies **inside our FW band** for Buyout (1.25 against [0.53, 1.29]) but not the EW band, and inside both VC bands.
    - Reading: sample and vendor differences shift levels; the same-vendor, value-weighted study matches the FW curve.
  - **Figure** (`figure_tradeoff.pdf`; preview checked).
    - x-ranges from the Q10 rule: Buyout [−6%, +8%], VC [−14%, +4%].
    - Colours #2F6DB5 / #C26A00, plus solid/dashed. The paper's navy #1F4E79 failed the palette checker (lightness and chroma); this pair passes all checks with CVD ΔE 23.0.
    - **Note to carry in the caption:** the bands are pointwise corrected-Wald bands, approximate per D4. Table 6's score set carries the inference; at α = 0 the Buyout EW band still covers 1 although the score test rejects (Table 5's score–Wald gap).
  - **Draft Table 6** (`table_pillar3.tex`) compiles. With 9 columns it is one line too wide, which goes to the exhibit build (step 7). It carries r_⊥ with a dagger until Q13 is decided.
- **A-G3. Empirics.** E-A1 to E-A5 for Buyout and VC, EW and FW, as Table 6 plus the one trade-off figure.
- **A-G4. Decision gate.**
  - *Revised 2026-11-29:* the gate now decides how much pillar-3 material goes into the main section, not whether to rebuild the paper.
  - **The rule is fixed in A-G2 above (2026-11-29).**
    - If B1 and B2 pass in all cells, pillar 3 goes in the main text.
    - If they fail in a no-shock cell, it shrinks to a remark, with the curve in the supplement.
    - If they fail only in 2c cells, it stays in the main text with the limitation stated.

### How A fits the earlier ideas (Section 11)

| Idea | Under A | Status |
|---|---|---|
| I1 Discount-rate headline | Becomes E-A1, the identified direction. It is presented as the identified combination, not as a "cost of capital". Use F̄*, not the sample mean F̄. | Absorbed |
| I2 QLR sets | Dropped after the third review: invalid in 2D, and in 1D the corrected sets nearly equal the Wald intervals (Section 0A). | Dropped |
| I3 Block-then-aggregate | Repurposed as "what breaks the ridge": blocks with different F̄_v. Under homogeneity, their curves intersect at (α, β); if they do not intersect, that signals heterogeneity. | Repurposed |
| I4 Ŭ − Path-IV contrast | Under A2, estimators with different weights cross α = 0 at different β, so the contrast also carries (weak) information on α. The Buyout gaps (−0.046, +0.140) may reflect α ≈ 0.6%/month rather than heterogeneity. | Repurposed |
| I5 Duration matching per vintage | Part of the pillar-2 horizon agenda: T3, a less noisy plug-in (Section 1A). | In agenda (T3) |
| I6 Vintage risk (ICC) | Belongs to direction B. One descriptive sentence at most. | Dropped |
| I7 Data-driven Path-IV instruments | An optional precision gain for Path-IV. | Deferred |
| B Hidden common risk across strategies | Rejected by the authors on 2026-11-29. | Dropped |
| C General theory of nonlinear present-value estimation | A1 holds for any method that uses pooled cash flows and a path-based deflator, so the paper states it generally. Re-estimating other methods (e.g. GPME) is deferred. | Partly absorbed |

### How A fits the original plan

| Plan element | Under A |
|---|---|
| Finite-pool theory and pair products (Theorems 1–2) | **Stays.** They are what makes the identified set estimable without bias. |
| D1 headline estimator | **Stays:** two-step Ŭ at H = 12.5 years (Q11). Pillar 3 adds E-A1 to E-A3 *next to* the α ≡ 0 estimate. |
| D2 "α ≡ 0 is a total loading" | **Complemented.** The α ≡ 0 estimate stays a main result, read as one point on the curve (E-A2). |
| D3 main table | **Split** per Section 1A, "Main exhibits": Table 5 (α ≡ 0 estimators only) and Table 6 (β̂(0), the local slope, the break-even α and its score set, the joint minimum; Q10, Q13, Q14), plus one trade-off figure. All built in step 7. |
| D4 inference (score tests plus Wald intervals) | **Stays for the α ≡ 0 slice.** It adds pointwise Wald bands along the curve and the break-even α with its null-score CI (Q10). No QLR. |
| D5 supplement moves | **Reversed for joint (α, β) material,** which becomes central. The 2D Path-IV AR figure stays out, replaced by the trade-off figure (QLR was dropped, Section 0A). Path-CUE stays dropped. |
| G1, G2, G3, score-set check, R2-11 | **All results stand.** They concern the α ≡ 0 slice estimator, which stays in the paper. The horizon rule is a plug-in duration match, with the variant chosen by H-G1 (Section 1A). |
| R2-1 to R2-11 text fixes | **Stay,** except R2-5, which A absorbs: the powerless 2D AR test is replaced by A's analysis. |
| S1–S14, Phase 5 hygiene | **Stay.** |
| Q1 title | **Keep the current title** (Section 1A). |

### Paper architecture
The architecture proposed here at first, with A as the frame, is **superseded** by the streamlined outline in Section 1A. Pillar 3 occupies Section 3.3 there, plus one Monte Carlo exhibit and the empirical curve and bounds.

### Risks
- **Part of A is a negative result.** Referees may read "β is not identified" as a weakness. The framing must lead with what *is* identified and with the practical mapping from α to β.
- **First-order formulas can mislead far from θ0.** G2 showed the first-order heterogeneity formula failing at large dispersion. The exhibits must therefore use the criterion-based sets; the formulas are for intuition.
- **Space.** New theory, Monte Carlo and exhibits must fit in 40 pages, so the D5 cuts become mandatory.
- **Time.** Weeks, not days.

---

## 2. Validation gates (run before rewriting the text)

### G1. Test the feasible Ŭ in the Monte Carlo
**Problem.**
- The Monte Carlo normalizes at the true β. `fit.u.norm` defaults to `ref = c(MKT = 1)` (`r_project/helper/jive_pathiv_extensions.R:351`), called at `r_project/simulation/mc_extensions.R:98`, and every A1 design has β₀ = 1.
- The data use the two-step reference β̂_{U,0}.
- The horse-race table reports no rejection rates for Ŭ.

**Tasks.** *(Done 2026-11-29; see "G1 result".)*
- [x] Add a two-step option: for each draw, first estimate β̂_{U,0}, then fit Ŭ with `ref = β̂_{U,0}`. Keep the fixed-reference fit for comparison.
- [x] Run every A1 design with the two-step option:
  - `core_BO`, `core_VC`, `het_time`;
  - `m4_shared`, `m4_shared2`, `m4p_shared2`, `u_vc_shared`;
  - the calendar design `cal_R3b_*`;
  - Design A′ at V = 25 and V = 100.
- [x] Add at least one design with β₀ ≠ 1, so that the fixed reference (0, 1) is not the truth. `m7_beta2` already exists; consider also β₀ = 1.5 with shared shocks.
- [x] Report Ŭ at H = 10, 12.5 and 15. For each, give bias, SD, RMSE, and the 5% rejection rate of the fixed-b HAC Wald test and of the null-score test.
- [x] Check whether SEs that ignore the first step are adequate. If they are not, use a stacked or delta-method SE.
- [x] On the data, compute two-step SEs and null-score p-values for β = 1 for Ŭ_{12.5}. So far these exist only for raw U_{v,12.5} (FW lag-0 score p = 0.097) and for the reference-1 fit.
- [ ] *(Moved to Phase 3 exhibits, R2-3; the G1 run is done.)* Add raw U_{v,12.5} and U_{v,15} as columns in the horse-race table (`results/make_upgraded_exhibits.R` → `exhibits_v2/table_mc_horse_race.tex`). They were computed but left out (R2-3).

**Proposed pass criteria** (fix these before running, not after):
- (i) Two-step Ŭ_{12.5} has |bias| ≤ 0.03 in every design where (X) holds, including the β₀ ≠ 1 design.
- (ii) Its RMSE is no worse than U_{v,0}'s in the designs without shared shocks.
- (iii) Its Wald rejection rate is:
  - ≤ 8% in the designs without shared shocks (`core_BO`, `core_VC`, `het_time`, `m7_beta2`). For comparison, U_{v,0} gets 4.6% / 6.4% in the cores.
  - ≤ 10% in the independent shared-shock designs (`m4_shared`, `m4_shared2`, `u_vc_shared`, and the new β₀ = 1.5 shared-shock design).
  - ≤ 15% in the persistent and calendar designs (`m4p_shared2`, `cal_R3b_BO`), where strong cross-vintage dependence at V = 25 is hard for a plug-in test. Report these next to the Path-IV AR test (2.7% / 6.0%) and the inception AR test (12.7% / 19.2%) in the same designs. The Path-IV numbers show the 10% bar is attainable, so 15% is a concession to plug-in Wald, not a ceiling for every test.

**If G1 fails:** the headline reverts to U_{v,0} (D1), and Ŭ is reported as a robustness check. *(Pre-registered rule. G1 did fail, and the authors chose Q7 (b) instead; see "G1 result".)*

### G1 result (run 2026-11-29)
*Code:* `r_project/simulation/mc_g1_feasible_unorm.R` (uncommitted at the time of the run) and `r_project/results/empirical_g1_unorm.R`.
*Outputs:* `results/mc_extensions/G1_feasible_unorm.csv` (summary), `G1_feasible_unorm_draws.csv` (per draw), `G1_feasible_unorm.log`, and `results/figures_bovc_us_g1/extensions/G1_empirical_unorm.csv`.
*Reproduction check:* the script reuses A1's seeds. U_{v,0}, the oracle Ŭ_{12.5} and Path-IV reproduce A1's bias and RMSE to the reported digits; for example, `u_vc_shared` gives +0.249/0.406, −0.012/0.259 and +0.033/0.358.

**Monte Carlo: two-step Ŭ_{12.5}**

| Design | β₀ | U_{v,0} bias / RMSE | Ŭ oracle bias | **Ŭ two-step bias / RMSE** | Wald HAC (corrected) | Null-score HAC (corrected) | U_{v,0} Wald |
|---|---|---|---|---|---|---|---|
| core_BO | 1 | −0.003 / 0.088 | +0.001 | +0.001 / 0.080 | 4.0% (4.0%) | 1.0% (0.7%) | 5.3% |
| core_VC | 1 | −0.014 / 0.114 | −0.005 | −0.005 / 0.107 | 5.3% (6.0%) | 2.7% (2.3%) | 6.7% |
| het_time_BO | 1 | −0.014 / 0.084 | −0.009 | −0.009 / 0.081 | 3.7% (4.0%) | 3.7% (3.0%) | 4.0% |
| m7_beta2 | 2 | +0.001 / 0.097 | +0.002 | +0.004 / 0.094 | 7.3% (7.3%) | 1.0% (1.0%) | 7.3% |
| m4_shared | 1 | +0.038 / 0.133 | −0.002 | −0.001 / 0.114 | 5.7% (6.0%) | 1.0% (1.3%) | 7.0% |
| m4_shared2 | 1 | +0.137 / 0.251 | −0.007 | −0.007 / 0.177 | 7.0% (8.7%) | 2.3% (1.3%) | 11.0% |
| u_vc_shared | 1 | +0.249 / 0.406 | −0.012 | −0.013 / 0.268 | **12.4% (13.2%)** | 2.0% (1.6%) | 20.8% |
| b15_shared2 | 1.5 | +0.059 / 0.222 | −0.037 | **−0.040** / 0.205 | 9.7% (**11.3%**) | 1.0% (1.0%) | 8.0% |
| m4p_shared2 | 1 | +0.116 / 0.319 | −0.012 | −0.007 / 0.276 | 13.0% (13.7%) | 4.3% (3.0%) | 15.3% |
| cal_R3b_BO | 1 | +0.108 / 0.414 | +0.013 | +0.024 / 0.391 | **27.2% (26.8%)** | 6.4% (5.6%) | 32.8% |
| Design A′, V = 25 | 1 | +0.304 / 0.456 | +0.289 | +0.317 / 0.471 | 59.2% (57.6%) | 16.8% (18.0%) | 61.2% |
| Design A′, V = 100 | 1 | +0.283 / 0.308 | +0.279 | +0.296 / 0.324 | 84.0% (77.5%) | 48.0% (64.0%) | 81.5% |

**Against the pass criteria fixed before the run** (bold cells above are the failures):

- **(i) |bias| ≤ 0.03 in every design where (X) holds.**
  - Passes in 9 of 10. Fails in `b15_shared2` (−0.040; the oracle gives −0.037).
  - With β₀ = 1.5, the zero-bias horizon is shorter than 12.5 years: bias is +0.015 at 10 years and −0.112 at 15. That fits Proposition 2(i): the root shrinks as the return rate rises.
- **(ii) RMSE no worse than U_{v,0} without shared shocks.** Passes in all 4 designs (e.g. 0.080 vs 0.088).
- **(iii) Wald rejection ≤ 8% / 10% / 15%.**
  - Passes in all 4 designs without shared shocks (4.0–7.3%), in `m4_shared` and `m4_shared2`, and in `m4p_shared2` (13.7% against a bar of 15%).
  - Fails in `u_vc_shared` (13.2%), in `b15_shared2` (11.3% corrected; 9.7% uncorrected) and in `cal_R3b_BO` (26.8%).

**Verdict as pre-registered: G1 fails.** It fails (i) in one design and (iii) in three. The pre-registered fallback is the U_{v,0} headline.

**But the fallback fails the same checks by wider margins:**
- U_{v,0}'s Wald test rejects 20.8% in `u_vc_shared` and 32.8% under calendar shocks.
- Its bias is +0.04 to +0.25 in every shared-shock design.
- The failures are about plug-in Wald inference under strong shared or calendar shocks, which affects every quadratic estimator.

This decision belongs to the authors (Q7).

**Other findings:**
- **Feasible ≈ oracle in the Monte Carlo.** Bias differs by ≤ 0.011 and RMSE by ≤ 0.009. This holds even in `m7_beta2`, where the fixed reference (0, 1) is wrong (bias +0.002 fixed vs +0.004 two-step). So R2-1's reference problem is not a Monte Carlo problem. The reference's large effect in the data at H = 5 (0.2–0.4) points to vintage heterogeneity, which makes G2 more important.
- **The first-step correction is immaterial.** SE/SD is unchanged (e.g. 0.80 → 0.80 in `core_BO`), and corrected rejection rates move by ≤ 1.6 points. The uncorrected SE is adequate.
- **The null-score fixed-b HAC test controls size in all 10 designs where (X) holds** (0.7–5.6% corrected). It is conservative, often at 1–3%. It is the only procedure that would pass (iii) everywhere.
- **Ranking:**
  - Ŭ two-step beats Path-IV in RMSE in 9 of 10 (X) designs; Path-IV wins only in `core_BO`, 0.076 vs 0.080.
  - Raw U_{v,12.5} still beats Ŭ in `u_vc_shared` (0.252 vs 0.268) and `cal_R3b_BO` (0.361 vs 0.391), and ties in `m4p_shared2`.

**Data: two-step Ŭ_{12.5}** (`G1_empirical_unorm.csv`; first-step-corrected values in brackets)

| Series | Ŭ_{12.5} | SE HAC | SE iid | β = 1: Wald HAC p | β = 1: lag-0 Wald p | β = 1: null-score HAC p |
|---|---|---|---|---|---|---|
| Buyout EW | 1.249 | 0.093 [0.101] | 0.112 [0.122] | 0.058 [0.077] | 0.035 | 0.039 [0.023] |
| Buyout FW | 1.354 | 0.122 [0.136] | 0.146 [0.161] | 0.044 [0.063] | 0.024 | 0.023 [0.015] |
| VC EW | 1.323 | 0.390 [0.381] | 0.236 [0.231] | 0.509 [0.501] | 0.185 | 0.538 [0.419] |
| VC FW | 1.518 | 0.448 [0.434] | 0.273 [0.265] | 0.366 [0.352] | 0.071 | 0.451 [0.292] |

- **The two tests disagree on Buyout.** The corrected Wald test does not reject β = 1 (p = 0.077 / 0.063). The null-score test does reject (p = 0.023 / 0.015 corrected). Because the score test is conservative in the Monte Carlo (0.7–1.0% in `core_BO`), its rejection is the stronger evidence. Under a score-test rule, "Buyout's total loading exceeds 1" becomes a finding. *Corrected 2026-11-29 (Section 0A, item 7):* this rests on one test, and the corrected Wald test, the corrected QLR, U_{v,0} and Path-IV do not reject. It is to be reported as **borderline**.
- **The two-step SEs differ from the reference-1 ones** used earlier in G4 (0.093 vs 0.087 for EW HAC).

### Score-set check (run 2026-11-29, after the Q7 decision)
*Code:* `r_project/results/empirical_g1_score_sets.R`. *Outputs:* `results/figures_bovc_us_g1/extensions/G1_score_sets.csv` (summary) and `G1_score_sets_grid.csv` (401-point grid over the feasible interval).

The null-score fixed-b HAC test was inverted for two-step Ŭ_{12.5}, with the first-step correction, and for U_{v,0}:

| Series | U_{v,0} 95% score set | Ŭ_{12.5} 95% score set (corrected) | p(β = 1), Ŭ_{12.5} corrected |
|---|---|---|---|
| Buyout EW | [−1.000, −0.376] ∪ [0.810, 1.472] ∪ [2.471, 3.994] | [1.048, 3.994] | 0.022 |
| Buyout FW | [−1.000, −0.451] ∪ [0.860, 1.572] ∪ [2.383, 3.994] | [1.085, 3.994] | 0.014 |
| VC EW | [−1.000, 3.994] | [−1.000, −0.313] ∪ [0.523, 3.994] | 0.41 |
| VC FW | [−1.000, 3.994] | [−1.000, −0.713] ∪ [0.461, 3.994] | 0.29 |

- **No islands for Buyout.** The far-away pieces seen for U_{v,0} do not appear for Buyout Ŭ_{12.5}: its set is one piece. VC keeps a small island at the lower edge.
- **But no upper bound.** In all four series the set runs to the box edge (3.994).
  - The Buyout p-values plateau at 0.06–0.16 for β ≥ 2 and never drop below 0.05; VC's stay at 0.23–0.41.
  - The cause: at large β a few vintages' scores dominate, so the mean score and its HAC SE grow together and the t-ratio levels off.
  - Sharper version (third review, verified): for a score vector (M, 0, …, 0) with one dominant vintage, |t_iid| = 1 for every M and V. So no self-normalized score test can reject where one vintage dominates. Near β = 3.99 that vintage is 1987, near the October 1987 pole of the arithmetic deflator.
- **So the score rule is informative only for tests of specific values and lower bounds.** It shows that Buyout's loading exceeds about 1.05, and it rejects β = 1. It cannot bound β from above.
- *Note (2026-11-29, after the third review):* the QLR comparison above was uncorrected. With the first-step correction, the Buyout QLR sets include β = 1, and QLR is dropped (Section 0A).
- **Refinement of D4, approved 2026-11-29 (Q8 a):**
  - Tests of β = 0 and β = 1, and lower bounds, come from the null-score test.
  - Interval width comes from the Wald interval with the first-step-corrected HAC SE, labelled approximate. It over-rejects only under strong shared or calendar shocks (G1). Approximate 95% intervals (fixed-b critical values 2.790 for Buyout and 2.867 for VC): Buyout EW [0.97, 1.53], Buyout FW [0.97, 1.73], VC EW [0.23, 2.42], VC FW [0.27, 2.76].
  - The full score sets go to the supplement, stating plainly that they are unbounded above.
- **R2-8 refined.** The hard-coded Buyout EW interval "[0.81, 1.48]" is the middle piece of a three-piece computed set. The FW interval "[0.85, 1.65]" matches no computed set: the middle piece is [0.860, 1.572].

### G3 check: plug-in horizon vs fixed 12.5 years (run 2026-11-29)
*Code:* `r_project/simulation/mc_g3_plugin_H.R`. It uses the same seeds as G1. *Outputs:* `results/mc_extensions/G3_plugin_H.csv`, `G3_plugin_H_draws.csv` and `G3_plugin_H.log`.

For each draw: compute the plug-in Ĥ0* from β̂_{U,0} (clipped to 5–20 years), then fit two-step Ŭ at that horizon.

| Design | β₀ | Ĥ0* median (10th–90th pct.) | Plug-in bias / RMSE | Fixed 12.5 bias / RMSE | Wald, corrected (plug-in vs fixed) | Null-score, corrected (plug-in vs fixed) |
|---|---|---|---|---|---|---|
| core_BO | 1 | 12.9 (12.3–13.5) | +0.002 / 0.080 | +0.001 / 0.080 | 4.3% vs 4.0% | 0.7% vs 0.7% |
| core_VC | 1 | 13.0 (12.4–13.7) | −0.002 / 0.109 | −0.005 / 0.107 | 6.0% vs 6.0% | 1.7% vs 2.3% |
| het_time_BO | 1 | 11.0 (10.6–11.4) | −0.010 / 0.081 | −0.009 / 0.081 | 4.3% vs 4.0% | 3.0% vs 3.0% |
| m7_beta2 | 2 | 9.6 (8.3–10.6) | +0.003 / 0.095 | +0.004 / 0.094 | 6.7% vs 7.3% | 1.0% vs 1.0% |
| m4_shared | 1 | 12.7 (11.8–13.5) | −0.001 / 0.119 | −0.001 / 0.114 | 6.0% vs 6.0% | 1.3% vs 1.3% |
| m4_shared2 | 1 | 12.3 (10.8–13.6) | +0.008 / 0.204 | −0.007 / 0.177 | 11.0% vs 8.7% | 1.0% vs 1.3% |
| u_vc_shared | 1 | 11.8 (9.7–13.8) | +0.049 / 0.364 | −0.013 / 0.268 | 21.6% vs 13.2% | 1.6% vs 1.6% |
| b15_shared2 | 1.5 | 11.3 (9.3–12.5) | +0.002 / 0.237 | −0.040 / 0.205 | 12.7% vs 11.3% | 1.0% vs 1.0% |
| m4p_shared2 | 1 | 12.4 (10.3–14.2) | +0.007 / 0.314 | −0.007 / 0.276 | 17.3% vs 13.7% | 2.3% vs 3.0% |
| cal_R3b_BO | 1 | 12.3 (9.9–14.3) | +0.036 / 0.415 | +0.024 / 0.391 | 28.0% vs 26.8% | 4.4% vs 5.6% |

- **Fixed 12.5 years wins, but only when the schedule matches.** R2-11 shows it fails when schedules differ, so the plug-in became the rule (Section 1A).
  - The plug-in removes the β₀ = 1.5 bias (−0.040 → +0.002).
  - But the estimated horizon is noisy, so RMSE rises in all five shared-shock designs (by 6–36%).
  - Wald size also gets worse (e.g. 13.2% → 21.6% in `u_vc_shared`).
  - Without shared shocks, the two are equivalent.
- *Superseded 2026-11-29:* the method briefly became the plug-in Ĥ0*. *Superseded again the same day by Q11:* H is fixed at 12.5, and plug-ins move to the conclusion (Section 1A, "Pillar 2 decided").
- **Recommendation (amended after R2-11, see "R2-11 result"):** for the Preqin data, keep H = 12.5, because it equals the data's duration match (plug-in Ĥ0* = 11.5–12.3 years). State the general rule as "the duration-matched horizon for the observed timing", not as a fixed constant. State the β₀ = 1.5 bias (−0.040) as a limitation: when the true loading is well above 1, the zero-bias horizon is shorter than 12.5 years (9.6 years at β₀ = 2).

### R2-11 result: J-curve and schedule mismatch (run 2026-11-29)
*Code:* `r_project/simulation/mc_r211_jcurve_mismatch.R`. *Outputs:* `results/mc_extensions/R211_jcurve_mismatch.csv`, `R211_jcurve_mismatch_draws.csv` and the log.

*Design:* every vintage's deal schedule departs from the 5-year / 11.5-year schedule in the same direction. The table compares Path-IV with the paper's J-curve proxy against an oracle Path-IV whose proxy matches the true schedule. It also compares two-step Ŭ at the fixed 12.5 years with Ŭ at the per-draw plug-in Ĥ0*. True β is 1; there are 300 draws per design (250 for the VC high-shock design).

| Design (investment / hold, years) | Ĥ0* median | U_{v,0} bias / RMSE | Ŭ, fixed 12.5: bias / RMSE (Wald, score) | Ŭ, plug-in H: bias / RMSE (Wald, score) | Path-IV, paper's proxy: bias / RMSE (AR) | Path-IV, matched proxy: bias / RMSE (AR) |
|---|---|---|---|---|---|---|
| Buyout core, 3 / 8 | 8.9 | −0.005 / 0.095 | −0.001 / 0.090 (4.7%, 1.7%) | −0.001 / 0.090 (4.7%, 1.7%) | −0.001 / 0.088 (1.7%) | −0.001 / 0.085 (2.3%) |
| Buyout core, 6 / 14 | 15.9 | −0.011 / 0.096 | −0.008 / 0.072 (4.0%, 3.0%) | −0.005 / 0.074 (3.3%, 1.7%) | −0.003 / 0.076 (1.7%) | −0.004 / 0.070 (2.7%) |
| VC core, 3 / 8 | 8.9 | −0.016 / 0.109 | −0.006 / 0.109 (5.7%, 1.3%) | −0.007 / 0.109 (7.3%, 1.3%) | +0.001 / 0.157 (1.3%) | −0.000 / 0.143 (1.3%) |
| Shared 2c, 3 / 8 | 8.4 | +0.145 / 0.281 | **−0.163** / 0.257 (13.7%, 2.0%) | +0.007 / 0.245 (10.7%, 1.3%) | +0.025 / 0.300 (1.0%) | +0.008 / 0.230 (0.7%) |
| Shared 2c, 6 / 14 | 14.8 | +0.123 / 0.232 | +0.029 / 0.169 (10.0%, 1.7%) | +0.003 / 0.183 (14.3%, 1.7%) | −0.008 / 0.166 (1.7%) | −0.007 / 0.165 (2.3%) |
| VC high shock, 3 / 8 | 7.9 | +0.237 / 0.460 | **−0.379** / 0.523 (29.3%, 8.0%) | +0.020 / 0.452 (19.7%, 3.2%) | +0.082 / 0.560 (4.0%) | +0.043 / 0.452 (3.6%) |

**Findings:**
- **Path-IV stays valid under a J-curve mismatch; it only loses precision.**
  - Bias stays at +0.08 or less, and AR size at 1–4%.
  - The proxies correlate 0.78 (short schedule) and 0.95 (long schedule).
  - Mismatch costs up to 30% in RMSE (0.300 vs 0.230; 0.560 vs 0.452).
  - So R2-11's concern is about precision, not validity. The paper should say so, and drop "optimal-proxy".
- **Fixed H = 12.5 is not a general rule.** Ŭ_{12.5} matches the 5/11.5 schedule by construction.
  - With shorter schedules under shared shocks it over-corrects badly: −0.163, and −0.379 in the VC high-shock design, where Wald rejects 29.3% and even the score test 8.0%.
  - The plug-in horizon removes this bias (+0.007 and +0.020) and lowers RMSE.
  - With longer schedules, the fixed horizon under-corrects slightly (+0.029). The plug-in fixes the bias but is noisier (RMSE 0.183 vs 0.169).
- **G3 amended.** The G3 check compared fixed and plug-in horizons only under the matching 5/11.5 schedule, where 12.5 is right by construction.
  - The rule the paper should state is: **H is the duration-matched horizon for the observed cash-flow timing, computed once from the data before estimation.** Briefly implemented as the plug-in Ĥ0*; since Q11, the paper states that 12.5 is the data's duration match and leaves feasible selection to future work.
  - For Preqin Buyout and VC, the plug-in Ĥ0* is 11.5–12.3 years, so H = 12.5 follows the rule and the headline does not change.
  - Ŭ is also flat over 10–15 years in the data (N2).
  - The paper must present 12.5 as the data's duration match, not as a universal constant. The schedule-mismatch table belongs in the supplement.

### H-G1 result: choice of the plug-in horizon (run 2026-11-29)
*Code:* `r_project/simulation/mc_hg1_horizon_variants.R` (mode `full` runs (c); mode `d` runs (d) and (b1)). *Outputs:* `results/mc_extensions/HG1_horizon_variants.csv` (a, b, c), `HG1_horizon_variants_all.csv` (all five variants), `HG1_horizon_variants_draws.csv`, `HG1_horizon_variants_d_draws.csv`, and two gitignored logs.
- (a) and (b) come from the stored G1, G3 and R2-11 draws; (c), (d) and (b1) are new.
- Same draws: the first-step β̂_{U,0} matches the stored runs to 5·10⁻¹⁵, and the (b) estimate recomputed inside (b1) matches G3 and R2-11 to 5·10⁻¹⁵.
- The per-unit horizon code for (d) reproduces the scalar helpers exactly (difference 0 for constant and mixed horizons; identical fits and tests).
- **(b1) was not pre-registered.** It is one fixed-point step of (b): Ĥ1 = H0*(Ŭ at H0*(β̂_{U,0})). It was added after (c) failed, as the direct fix for the feedback mechanism of (b) (Section 0A, item 6).

Bias of two-step Ŭ by horizon variant. True β is 1, except 2 (`m7_beta2`) and 1.5 (`b15_shared2`). Bold marks the pre-registered failures of (a) and (b). The last column is the Monte Carlo SE of the bias for (b1); the other variants' SEs differ from it by at most 0.009.

| Design | Ĥ median, (b) / (b1) / (c) | (a) fixed 12.5 | (b) β root at β̂_{U,0} | (c) α root, pooled | (d) α roots per vintage | (b1) post hoc | MC SE |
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
| **Designs with abs. bias > 0.03** | | 3 | 2 | 7 | 7 | 0 | |
| **Max abs. bias** | | 0.379 | 0.049 | 0.144 | 0.113 | 0.029 | |
| **Median RMSE ratio to (a)** | | 1.000 | 1.025 | 0.986 | 0.986 | 1.006 | |
| **Max null-score size (corrected)** | | 8.0% | 4.4% | 6.0% | 7.6% | 4.8% | |

**Findings:**
- **As pre-registered, no variant passes.** The registered fallback therefore applies: (a) fixed 12.5 years, with the R2-11 limitation stated, and (b) as a sensitivity check. *Decision pending: Q11.*
- **Why (c) and (d) fail: the bracket must be taken in the direction of the estimated loading.**
  - At β₀ = 1 the α root is 1.0–1.4 years longer than the (b1) β root in every schedule (14.1 vs 12.9 in `core_BO`); the exception is `het_time_BO` (0.6 years). The gap is 3.0 years at β₀ = 1.5 and 5.2 years at β₀ = 2.
  - (d)'s median per-vintage horizon is within 0.1 years of (c)'s in every design, so (d) inherits the offset. The offset comes from the direction of the bracket, not from pooling.
  - The shared-shock bias works through the β-score, which weights each month by F_u/G_u. The α-bracket weights each month by 1/G_u. On the historical path the two roots differ, so a "timing-only" root over-corrects: bias −0.034 to −0.144 in the seven designs with strong shared shocks (the weak-shock `m4_shared` gives −0.011).
  - (c) and (d) have the lowest RMSE (median ratio 0.986), because they trade bias for variance. The criteria rule that out.
  - The hope in Section 1A, that a timing-only variant would shrink T1/T2 to a remark, does not hold.
- **(b1) removes the feedback and keeps the schedule robustness.**
  - It passes in all 16 designs: max abs. bias 0.029 (`cal_R3b_BO`), median RMSE ratio 1.006, null-score size ≤ 4.8%.
  - Paired with (b) in `u_vc_shared`, the bias change is −0.044 (paired SE 0.004).
  - Its horizon does not move with the shock level. At each schedule it is the same with and without shared shocks: 12.7–13.0, 8.9 and 15.8 years. So it recovers the shock-free duration match, the object Proposition 2(i) defines.
  - The cost is precision. The estimated horizon is noisy and moves with the error, so (b1)'s RMSE is 4–40% above (a)'s in the shared-shock designs at the calibrated schedule (`u_vc_shared` 0.375 vs 0.268), and corrected Wald size worsens (22.4% vs 13.2% there). Under a schedule mismatch, its RMSE is 6–9% below (a)'s in the two shared-shock short schedules and 6% above it in `m4_shared2_long`.
- **The 0.03 bias criterion is close to Monte Carlo noise in three designs.**
  - The MC SE of the bias is 0.024 (`u_vc_shared`), 0.026 (`cal_R3b_BO`) and 0.030 (`u_vc_shared_short`).
  - In `cal_R3b_BO` every variant's bias (−0.005 to +0.036) is within 1.5 MC SEs of zero. (b)'s failure and (b1)'s pass there cannot be told apart from noise.
  - Paired differences between variants are precise (paired SEs 0.0001–0.02).
  - Failures beyond noise: (a) in `b15_shared2` (3.4 MC SEs), `m4_shared2_short` and `u_vc_shared_short`; (b) in `u_vc_shared` (2.1 MC SEs, and 12 paired SEs from (b1)); (c) and (d) in the seven strong-shock designs (at least 2.8 MC SEs each; `m4p_shared2` is the closest).
- **`cal_R3b_BO` may be structural for every β plug-in, not only noise.** The plug-in uses the static-shock bracket, and Proposition 2(ii) says overlapping calendar shocks lengthen the optimal horizon by 2.1–2.4 years. (a), (b) and (b1) all sit at 12.3–12.7 years there and are all biased upward (+0.024 to +0.036); (c) and (d) sit at 14.0 years and are unbiased. A confirmation run of (b1) could fail there for this reason, so a strict or scoped treatment of that design has to be fixed before running (see the brief).
- **Inference with an estimated horizon (T2).** The null-score test ignores the horizon's estimation error and still holds size: ≤ 4.8% for (b1) in all 16 designs. A bootstrap over the plug-in step is therefore not needed for the score rule. The Wald over-rejection is the known shared-shock problem (D4), not a new one.
- **Preqin (`P1_plugin_H_empirical.csv`, rerun 2026-11-29 with all four rules).** The choice barely matters for the data: across the rules Ŭ moves by at most 0.019.

  | Series | Ĥ: (b) / (b1) / (c) / (a) | Ŭ: (b) / (b1) / (c) / (a) | Null-score p, β = 1: (b1) / (a) | Corrected Wald p, β = 1: (b1) / (a) |
  |---|---|---|---|---|
  | Buyout EW | 11.50 / 11.13 / 12.48 / 12.5 | 1.251 / 1.252 / 1.249 / 1.249 | 0.031 / 0.023 | 0.086 / 0.077 |
  | Buyout FW | 11.57 / 11.05 / 12.72 / 12.5 | 1.343 / 1.338 / 1.357 / 1.354 | 0.028 / 0.015 | 0.089 / 0.063 |
  | VC EW | 12.25 / 12.81 / 12.92 / 12.5 | 1.325 / 1.321 / 1.320 / 1.323 | 0.419 / 0.419 | 0.501 / 0.501 |
  | VC FW | 11.50 / 12.27 / 12.97 / 12.5 | 1.531 / 1.521 / 1.514 / 1.518 | 0.293 / 0.292 | 0.352 / 0.352 |

  - The Buyout pattern is the same under every rule: the null-score test rejects β = 1 (p = 0.015–0.031), the corrected Wald test does not (p = 0.060–0.089).

**Addendum (2026-11-29, after an outside review of the decision brief): variant (e) and the Path-IV comparison.**
- The review made two points the brief had missed:
  - the brief never compared the horizon rules with Path-IV;
  - it set aside, untested, the β root at the fixed reference β = 1, called **(e)**. This rule has no feedback and computes the root in the β direction.
- (e) was then run once on the same seeds (`HG1_horizon_variants_six.csv`; mode `e`). Like (b1), it is post hoc.
- Path-IV numbers come from the stored G1 and R2-11 draws.

| Design | (e): Ĥ p10–p90 | (e): bias (MC SE) | RMSE: (a) / (b1) / (e) / Path-IV | Null-score size (e) |
|---|---|---|---|---|
| core_BO | 12.6–13.2 | +0.001 (0.005) | 0.080 / 0.080 / 0.079 / **0.076** | 1.0% |
| core_VC | 12.6–13.4 | −0.004 (0.006) | 0.107 / **0.105** / 0.108 / 0.122 | 2.3% |
| het_time_BO | 10.6–11.2 | −0.010 (0.005) | 0.081 / 0.080 / **0.080** / 0.093 | 3.0% |
| m7_beta2 | 14.6–15.5 | +0.005 (0.005) | 0.094 / **0.094** / 0.095 / 0.097 | 1.0% |
| m4_shared | 12.6–13.2 | −0.003 (0.007) | 0.114 / 0.118 / **0.114** / 0.116 | 1.3% |
| m4_shared2 | 12.6–13.2 | −0.015 (0.010) | 0.177 / 0.203 / **0.175** / 0.195 | 1.3% |
| u_vc_shared | 12.6–13.3 | **−0.039** (0.016) | 0.268 / 0.375 / **0.261** / 0.358 | 1.6% |
| b15_shared2 | 13.6–14.3 | **−0.080** (0.011) | **0.205** / 0.241 / 0.209 / 0.228 | 1.0% |
| m4p_shared2 | 12.6–13.2 | −0.015 (0.016) | 0.276 / 0.315 / **0.275** / 0.313 | 2.7% |
| cal_R3b_BO | 12.0–13.5 | +0.021 (0.024) | 0.391 / 0.417 / **0.384** / 0.443 | 6.8% |
| core_BO_short | 8.6–9.2 | −0.002 (0.005) | 0.090 / 0.090 / 0.090 / **0.088** | 1.7% |
| core_BO_long | 15.1–16.5 | −0.006 (0.004) | 0.072 / 0.072 / **0.071** / 0.076 | 1.7% |
| core_VC_short | 8.5–9.2 | −0.008 (0.006) | 0.109 / 0.110 / **0.107** / 0.157 | 1.3% |
| m4_shared2_short | 8.6–9.2 | −0.022 (0.012) | 0.257 / 0.243 / **0.207** / 0.300 | 1.0% |
| m4_shared2_long | 15.1–16.4 | −0.020 (0.009) | 0.169 / 0.179 / **0.150** / 0.166 | 1.0% |
| u_vc_shared_short | 8.5–9.2 | **−0.048** (0.025) | 0.523 / 0.477 / **0.392** / 0.560 | 3.6% |

Summary over the 16 designs:

| Rule | Designs with abs. bias > 0.03 | Max abs. bias | Median RMSE ratio to (a) | Max test size |
|---|---|---|---|---|
| (e) | 3 | 0.080 | 0.992 | 6.8% |
| Path-IV | 2 (`u_vc_shared` +0.033, `u_vc_shared_short` +0.082) | 0.082 | 1.106 | 6.0% (AR test) |

- **What the review got right, verified:**
  - (b1) gives up Ŭ's precision edge over Path-IV when the schedule matches. Across the 9 shared-shock designs, (b1) has lower RMSE than Path-IV in only 3, at a ratio of 0.81–1.08. Fixed 12.5 is lower in 8 of 9; (e) in all 9.
  - (b1)'s horizon is more dispersed than (b)'s in `u_vc_shared` (10th–90th percentile 10.5–15.2 against 9.7–13.8 years). Its score and Wald sizes are slightly worse than (b)'s there.
  - The binary 0.03 gate is close to MC noise. An exactly unbiased rule would fail at least one of the three noisiest designs about 60% of the time; the review said 70%.
  - (e)'s horizon is tight (10th–90th percentile about 0.6 years wide), and it adapts to the schedule: 8.9 years at 3/8, 15.7 years at 6/14.
- **What the review got wrong or overstated:**
  - Its Path-IV table left out the designs where (b1) beats Path-IV: `m4_shared2_short` (0.243 against 0.300), `u_vc_shared_short` (0.477 against 0.560) and `core_VC` (0.105 against 0.122).
  - It predicted a "tiny −0.04" bias for (e) at β₀ = 1.5. The actual bias is −0.080, twice (a)'s −0.040: with β₀ above the reference, the root is too long (13.9 against about 11.6 years).
  - (e) does not remove the shared-shock bias: −0.039 in `u_vc_shared` and −0.048 in `u_vc_shared_short`.
  - Path-IV's AR test does not have "exact finite-sample size"; it is a fixed-b HAC test (sizes 0.7–6.0% here).
- **Reading of the evidence.** No horizon rule dominates; there is a genuine bias–variance trade-off.
  - A per-draw adaptive horizon, (b1), is unbiased but its noise co-moves with the error, which costs RMSE.
  - A fixed or reference-based horizon, (a) or (e), is efficient but biased when its reference is wrong: the schedule for (a), the loading for (e).
  - The paper's own data sit near the case where (e) does worst: VC has β̂ about 1.3–1.5 and strong shocks, which is the `b15_shared2` setting.
  - On Preqin, all five rules give Ŭ within 0.020 (Section 2 table; `P1_plugin_H_empirical.csv`, now with (e)): (e) is 12.00 / 12.26 / 13.99 / 14.15 years and Ŭ 1.250 / 1.351 / 1.314 / 1.511.

### G2. Shared shocks versus vintage heterogeneity
**Problem.**
- Ŭ's horizon pull acts on any positive level of U_{v,0}.
- The paper's own Remark `rem:heterogeneity_target` (`sdf_paper.tex:397–406`) implies Û_0 > 0 under vintage heterogeneity, or under a wrong α = 0, even when c_v = 0.
- So both the direct test and Ŭ's VC adjustment may be reacting to heterogeneity rather than to shared shocks (R2-2).

**Tasks.** *(Done 2026-11-29 by re-pricing the draws in `mc_g2_heterogeneity.R`, with no change to `mc_generate.R`; see "G2 result".)*
- [x] Add designs with vintage-varying β_v and c_v = 0. This may need a per-vintage β option in `r_project/simulation/mc_generate.R`.
  - (a) **Dot-com block:** β_v = 2 for vintages 1993–1997 and β_v = 1 otherwise, on the VC calendar.
  - (b) **Random:** β_v ~ N(1, 0.3²), independent across vintages, on both calendars.
- [x] For L2, U_{v,0}, Ŭ_{12.5} and Path-IV, report the bias against two targets:
  - the weighted target of eq. `heterogeneity_target` (weights q_v A² J_v J_v′);
  - the simple average of β_v.
- [x] Report the direct test's rejection rate under pure heterogeneity.
- [x] Record √Û_0 per commitment under pure heterogeneity (deal-unit √U divided by 15), and compare it with VC's empirical 0.29–0.34. This shows whether plausible heterogeneity alone can produce VC's U level.

**How to read the results.**
- If the direct test rejects often under pure heterogeneity, call it a **specification test**, not a shared-shock test, everywhere in the paper.
- If Ŭ stays near U_{v,0}'s target, the VC story can read "shared shocks or heterogeneity".
- If Ŭ moves away, the paper must say that the VC adjustment assumes the positive U level comes from shared shocks.

### G2 result (run 2026-11-29)
*Code:* `r_project/simulation/mc_g2_heterogeneity.R`. *Outputs:* `results/mc_extensions/G2_heterogeneity.csv`, `G2_heterogeneity_draws.csv`, `G2_heterogeneity_extra.csv`, `G2_heterogeneity_extra_draws.csv` and the logs.

*Design:* each vintage's deals are re-priced exactly at their own β_v, with c_v = 0 and the payoff noise draw kept. The core seeds are used, with 300 draws per design.
- Each estimator's *own target* is the same estimator applied to a noise-free copy of the draw.
- The "J-weighted" target is the first-order formula of Remark `rem:heterogeneity_target`.
- √Û_0 is per commitment: deal units ÷ 15.

| Design | Mean β_v | J-weighted target | √Û_0 per commitment (median) | Direct test rejection, lag-0 / HAC | Own target: L2 / U_{v,0} / Ŭ_{12.5} / Path-IV |
|---|---|---|---|---|---|
| Dot-com block (1993–97 at β = 2), VC calendar | 1.217 | 1.022 | 0.048 | 8.0% / 2.7% | 1.069 / 1.080 / 1.056 / 1.038 |
| Dot-com block, BO calendar | 1.200 | 1.019 | 0.060 | 14.7% / 6.7% | 1.074 / 1.073 / 1.050 / 1.040 |
| β_v ~ N(1, 0.3²), VC calendar | 0.996 | 0.958 | 0.072 | 20.3% / 10.0% | 1.079 / 1.078 / 1.040 / 1.019 |
| β_v ~ N(1, 0.3²), BO calendar | 0.997 | 0.956 | 0.086 | 28.0% / 15.0% | 1.081 / 1.081 / 1.039 / 1.019 |
| β_v ~ N(1, 0.6²), VC calendar | 0.993 | 0.836 | 0.155 | 57.3% / 25.0% | 1.287 / 1.279 / 1.153 / 1.079 |
| β_v ~ N(1, 1.0²), VC calendar | 0.988 | 0.568 | 0.230 | 83.3% / 37.0% | 1.633 / 1.606 / 1.372 / 1.212 |

For comparison:
- **Null size of the direct test** (A3, no shocks): 4.0–4.75% lag-0 and 1.25–2.0% HAC.
- **U levels.** Data: Buyout 0.147, VC 0.29–0.34. Shared shocks (per commitment): about 0.13 at c, 0.25 at 2c, and 0.41–0.44 at σ_W = 0.50.
- **Finite-sample bias against each estimator's own target** is at most 0.042 in absolute value for U_{v,0}, Ŭ and Path-IV. L2's is +0.07 to +0.20, the variance tilt.

**Against the reading rules:**
- **The direct test responds to heterogeneity, so it is a joint specification test.**
  - It rejects 8–28% (lag-0) under modest heterogeneity and 57–83% under SD 0.6–1.0, against 4–5% under the null.
  - The paper should call it a test of "no shared shocks *and* no vintage heterogeneity", not a shared-shock test.
- **Ŭ moves under heterogeneity, so the VC adjustment rests on an assumption.**
  - Relative to U_{v,0}'s target, Ŭ_{12.5}'s target shifts by −0.02 to −0.04 under modest heterogeneity, by −0.13 at SD 0.6, and by −0.23 at SD 1.0.
  - Under the plan's rule, the paper must therefore say that Ŭ's VC adjustment assumes the positive U level comes from shared shocks. Under β-heterogeneity it is a change of target, not a bias correction.
- **The data cannot tell the two mechanisms apart.**
  - *U level.* VC's √Û_0 (0.29–0.34) needs either shared shocks between 2c and σ_W = 0.50, or β-heterogeneity with SD around 1 or more (0.23 at SD 1.0). Buyout's 0.147 fits c-scale shocks (≈ 0.13) or heterogeneity with SD ≈ 0.6 (0.155).
  - *Ordering.* Heterogeneity with SD 1.0 reproduces the VC ordering L2 ≈ U_{v,0} > Ŭ > Path-IV (1.63 / 1.61 / 1.37 / 1.21). The steps are similar to the data's: U_{v,0} → Ŭ is −0.23 (data −0.17 / −0.22), and U_{v,0} → Path-IV is −0.39 (data −0.43 / −0.55).
  - *Vintage spread.* VC's vintage-level β̂_v have SD 0.96 / 1.05 (robust: 0.77 / 0.65; 18 vintages with an estimate). Buyout's are 0.45 / 0.46. These include estimation noise, but they do not rule out a true SD of 0.6–1.0 in VC.
- **One conclusion survives, restricted to mechanisms that reproduce VC's U level** (*corrected 2026-11-29; Section 0A, item 9*).
  - Under shared shocks, Ŭ_{12.5} and Path-IV are close to the common β (G1).
  - Under *random* β-dispersion with SD 0.6–1.0, every pooled estimator's target lies *above* the vintage-average β, by +0.09 to +0.65. Path-IV is the closest; U_{v,0} and L2 are the farthest.
  - Under the *dot-com-block* designs the targets lie **below** the vintage mean: 1.04–1.08 against 1.217 (VC calendar) and 1.200 (Buyout calendar). So the direction depends on the heterogeneity pattern.
  - The dot-com pattern alone produces √Û_0 of only 0.05–0.06, far below VC's 0.29–0.34.
  - The original wording ("every pooled estimator's target lies above") was wrong.
  - Among the mechanisms that reproduce VC's U level (shared shocks between 2c and σ_W = 0.50, or random β-dispersion with SD ≈ 1), VC's U_{v,0} (1.49 / 1.74) and L2 (1.93 / 2.29) are too high. There, the plausible range lies at or below Ŭ (1.32 / 1.52), with Path-IV (1.07 / 1.19) the lowest pooled estimate.
  - The text must state this restriction.
- **The first-order heterogeneity formula fails at realistic dispersion.** The J-weighted target is 0.57 at SD 1.0, against own targets of 1.2–1.6. Remark `rem:heterogeneity_target` should be labelled a local approximation and not used quantitatively.
- **An economic clarification for the text.** A random, path-independent vintage shift in *abnormal performance* (α_v with mean zero) leaves (X) intact. It is a shared shock in the paper's sense, so Ŭ's correction is valid for it. Path-dependent *loading* differences (β_v) are not. That marks the dividing line between "shared shocks" and "heterogeneity".

**Consequences for the text (feed into Phase 3 and R2-2):**
- The VC paragraph presents both readings and the robust conclusion above.
- The direct test is renamed as a joint specification test.
- The abstract and intro drop "Venture Capital's shared-shock structure" in favour of "shared shocks or vintage heterogeneity".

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
  - Run G1. *(Done; and in step 7 the supplement horse race switched from the oracle to the feasible two-step Ŭ, 2026-11-29. The text change remains for Phase 4.)*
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
  - *Table done in step 7 (2026-11-29):* the horse race now has a raw U_{v,12.5} column and the feasible two-step Ŭ, and its note's numbers are computed. Raw U_{v,12.5} has the lowest RMSE under persistent, strong-VC and calendar shocks. The text must therefore not call Ŭ "lowest" there; "near-zero bias, competitive RMSE" is the accurate claim.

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
  - **Result of the timing check (2026-11-29).** The −7.11 is Buyout **FW** at β = 3.99, the upper bound of the parameter domain (EW: −1.26). Vintage 1987 has 4 funds.
    - Two started calling capital before October 1987: fund 785 (March 1987, 32% of commitments called by October) and fund 1993 (June 1987, 20%).
    - Two started in December 1987: fund 1120 (82% of the vintage's FW weight) and fund 873.
    - At β = 3.99 the October 1987 gross return is G = 0.081, so every cash flow after the crash is scaled up 12.4-fold for funds whose inception precedes it, and not for the others. At the estimate (β = 1.147) the factor is only 1.35.
    - Per-commitment pricing errors at β = 3.99: 785 +2.51, 1993 −1.22, 1120 −4.20, 873 −0.32. The only positive fund is the one with the largest pre-crash share, but the signs do not sort cleanly by timing (1993 also started before the crash).
    - At the estimate, only the large post-crash fund 1120 is negative (−0.34), and the FW pair product is −0.23 (EW +0.07).
    - **Conclusion:** the sign split is driven by inception dates straddling the crash month, which puts funds of one vintage on different stretches of the factor path. The paper's premise that a vintage's funds "experience the same factor path" holds only from a common origin.
    - **Text fix (Phase 4):** use the softer wording above, "typically sign-aligned; vintages whose funds start on either side of a crash can violate it", and "mostly driven by" for the bootstrap diagnosis. The realized negative pair product is a boundary phenomenon: it requires the 12-fold amplification near the domain bound.

**R2-8. Inference has become a menu.**
- *Evidence:*
  - **Asymmetric choices.** Buyout gets lag-0 SEs where HAC rejects β = 1 (`:724`). VC keeps HAC where lag-0 would reject: VC FW lag-0 p = 0.0035 at H = 0 (`extensions/B3_se_iid_vs_hac.csv`). Table 5's primary SE is HAC for both.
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
  - **Unsourced numbers.** The "[0.81, 1.48] / [0.85, 1.65]" intervals and "t_HAC = −3.16/−3.42" are **hard-coded text** in `r_project/results/main_exhibits_u.R:211` (the Table 5 note) and repeated at `sdf_paper.tex:719`. No output file contains them: the computed lag-0 score and wild sets start at 0.848 (EW) and 0.923 (FW).
  - **Other robust sets.** The Path-IV AR set spans [−1, 3.994] for Buyout. The inception AR sets end at 3.994 in all four series.
  - **Redundant column.** `rad.raw` equals `wild.rad` in all 14 rows of A4. This is not a bug. Rademacher sign flips leave Σg² unchanged, so the studentized bootstrap t increases with the raw mean, and the two p-values coincide (`jive_pathiv_extensions.R:586` vs `:600`).
- *Fix:*
  - Apply D4 and G4.
  - Report score p-values only, or report the full sets honestly.
  - Replace the hard-coded intervals with computed ones, or delete them. *(Done in the generator 2026-11-29: the computed pieces are [0.81, 1.47] (EW) and [0.86, 1.57] (FW), with three pieces each, the others near the domain bounds. The old [0.85, 1.65] for FW was wrong.)*
  - *Still for Phase 3/4:* `sdf_paper.tex:719` repeats the hard-coded intervals and says the score tests "never reject β = 1". That is false for the headline Ŭ_{12.5} (Buyout score p = 0.023/0.015). Rewrite it from the computed sets.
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
  - Explain the V = 100 rows correctly. Verified in `simulation/mc_extensions.R:363–371`: the V = 25 rows use the historical path (`path = NULL`), while the V = 100 rows resample paths i.i.d. from 1967–2021. So the drop from 0.185 to 0.035 compares two path regimes, not two values of V. Either add a V = 25 resampled-path row or say so in the table note. *(Done 2026-11-29: table-note route, in `make_upgraded_exhibits.R`.)*

**R2-11. Path-IV's Monte Carlo advantage partly reflects an instrument built from the true schedule.**
- *Evidence:*
  - The J-curve proxy uses entries uniform over 5 years and holds of 0.25–11.5 years (`sdf_paper.tex:416–421`). That is the same schedule that generates the simulated funds (`:639`).
  - The code confirms this: `build.path.instruments(..., inv.years = 5, hold.max = 11.5)` (`jive_pathiv_extensions.R:40`).
  - Only `het_time` tests a mismatch. Its vintages alternate short and long schedules: odd vintages have 2-year investment and 4-year holds, even vintages 6-year investment and 14-year holds (code in `draw_het_timing`; the comment at `mc_extensions.R:40` that says 3/6 vs 6/13 is stale). There Path-IV loses to U_{v,0} (RMSE 0.093 vs 0.084).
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
- [ ] **S7.** Table 5 Panel A has no SE for Ŭ.
  - The B1 SEs (`Unorm.125.se.iid` / `se.hac`) belong to the reference-1 fit (Ŭ = 1.236 for Buyout EW).
  - The table reports the two-step value (1.249).
  - Compute two-step SEs (G1).
- [ ] **S8.** The supplement proof of the heterogeneity remark (~l.252) says normalization "freezes the weights … across all horizons". That holds only to first order. The scale-Jacobian term acts on μ_v(θ†)², so say so.
- [ ] **S9.** Path-CUE appears in Table 5 and the intro as an equal estimator, although its RMSE is 1.5–7× Path-IV's. Drop it or demote it (D5).
- [ ] **S10.** Provenance.
  - Every regenerated exhibit is stamped "(uncommitted changes)".
  - `table_published_estimates.tex` is stamped `210a478`.
  - Rerun from a clean committed state (Phase 5).
  - **Fix the ACGP18 row before regenerating** (`r_project/results/table_published_estimates.R:56` and the note at `:61`), checked against ACGP18 Table III on 2026-11-29:
    - The data column says "Preqin (1994--2015)". The vintages are 1994–2008; only the cash flows run to 2015Q2.
    - The β ranges 1.22–1.32 (Buyout) and 1.72–1.80 (VC) mix CAPM with multi-factor market betas. Report the CAPM β separately: 1.25 and 1.80.
    - Add the VC CAPM α = 0.0% a year, which is missing.
    - The implied Buyout α + βF̄ is 0.333 + 1.25 × 0.793 ≈ 1.32%/month, not 1.30.
    - Say that α is the constant making the value-weighted PME equal one at the estimated β.
- [ ] **S11.** A supplement table note contains the internal path `r_project/simulation/mc_generate.R`, found by the PDF text scan of `jbes_supplement_blind.pdf`. Replace it with "replication archive".
- [ ] **S12.** LaTeX comments mention "REFEREE REPORTS" (`sdf_paper.tex:72`, `:82`, `:118`). Reword them neutrally (e.g. "STYLE RULES — DO NOT REGRESS") so the readability guardrails can stay in the source.
- [ ] **S13.** Neon's plan has inconsistent tracking: its tracker says done while every detailed checklist is unticked. Use this file as the tracker from now on.
- [ ] **S14.** Length: the supplement grew from 60 to 85 pages, and the main text is exactly 40. Proposed target: ≤ 65 pages, as a cleanliness goal rather than a hard constraint. A second reviewer says JBES does not cap the supplement and cites an 85-page supplement among `jbes/similar_papers/`; that claim is not verified, so check the current author guidelines. Because D5 moves material in, reaching 65 pages means merging or dropping overlapping Appendix D and F exhibits.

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

*Updated 2026-11-29 for direction A. ✅ = done.*

**Phase 1: decisions, no computation.** ✅
- [x] D1–D5 decided (D1 and D4 after G1; D1's horizon rule revised to the plug-in).
- [x] Q2, Q5, Q7, Q8 and Q9 resolved.
- [x] Horizon rule: fixed 12.5 years, the data's duration match (Q11, 2026-11-29). Data-driven selection moves to the conclusion.
- [x] Direction A adopted (Section 1B).
- [x] Three-pillar storyline decided (Section 1A).
- [x] Q1 decided 2026-11-29: keep the title.
- [x] Q12 decided 2026-11-29: five or six main-text floats with the horizon profile in the supplement; Table 1 folded into the text; the conclusion ends on cash-flow pricing.
- [x] Q10 decided 2026-11-29: the break-even α via the β-score, no α grid, % a year, and the figure-range rule.

**Phase 2: validation of the α ≡ 0 estimator.** ✅
- [x] G1: feasible Ŭ, β₀ ≠ 1 designs, rejection rates.
- [x] Score-set check.
- [x] G3 check (plug-in vs fixed horizon).
- [x] G2: heterogeneity.
- [x] R2-11: J-curve and schedule mismatch.
- [x] R2-10: the V = 100 path-regime difference, verified in code. The text change is still to do.
- [x] P1 check: Ŭ at the plug-in horizon on Preqin, and Ĥ0* along the ridge.

**Phase 2A: pillar 3 (direction A), slimmed 2026-11-29 (Section 0A).**
- [x] A-G0: first-order ridge check on the data. Corrected after the third review: r_⊥ uses m_F, and the condition number is scale-free.
- [x] A-G1: Proposition A, drafted, proved and verified on 2026-11-29: (a) curvature, (b) r_⊥ and ρ, (c) the curve's slope −1/F̄*, (d) the α ≡ 0 projection and the break-even α, (e) scale normalization keeps the inception geometry. Remark A.1 holds the caveats. Draft: `tex/drafts/prop_A_draft.tex`; check: `A1_propA_check.csv`. The authors' review is still open.
- [x] A-G2 criteria fixed 2026-11-29 (Section 1B): B1/B2 binding, D1–D5 reported, 500 draws per cell.
- [x] A-G2 run 2026-11-29: all 8 cells pass B1 and B2 (Section 1B, "A-G2 result"). D1–D3 need no text changes; D4 found the break-even sets often unbounded below; D5 found the projection formula local.
- [x] A-G4 by the fixed rule: pillar 3 goes in the main text.
- [x] A-G3 run 2026-11-29 (Section 1B, "A-G3 result"): break-even α and score sets, curves and bands, joint fits, the draft Table 6 and the figure.
- [x] Q13 settled 2026-11-29 by the r_⊥ validation run (`mc_ag3_rperp.R`): R1 failed under shared shocks, so r_⊥ is a point estimate in the text and the column is removed from the draft Table 6.
- [ ] A-G4: how much pillar-3 material goes in the main section.

**Phase 2B: pillar 2, slimmed 2026-11-29 (Section 0A).**
- [x] H-G1: horizon variants (a)–(d), plus the post-hoc (b1), in the 10 (X) designs of G1 and the 6 R2-11 designs (2026-11-29). No pre-registered variant passes; (b1) passes. See Section 2, "H-G1 result".
- [x] **Q11 decided 2026-11-29: fixed 12.5** (option (i)); no confirmation run.
- [x] T1/T2: cut (no estimated horizon in the paper's procedure); moved to the conclusion as future research.
- [x] T4 and T5: cut. T5 survives as the two-sentence P1 check.

**Phase 2C: pre-rewrite computations and exhibits (added 2026-11-29; see "Read first", steps 6–7).**
- [x] The duration match at the headline Ŭ_{12.5} estimate: 11.14 / 11.01 / 12.82 / 12.31 years (2026-11-29; added to `P1_plugin_H_empirical.R`).
- [x] The R2-7 timing check (2026-11-29): see R2-7 in Section 3.
- [x] R2-8 (2026-11-29): `main_exhibits_u.R` now builds the Table 5 note's H = 0 score-set sentence from `extensions/G1_score_sets.csv` (`score.set.sentence()`), with no hard-coded numbers. The script parses; the table is regenerated in the step-7 build.
- [x] R2-10 (2026-11-29): `make_upgraded_exhibits.R` labels the V = 100 rows "resampled paths" and its note explains the path regimes. The script parses; regenerated in the step-7 build.
- [x] **Step 7 done 2026-11-29.** All exhibits compile together in a test document, with no errors and no overfull lines (the undefined references are expected outside the paper). Details are in "Exhibit build" below.
- [x] Main-text exhibits from scripts:
  - the three-panel Monte Carlo table (finite-pool bias; fixed 12.5 vs H0*(θ0); curve recovery and band coverage);
  - Table 5 with the duration-match note;
  - Table 6;
  - the trade-off figure with the published CAPM points;
  - the Proposition 2 figure, Panels A–B.
- [x] Supplement exhibits from scripts:
  - the horizon-profile figure;
  - the H-G1 direction-specificity numbers;
  - the R2-11 schedule table with the H0*(θ0) column;
  - the published-estimates table with the S10 fixes;
  - the horse-race table with the raw-U columns (R2-3).

**Exhibit build (step 7, 2026-11-29).** All files are generated by scripts; regenerate them from a committed tree in Phase 5.

| Exhibit | File | Generator | Notes |
|---|---|---|---|
| **Main: Monte Carlo table, three panels** | `results/figures_bovc_us_g1/jbes_main/table_mc_three_panel.tex` | `results/jbes_main_exhibits.R` | A: L2 / U_{v,0} / Ŭ_{12.5} in four designs. B: fixed 12.5 vs H0\*(θ0) across schedules. C: the curve at the true α, with band and break-even coverage. Replaces the four old Monte Carlo floats. |
| **Main: Table 5** | `jbes_main/table5_alpha0.tex` | same | L2, U_{v,0}, Ŭ_{12.5} with SE, interval and score p, Path-IV, direct test. The note gives the score sets and the headline duration match (11.1/11.0/12.8/12.3 years). Keeps the label `tab:u_l2_beta`. |
| **Main: Table 6** | `pillar3/table_pillar3.tex` | `results/pillar3_figure.R` | Seven columns (Q13/Q14). |
| **Main: trade-off figure** | `pillar3/figure_tradeoff.pdf` and `.tex` | same | The caption note says the bands are approximate and the score sets carry the inference. |
| **Main: Proposition 2 figure, Panels A–B** | `2025 sdf paper/tex/figure/figure_optimal_H_theory_AB.pdf` | `r_project/simulation/optimal_H_theory/figure_optimal_H_theory_AB.tex` (pdflatex) | Derived from the 3-panel original by dropping Panel C. |
| Supp.: Proposition 2, Panel C | `tex/figure/figure_optimal_H_theory_C.pdf`; wrapper `jbes_supp/figure_prop2_panelC.tex` | `..._C.tex`; `results/jbes_supp_exhibits.R` | |
| Supp.: deal-schedule mismatch | `jbes_supp/table_supp_schedule.tex` | `results/jbes_supp_exhibits.R` | R2-11 table with an H0\*(θ0) column instead of the plug-in. |
| Supp.: direction of the duration match | `jbes_supp/table_supp_direction.tex` | same | The α root is 1.1–1.3 years longer than the β root at the truth (0.6 with mixed schedules) and over-corrects under strong shocks (Proposition 2(iii)). |
| Supp.: horse race | `exhibits_v2/table_mc_horse_race.tex` | `results/make_upgraded_exhibits.R` | **R2-1/R2-3 fixed:** feasible two-step Ŭ (G1 draws) instead of the oracle; raw U_{v,12.5} added; note numbers computed. Raw U_{v,12.5} now has the lowest RMSE under persistent, strong-VC and calendar shocks, and the old claim that Ŭ is "lowest in every shared-shock design" is gone. |
| Supp.: functional form | `exhibits_v2/table_functional_form.tex` | same | R2-10 path-regime note. |
| Supp.: published estimates | `step5/table_published_estimates.tex` | `results/table_published_estimates.R` | S10 ACGP18 fixes; β + α/F̄ labelled first-order. |
| Supp.: full horizon table and horizon profile | `main_u/table_E1_beta_jbes.tex`, `main_u/figure_E1_beta_profiles.pdf` | `results/main_exhibits_u.R` | Computed H = 0 score-set sentence (R2-8). This is the old Table 5, now the supplement's full horizon table. |

**For the Phase 3 rewrite:**
- `\input` the `jbes_main/` and `pillar3/` files. The paper's graphicspath already contains `figures_bovc_us_g1/`, so `pillar3/figure_tradeoff.pdf` resolves.
- Replace the Proposition 2 figure's `\includegraphics` with `figure_optimal_H_theory_AB.pdf` and drop the Panel C sentence from its caption (`sdf_paper.tex:536–545`).
- The old `table_E2_alpha_beta_jbes.tex` (joint fits and a 2D Path-IV AR test) is superseded by Table 6. Its 2D AR panel conflicts with the one-dimensional rule, so it goes to the supplement at most.
- The old Monte Carlo floats (`table_S1_core`, `figure_S1_decomposition`, `table_AS3_alpha_beta`, the main-text horse race) leave the main text; the supplement keeps them where they serve.
- Placeholders in drafts and notes, "Proposition~[A]" and "Table~[6]", become real labels when Proposition A is inserted.

**Phase 3: restructure the text along the streamlined outline (Section 1A).**
- [ ] Section 3, the main section: 3.1 pair products (Theorem 2(c)(ii) moves to a supplement remark, refinement 7), 3.2 the optimal horizon (Proposition 2 reorganised, transportability remark, the "Empirical plug-in duration matching" paragraph), 3.3 what is identified (Proposition A from `tex/drafts/prop_A_draft.tex`, in the main text per A-G4), 3.4 inference.
- [ ] Wire in the main exhibits built in step 7 ("Exhibit build" above): the three-panel Monte Carlo table, Table 5, Table 6, the trade-off figure and the Proposition 2 figure (Panels A–B). The horizon-profile figure goes to the supplement (Q12).
- [ ] Abstract (one paragraph, 120–150 words), intro (`:140–176`) and contributions: three questions and three answers (the recipe's framing), one estimator family, one horizon rule, and honest VC and α statements.
- [ ] Conclusion: two short paragraphs ending on cash-flow pricing itself, not on a PE question (Q12 (3); the structure is in Section 1A, "Fit with the editorial recipe").
- [ ] Table 1 (hierarchy, `:428–452`): **fold it into the text** (Q12 (2)), as one account of the estimators. Carry over the corrected Ŭ and inception-AR statements (R2-3, R2-4).
- [ ] Monte Carlo section: built around the one three-panel table (question-based headings, per the recipe); the rest goes to the supplement.
- [ ] Present H = 12.5 as the data's duration match. Main-text Monte Carlo: fixed vs H0*(θ0) across schedules. Keep the "Empirical plug-in duration matching" paragraph short (`sdf_paper.tex:532–535`) and drop its α-root claim. Keep the conclusion short; its existing future-research sentence covers data-driven selection.

**Phase 4: claim fixes.**
- [ ] R2-1 to R2-11, except R2-5, which A absorbs. This includes the pending R2-7 timing check.
- [ ] S1 to S14.

**Phase 5: clean rerun and packaging.** Unchanged:
- [ ] Commit the code, then rerun every changed script from the clean commit, so that no exhibit carries an "(uncommitted changes)" stamp. In the empirical pipeline, run `results/analyze_empirical_results.R` between estimation and the exhibit scripts (see the 2026-11-27 audit note).
- [ ] Regenerate `table_published_estimates.tex` (S10). Under A it becomes the literature map (E-A5).
- [ ] Recompile `jbes_main_blind.pdf` (≤ 40 pages; near 40 is fine, readability first) and `jbes_supplement_blind.pdf` (target ≤ 65 pages), with zero undefined references.
- [ ] Run a blind PDF text scan for: author names, the affiliation, `original submission`, `repaired`, `Step 4`, `Step 5`, `pipeline r`, `referee`, `r_project/`, and local paths.
- [ ] Update `jbes_cover_letter.tex`: page counts, abstract words and contributions.
- [ ] Rebuild the archive with `2025 sdf paper/jbes/build_jbes_replication.sh`, including the new scripts, and leak-scan it.
- [ ] Do a fresh adversarial referee pass on the compiled PDFs.

---

## 8. Open questions for the authors

- **Q1. Title.** **Recommendation since 2026-11-29: keep** "Cash-Flow Pricing of Non-Traded Assets: Finite-Pool Identification, Horizon Selection, and Inference". It covers all three pillars, and identification spans both the finite-pool result and the identification of risk. **Decided 2026-11-29 by the authors: keep it.** *(Earlier, when A was to be the frame, the plan proposed renaming the paper to name what is identified.)*
- **Q2. Inference rule.** Resolved 2026-11-29: Option B (see D4 and Q7).
- **Q3. Path-CUE.** *Settled by Section 0A: out of the main text.* At most one supplement line (S9). Original question: drop it, or keep one supplement line?
- **Q4. Log-linear deflator.** *Settled by Section 0A: robustness only, in the supplement.* Original question: keep it as robustness only (recommended), or give it a main-text role?
- **Q5. Reference parameter for Ŭ.** **Effectively settled 2026-11-29: two-step.** Q7 (b) kept the two-step estimator, and G1 showed it matches the oracle in the Monte Carlo. Original question: two-step β̂_{U,0}, which adapts to the data and is what the text currently reports? Or fixed (0, 1), which is simpler but is not the truth when β₀ ≠ 1? Decide after G1.
- **Q6. Pretest rule for the headline?** *Settled 2026-11-29: no pretest.* Ŭ is the headline for every series (Q7 (b), D1), and the direct test is reported alongside it. *Earlier note: under direction A, likely moot:* the curve replaces a single headline number. Original question: Report U_{v,0} when the direct test does not reject (Buyout) and Ŭ_{12.5} when it does (VC). This avoids the Buyout optics in D1, but makes the headline depend on a pretest, whose effect on size must then be reported. Not recommended by default: in the oracle Monte Carlo, Ŭ costs nothing in RMSE without shared shocks. Decide after G1.
- **Q7. After G1: keep Ŭ_{12.5} or fall back?** **Resolved 2026-11-29: option (b).** The options considered were as follows. G1 failed as pre-registered (see "G1 result"), but the fallback U_{v,0} fails the same checks by wider margins. Options:
  - (a) Follow the rule and revert to U_{v,0}.
  - (b) Keep Ŭ_{12.5} and adopt the null-score test as the inference rule (G4 Option B). Disclose that this was decided after G1, and present Wald intervals as approximate.
  - (c) Keep Ŭ_{12.5} with the Wald test and report its over-rejection under strong shocks.
  - Recommendation: (b). Before locking it, compute the null-score *set* for Ŭ_{12.5} on the data, to check whether the far-away islands seen for U_{v,0} also appear.
  - Also decide whether H should follow the plug-in Ĥ0*, given the `b15_shared2` result (G3). Checked 2026-11-29: keep H fixed at 12.5 (see "G3 check"). Later the same day this was replaced by the plug-in rule (Section 1A), after R2-11.
- **Q8. Interval rule under the score test.** **Resolved 2026-11-29: option (a).** The score sets are unbounded above (see "Score-set check"). The options considered were:
  - (a) Recommended: score tests and lower bounds, plus approximate Wald intervals with the corrected HAC SE.
  - (b) Score sets only.
- **Q9. How direction A enters.** **Resolved 2026-11-29 by a third option (the authors).** A is pillar 3 of a streamlined storyline, next to the U estimator and the plug-in horizon theory, in one main section (Section 1A). The options considered were:
  - (1) A as the organizing framework of the JBES paper. Recommended at first.
  - (2) A as a separate paper.
- **Q11. Horizon rule after H-G1.** **Decided 2026-11-29 by the authors: option (i), fixed 12.5,** with data-driven horizon selection moved to the conclusion (Section 1A, "Pillar 2 decided"). The record of the options follows. Opened 2026-11-29. No pre-registered variant passed (Section 2, "H-G1 result"). A self-contained brief for outside review is in `jbes/archive/hg1_decision_brief.md`: what (b1) is, the timeline, all results, and the `cal_R3b_BO` risk for a confirmation run. Options:
  - (i) *The registered fallback.* Headline at fixed 12.5 years. State the R2-11 limitation (fixed horizons fail when deal schedules differ), and report the plug-in as a sensitivity check. Pillar 2 then argues that 12.5 is the data's own duration match (every plug-in variant gives 11.0–13.0 years on Preqin).
  - (ii) *Adopt (b1) as the horizon rule.* Disclose it as a post-hoc refinement of (b), motivated by the diagnosed feedback. Confirm it first on fresh seeds, with the criterion unchanged (abs. bias ≤ 0.03 in all 16 designs), 1,000 draws in the three designs whose MC SE exceeds 0.02, and 300 elsewhere. If it fails the confirmation, fall back to (i).
  - ~~Recommendation: (ii).~~ *Withdrawn 2026-11-29 after the outside review and the (e) run (see the addendum to "H-G1 result").*
  - **Revised recommendation: (i), without a confirmation run and without any pre-registration language in the paper.**
    - No horizon rule dominates.
    - (b1)'s robustness costs Ŭ its precision edge over Path-IV when the schedule matches.
    - (e) is efficient but biased exactly where the paper's VC data sit.
    - The empirical results do not depend on the choice (Ŭ within 0.020 across five rules).
    - What the paper then says:
      - **Main text:** H must match the cash-flow duration in the direction of the loading (Proposition 2(i) and (iii)). For Preqin, every data-based duration match (11.0–14.2 years) corroborates H = 12.5, and Ŭ is flat across them. A fixed horizon carried to assets with different deal schedules over- or under-corrects.
      - **Supplement:** one table of (a), (b1), (e) and Path-IV across the designs (bias, RMSE, score size), showing the trade-off.
  - (iii) (b) as headline: not recommended (it fails beyond noise in `u_vc_shared`).
- **Q12. Exhibit budget and conclusion ending (from the recipe check, Section 1A, "Fit with the editorial recipe").** Opened 2026-11-29; two of the three choices are decided.
  - (1) **Decided 2026-11-29:** about five or six main-text floats: one three-panel Monte Carlo table, Table 5, Table 6, the trade-off figure and the Proposition 2 figure. **The Preqin horizon-profile figure moves to the supplement,** because the Section 3 plug-in paragraph makes its point.
  - (2) **Decided:** fold Table 1 into the text.
  - (3) **Decided:** the conclusion ends on cash-flow pricing itself (the general lesson and its reach to other non-traded assets), not on a PE-specific question.
- **Q14. Table 6's ρ column (from the refinements, Section 1A).** **Decided 2026-11-29 by the authors: option (b), drop ρ.** The draft table (`pillar3/table_pillar3.tex`) now has seven columns and fits the page; `pillar3_summary.csv` keeps ρ for the text. The record of the options follows. ρ is local: Buyout −0.64/−0.56 at α = 0 against −0.82/−0.77 at the joint minimum; VC −0.92 against −0.83/−0.80. Options:
  - (a) keep it at α = 0, with the joint-minimum values in the note (the current draft);
  - (b) drop it from Table 6, give CV and ρ in the text as an illustration of Proposition A at zero abnormal return with the "local" caveat, and rest the Buyout–VC separability contrast on the bands and score sets.
  - **Recommendation: (b).** Table 6 then holds only one-dimensional, validated quantities (β̂(0), the local slope, the break-even α and its score set, the joint minimum). That reads more simply and also fixes the table's width.
- **Q13. r_⊥ in Table 6 (from A-G3).** **Decided 2026-11-29 by the pre-fixed rule after the validation run: option (b),** the r_⊥ point estimate in the text only, with no SE, and no r_⊥ column in Table 6. Q10 had put r_⊥ with its SE in Table 6. A-G3 found:
  - (i) its SE is a 2D sandwich, outside Section 0A's one-dimensional rule and not validated in the Monte Carlo;
  - (ii) for VC the sandwich correlation of (α̂, β̂) has the wrong sign;
  - (iii) m_F, and hence the combination itself, depends on the evaluation point.
  - Options:
    - (a) keep r_⊥ with the sandwich SE, flagged approximate;
    - (b) report the r_⊥ point estimate in the text only, with no SE (Buyout about 9.4–9.8% a year at the joint minimum);
    - (c) drop r_⊥ from the exhibits and keep it as theory (Proposition A(b));
    - (d) validate the SE in a small Monte Carlo first (V = 25 cells, about 15 minutes).
  - **Recommendation: (b).** Proposition A(b) keeps the idea; the text gives the joint-minimum value as an illustration; Table 6 keeps only one-dimensional, validated quantities: β̂(0), the local slope, the break-even α and its score set, ρ, and the joint minimum.
  - **The authors chose (d) on 2026-11-29: validate the SE first.** The design and decision rule were fixed here before any run.
    - **Cells (6), 500 draws each, seeds 1–500, H = 12.5, reference (0, β̂_{U,0}).**
      - The four V = 25 cells of A-G2: the Buyout calendar, α0 ∈ {0, +0.5%/month} × {no shocks, 2c}.
      - Two VC-shaped cells at α0 = 0, because VC is where the sandwich sign flipped: `core_VC` (no shocks) and `u_vc_shared` (log-s.d. 0.50).
    - **Estimator, exactly as in A-G3:**
      - the joint two-step Ŭ_{12.5} fit;
      - m̂_F from the draw's vintage pools at the joint estimate, with Ŭ weights;
      - r̂_⊥ = α̂ + m̂_F β̂;
      - the first-step-corrected 2D sandwich SE, with fixed-b q = 1 critical values.
    - **Target.** The estimated combination at the truth, α0 + m̂_F·β0, which treats the data-chosen direction as fixed (the standard target for a Wald interval on a data-chosen linear combination).
    - **Binding rule R1:** the nominal 95% interval for r_⊥ covers its target in at least 90% of interior draws in **every** cell.
      - Pass → option (a): Table 6 reports r_⊥ with its SE.
      - Any failure → option (b): the r_⊥ point estimate in the text only, no SE.
    - **Reported only:**
      - the share of draws with a joint fit at a bound;
      - the bias of r̂_⊥ against its target;
      - the coverage of the marginal Wald intervals for α and β;
      - the median sandwich correlation and the share of draws whose sandwich correlation is positive (the VC sign flip), against the curvature correlation;
      - m̂_F against m_F at θ0.
    - **Result (run 2026-11-29; `simulation/mc_ag3_rperp.R` → `results/mc_extensions/AG3_rperp.csv`, `AG3_rperp_draws.csv`).**
      - Before the run, the MC code reproduced the empirical Buyout EW r̂_⊥ (9.767% a year), its SE (0.698), the joint fit and the sandwich correlation exactly.
      - All 3,000 joint fits are interior.

      | Cell | R1: r_⊥ coverage | Bias of r̂_⊥ (% a year) | Median SE vs SD of r̂_⊥ (% a year) | Marginal coverage α / β | Sandwich corr. (positive share) |
      |---|---|---|---|---|---|
      | Buyout, α0 = 0, no shocks | 95.0% | −0.05 | 0.37 vs 0.51 | 89.8% / 93.8% | −0.73 (2%) |
      | Buyout, α0 = 0, 2c | **87.6%** | +0.01 | 0.77 vs 1.36 | 79.0% / 82.6% | −0.75 (1%) |
      | Buyout, α0 = +0.5%, no shocks | 91.2% | −0.06 | 0.32 vs 0.51 | 80.4% / 91.4% | −0.66 (2%) |
      | Buyout, α0 = +0.5%, 2c | **79.0%** | −0.23 | 0.74 vs 1.55 | 67.6% / 81.0% | −0.71 (1%) |
      | VC, α0 = 0, no shocks | 92.4% | −0.08 | 0.43 vs 0.66 | 90.0% / 93.4% | −0.71 (2%) |
      | VC, α0 = 0, log-s.d. 0.50 | **80.6%** | +0.19 | 1.12 vs 2.26 | 77.4% / 86.0% | −0.72 (2%) |

      - **R1 fails in the three shared-shock cells.** By the fixed rule, Q13 is option (b).
      - The 2D sandwich understates the spread of r̂_⊥ in every cell, by about half under shared shocks. Without shocks, the wide fixed-b critical value rescues coverage. The marginal 2D Wald intervals for α and β under-cover too (68–94%).
      - This **confirms Section 0A's one-dimensional rule:** no 2D sandwich appears anywhere in the paper.
      - The point estimate is nearly unbiased (−0.23 to +0.19% a year), and m̂_F tracks m_F at θ0, so the text may quote r̂_⊥ as an illustration of Proposition A(b): for Buyout, about 9.4–9.8% a year at the joint minimum. It is not an inference object.
      - **The empirical VC sign flip is rare in the Monte Carlo** (1–2% of draws have a positive sandwich correlation). The VC data depart from the simulated VC designs, plausibly through vintage heterogeneity (G2). No action; it is consistent with the VC caveats already in the plan.
- **Q10. Which α values to report (E-A3).** **Decided 2026-11-29, before any pillar-3 estimate was computed:** no α grid. Instead, the break-even α and three summary quantities. An outside review was checked against the plan and the output files; its amendments are folded in below.
  - **Table 6, per series.** All rates are in **% a year** (12 × the monthly value), in Table 6 and in the figure alike.
    - ~~r_⊥ = α + m_F·β, with its SE.~~ *Removed by Q13 (2026-11-29):* the 2D sandwich SE under-covers under shared shocks. The r_⊥ point estimate goes in the text only.
    - ~~The implied corr(α̂, β̂) and the scale-free condition number.~~ *Removed by Q14 (2026-11-29): local; in the text only.*
    - β̂(0), which equals Table 5's Ŭ_{12.5}.
    - The **local** slope dβ/dα at α = 0, per +1% a year, computed numerically from the estimated curve and labelled local. The curve bends: in Buyout EW, the first-order local slope −1.44 per %/month compares with an observed chord of −1.30 between the α ≡ 0 and the joint fit.
    - **The break-even α** with its 95% CI, defined below.
  - **Definition of the break-even α (binding).**
    - α_be is where the trade-off curve crosses β = 1, β̂(α_be) = 1, which is the root of the **β-score** g_β(α, 1) = 0.
    - Its CI is the set of α at which the one-dimensional fixed-b null-score test of β = 1, at that fixed α, does not reject. It uses the same first-step correction and the same reference as Table 5.
    - At α = 0 this test *is* Table 5's score test of β = 1 (p = 0.023 / 0.015 for Buyout EW / FW). So the CI agrees with Table 5 and with the figure's bands by construction.
    - First order: α_be ≈ F̄*·(β̂(0) − 1), about 2.1% (EW) and 3.0% (FW) a year for Buyout.
    - **Not to be confused with α̂(β = 1) = argmin_α Q(α, 1),** the root of the α-score. That answers a different question, "what α do the cash flows imply if β = 1 is imposed (PME-style)". It is about twice as large: roughly 4.8% a year for Buyout EW at first order, using the U_{v,0} joint fit. It is **not reported**, so the table, the figure and Table 5 cannot disagree.
  - **Common settings across the α grid of the curve.**
    - The reference is θ_ref = (0, β̂_{U,0}), fixed, so β̂(0) matches Table 5 exactly.
    - H = 12.5 years. Every fixed-α slice is a one-dimensional problem.
  - **Figure α range (rule, not symmetric).**
    - Per strategy, the range runs from min(published α, our joint Ŭ_{12.5} α̂, −4%) to max(published α, our joint Ŭ_{12.5} α̂, +4%) a year, rounded outward to the next 2%.
    - Expected: about [−6%, +8%] for Buyout and [−14%, +4%] for VC. The Buyout upper end depends on the joint Ŭ_{12.5} α̂, which is still to be computed; the +7.3% a year in the published-estimates table is the U_{v,0} joint fit.
    - Where the deflator is infeasible, the curve is shown as missing.
  - **Published points in the overlay.** Only studies reporting a single-factor (CAPM-type) (α, β_MKT) pair can be placed on the curve. Multi-factor estimates (e.g. FNP12's 4-factor) are not on this plane.
    - From `step5/table_published_estimates.tex`: Buyout has DLP12 CAPM (−4.9% a year, 1.31), ACGP18 CAPM (+4.0% a year, 1.22–1.32) and Boyer et al. (secondaries, α ≈ 0, 1.76–1.79); VC has only DLP12 CAPM (−13.1% a year, 2.73).
    - **Checked 2026-11-29 in ACGP18 itself** (*J. Finance* 2018, Table III; local PE library).
      - **VC, CAPM: β = 1.80 (posterior SD 0.30), α = 0.00 a year (SD 0.01).** So the VC overlay has two CAPM points: DLP12 (−13.1% a year, 2.73) and ACGP18 (0.0% a year, 1.80).
      - Buyout, CAPM: β = 1.25 (SD 0.25), α = +4% a year (SD 0.01).
      - Sample: U.S. Preqin funds of vintages 1994–2008, cash flows 1994Q1–2015Q2.
      - Their α is the annual constant that makes the *value-weighted* average PME equal one at their estimated β, so compare it first with our FW series. Their β comes from a Bayesian latent-return model, not from an NPV criterion.
      - The other single-factor rows (an equal-weighted index, a traded S&P 500 factor) use different market proxies and are not on our MKT plane.
    - **How to read the overlay.** A published (α, β) point is compared with our pointwise band *at its α*: is the published β inside our band at that α? That is a valid one-dimensional statement however the study estimated its α. It does not test the point against our curve's α-profile.
    - The text must say that published points differ in sample and vendor, so they shift levels, not only positions on the curve.
  - **Manuscript wording.** No pre-registration prose (Section 0A). For example: "Table 6 reports the local slope and the break-even α instead of an arbitrary α grid; Figure X spans our joint and the published estimates." 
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
- **Arithmetic in Tables 5–6** (`table_E1_beta_jbes.tex`, `table_E2_alpha_beta_jbes.tex`).
  - α + βF̄ and β_eq are correct at every horizon (F̄ = 0.793%/month). This is an arithmetic check only. Under direction A the right normalization is F̄*, not F̄ (Section 1B, A1).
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
- The score intervals quoted in Table 5 and at `:719` are hard-coded text, not computed output (R2-8).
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

**Second review of this plan (2026-11-29).** Another agent reviewed this plan. Its transcript lists edits to `jive_pathiv_extensions.R` and this file, but git shows no change beyond the user's commit `f1b0844`. Its six points, checked:
- **Accepted:**
  - the D5 vs Phase 3 contradiction on joint (α, β), now resolved by keeping a compact Table 6;
  - stale table numbers (the empirical tables are Tables 5–6);
  - recording √Û_0 under heterogeneity in G2;
  - rewording the S12 comments instead of stripping them.
- **Accepted in part:**
  - **G1(iii) threshold split.** Adopted, but its premise was wrong. It said no V = 25 fixed-b test meets 10% under persistent or calendar shocks, yet Path-IV AR rejects only 2.7% / 6.0% there.
  - **Buyout optics.** Added to D1. Its claim that null-score p-values for Ŭ do not reject β = 1 is unverified, since they have not been computed for Ŭ; this is now a G1 task. Its pretest alternative is Q6.
  - **Supplement target.** Kept as soft. The claim that JBES has no supplement cap is unverified.

**Third review (2026-11-29).** Another AI model audited the plan and the scripts; see Section 0A.
- All its numerical claims were re-derived from the output files: the corrected Wald p-values 0.084 / 0.079 at the plug-in, the scale-free condition numbers, the variance inflation at F̄*, the corrected QLR at β = 1, and the convexity drag of 0.241 (scratchpad check: mean F_u/G_u = 0.552 against F_u 0.793 at β = 1.147).
- Scripts corrected and re-run:
  - `A0_ridge_check.R` adds `Fbar.star.pct`, `var.ratio.at.Fbar.star` and `cond.scalefree`, and renames the raw number to `cond.number.raw.units`.
  - `I2_qlr_sets.R` and `P1_plugin_H_empirical.R` now report uncorrected and first-step-corrected QLR sets.
- Corrected QLR sets: Buyout [0.960, 1.522] (EW) and [0.973, 1.709] (FW) at 12.5 years; [0.960, 1.534] and [0.948, 1.722] at the plug-in.

**A-G2 (run 2026-11-29).** Results are in Section 1B, "A-G2 result".
- The criteria and cells were fixed in the plan before the run. A design fact, H0*(θ0) by cell, was measured on four draws per cell without looking at any estimate.
- The G1 reproduction check passed on three seeds before the full run, and on all 300 overlapping seeds in it.
- The break-even root-finder was replaced after the first run (secant divergence at V = 100). The rerun reproduces every other column exactly.

**A-G1: Proposition A (2026-11-29).**
- A0's "corr.implied = corr.formula" is an algebraic identity, because both are built from the same J_v. So A1_propA_check.R tests the first-order geometry against the actual sample criteria. Results are in Section 1B, A-G1.
- All of Proposition A's closed forms were confirmed on a random exact quadratic.
- A contrast column ("α at β = 1, first order") used the wrong anchor, (0, β̂(0)) instead of the joint minimum. It was removed before the CSV was used.

**P1 check: plug-in horizon on Preqin and along the ridge (run 2026-11-29).**
- Code: `results/exploratory/P1_plugin_H_empirical.R` (tracked); output `extensions/P1_plugin_H_empirical.csv`. It produced the Section 1A table and the ridge-stability evidence.
- At the plug-in horizon, Ŭ moves by at most 0.013 from the 12.5-year values. The Buyout score test still rejects β = 1 (p = 0.029 EW, 0.022 FW).
- Ĥ0* at the joint ridge point vs at α = 0: Buyout 12.25 vs 11.50 (EW) and 12.35 vs 11.57 (FW); VC 12.33 vs 12.25 (EW) and 11.40 vs 11.50 (FW).

**Direction A, A-G0 (run 2026-11-29).**
- `results/exploratory/A0_ridge_check.R` (tracked; output `A0_ridge_check.csv`) produced the A1 table in Section 1B.
- The formula −1/√(1 + CV²) reproduces the Hessian-implied correlation exactly.
- The predicted trade-off slope (−1.44 / −1.41 for Buyout EW / FW) is within about 10% of the slope between the paper's joint and α ≡ 0 fits (−1.30 / −1.33).
- The exploratory QLR and ICC numbers (I2, I6) were first computed from a session-scratchpad script. They were then reproduced exactly by the tracked `results/exploratory/I2_qlr_sets.R` (output `I2_qlr_sets.csv`).

**H-G1 (run 2026-11-29).** Results are in Section 2, "H-G1 result".
- An outside review of the decision brief was checked against the files. Its Path-IV RMSEs are correct for the designs it lists, but it left out the designs where (b1) beats Path-IV, and its bias prediction for (e) at β₀ = 1.5 was half the actual value.
- (e) was run once (mode `e`); its first step matches the stored draws to 5·10⁻¹⁵. `P1_plugin_H_empirical.R` now also reports (e).
- The run order (c first, then (d) only if (c) failed) was written into Section 1A before the run.
- (b1) was added after (c) failed and is labelled post hoc throughout.
- Checks: β̂_{U,0} and the (b) estimate match the stored draws to 5·10⁻¹⁵; the per-unit horizon code reproduces the scalar helpers exactly; the pooled per-vintage roots reproduce `empirical.H0.star(..., param = "Alpha")`.
- One patch attempt failed on a text anchor that matched twice (the known trap); the edit was redone with the Edit tool before any run.
- `P1_plugin_H_empirical.R` now reports four horizon rules; its (b) and fixed-12.5 rows reproduce the earlier values.

**R2-11 (run 2026-11-29).** Results are in Section 2, "R2-11 result". One attempt to patch the script failed on a text anchor. The re-run it triggered reproduced identical numbers, which confirms the script is deterministic.

**Gate G2 (run 2026-11-29).** Results are in Section 2, "G2 result". A first attempt to add the extra designs failed (a text anchor matched twice), so the script re-ran the four standard designs. That re-run reproduced identical numbers, which confirms the script is deterministic.

**Score-set and G3 checks (run 2026-11-29).** Results are in Section 2, under "Score-set check" and "G3 check".

**Gate G1 (run 2026-11-29).** Results and verdict are in Section 2, "G1 result". The run reproduced A1's draws exactly, so the oracle columns there are checked numbers, not re-quotes.

**Not verified** (taken from the paper's own description):
- That Design A′ satisfies (P).
- That `u_vc_shared` uses the default 15 deals per fund (`mc_designs.yaml:15`, `no_deals: 15`).

---

## 11. New ideas after the gates (2026-11-29; proposals, not decisions)

*Principle:* each idea should **replace** an existing piece of the paper, not add one, so that the revision gets simpler.

*Status after direction A and the three-pillar decision (2026-11-29):* the authors chose direction A, which is related to C below, as pillar 3 of a streamlined storyline (Section 1A). The table in Section 1B gives each idea's role under A:
- I1 absorbed, as E-A1 without the "cost of capital" framing;
- I2 dropped after the third review (invalid in 2D; no gain in 1D);
- I3 and I4 repurposed, as "what breaks the ridge" and as information on α;
- I5 moved into the pillar-2 agenda (T3), I7 deferred;
- I6 dropped.

The two broader directions discussed in the same session are recorded at the end of this section.

**I1. Make the total excess discount rate the empirical headline.**
- *Problem it addresses:* α and β are not separately identified, and the single-factor β is a total loading.
- *Idea (as first proposed; the "cost of capital" framing was later rejected, see the status above):* the identified object is α + βF̄, the cost of capital of PE cash flows. That is what LPs, secondary buyers and NAV valuation need.
- *Evidence:* it is precisely estimated, with no new computation. At 12.5 years, Table 6's U_{v,H} gives Buyout 0.924 %/month (SE 0.052) EW and 0.969 (0.046) FW, about 11–12% per year in excess of the risk-free rate.
- *What it replaces:* the β/α ridge discussion.

**I2. Criterion-based (QLR / distance-metric) confidence sets as the single inference rule.**
- *Problem it addresses:* score sets have no upper bound, and Wald intervals are symmetric.
- *Idea:* the set is {b : 2V(Q(b) − Q(β̂))·Ĥ/Ψ̂ ≤ c_KV²}. Locally it equals the Wald test, but globally it follows the criterion's shape.
- **Dropped 2026-11-29 (Section 0A, items 4–5).** The table below was *uncorrected*. With the first-step correction, Buyout gives [0.960, 1.522] and [0.973, 1.709], and both include β = 1.
- *Evidence (`results/exploratory/I2_qlr_sets.R`, output `extensions/I2_qlr_sets.csv`, uncorrected columns):* on the data, two-step Ŭ_{12.5} gives bounded single intervals.

  | Series | QLR set | QLR at β = 1 (critical value² 7.78) |
  |---|---|---|
  | Buyout EW | [0.985, 1.497] | 6.82 |
  | Buyout FW | [1.010, 1.672] | 7.84 (rejects) |
  | VC EW | [0.186, 2.296] | — |
  | VC FW | [0.174, 2.608] | — |

  *(Uncorrected. The claim that this reconciles the score–Wald tension was wrong; see the corrected sets above.)*
- *Still needed:* a Monte Carlo size study on the G1 designs. It may share Wald's over-rejection under strong shocks.
- *What it replaces:* the score-test-plus-Wald rule (D4/Q8).

**I3. Estimate by vintage block, then aggregate with transparent weights.**
- *Problem it addresses:* under β-heterogeneity, the estimand is ambiguous in VC.
- *The analogy:* this is the "implicit weights" problem of the heterogeneous-treatment-effects difference-in-differences literature. Vintages are cohorts, and the pooled β is like a two-way fixed-effects coefficient whose weights are set by the estimator (U_{v,0} puts 35–52% on 1994 alone).
- *The remedy from that literature:* estimate by cohort group, then aggregate with weights the researcher chooses.
- *Applied here:* pair products on 4–6 vintage blocks of 50–80 funds each, aggregated with commitment weights or equal weights. G2 shows why: under heterogeneity, every pooled estimator lands above the vintage average (by +0.09 to +0.65).
- *What it replaces:* the VC "progression" narrative. It answers "which β?" with a stated weighting.

**I4. A contrast test between two consistent estimators that weight vintages differently.**
- *The test:* D = Ŭ − Path-IV.
  - Under homogeneous β, both are consistent with or without shared shocks, so D ≈ 0.
  - Under heterogeneity or α ≠ 0 they target different weighted averages.
- *Evidence from saved draws (G1/G2):*
  - The null SD of D is small without strong shocks: 0.019 Buyout core, 0.023 at c, 0.045 at 2c.
  - It is large under VC-scale shocks: 0.203.
  - Heterogeneity at SD 1.0 gives mean D = +0.142. Power against the no-shock null is 46%; against the shared-shock null it is 4%.
- *Data:* Buyout D = −0.046 EW and +0.140 FW. These are large relative to the EW null spread; the FW null was not simulated. VC D is +0.255 / +0.330, about 1.5 SD of the shared-shock null.
- *Reading:* this is promising as a Buyout misspecification check (heterogeneity or α ≠ 0) where the direct test is silent. It is weak in VC.
- *Still needed:* a stacked-influence SE and a size study.
- *What it replaces:* part of the direct-test discussion.

**I5. Duration matching per vintage.**
- *Problem it addresses:* R2-11 shows the right horizon follows the cash-flow schedule (7.9–15.9 years), and the pooled plug-in is noisy under shared shocks (G3).
- *Idea:* give each vintage its own H_v, so that its own score bracket vanishes. The supplement already notes that the first-step term then vanishes vintage by vintage. H_v could come from that vintage's own timing at a fixed reference, which is less noisy than the pooled plug-in that depends on β̂.
- *Assessment:* the most novel econometric idea and the riskiest; it needs a code change (per-unit horizons in `fast.horizon.scale` and `fast.unit.errors`).
- *What it replaces:* the fixed-12.5 rule and its exceptions (G3, R2-11, b15).

**I6. Report vintage risk as an economic quantity.**
- *Idea:* the pair-product level measures the between-vintage share of unexplained pricing-error variance, i.e. an intraclass correlation.
- *Evidence (EW, exploratory):* ICC = 0.11 for Buyout and 0.10 for VC. So about 10% of fund-level dispersion cannot be diversified within a vintage, although VC's absolute vintage component is four times Buyout's.
- *Why it matters:* it tells LPs how much vintage diversification buys.
- *What it replaces:* it reframes the direct test as an estimate, not only a test.

**I7. Data-driven Path-IV instruments.**
- *Problem it addresses:* R2-11 shows a mismatched J-curve proxy costs up to 30% in RMSE.
- *Idea:* build the instrument from the leave-vintage-out empirical cash-flow schedule, or from the other asset class's schedule in the same vintage. Validity is kept and precision recovered.
- *Assessment:* modest novelty and low risk.

**B. Hidden common risk across strategies (rejected 2026-11-29).**
- *Idea:* same-vintage pairs of funds from different strategies identify the covariance of vintage shocks across the 12 Preqin strategies, free of fund-level noise.
- *Why rejected:* the authors preferred A. Not pursued.

**C. A general theory of nonlinear present-value estimation (partly absorbed into A).**
- *Idea:* the finite-pool variance trap affects every method that estimates discount parameters from pooled noisy cash flows, for example GPME-style SDF estimation.
- *Under A:* the ridge result A1 does not depend on the estimator, so the paper states it generally. Re-estimating other published methods is deferred.

**The "cost of capital of private markets" framing (rejected 2026-11-29).**
- *Why rejected:* the authors judged it trivial, because the precisely identified level is close to what pooled excess IRR or PME already measure.
- *What survives:* the identified direction (E-A1), as a component of A.

## 12. File map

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
| G1: feasible Ŭ (Monte Carlo) | `r_project/simulation/mc_g1_feasible_unorm.R` → `results/mc_extensions/G1_feasible_unorm*.csv` |
| G1: empirical two-step SEs and p-values | `r_project/results/empirical_g1_unorm.R` → `results/figures_bovc_us_g1/extensions/G1_empirical_unorm.csv` |
| Score-set check | `r_project/results/empirical_g1_score_sets.R` → `extensions/G1_score_sets*.csv` |
| G2: heterogeneity | `r_project/simulation/mc_g2_heterogeneity.R` → `results/mc_extensions/G2_heterogeneity*.csv` (modes `full`, `extra`) |
| G3 check: plug-in horizon | `r_project/simulation/mc_g3_plugin_H.R` → `results/mc_extensions/G3_plugin_H*.csv` |
| R2-11: J-curve and schedule mismatch | `r_project/simulation/mc_r211_jcurve_mismatch.R` → `results/mc_extensions/R211_jcurve_mismatch*.csv` |
| H-G1 decision brief (Q11 record, archived) | `2025 sdf paper/jbes/archive/hg1_decision_brief.md` |
| H-G1: horizon variants (a)–(d), post-hoc (b1) and (e), Path-IV comparison | `r_project/simulation/mc_hg1_horizon_variants.R` (modes `full`, `d`, `e`) → `results/mc_extensions/HG1_horizon_variants*.csv` (`_six.csv` holds all rules) |
| P1 check: plug-in horizon on Preqin, Ĥ0* along the ridge (exploratory) | `r_project/results/exploratory/P1_plugin_H_empirical.R` → `extensions/P1_plugin_H_empirical.csv` |
| Q13: r_⊥ SE validation (6 cells) | `r_project/simulation/mc_ag3_rperp.R` → `results/mc_extensions/AG3_rperp*.csv` |
| Step 7: all main-text and supplement exhibits | see Section 7, "Exhibit build" (`results/jbes_main_exhibits.R`, `results/jbes_supp_exhibits.R`, `results/pillar3_figure.R`, `simulation/optimal_H_theory/figure_optimal_H_theory_{AB,C}.tex`) |
| A-G3: pillar-3 empirics, draft Table 6 and trade-off figure | `r_project/results/pillar3_exhibits.R` (compute) and `pillar3_figure.R` (figure, table) → `results/figures_bovc_us_g1/pillar3/` |
| A-G2: pillar-3 Monte Carlo (8 cells) | `r_project/simulation/mc_ag2_pillar3.R` → `results/mc_extensions/AG2_pillar3.csv`, `AG2_pillar3_draws.csv` |
| A-G1: Proposition A draft (main-text block and supplement proof) | `2025 sdf paper/tex/drafts/prop_A_draft.tex` (compiles standalone) |
| A-G1 check: first-order geometry vs the sample criteria (exploratory) | `r_project/results/exploratory/A1_propA_check.R` → `extensions/A1_propA_check.csv` |
| A-G0: first-order ridge check (exploratory) | `r_project/results/exploratory/A0_ridge_check.R` → `extensions/A0_ridge_check.csv` |
| I2 QLR sets and I6 ICC (exploratory) | `r_project/results/exploratory/I2_qlr_sets.R` → `extensions/I2_qlr_sets.csv` |
| Shared loader for exploratory scripts | `r_project/results/exploratory/common_load.R` |
| Run logs (gitignored) | `results/mc_extensions/*.log` |
