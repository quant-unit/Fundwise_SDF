# JBES revision plan (working version)

*Branch:* `revision-2026`. *Last updated:* 2026-12-03, Section 13 done: all six points of the mock referee report of 2026-12-02 integrated, committed (`3290fd4`, `6106ae8`), exhibits rerun clean (`bd0b2ca`), package rebuilt (`ef26024`); point-by-point record in `response_to_referee_2026-12-02.md`. Not pushed. *Earlier:* 2026-12-02, Section 13 added. *Before that:* 2026-12-01, after reaching the 35-page JBES target, referee-proofing, auditing both supplementary documents, renaming the optional companion to *Additional Results*, and rebuilding the submission package.

*What this file is.* The working plan and status ledger for the JBES submission. It records what is decided, what the text says, and the final packaging checklist (Phase 5).

*Where the full record is.* `archive/revision_plan_record_2026-11-29.md` is a frozen copy of this file as it stood before slimming. It holds every gate's design, the pass criteria fixed before each run, the full result tables, the round-1 history, the verification log, the discussion behind Q1–Q14 and the list of new ideas.
- Section numbers here match the record's wherever a section was kept.
- Sections 5 (where round 1 was wrong), 6 (status of round-1 points), 10 (verification log) and 11 (new ideas) exist only in the record.
- Sections 2 and 8 here are short summaries of the record's.
- "The record" below always means that file.

*Commits through `9cdc8ae`, all pushed:*
- Neon's revision: `cb580dc`, `74fc852`, `ef3eca0`;
- plan, gates G1–G3, R2-11, direction A, third-review fixes, H-G1, Q11/Q12: `f1b0844`, `bd2b89b`, `98e40ea`, `35c7c68`, `5ea71d6`, `8b9dafb`, `ed95cfd`;
- Phase 3–4 rewrite, clean-commit exhibit regeneration, supplement audit/split, title & single-asset baseline: `877d4c1` through `d37c570`;
- Section 5 compression and exhibit-note streamlining: `d8a853d`, `8460238`;
- Section 4 compression (moving extended MC commentary to Online Supplement C.6): `c8d1d80`;
- Sections 2.2 & 3.1–3.4 streamlining, Intro MC+empirical merge, Remark B.5 → B.13, plug-in duration numbers → D.2, null-score unboundedness → C.4 (reaching 35 pages exact): `2cc5d9d`;
- Referee-proofing pass (benchmark-deflator framing, `GN18`/`GSW20`/`Martin12`/`Merton80`, Preqin quarterly timing, seasoned NAV stats & `BGK19`/`JLRS20`/`brown2023nowcasting`, pre-inception $H<0$ note, follow-on deals): `9cdc8ae`.

*Commits after that:* the authors' commits `633dab1` through `3cc7ce3` (Additional Results) are pushed. **Not pushed:** the response to the mock referee report of 2026-12-02, `3290fd4` (points 1–6), `6106ae8` (script names, null-referenced sets), `bd0b2ca` (clean rerun), `ef26024` (blind PDFs, README, archive), plus the documentation commit of 2026-12-03.

*Updates of 2026-12-01 (since committed and pushed by the authors, `633dab1`–`3cc7ce3`):*
- Archived `appendix_audit.md` and `appendix_audit_scan.py` into `jbes/archive/` (by the authors).
- Full scan and fixes across both the **Online Supplementary Material** (`sdf_paper_appendix.pdf`, 56 pp.) and the renamed **Additional Results** (`sdf_paper_supplementary_results.pdf`, 45 pp.), with all exhibit-note fixes synced into their R generator scripts; verified zero mentions of Additional/Supplementary Results in Main (`sdf_paper.pdf`, 35 pp.) and Online Supplement.
- Rewritten concise 1-page JBES cover letter + 1-page ASA data-exemption request (`jbes_cover_letter.tex`/`.pdf`), updated `jbes_replication/README.md`, rebuilt blind PDFs (`jbes_main_blind.pdf`, `jbes_supplement_blind.pdf`) and `jbes_replication.zip`, and updated this plan.

*Document map (`2025 sdf paper/jbes/`):*

| File | Role |
|---|---|
| `revision_plan.md` | **This plan and status ledger.** |
| `archive/revision_plan_record_2026-11-29.md` | The full record up to the slimming (see above). Do not edit it. |
| `archive/handover_prompt.md`, `archive/appendix_audit.md`, `archive/appendix_audit_scan.py` | Archived rewrite brief and earlier Online Supplement audit tools. |
| `archive/jbes_revision_recipe.md` | Editorial guide for the Phase 3 rewrite: structure, length budget, and the abstract and introduction moves. |
| `jbes_cover_letter.tex` / `.pdf` | The 1-page JBES cover letter plus 1-page ASA data-exemption request and package summary. |
| `build_jbes_replication.sh`, `jbes_replication/`, `jbes_replication.zip` | The anonymized JBES replication package. |
| `archive/` (other files) | Superseded plans and records, kept for provenance; do not edit. |

*Table numbers:* in the compiled 35-page main text (`sdf_paper.pdf`), the three main tables are **Table 1** (`tab:mc_three_panel`), **Table 2** (`tab:u_l2_beta`), and **Table 3** (`tab:pillar3`), and the two figures are **Figure 1** (`fig:optimal_H_theory`) and **Figure 2** (`fig:tradeoff`). Earlier sections of this plan retain their original working shorthand ("Table 5" = `tab:u_l2_beta`, "Table 6" = `tab:pillar3`, "Proposition A" = Proposition 3).

---

## Read first: current state (2026-12-03)
*This block summarises what is decided and where the submission package stands. Where older text below conflicts with this block, Section 0A or Section 0B, those three win.*

**Submission package status (ready for final author read-through and portal upload):**
- **Main manuscript** (`jbes_main_blind.pdf`, from `sdf_paper.tex`): **35 pages exact** (12 pt double-spaced, Conclusion p. 30, End Matter p. 31, References pp. 32–35; 151-word abstract, 2 figures, 3 tables), 0 errors, 0 undefined references, blind metadata & leak scan clean.
- **Online Supplementary Material** (`jbes_supplement_blind.pdf`, from `sdf_paper_appendix.tex` + `sdf_paper_online_appendices.tex`): **69 pages** after the 2026-12-03 second-round response (56 before 2026-12-02; above the old soft target of 65; Appendices A–D), 0 errors, 0 undefined references, 0 overfull boxes, zero mentions of Additional/Supplementary Results, blind metadata & leak scan clean.
- **Title page** (`jbes_titlepage.pdf`): 1 page, non-blind.
- **Cover letter** (`jbes_cover_letter.pdf`): 1-page concise JBES pitch + 1-page ASA data-exemption request and 4-file package summary (now states 69 supplement pages).
- **Replication archive** (`jbes_replication.zip`): rebuilt 2026-12-03 via `build_jbes_replication.sh` (168 files) with the new generators and checks and a renumbered `README.md`; leak scan clean; a fresh unzip reproduces the public exhibits, the synthetic verification and the unit tests.
- Blind PDFs are built in `tex/` (`jbes_main_blind.pdf`, `jbes_supplement_blind.pdf`).
- **Optional companion (not part of the JBES submission):** *Additional Results to "Cash-Flow Pricing of Non-Traded Assets"* (`sdf_paper_supplementary_results.pdf`, 39 pp. after the authors moved old S.1 and the literature section to `sdf_paper_additional_remarks.tex` (prefix R) on 2026-12-03, 0 errors, 0 warnings, 0 overfull boxes; not cited anywhere in Main or Online Supplement).

**Locked decisions**

| Topic | Decision | Detail |
|---|---|---|
| Headline estimator | Two-step Ŭ_{v,H}, with reference β̂_{U,0} | D1 |
| Horizon | Fixed H = 12.5 years, presented as the data's duration match. "Empirical plug-in duration matching" stays as a **short paragraph in Section 3** and serves as the data check. Data-driven horizon selection is **one plain future-research mention in the conclusion**, with no details. | 1A, "Pillar 2 decided"; Q11 |
| Inference | One-dimensional fixed-b Bartlett HAC only. Null-score tests for β = 0, β = 1 and lower bounds, at α = 0 and along the curve; the latter give the break-even α (Q10). First-step-corrected Wald intervals, labelled approximate. No QLR. | D4; 0A |
| Storyline | Three pillars in one main section: (1) pair products; (2) optimal-horizon theory; (3) what is identified | 1A |
| Pillar 3 | The precise combination r_⊥ = α + m_F·β, the trade-off curve β(α), and the α at which β = 1 | 1B |
| Scope | Section 0A is binding: one in, one out; one-dimensional inference; no gate language in the paper; detail goes to follow-up papers | 0A |
| Writing | **Readability before compression.** Final goal 35 pages (JBES instructions; achieved 2026-12-01). | 0B |
| Cuts | QLR and the CHT framing, Europe, T4/T5, feasible plug-in rules and T1/T2, direction B, I6, I7, Path-CUE (Q3); the log-linear deflator is supplement robustness only (Q4) | 0A |
| Title | **"Cash-Flow Pricing of Non-Traded Assets"** (2026-12-01: "Pooled" dropped again, single-asset baseline added; supersedes Q1 and the 2026-11-30 versions) | 1A, Title |

**Completed (Phases 1–5):**
- All validation runs (G1, score sets, G2, G3, R2-11, H-G1, P1, A-G0 to A-G4, r_⊥ check), Phase 3–4 full rewrite and claim fixes (R2-1 to R2-11, S1–S14), clean-commit exhibit regeneration, 35-page trim, referee-proofing (`9cdc8ae`), full audit & fixes of both Online Supplement and renamed *Additional Results*, concise 1-page cover letter + data-exemption request, blind PDFs, and replication zip.

**Remaining (2026-12-03):**
1. Author review of the Section 13 changes, above all Proposition C.3 and its proof (C.3), Lemma B.2 (B.11) and the new §5.2 Buyout wording.
2. Decide whether 68 supplement pages are acceptable or whether to move material to the Additional Results.
3. Optional: citations considered but not added (SPJ08; NAV-conservatism papers); Additional Results Table E1 still says "c_v bound" (not submitted).
4. Final author read-through of the submission files (`tex/jbes_main_blind.pdf`, `tex/jbes_supplement_blind.pdf`, `jbes_titlepage.pdf`, `jbes_cover_letter.pdf`, `jbes_replication.zip`).
5. Push `revision-2026`, then upload to the JBES portal.

**Open questions:** none. Q1–Q14 are all decided (Section 8).

**New (2026-12-12): mathematical review.** `math_review/README.md`; response in `response_to_math_review_2026-12-12.md`. The main text, supplement and simulations changed, so the page counts, blind PDFs and replication archive listed above are out of date until they are rebuilt. The checks it taught us are in **Section 0C**.

**New (2026-12-02): mock referee report, major revision.** `jbes_referee_report_2026-12-02.pdf` raises six points. Every factual claim in it was verified against the files, and the referee's Buyout reruns reproduce exactly. The response plan, all numbers and the work order are in **Section 13**; all of it is done (2026-12-03) and recorded point by point in `response_to_referee_2026-12-02.md`.

**What changed after the pillar-3 runs** (Section 1A, "Refinements"): the Buyout break-even statement becomes the empirical takeaway; the ridge explains only part of the published disagreement; identification strength is local; Theorem 2(c)(ii) moves to the supplement.

---

## 0A. Scope rules (binding)

*Round 2's main criticism was scope creep. A third review (another AI model, 2026-11-29) audited the plan and the scripts, and the authors agreed that "the creep risk is real". Where older text conflicts with this section, this section wins. The third review's item-by-item audit is in the record.*

### Scope rules
- **One in, one out.** No new estimator, inference object or exhibit without removing one.
- **Page budget.** Final goal: 35 pages including references, figures and tables, as the JBES instructions state (authors, 2026-12-01; the earlier 40-page cap came from older notes). Readability comes before compactness: no heavy cutting now, a draft may run over the goal, and the trim is the last step (Section 0B). Each pillar gets one theory statement, one main-text Monte Carlo exhibit and one main-text empirical exhibit.
- **No internal process language** in the manuscript (gates, "pre-registered", "post-hoc"). The paper reports the Monte Carlo fully, failures included: the β₀ = 1.5 bias, and Wald size under strong and calendar shocks. It justifies its choices by that evidence and by the comparison with U_{v,0}. It must not present simulation-driven choices as fixed in advance.
- **Notation** (CV_w, r_⊥, F̄*, Ĥ0*) stays out of the abstract, the introduction and the conclusion.
- **One-dimensional inference only.** No two-dimensional sandwich, QLR set or joint confidence region anywhere in the paper. The r_⊥ validation confirmed this rule (Q13).
- **Detail goes to follow-up papers** (authors, 2026-11-29). The paper keeps the fundamental results; detailed variant analyses go to the conclusion as one plain sentence, or to later work.

### Final scope

| Pillar | Theory | Main-text Monte Carlo | Main-text empirics |
|---|---|---|---|
| 1. Pair products (U) | Theorems 1–2 (2(c)(ii) moves to a supplement remark) | finite-pool bias (panel A of the Monte Carlo table) | L2 against U_{v,0} (Table 5) |
| 2. Optimal-horizon theory (duration matching) | Proposition 2, reorganised as the theory of the optimal horizon, plus a transportability remark | fixed 12.5 against the duration match at the true loading, across deal schedules and shock levels (panel B) | Table 5's U_{v,0}-against-Ŭ_{12.5} columns, plus the Section 3 plug-in paragraph. The horizon-profile figure goes to the supplement (Q12). |
| 3. What is identified | Proposition A: the precise combination r_⊥, the trade-off slope −1/F̄*, the α ≡ 0 projection and the break-even α | curve recovery and band coverage in the 8 A-G2 cells (panel C) | Table 6 and one trade-off figure with the published estimates overlaid |

**Inference:** fixed-b Bartlett HAC, one-dimensional problems only.
- Null-score tests for β = 0 and β = 1 on the α ≡ 0 slice.
- The break-even α, where β̂(α) = 1, with a set from inverting the null-score test of β = 1 at each fixed α (Q10).
- First-step-corrected Wald intervals, for the slice and pointwise along the curve.

### Cut from this paper
- **QLR / criterion-based sets and the Chernozhukov–Hong–Tamer framing.** They are invalid in 2D. In 1D, the corrected sets nearly equal the Wald intervals: Buyout [0.960, 1.522] and [0.973, 1.709], against Wald [0.97, 1.53] and [0.98, 1.73].
- **The Europe data** and cross-market identification.
- **T4** (MSE-optimal horizon; Proposition 2(iii) already covers it) and **T5** (now the two-sentence P1 check).
- **Feasible plug-in horizon rules and T1/T2** (consistency and inference with an estimated horizon). Moved to the conclusion as future research on 2026-11-29 (Q11). The H-G1 code and outputs stay in the repository as the starting point for that work.
- **The full A-G2 grid;** its 8 cells remain.
- **Out of the main text:** direction B, I6, I7, Path-CUE and the log-linear deflator (supplement at most).

### Third-review points that still shape the text
- **The precise combination is α + m_F·β** (minimum variance), not α + F̄*·β. The latter is constant along the valley floor of the criterion and (1 + CV²) times as variable (Section 1B).
- **F̄_v is a deflator-adjusted excess return,** not the raw market excess return: over 1985–2021 at β = 1.147, F_u/G_u averages 0.552%/month against F_u's 0.793 (Section 1B).
- **Never report the raw-unit condition number;** it is a unit artifact. The scale-free version is a monotone function of ρ and is not needed in the paper.
- **The Buyout test of β = 1 rests on the null-score test alone.** The corrected Wald test, U_{v,0} and Path-IV do not reject. The text therefore states it through the break-even abnormal return (Section 1A, refinement 1), not as a firm "β > 1".
- **The direction of the heterogeneity effect depends on the pattern** (Section 2, G2).
- **Kept against the review:** the first-step correction in the null-score test (plugging in the first step's estimated influence is standard, and the corrected test kept size ≤ 5.6% in all ten (X) designs), and the middle ground on disclosure (no gate narrative, but no pretence that simulation-driven choices were fixed in advance).

---

## 0B. Writing guidance for the rewrite (authors, 2026-11-29)

*Guidelines, not rules. They are here because this plan is written in a compressed working style that must not leak into the paper. Where following one would make a passage worse, use judgment.*

**Readability first, length last.**
- **Final length goal: 35 pages (authors, 2026-12-01).** The JBES instructions (updated 25-07-2025) say a typical paper is "no more than 35 pages, which includes the abstract, tables, references, and figures", double-spaced in 12 pt, and they discourage very small type. The earlier 40-page cap came from older notes.
- Pleasant readability matters more than the page count. Write each section for clarity first; no heavy cutting or compressing now at the cost of understandability (authors, 2026-12-01). A draft may well run over 35 pages, and that is fine.
- The 35-page goal is a final-finish target, checked in Phase 5, not a constraint while drafting.
- When trimming at the end, cut content rather than words. Move a robustness result, a secondary remark or a proof step to the supplement; delete a point that is made twice (the introduction, the section and the conclusion often repeat each other); merge two exhibits that do the same job. Do not reach the cap by squeezing sentences.
- If the trim needs a judgment about what the paper is about, list the candidates and ask the authors.

**Natural prose, not compressed notes.**
- Write full sentences with ordinary connectives (because, so, which means, by contrast). A reader should be able to follow a paragraph without decoding it.
- Give the intuition before a formal statement, and say afterwards what the result means for someone who prices risk from cash flows.
- One main point per paragraph, stated early in the paragraph.
- Avoid the shorthand of working notes: slash pairs ("1.25/1.35", "EW/FW"), arrows, "vs", stacked parentheticals, chains of "i.e." and "e.g.", and long runs of numbers inside a sentence. As a rough guide, a sentence carries two or three numbers at most; more belong in a table, with the text pointing to it.
- Prefer plain words. Introduce each technical term once, in words, where it first matters, and then use it consistently.
- Do not copy wording from this plan into the paper; rephrase it for the reader.
- Keep existing text that reads well. Rewrite a passage because it is wrong, unclear or out of place in the new structure, not for the sake of rewriting.

**Terms and notation.**
- One name for each object throughout. For example: abnormal return (α), market loading or loading (β), vintage, pair products, duration-matched horizon, break-even abnormal return. EW and FW can be used in tables once defined; in running text, "equal-weighted" and "fund-size-weighted" read better at first mention.
- No notation in the abstract, the introduction or the conclusion (Section 0A). In the main sections, use symbols where a statement needs them, and say in words what each displayed equation does.
- Plan vocabulary stays out of the paper: gate names, the R2-x, S-x and Q-x labels, "pillar", "direction A", "oracle", "pre-registered", "post hoc", and Monte Carlo design codes such as `u_vc_shared`. Name the designs by what they are ("strong shared shocks on the Venture Capital calendar"). The recipe's "three questions" is the reader-facing name for the three pillars.

**The paper's own guardrails.** The comment block at the top of `sdf_paper.tex` (lines 70–98 at `ef3eca0`) points the same way for the abstract, the introduction and the conclusion: natural English, no formulas or Greek letters, no p-values or runs of numbers. Keep it, with its headings reworded as S12 says. Where its abstract target (115–140 words) and the recipe's (120–150) differ, aim for 120–140.

**Claims and exhibits.**
- Claim what the evidence shows and no more: "near-zero bias and competitive error", not "best"; "borderline" where only one test rejects. State each limitation once, next to the result it qualifies, rather than hedging every sentence.
- Introduce every exhibit in the text by the comparison it is there to show, and quote the two or three numbers that carry the argument. Table notes explain how to read the table; they do not repeat the text.
- Every number in the text comes from an output file or a generated exhibit. Recompute rather than copy a number from this plan when in doubt.

---

## 0C. Checks before a claim goes into the paper (2026-12-13)

*From the mathematical review of 2026-12-12 (`math_review/README.md`, response in `response_to_math_review_2026-12-12.md`). Checks 1 to 10 answer mistakes the review found after earlier rounds had passed them; checks 11 to 13 come from carrying out the revision. Commits and dates were checked in git.*

**Numbers and simulations**
1. **No typed claims in table notes.** Words such as "every", "never" and "at most" come from a computed value or a `stopifnot` in the generator. *Why: until 2026-12-07 the Path-IV note printed the computed share of draws without a root. The new simulation (70b5235) no longer saved the root count, and a typed "finds a root in every draw" replaced it. That was false.*
2. **Save the solver's status with every estimate:** number of roots, fallback used, bound hit. Otherwise nobody can check the note later.
3. **A label must pass its own definition.** Before a column is named after a theoretical object, evaluate the defining equation at it. *Why: from 2026-11-29 (5ab7930) Table 1 called a per-draw timing rule H_0\*(θ_0). The expected score at that horizon was not zero, and the column blamed the theory for a bias that the rule caused. Likewise, until 2026-12-13 Supplement Table C.1 showed Design A as Design A': only the comment in the code said A', the design name did not.*
4. **Estimate a target and test its coverage on different draws,** and report the target's Monte Carlo error. *Why: the averaged break-even target (3290fd4) used the same 500 draws for both.*
5. **One range, one rule.** Do not pool a fixed horizon and an infeasible one in a single "x% to y%".
6. **Say what is rejected.** "Size" only if the criterion's target is the hypothesised value; otherwise "rejects the true loading".

**Theory**

7. **Try to break it first.** Before writing "unique", "exact", "strictly" or "if and only if", search for a counterexample with two states, two funds or two deals. *Why: three claims (Path-IV uniqueness, exact unbiasedness with a fitted reference, overlap lengthens the matched horizon) fell to examples of that size.*
8. **Fixed reference or fitted reference?** State which version a result covers. An exact result for a known reference is only a limit result once the reference is estimated.
9. **Match the assumption to the process.** For each test, name the sum that is normalised and check that the assumption is about that sum. *Why: the direct test uses the level of the criterion, while A5 restricts only its score.*

**Data conventions**

10. **Write the convention from the code, then vary it once.** This covers the valuation origin, window end points, grids and dates. *Why: the text used the fund's own start date and 151 monthly dates, the code the vintage's first date and 150. Moving the origin to December 31 lifts the equal-weighted Buyout p-value from .023 to .054.*

**Before handing over**

11. Long runs write their results after every design, not only at the end. Before calling a run done, open its output file and look for the new rows. *Why: the December 31 rows of the Buyout robustness table were noted as saved but were not in the file; only a `stopifnot` in the table generator caught it.*
12. Placeholders use one marker (`@@NAME@@`), and the final build greps for it.
13. Look at the rendered pages, not only the log. *Why: `\singlespacing` at the start of every float added an empty line to the running text, and no log reports that. Use `\setstretch{1}`.*

**From the second read (2026-12-13, `math_review/second_read.md`)**

14. **Fix the construction, not the table.** After a correction, search all generators and both documents for the same construction. *Why: on 2026-12-12 the averaged-target exhibit searched the whole range of abnormal returns, but its sister simulation (A-G2b) still searched 12 points either side. Its rates for "wholly above" stood in three passages and two tables, and 6 of the 8 sets behind them also accept -24% a year.*
15. **A statement about a whole set needs a search of the whole domain,** end points included. Say that a grid can miss narrow pieces.
16. **More conditioning is a new assumption.** Independence and zero means given a fund's own design need not hold given all designs. State both again whenever the conditioning set grows.
17. **After a theorem is narrowed, reread the introduction, the section leads and the cover letter against it.** They are written first and corrected last.
18. **No chronology without a record.** "Fixed in advance" only if the history shows it. *Why: the 12.5-year horizon was kept after a simulation round, so the paper now says "throughout".*

---

## 1. Decisions

*Current decisions only. The reasoning before G1, and the options each decision replaced, are in the record.*

### D1. Headline estimator: two-step Ŭ_{v,H} at H = 12.5 years, the data's duration match
- Two-step Ŭ_{v,12.5}, with reference θ_ref = (0, β̂_{U,0}), is the headline estimator for every series (Q5–Q7, Q11). It is also the criterion over (α, β) for pillar 3.
- **Why one estimator family.** Ŭ_{v,H} nests U_{v,0} at H = 0, so the paper can present a single family:
  - pair products remove idiosyncratic finite-pool noise;
  - scale-normalized compounding to the duration-matched horizon removes the first-order shared-shock bias;
  - the direct test tells readers when the horizon matters.
- **Evidence.**
  - The feasible two-step version matches the oracle in the Monte Carlo (Section 2, G1), and its RMSE is below U_{v,0}'s in every design without shared shocks (e.g. Buyout core 0.080 against 0.088).
  - In the data, the reference choice moves Ŭ_{12.5} by only 0.007–0.026, and Ŭ is flat over 10–15 years (Section 9, N2).
- **What the text must handle.**
  - The choice was made after G1, whose pre-registered rule it failed; the fallback U_{v,0} failed the same checks by wider margins. No gate narrative in the paper, but no claim that the choice was fixed in advance (Section 0A).
  - **Buyout optics.** The direct test does not reject in Buyout, yet Ŭ_{12.5} gives 1.249 (EW) and 1.354 (FW), and FW lies above L2 (1.224), the benchmark the paper calls biased upward. This is defensible if explained: the Buyout estimates are within about one SE of each other across criteria.

### D2. What the α ≡ 0 estimate means
- The single-factor estimate is a **total excess-return loading**, roughly β + α/F̄*, not a pure risk exposure. That conversion is first order and local (Section 1A, refinement 5).
- It stays a main result, read as one point on the trade-off curve β(α). The identified combination and the break-even abnormal return are reported next to it.
- Vintage weights q_v = 1.
- Both EW and FW columns stay. They answer different questions: the average fund versus the average dollar.

### D3. Main empirical table: Table 5 (built: `jbes_main/table5_alpha0.tex`, label `tab:u_l2_beta`)
- **Rows:** Buyout EW and FW, VC EW and FW.
- **Columns:** L2; U_{v,0}; Ŭ_{12.5} with its corrected SE, approximate 95% interval and null-score p-value for β = 1; Path-IV; the direct test (√Û_0 and its p-value). The note gives the score sets and the data's duration match for each series.
- **Reporting rule.**
  - Where the direct test does not reject (Buyout), the estimate is the answer, and Path-IV agrees with it.
  - Where it rejects (VC), report Ŭ_{12.5}, U_{v,0} and Path-IV as a range. Say that the data cannot tell shared shocks from vintage heterogeneity (Section 2, G2), and do not pick a point inside the range.
- The pillar-3 summary is a separate Table 6, with one trade-off figure (Section 1A, "Main exhibits"). The full horizon table and the horizon-profile figure go to the supplement.

### D4. Inference rule: one-dimensional, fixed-b Bartlett HAC
- **Tests.** Tests of β = 0 and β = 1, and the 95% lower bound, come from the null-evaluated fixed-b Bartlett HAC score test with the first-step correction. Along the trade-off curve, the same test of β = 1 at each fixed α gives the set for the break-even abnormal return (Q10).
- **Intervals.** Interval width comes from the Wald interval β̂ ± c_KV(b) × SE_HAC, with the first-step-corrected SE, labelled approximate: it over-rejects under strong shared or calendar shocks (13–27% in G1). The same construction gives the pointwise bands along the curve.
- **Score sets.** The full score sets go in the supplement, stated plainly as unbounded above (Section 2, "Score sets").
- **No QLR,** no two-dimensional sandwich and no joint confidence region (Section 0A).
- **What the text must explain.** For Buyout, the score test rejects β = 1 (p = 0.023 EW, 0.015 FW, as in Table 5) while the approximate Wald interval just includes it ([0.97, 1.53] and [0.98, 1.73]). The Wald interval uses the score variance at the estimate and is symmetric; the score test uses the variance at the null value. Because the score test is conservative in the Monte Carlo, its rejection is the stronger evidence. Pillar 3 then turns this tension into a clean statement conditional on the abnormal return (Section 1A, refinement 1).

### D5. Moved to the supplement (or dropped)
- Raw U_{v,H} horizon profiles at every horizon, the full horizon table and the horizon-profile figure.
- The old seven-horizon joint (α, β) table. The 2D Path-IV AR figure stays out: it conflicts with the one-dimensional rule.
- The log-linear deflator (robustness only).
- HC3, the wild bootstrap and the block bootstrap; inception AR sets (P).
- Path-CUE: dropped, or one supplement line. Its RMSE is 1.5–7 times Path-IV's.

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
*Authoritative. The superseded subsections that record how the decision was reached ("Horizon rule", "Toward an optimal-horizon theory") are in the record.*

**Decision (authors).**
- The headline horizon is fixed at **H = 12.5 years**, presented as the duration match for this asset class's cash-flow timing.
- Feasible data-driven horizon selection (plug-in rules) is not part of this paper.
  - **"Empirical plug-in duration matching" stays as a short paragraph in Section 3** (authors, 2026-11-29). It is the data check that corroborates 12.5.
  - The conclusion gives data-driven horizon selection **one plain future-research mention, with no details**, following JBES practice (authors, 2026-11-29).
- **Why:**
  - No feasible rule dominated in H-G1 (Section 2 here; the full tables are in the record).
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

**Empirical evidence.** In the main text: Table 5's U_{v,0}-against-Ŭ_{12.5} columns and the Section 3 paragraph below. The horizon profile of Ŭ on Preqin (`figure_E1_beta_profiles`), marking the data's duration match, is in the supplement (Q12).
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
- *(The longer draft paragraph proposed earlier on 2026-11-29 is withdrawn. Its points, the feedback of an inception-based plug-in and the reference and noise trade-off, stay in the archived brief and in the record as notes for a follow-up paper.)*

**Cut from the paper (kept in the repository for the follow-up work):**
- the feasible plug-in variants (b), (b1), (c) and (d), and (e) used as a feasible rule;
- the H-G1 pass/fail framing;
- G3's plug-in comparison;
- T1/T2;
- the plug-in column of the R2-11 table, which the H0\*(θ0) column replaces.

**Manuscript changes this implies (for Phases 3–4):**
- The paragraph "Empirical plug-in duration matching" (`sdf_paper.tex:532–535`) stays, kept short, as described above, without the α-root claim.
- Remove "plug-in horizon" language from the abstract and introduction.
- *(Superseded 2026-11-30: the title is now "Cash-Flow Pricing of Pooled, Non-Traded Assets"; see Title in Section 1A.)* The old subtitle's "Horizon Selection" had been kept on the reading that it is the theory of the optimal horizon.
- The replication package needs only the H0\*(θ0) column: mode `e` of `mc_hg1_horizon_variants.R`, or a slim exhibit script.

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

### Main exhibits (decided by Q10–Q14; all built in step 7)
Five main-text floats (Q12):
1. **One Monte Carlo table in three panels,** one per question (`jbes_main/table_mc_three_panel.tex`):
   - (A) finite-pool bias: L2 against U_{v,0} and Ŭ_{12.5};
   - (B) fixed 12.5 against the duration match H0\*(θ0), across deal schedules and shock levels;
   - (C) recovery of the trade-off curve at the true abnormal return, with band and break-even coverage.
2. **Table 5,** the α ≡ 0 estimators (D3).
3. **Table 6,** the pillar-3 summary (`pillar3/table_pillar3.tex`), one row per series, all rates in % a year:
   - β̂ at α = 0, equal to Table 5;
   - the local slope dβ/dα at α = 0, per +1% a year;
   - the break-even abnormal return, with its null-score set;
   - the joint minimum (α̂, β̂).
   r_⊥ and ρ are not in the table (Q13, Q14); the text gives them as illustrations.
4. **The trade-off figure** (`pillar3/figure_tradeoff.pdf` and `.tex`): β̂(α) with pointwise corrected-Wald bands, the α ≡ 0 points, the joint minima and the published single-factor estimates.
5. **The Proposition 2 figure, Panels A–B** (`tex/figure/figure_optimal_H_theory_AB.pdf`). Panel C goes to the supplement.

Table 1 (the estimator hierarchy) is folded into the text (Q12). The horizon-profile figure, marking the data's duration-match range (11.0–14.2 years), goes to the supplement; the Section 3 plug-in paragraph carries its message.

### Fit with the editorial recipe (checked 2026-11-29)
*Source: `archive/jbes_revision_recipe.md`.* **Verdict: compatible.** The recipe's structure is this plan's storyline in reader-facing words.

| Recipe | Plan |
|---|---|
| Three questions, in the same order in methods, Monte Carlo and application: (1) what within-vintage pairing fixes; (2) when duration matching helps; (3) what short vintage panels say about market exposure and abnormal performance separately | Pillars 1–3, in the same order (outline above) |
| Fixed 12.5 and a plug-in in **one** duration-matching subsection; one primary specification in the application; full horizon grids in the supplement | Q11: the headline at 12.5, and "Empirical plug-in duration matching" as a short paragraph in Section 3 |
| Inference as a compact final methods subsection | 3.4: one-dimensional fixed-b HAC only |
| One primary Monte Carlo exhibit per question, with question-based headings | "One compact exhibit per pillar" |
| Limitations that change the reading stay beside the text | Buyout borderline; heterogeneity vs shared shocks; first-order residual of the duration match; calendar shocks |
| Conclusion: two short paragraphs, at the level of interpretation | Short conclusion with no details (authors, 2026-11-29) |

**Targets taken from the recipe.**
- **Length:** the final goal is 35 pages, as in the JBES instructions (authors, 2026-12-01; until then the working length was near a 40-page cap, not the recipe's 30–34 pages). Readability comes first (Section 0B). The section budgets below are a guide to proportions, not targets.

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
- **The estimator and inference inventories:** merged into one account of how the main analysis is done. This is where Table 1's content goes.

**How the conclusion ends (Q12, decided 2026-11-29): on cash-flow pricing itself, not on a private-equity question.**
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
The title was "Cash-Flow Pricing of Non-Traded Assets: Finite-Pool Identification, Horizon Selection, and Inference", kept on 2026-11-29 (Q1). **Changed 2026-11-30 (authors): shortened to "Cash-Flow Pricing of Non-Traded Assets".**
- Reasons: generality; the subtitle promised horizon *selection*, which the conclusion leaves to future work; the abstract's first sentence now defines cash-flow pricing, so the short title stands on its own.
- Cost accepted: the title no longer signals an econometrics paper. The abstract, the keywords and the JEL C codes carry that.
- Renamed in the main text, both supplements, both title pages, the cover letter and the replication README. Not yet checked: whether another paper already uses this title.
- **Changed again 2026-11-30 (authors): "Cash-Flow Pricing of Pooled, Non-Traded Assets".** "Pooled" names the feature behind every result (the finite-pool bias, within-cohort pairing, what pooled cash flows identify) and matches the scope; it reads correctly for both levels of pooling in the introduction.
- **Changed again 2026-12-01 (authors): back to "Cash-Flow Pricing of Non-Traded Assets", with a single-asset baseline.** The variance trap is a property of squared-loss cash-flow pricing and is largest for one asset (a one-payoff asset is a multi-period return); pooling is the remedy the paper studies, not its scope. In econometrics "pooled" also suggests pooled regression.
  - Content added with it (drafts): main §2.2 "One fund, then two" and "What pooling does"; Supplementary Results S.2 "The Unpooled Baseline and Multi-Period Returns" (Proposition S.2.1; later S sections shift by one); numbers from `r_project/simulation/one_unit_baseline.R`.
  - Abstract sentences 1–2 (150 words), the introduction's pooling paragraph, one sentence in the trap paragraph and the roadmap were rewritten to match. Renamed in the main text, both supplements, both title pages, the cover letter and the replication README.
  - Title check done 2026-12-01 (web search for the exact title and its spelling variants): no paper uses it. Closest: Jarrow (2023), "The no-arbitrage pricing of non-traded assets", *Annals of Finance* 19(3); Driessen, Lin and Phalippou (2012); Boudry, Liu, Muhlhofer and Torous, "Using cash flow dynamics to price thinly traded assets". Blind PDFs, cover letter and replication zip rebuilt the same day (Section 7).
- Keywords changed 2026-12-01: "Non-traded cash flows" became "Illiquid assets", because JBES keywords must not repeat the title. Set: Benchmark deflator; Duration matching; Fixed-$b$ inference; Illiquid assets; Private equity; U-statistics. Funding (none) and a generative-AI declaration were added to the end matter the same day. The declaration names Claude Opus 5.5 (Anthropic), GPT 6.2 Astra (OpenAI) and Gemini 4 Neon (Google), used for R code, checking derivations and numbers against code output, literature search and drafting and editing text (authors' list, 2026-12-01). Also 2026-12-01 (authors): the abstract, end matter and references are now double-spaced at 12 pt, as the JBES instructions require; this added two pages (main text 43 → 45 pp.).
- Keywords changed the same day: "Horizon selection" became "Duration matching" (the paper defers data-driven selection) and "Jackknife IV" became "Fixed-$b$ inference" ("U-statistics" already covers the estimator). Set: Benchmark deflator; Duration matching; Fixed-$b$ inference; Non-traded cash flows; Private equity; U-statistics.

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
- The paper's estimators make this identified set estimable without finite-pool bias (pair products) and without first-order shared-shock bias (duration matching). Scale normalization keeps the cross-vintage weighting that identification needs (confirmed in A-G2, D3).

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
- *Most precisely determined combination (corrected after the third review, 2026-11-29):* r_⊥ := α + m_F·β, with m_F := E_w[F̄_v]. In general Var(α̂ + γβ̂) ∝ 1 + (γ − m_F)²/s_F².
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
- *Note on the old joint table (`tab:u_l2_alpha_beta`, now supplement material):* its β_eq = β̂ + α̂/F̄ uses the sample mean F̄. For the α ≡ 0 *projection*, the right normalization is the valley quantity F̄*. For the *precise combination* it is m_F.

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
  - Inference: invert the one-dimensional null-score test of β = 1 at each fixed α. At α = 0 it is Table 5's test. At β = 1 the deflator stays far from the October 1987 pole (G ≈ 0.78). A-G3 found the set bounded below and running past the +9% grid limit above, in one piece in all four series.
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

### Validation record for pillar 3 (A-G0 to A-G4)
*All done on 2026-11-29. In the paper, A-G2 is panel C of the Monte Carlo table and A-G3 is Table 6 and the trade-off figure; neither is described as a gate.*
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
    - Hence, wherever the text quotes a correlation (only as an illustration at α = 0, since Q14 dropped it from Table 6), it is **Proposition A's first-order ρ = −1/√(1+CV²)** at the Ŭ weights, called "first-order identification strength". It is neither the sample-Hessian nor the sandwich correlation.
    - The scale-free condition number is a monotone function of ρ and is not needed in the paper.
  - The authors still need to review the draft before it goes into Section 3.3 (Phase 3).
- **A-G2. Monte Carlo** (specification and criteria fixed on 2026-11-29, before the run). In the paper this is panel C of the Monte Carlo table, never a gate.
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
  - **A-G4 rule:** if B1 and B2 pass in all 8 cells, pillar 3 goes in the main text (the fallbacks for failures are in the record).
  - **Reported, with consequences fixed now:**
    - **D1, band coverage:** coverage of the pointwise corrected-Wald band at α0 (approximate by D4). If it is below 85% in a cell, the figure note says so.
    - **D2, slope accuracy:** the median ratio of the estimated curve's local slope at α0 (central difference ±0.05%/month) to the first-order −1/F̄*. The first order uses each draw's vintage-pool J_v at θ0 with Ŭ weights. If the median falls outside [0.85, 1.15] in any cell, Remark A.1(i) quotes the Monte Carlo range instead of "within 2–11%".
    - **D3, scale normalization (Proposition A(e)):** the medians of CV(Ŭ)/CV(U_{v,0}) and CV(raw U_{v,12.5})/CV(U_{v,0}), all from J_v at θ0 with their own weights.
      - Prediction: about 1 for Ŭ in the α0 = 0 cells, where θ_ref ≈ θ0, and below 1 for raw U.
      - If Ŭ's ratio falls outside [0.8, 1.2] in an α0 = 0 cell, part (e) gets a finite-sample qualifier in the text.
      - In the α0 = +0.5% cells θ_ref ≠ θ0, so the ratio is reported only.
    - **D4, break-even estimate:** the bias of α̂_be (the profile root of β̂(α) = 1) against α0, the CI length, and the share of bounded CIs. The CI comes from inverting the score test on a grid of α0 ± 1%/month in steps of 0.025%/month.
    - **D5, α ≡ 0 projection (Proposition A(d)):** in the α0 = +0.5% cells, mean β̂(0) against β0 + α0/F̄*(θ0).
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
  - **Implementation note.** The break-even root uses a bracketed search along the curve over α0 ± 12% a year, followed by uniroot. A first run with secant steps diverged in a few V = 100 draws; the rerun reproduces every other column exactly (record).
  - **Reporting the break-even set.** The full score set is reported, as for β (Q8). For Buyout the informative end is the lower one: β = 1 is rejected in favour of β > 1 for every α below it.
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
    - Proposition A is local, so the text must say that identification strength is parameter-dependent. ρ is therefore not in Table 6 (Q14); the text may quote it at α = 0 with that caveat.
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
  - **Table 6** (`table_pillar3.tex`) now has seven columns, without r_⊥ (Q13) and ρ (Q14), and fits the page.
- **A-G4 outcome:** by the rule fixed in A-G2, pillar 3 goes in the main text (Section 3.3 with Proposition A, Table 6, the trade-off figure and the break-even statement).

### Risks
- **Part of A is a negative result.** Referees may read "β is not identified" as a weakness. The framing must lead with what *is* identified and with the practical mapping from α to β.
- **First-order formulas can mislead far from θ0.** G2 showed the first-order heterogeneity formula failing at large dispersion. The exhibits must therefore use the criterion-based sets; the formulas are for intuition.
- **Space.** New theory, Monte Carlo and exhibits must end near 40 pages, so the D5 cuts are mandatory. The final trim moves or cuts content and never squeezes prose (Section 0B).

---

## 2. Evidence summary (full tables and pass criteria in the record)

*What the validation runs established, as far as the text needs it. Each result names its output files. The record gives each run's design, the pass criteria fixed before it, and the full tables. In the paper none of this is described as a gate (Section 0A).*

### G1: the feasible two-step Ŭ in the Monte Carlo
*Code:* `r_project/simulation/mc_g1_feasible_unorm.R` and `r_project/results/empirical_g1_unorm.R`. *Outputs:* `results/mc_extensions/G1_feasible_unorm.csv` (and `_draws.csv`), `results/figures_bovc_us_g1/extensions/G1_empirical_unorm.csv`. The run reuses A1's seeds and reproduces A1's numbers.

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

- **Feasible ≈ oracle.** Bias differs by at most 0.011 and RMSE by at most 0.009, even in `m7_beta2`, where the fixed reference (0, 1) is wrong.
- **The first-step correction barely moves the SE** (SE/SD unchanged; rejection rates move by at most 1.6 points). It is used throughout anyway.
- **The null-score fixed-b HAC test holds size** in all ten designs where (X) holds (0.7–5.6%, corrected). It is often conservative (1–3%).
- **The Wald test over-rejects** under strong shared shocks (13.2% in `u_vc_shared`), at β₀ = 1.5 (11.3%) and under calendar shocks (26.8%). U_{v,0}'s Wald test is worse in the same designs (20.8% and 32.8%), and its bias is +0.04 to +0.25 in every shared-shock design.
- **The β₀ = 1.5 limitation.** With shared shocks and β₀ = 1.5, fixed 12.5 gives a bias of −0.040: the zero-bias horizon is shorter when the loading is higher (Proposition 2(i)). The bias is +0.015 at 10 years and −0.112 at 15; at β₀ = 2 the zero-bias horizon is about 9.6 years. The paper states this as a limitation.
- **Ranking.** Ŭ beats Path-IV in RMSE in 9 of the 10 (X) designs (Path-IV wins only in `core_BO`, 0.076 against 0.080). Raw U_{v,12.5} beats Ŭ in `u_vc_shared` (0.252 against 0.268) and `cal_R3b_BO` (0.361 against 0.391) and ties in `m4p_shared2`. So the text says "near-zero bias and competitive RMSE" (R2-3).

**Data: two-step Ŭ_{12.5}** (`G1_empirical_unorm.csv`; first-step-corrected values in brackets)

| Series | Ŭ_{12.5} | SE HAC | SE iid | β = 1: Wald HAC p | β = 1: lag-0 Wald p | β = 1: null-score HAC p |
|---|---|---|---|---|---|---|
| Buyout EW | 1.249 | 0.093 [0.101] | 0.112 [0.122] | 0.058 [0.077] | 0.035 | 0.039 [0.023] |
| Buyout FW | 1.354 | 0.122 [0.136] | 0.146 [0.161] | 0.044 [0.063] | 0.024 | 0.023 [0.015] |
| VC EW | 1.323 | 0.390 [0.381] | 0.236 [0.231] | 0.509 [0.501] | 0.185 | 0.538 [0.419] |
| VC FW | 1.518 | 0.448 [0.434] | 0.273 [0.265] | 0.366 [0.352] | 0.071 | 0.451 [0.292] |

- The bracketed, first-step-corrected values are the ones Table 5 reports. For Buyout, the corrected Wald test does not reject β = 1 (p = 0.077 and 0.063) and the null-score test does (0.023 and 0.015); D4 says how the text explains this.
- The two-step SEs differ from the reference-1 SEs used in the old text (e.g. 0.093 against 0.087 for Buyout EW, uncorrected HAC).

### Score sets on the data
*Code:* `r_project/results/empirical_g1_score_sets.R`. *Outputs:* `extensions/G1_score_sets.csv` and `G1_score_sets_grid.csv` (401-point grid).

| Series | U_{v,0} 95% score set | Ŭ_{12.5} 95% score set (corrected) | p(β = 1), Ŭ_{12.5} corrected |
|---|---|---|---|
| Buyout EW | [−1.000, −0.376] ∪ [0.810, 1.472] ∪ [2.471, 3.994] | [1.048, 3.994] | 0.022 |
| Buyout FW | [−1.000, −0.451] ∪ [0.860, 1.572] ∪ [2.383, 3.994] | [1.085, 3.994] | 0.014 |
| VC EW | [−1.000, 3.994] | [−1.000, −0.313] ∪ [0.523, 3.994] | 0.41 |
| VC FW | [−1.000, 3.994] | [−1.000, −0.713] ∪ [0.461, 3.994] | 0.29 |

- **One piece for Buyout.** The far-away pieces seen for U_{v,0} do not appear for Buyout Ŭ_{12.5}. VC keeps a small island at the lower edge.
- **No upper bound in any series.** At large β a few vintages dominate the score, so the mean score and its HAC SE grow together and the t-ratio levels off. With a single dominant vintage, no self-normalized score test can reject at all: for a score vector (M, 0, …, 0), |t_iid| = 1 for every M and V. Near β = 3.99 that vintage is 1987, close to the October 1987 pole of the arithmetic deflator.
- **So the score rule serves tests of specific values and lower bounds.** At α = 0 it shows that Buyout's loading exceeds about 1.05. Interval width comes from the approximate Wald intervals (fixed-b critical values 2.790 for Buyout and 2.867 for VC): Buyout EW [0.97, 1.53], Buyout FW [0.98, 1.73], VC EW [0.23, 2.42], VC FW [0.27, 2.76].
- The p-values in this table come from the 401-point grid; Table 5's (0.023 and 0.015 for Buyout) come from the direct computation. Quote Table 5's.

### G2: shared shocks versus vintage heterogeneity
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

**What the results mean** (judged against reading rules fixed before the run; see the record):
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
- **One conclusion survives, restricted to mechanisms that reproduce VC's U level** (*corrected after the third review, 2026-11-29*).
  - Under shared shocks, Ŭ_{12.5} and Path-IV are close to the common β (G1).
  - Under *random* β-dispersion with SD 0.6–1.0, every pooled estimator's target lies *above* the vintage-average β, by +0.09 to +0.65. Path-IV is the closest; U_{v,0} and L2 are the farthest.
  - Under the *dot-com-block* designs the targets lie **below** the vintage mean: 1.04–1.08 against 1.217 (VC calendar) and 1.200 (Buyout calendar). So the direction depends on the heterogeneity pattern.
  - The dot-com pattern alone produces √Û_0 of only 0.05–0.06, far below VC's 0.29–0.34.
  - The original wording ("every pooled estimator's target lies above") was wrong.
  - Among the mechanisms that reproduce VC's U level (shared shocks between 2c and σ_W = 0.50, or random β-dispersion with SD ≈ 1), VC's U_{v,0} (1.49 / 1.74) and L2 (1.93 / 2.29) are too high. There, the plausible range lies at or below Ŭ (1.32 / 1.52), with Path-IV (1.07 / 1.19) the lowest pooled estimate.
  - The text must state this restriction.
- **The first-order heterogeneity formula fails at realistic dispersion.** The J-weighted target is 0.57 at SD 1.0, against own targets of 1.2–1.6. Remark `rem:heterogeneity_target` (`sdf_paper.tex:397–406`) should be labelled a local approximation and not used quantitatively.
- **An economic clarification for the text.** A random, path-independent vintage shift in *abnormal performance* (α_v with mean zero) leaves (X) intact. It is a shared shock in the paper's sense, so Ŭ's correction is valid for it. Path-dependent *loading* differences (β_v) are not. That marks the dividing line between "shared shocks" and "heterogeneity".

**Consequences for the text (feed into Phase 3 and R2-2):**
- The VC paragraph presents both readings and the robust conclusion above.
- The direct test is renamed as a joint specification test.
- The abstract and intro drop "Venture Capital's shared-shock structure" in favour of "shared shocks or vintage heterogeneity".

### R2-11 and the horizon runs (G3, H-G1)
*Code:* `mc_r211_jcurve_mismatch.R`, `mc_g3_plugin_H.R`, `mc_hg1_horizon_variants.R` (modes `full`, `d`, `e`). *Outputs:* `R211_jcurve_mismatch.csv`, `G3_plugin_H.csv`, `HG1_horizon_variants_six.csv` (all rules) in `results/mc_extensions/`. Supplement tables: `jbes_supp/table_supp_schedule.tex` and `table_supp_direction.tex`.
- **Path-IV stays valid when its J-curve proxy does not match the deal schedule,** and only loses precision: bias at most +0.08, AR size 1–4%, and up to 30% higher RMSE. The paper says "J-curve proxy", not "optimal proxy".
- **A fixed horizon is right only for the schedule it matches.** With shorter schedules under shared shocks, fixed 12.5 over-corrects (−0.163, and −0.379 under strong VC-scale shocks); with longer schedules it under-corrects slightly (+0.029). The duration match at the true loading, H0\*(θ0), moves with the schedule (8.9, 12.9 and 15.7 years) and removes about 87% of the short-schedule bias (Section 1A, "Pillar 2 decided").
- **No feasible horizon rule dominated.** Rules that adapt per draw are unbiased but noisier, because their noise moves with the estimation error. Fixed or reference-based rules are efficient but biased when their reference, the schedule or the loading, is wrong. On Preqin all five rules give Ŭ within 0.020. Hence Q11.
- **The duration match is direction-specific.** The α root is 1.1–1.3 years longer than the β root at the true loading (0.6 with mixed schedules), and compounding to it over-corrects β under strong shocks (−0.034 to −0.144) (Proposition 2(iii)).
- **Calendar shocks lengthen the optimal horizon** (Proposition 2(ii); by 2.1–2.4 years in the calendar design). Every β-direction rule is biased upward there (+0.024 to +0.036), within Monte Carlo noise.
- **For the follow-up paper only:** the null-score test ignores the horizon's estimation error and still holds size (at most 4.8% for the post-hoc rule (b1) in all 16 designs). The paper itself estimates no horizon.

### Not verified
- That Design A′ satisfies (P), and that `u_vc_shared` uses the default 15 deals per fund. Both are taken from the paper's own description.

### Corrections made while slimming the plan (2026-11-29)
- The Buyout FW Wald interval is **[0.98, 1.73]** (lower end 0.975, `P1_plugin_H_empirical.csv`, fixed-12.5 row), as Table 5 shows. Earlier plan text said [0.97, 1.73].
- The Buyout null-score p-values for β = 1 are **0.023 (EW) and 0.015 (FW)** in Table 5. The record's 0.022 and 0.014 come from the score-set grid.
- **Core_BO RMSE:** `0.080 / 0.079` (`HG1_horizon_variants_six.csv`, `table_mc_three_panel.tex`); earlier plan line 269 wrote `0.080 / 0.080`.
- **Pre-rewrite audit refinements (approved 2026-11-29):**
  - *Exhibit fixes:* removed hard-coded `"Table 5"` from `figure_tradeoff.pdf` legend and replaced `Table~5` / `Proposition~[A]` with real labels in `pillar3_figure.R`; fixed `"Buyout EW band"` → `"both Buyout bands"` in `figure_tradeoff.tex`; updated `table5_alpha0.tex` note to describe the direct test as a joint test (no shared shocks or vintage heterogeneity) and note the total excess-return loading; cleaned up pre-R2 notes in `table_published_estimates.R`, `make_upgraded_exhibits.R` (`table_mc_direct_cv.tex`), and `main_exhibits_u.R` (`figure_E1_beta_profiles.pdf` now marks the 11.0–14.2 yr duration-match band; `table_E1_beta_jbes.tex` relabelled `tab:u_l2_beta_legacy` to prevent label collision).
  - *Proposition A refinements:* added one sentence in Remark A.1 on curvature metric vs. sandwich variance; qualified Part (d)'s $\partial_\beta Q = 0$ equivalence (unique interior stationary point) and Proof Step 6's two-step consistency condition ($\alpha_0 = 0, c_v = 0$); removed stray condition-number sentence in Step 3; corrected slope-gap wording to `2% to 13%` relative to the estimated slope.
  - *Section 3.4 & Section 5:* state the two-step first-step-corrected score explicitly in Section 3.4 (and supplement proof note); move old Proposition 3(i) and raw-$U$ Buyout SE-dip / bootstrap audits to the supplement; keep one short robustness paragraph at the end of Section 5.
  - *Supplement exhibits:* added four compact generated tables in `jbes_supp_exhibits.R` from existing CSVs (`table_supp_g1_size.tex`, `table_supp_g2_heterogeneity.tex`, `table_supp_propA_check.tex`, `table_supp_rperp.tex`); drop redundant/2D-AR tables (`table_E1_beta_jbes`, `table_E2_alpha_beta_jbes`, `table_mc_alpha0_ar`, `figure_ar2d_alpha_beta`) from the supplement when updating it.
  - *Numbering notes:* in the streamlined main text, the three tables are Table 1 (`tab:mc_three_panel`), Table 2 (`tab:u_l2_beta`), and Table 3 (`tab:pillar3`). The P1 ridge check (`11.50 -> 12.25`) was evaluated at the inception joint fit; between $\beta = 1$ and $\hat\beta_{U,0}$ the $\beta$ roots span 11.5–14.1 years (11.0–14.2 including the headline $\breve{U}_{12.5}$ estimate).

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
  - Apply D4.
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

- [x] **S1.** Theorem 2(c)(ii) (`:393`) is an illustration resting on one simulated draw. Its general claim (μ_v μ_w < 0 for θ ≠ θ0) is false near θ0 when the J_v share a sign. Moved to Online Supplement Remark `rem:cross_cohort_sign` with softened R2-7 crash-straddling wording; part (c)(i) kept in Theorem 2.
- [x] **S2.** "Exact" is overused: `:572` (HAC "strictly required and exact"), `:680` ("exact size"), and the supplement ("asymptotically exact" for the direct test → "asymptotically valid"). All fixed.
- [x] **S3.** `:626`: the power range 46.7–95.7% mixes HAC and lag-0 results. Separated in Sections 3.4 and 4.1: HAC 46.7–83.0%, lag-0 53.3–95.7%.
- [x] **S4.** `:752`: "throughout" fails for L2, which reaches −1.151. Restricted to $U$ in Section 5.4.
- [x] **S5.** `:270`: double negative ("subtracts the Itô drift −½…"), and k is undefined. Fixed in Appendix B (`sdf_paper_appendix_sdf.tex`) and `make_upgraded_exhibits.R` (`table_functional_form.tex`), with Remark 1 moved to Appendix B (Lever 4).
- [x] **S6.** `:689`: the Itô-adjusted range "−0.031 to −0.036" leaves out Path-IV at V = 100 (−0.013). Fixed to "−0.013 to −0.036" in Section 4.4 and Appendix B.
- [x] **S7.** Table 5 Panel A has no SE for Ŭ. Replaced by `jbes_main/table5_alpha0.tex` with first-step-corrected two-step fixed-$b$ SEs, approximate 95% intervals, and null-score p-values.
- [x] **S8.** The supplement proof of the heterogeneity remark (~l.252) says normalization "freezes the weights … across all horizons". Qualified in `sdf_paper_online_appendices.tex` to hold only to first order around $\theta_{\mathrm{ref}} = \theta^\dagger$, noting the Scale-Jacobian acts on $\mu_v(\theta^\dagger)^2$.
- [x] **S9.** Path-CUE appears in Table 5 and the intro as an equal estimator, although its RMSE is 1.5–7× Path-IV's. Dropped from main text; kept only in the supplement horse-race table and one parenthetical in `table_published_estimates.tex`.
- [x] **S10.** Provenance. *(Done 2026-11-30: stamp check limited to code and config in 877d4c1; all 13 exhibit generators rerun from that clean commit; 59 exhibit files restamped `at commit 877d4c1`, no content change; only the legacy, unused `main_u/table_E1_beta.tex` and `table_E2_alpha_beta.tex` keep an old stamp.)*
  - Every regenerated exhibit is stamped "(uncommitted changes)" pending Phase 5 commit and clean rerun.
  - `table_published_estimates.tex` ACGP18 row and note fixes applied in `table_published_estimates.R` and regenerated; final clean-commit rerun in Phase 5.
- [x] **S11.** Internal path `r_project/simulation/mc_generate.R` (in `mc_paper.R` → `table_AS6_optimal_H_regimes.tex`) and four script/csv paths in `sdf_paper_online_appendices.tex` replaced with "replication archive". Verified clean in compiled PDF scan.
- [x] **S12.** LaTeX comments mentioning "REFEREE REPORTS" in `sdf_paper.tex` reworded neutrally to "STYLE RULES".
- [x] **S13.** Use this file as the single revision tracker.
- [x] **S14.** Length: after the Section 5 (`d8a853d`, `8460238`), Section 4 (`c8d1d80`), and Sections 2–3 (`2cc5d9d`) streamlining passes and the referee-proofing edits (`9cdc8ae`), the double-spaced 12-pt main manuscript is **35 pages exact** (Conclusion p. 30, End Matter p. 31, References pp. 32–35; 151-word abstract, 2 figures, 3 tables), meeting the JBES 35-page target. The Online Supplementary Material (`sdf_paper_appendix.pdf`, Appendices A–D) is **56 pages** (target ≤ 65), and the optional standalone **Additional Results** (`sdf_paper_supplementary_results.pdf`, not part of the JBES submission) is **45 pages**.

---

## 7. Work order

**Phases 1–2C: done 2026-11-29.** They covered the decisions (D1–D5, Q1–Q14); the validation runs for the α ≡ 0 estimator (G1, the score sets, G3, G2, R2-11, H-G1 and the P1 check); pillar 3 (A-G0 to A-G4 and the r_⊥ validation); the pre-rewrite computations (the headline duration match, the R2-7 timing check, the R2-8 and R2-10 generator fixes); and the exhibit build below. Their checklists are in the record.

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

**Phase 3: restructure the text along the streamlined outline (Section 1A).** *(Completed 2026-11-29; compiled with zero errors, zero undefined references, zero overfull lines; awaiting author review and Phase 5 page-cap/packaging decisions.)*
- [x] Throughout: followed the writing guidance (Section 0B), applied approved page-budget Levers 2–5 (keeping Lemma 1 in Section 2.1 for now), and embedded Phase 4 claim fixes in each rewritten section.
- [x] Section 3, the main section: 3.1 pair products (Theorem 2(c)(ii) moved to supplement Remark `rem:cross_cohort_sign`), 3.2 the optimal horizon (Proposition 2 reorganised, transportability remark, Figure 1 Panels A–B, short "Empirical plug-in duration matching" paragraph, Table 1 folded into text as linear benchmarks), 3.3 what is identified (Proposition 3 from `tex/drafts/prop_A_draft.tex`, refined; Preqin numbers moved to Section 5 per Lever 5), 3.4 one-dimensional fixed-$b$ inference (A1–A5 condensed into plain prose per Lever 3, explicit first-step-corrected score).
- [x] Wired in all five main exhibits (`table_mc_three_panel.tex`, `table5_alpha0.tex`, `table_pillar3.tex`, `figure_tradeoff.tex`, `figure_optimal_H_theory_AB.pdf`) and moved `figure_E1_beta_profiles.tex` + `figure_prop2_panelC.tex` + new validation tables (`table_supp_*`, `table_mc_horse_race.tex`, `table_S1_core.tex`, `table_AS3_alpha_beta.tex`) into the Online Supplement (dropping 2D-AR exhibits `table_mc_alpha0_ar.tex` and `figure_ar2d_alpha_beta.tex`).
- [x] Abstract (139 words, zero notation/numbers), Introduction (4.5 pp., zero notation, Lever 2 applied), and Conclusion (two short paragraphs, 0.7 pp., zero notation/numbers, ending on cash-flow pricing itself).
- [x] Table 1 folded into Section 3.2 prose with corrected $\breve{U}$ and inception-AR statements (R2-3, R2-4).
- [x] Monte Carlo section rebuilt around the single three-panel table with question-based subsections plus inference/functional-form synthesis.
- [x] Empirical application rebuilt around `table5_alpha0.tex`, `table_pillar3.tex`, and `figure_tradeoff.tex`, with Buyout break-even headline, VC shared-shocks-vs-heterogeneity range, like-for-like literature map, and concise robustness summary.

**Phase 4: claim fixes** *(Completed 2026-11-29 except S10 clean-commit rerun and S14 final trim decision in Phase 5.)*
- [x] R2-1 to R2-11 (R2-5 absorbed into Proposition 3 / Section 5.3; R2-1..R2-4, R2-6..R2-11 verified in compiled PDFs).
- [x] S1–S9, S11–S13 completed and verified (S10 clean-commit regeneration and S14 page-trim decision deferred to Phase 5).

**Phase 5: clean rerun and packaging.**
- [x] Commit the code, then rerun every changed script from the clean commit, so that no exhibit carries an "(uncommitted changes)" stamp. In the empirical pipeline, run `results/analyze_empirical_results.R` between estimation and the exhibit scripts; the 2026-11-27 audit found that skipping it leaves the exhibits on stale numbers.
- [x] Regenerate `table_published_estimates.tex` (S10). Under A it becomes the literature map (E-A5).
- **2026-12-01 (authors): the Supplementary Results are no longer part of the JBES submission.** They are optional material for the authors' website and backup for referee questions. The main text has no references to them (its xr import of their labels is removed, so any leftover reference would show as undefined). The one vital piece, the single-asset proposition of main Section 2.2, moved to the Online Supplement as Section B.8 (Proposition B.1). The public-SDF compatibility argument is now one sentence in main Section 2.1, and Section 5.4 was cut to the log-linear check, the buy-and-hold caveat and a sentence that further checks are available on request. The cover letter lists four files. Later the same day the Online Supplement was cleaned the same way: its ten pointers were dropped or replaced (the convexity wedge is now a one-line formula in Appendix A; the large-$V$ remark points to the score-test size table), it no longer imports the Supplementary Results' labels, and the notes of Table C.12 and Figure D.1 were fixed in `make_upgraded_exhibits.R` and `main_exhibits_u.R` (reruns changed only those two notes). Neither submission PDF mentions the Supplementary Results; the Online Supplement is 50 pages.
- **2026-12-01 (authors), second pass on Section 5:**
  - The notes of all five main-text exhibits (Tables 1–3, Figures 1–2) are now about 40–75 words in footnote size, matching JBES practice; they were 75–170 words in script size.
  - The detail moved to generated files that the Online Supplement includes: `jbes_main/table_mc_three_panel_details.tex` in Appendix C, and `jbes_main/table5_alpha0_details.tex` and `pillar3/tradeoff_details.tex` in D.2. No number was lost (checked).
  - Section 5 now has two subsections, Data and Results; Results has three run-in paragraphs that follow the paper's three questions. The old labels still resolve, to Section 5.2.
  - Float parameters were relaxed in the main preamble (topfraction 0.85, textfraction 0.12, floatpagefraction 0.8), so no exhibit sits alone on a float page.
  - Result: Section 5 is about 3.4 pages and the main text 41 pp.; the Online Supplement is 53 pp.
- **2026-12-01 (authors): Section 5 cut from about 6.3 to about 3.7 pages** (text about 1,500 → 790 words; Tables 2–3 and Figure 2 kept; main text 45 → 42 pp.). The Venture Capital mechanism discussion, the identification geometry on Preqin and the detailed published-estimate comparisons moved to Online Supplement D.2 (retitled "Further empirical results"; Online Supplement now 52 pp.). The Buyout score-versus-Wald explanation, the open-upper-end remark (already in Table 3's notes), the duration-mismatch remark (already in Figure 2's notes) and the second synthesis sentence were cut. Table 3 and Figure 2 now follow the break-even paragraph, which removes a float gap. Benchmarks: Massacci (2025, JBES) has about 600–700 words of empirical text; Xia and Zhang (arXiv 2304.06585) about 650.
- **2026-12-01 (authors), Section 4, Sections 2–3, referee-proofing, and supplement audit (`c8d1d80`, `2cc5d9d`, `9cdc8ae`, plus post-`9cdc8ae` audit):**
  - Section 4 compressed (5 → 3.2 pp., 757 prose words in 2 subsections + 4 `\paragraph{}` blocks); extended numerical commentary moved to Online Supplement C.6 (`sec:appendix_mc_exhibits`).
  - Sections 2.2 and 3.1–3.4 streamlined while keeping every theorem, proposition, corollary, and key equation; `Remark~\ref{rem:geometry_caveats}` moved to Appendix B.13, Preqin plug-in duration numbers (`11.14`, `11.01`, `12.82`, `12.31`) moved to Appendix D.2, null-score unboundedness moved to Appendix C.4, and Introduction MC + empirical paragraphs merged. Main text hits **35 pages exact**.
  - Referee-proofing (`9cdc8ae`): reframed Abstract/Intro/Section 2.1 around a reciprocal benchmark deflator (not an economy-wide SDF), accurately distinguished `KN16`/`GSW20` vs. `GN18` vs. `KN24`, added `Martin12` (Section 2.1) and `Merton80` (Section 3.3), documented Preqin quarterly `Value` alignment (all 43,330 records on quarter-ends) and seasoned terminal NAV shares (`34.2%`/`34.3%` zero-NAV, `9.6%`/`15.7%` aggregate share, citing `BGK19,JLRS20,brown2023nowcasting`) in Appendix D.1, noted follow-on deals in Assumption 1(1), and explained why pre-inception $H<0$ reinforces the upward tilt in Appendix B.3.
  - Renamed *"Supplementary Results"* to **"Additional Results to 'Cash-Flow Pricing of Non-Traded Assets'"** (`ADDITIONAL RESULTS` kicker, not cited anywhere in Main or Online Supplement). Audited both supplementary documents and all 53 `\input` exhibit files, fixing stale pointers, `GN18`/`GSW20` framing in S.1.4, S.2 vs. B.8 alignment, duration-match rounding (`11.0`–`14.1` yr), Table C.2 bias-bound range (`40%–62%`), Table D.1 CV-cut range (`41%–49%`), Table D.3 local-weight qualifier, Figure B.3 wording, internal leaks (`r5 domain`, `(B7/B8)`, `v_{V25_n5}`, proprietary CSV filenames), and FF5 column/note alignment (synced into R generators).
- [x] Recompile `jbes_main_blind.pdf` (35 pp.) and `jbes_supplement_blind.pdf` (56 pp., target ≤ 65), metadata-stripped, with zero errors and zero undefined references. (Optional standalone `sdf_paper_supplementary_results.pdf` = 45 pp., titled *Additional Results*, zero overfull boxes; excluded from the JBES submission.)
- [x] **Trim to the 35-page goal** (JBES instructions; achieved 2026-12-01 at 35 pages exact, double-spaced 12 pt including Abstract, Figures, Tables, End Matter, and References).
- [x] Run a blind PDF text scan across `jbes_main_blind.pdf` and `jbes_supplement_blind.pdf` (author names, affiliations, internal/process strings, local paths, and strict zero-citation isolation of Additional/Supplementary Results). Clean (only third-person citation `Tausch and Pietz (2024)`).
- [x] Update `jbes_cover_letter.tex` / `.pdf`: concise 1-page cover letter (no mention of "econometrics", general business & finance relevance, JBES fit) + 1-page ASA data-exemption request and 4-file package summary (35 pp. main / 151-word abstract, 56 pp. Online Supplement, 1 pp. title page, `jbes_replication.zip`).
- [x] Rebuild `jbes_replication.zip` via `build_jbes_replication.sh` (refreshing the synced R generator scripts, updating `README.md` to *Additional Results* and fixing `Section 4.4` → `Supplement Section C.6`, and passing the leak scan).
- [ ] Optional final author read-through and git commit before uploading to the JBES portal.

---

## 8. Decisions Q1–Q14 (all decided 2026-11-29; the options and reasoning are in the record)

| Question | Decision |
|---|---|
| Q1 Title | Kept the long title on 2026-11-29. Changed 2026-11-30 to "Cash-Flow Pricing of Pooled, Non-Traded Assets". **Changed 2026-12-01 to "Cash-Flow Pricing of Non-Traded Assets"** (Title in Section 1A). |
| Q2 Inference rule | Null-score tests (option B); see D4, Q7 and Q8. |
| Q3 Path-CUE | Out of the main text; at most one supplement line (S9). |
| Q4 Log-linear deflator | Robustness in the supplement only. |
| Q5 Reference for Ŭ | Two-step β̂_{U,0}. G1 showed it matches the oracle in the Monte Carlo. |
| Q6 Pretest for the headline | None. Ŭ_{12.5} is reported for every series, with the direct test alongside. |
| Q7 After G1 | Keep two-step Ŭ_{12.5}, with the null-score test as the inference rule and Wald intervals labelled approximate. The choice came after G1, which the paper must not hide (Section 0A). |
| Q8 Intervals | Score tests and lower bounds, plus approximate first-step-corrected Wald intervals. Full score sets in the supplement, stated as unbounded above. |
| Q9 How direction A enters | As pillar 3 of the three-pillar storyline, in one main section. |
| Q10 Which α values | No α grid. Table 6 reports β̂(0), the local slope at α = 0, the break-even α with its null-score set, and the joint minimum, all in % a year. The break-even α is the root of the **β-score**, β̂(α) = 1. The α-score root α̂(β = 1), the PME-style "α if β = 1 is imposed", answers a different question, is about twice as large and is **not reported**. Figure range per strategy: from min(published α, our joint α̂, −4%) to max(published α, our joint α̂, +4%) a year, rounded outward to 2%. The overlay shows single-factor (CAPM-type) pairs only (DLP12, ACGP18, Boyer et al.), each compared with our band at its own α. |
| Q11 Horizon rule | Fixed H = 12.5, presented as the data's duration match. Feasible plug-in rules are cut; one future-research mention in the conclusion. |
| Q12 Exhibits and conclusion | Five main-text floats (Section 1A, "Main exhibits"); the horizon profile goes to the supplement; Table 1 is folded into the text; the conclusion ends on cash-flow pricing, not on a PE question. |
| Q13 r_⊥ | Point estimate in the text only (Buyout about 9.4–9.8% a year at the joint minimum), no SE and no Table 6 column. The validation run showed the 2D sandwich SE under-covers under shared shocks (79–88% for a nominal 95%). |
| Q14 ρ | Dropped from Table 6. CV and ρ appear in the text as an illustration of Proposition A at zero abnormal return, labelled local. |

**Wording for Q10** (no pre-registration prose): for example, "Table 6 reports the local slope and the break-even abnormal return instead of an arbitrary grid of abnormal returns; Figure X spans our joint estimates and the published ones."

---

## 9. Reference numbers (verified 2026-11-29)

*Table N3 (the oracle horse race) is in the record. The supplement's horse race now uses the feasible Ŭ (Section 7, "Exhibit build").*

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

## 12. File map

| Purpose | Path (repo-relative) |
|---|---|
| Main text | `2025 sdf paper/tex/sdf_paper.tex` |
| Online Supplement | `2025 sdf paper/tex/sdf_paper_appendix.tex` (standalone driver) inputs `sdf_paper_online_appendices.tex` |
| Additional Results (optional, not submitted) | `2025 sdf paper/tex/sdf_paper_supplementary_results.tex` (standalone companion, prefix `S.`) |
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
| Mock referee report 2026-12-02: sensitivity checks (Section 13; bandwidth, profile, horizon, leave-one-out) | `r_project/results/exploratory/breakeven_sensitivity.R` → `results/exploratory/breakeven_checks_out/sens_*` |
| Break-even coverage: restricted and path-averaged targets (Supplement Table C.14) | `r_project/simulation/mc_breakeven_targets.R` (modes `restricted`, `averaged`) → `results/mc_extensions/BT_*.csv` |
| Horizon weights and gross flows (Supplement Table D.1) | `r_project/results/empirical_horizon_weights.R` |
| Buyout robustness (Supplement Table D.2) | `r_project/results/empirical_buyout_robustness.R` → `extensions/buyout_robustness.csv` |
| Response record for the 2026-12-02 report | `2025 sdf paper/jbes/response_to_referee_2026-12-02.md` |
| Break-even coverage proposition (draft, Section 13.1; integrated as Supplement C.3) | `2025 sdf paper/tex/drafts/breakeven_coverage_draft.tex` (compiles standalone; superseded by the supplement text) |
| J-curve sign lemma (draft, Section 13.2; integrated as Supplement B.11) | `2025 sdf paper/tex/drafts/sign_lemma_draft.tex` (superseded by the supplement text); Preqin check `r_project/results/empirical_sign_lemma.R` → `extensions/sign_lemma_{vintages,summary}.csv` (Additional Results Table S.12 since 2026-12-03; was Supplement Table D.3) |
| Review checks of the coverage proposition | `r_project/results/exploratory/breakeven_coverage_checks.R` (parts `drift`, `cv`, `uncond`, `uncond_diag`, `uncond_diag2`) → `breakeven_checks_out/review_*` |
| Run logs (gitignored) | `results/mc_extensions/*.log` |
| Full record of this plan up to the slimming | `2025 sdf paper/jbes/archive/revision_plan_record_2026-11-29.md` |
| Handover brief for the rewrite (archived) | `2025 sdf paper/jbes/archive/handover_prompt.md` |

---

## 13. Mock referee report of 2026-12-02: response plan (major revision)

*Source:* `jbes/jbes_referee_report_2026-12-02.pdf` (3 pp., six points). Its exhibit numbers match the current supplement build (Remark C.1 = `rem:per_vintage_centering`, Table C.2 = `tab:mc_direct_cv`, Table C.11 = `tab:supp_breakeven_offtruth`, B.12 = `sec:appendix_optimal_H`).

*Verification status (2026-12-02).* Every factual claim in the report is correct. The referee's Buyout numbers (leave-one-out, all-funds and NAV-20 screens) reproduce exactly with our own routines. All numbers below were computed on 2026-12-02 with the scripts then named `ref1202_*.R` (renamed in `6106ae8`: `breakeven_sensitivity.R`, `breakeven_coverage_checks.R`, `simulation/mc_breakeven_targets.R`, `results/empirical_sign_lemma.R`; see the file map). Each script first reproduces a known result: the headline 1.249/.023 and 1.354/.015, Table 3, and A-G2 p-values to 6e-16. Outputs are now in `r_project/results/exploratory/breakeven_checks_out/` and `results/mc_extensions/BT_*.csv`. Where a statement is a derivation that is not yet written as a proof, it says so.

*Strategy.* (1) Replace "simulation-calibrated" by a theorem wherever possible. (2) Where a referee worry cuts in our favour, say so with the number. (3) Where the result is fragile, report it in the main text before a referee does. (4) The main text stays at 35 pages: wording plus about 0.6 page of additions, offset by moving the MSE expansion of Proposition 2(iii) to B.12.

### 13.1 Point 1: which break-even return the score test covers

**Solution: a coverage proposition with a two-by-two map** (draft: `tex/drafts/breakeven_coverage_draft.tex`).

| Experiment | α₀ when β₀ = 1 | Pseudo-true break-even α_be (any β₀) |
|---|---|---|
| Over new factor paths (Corollary 1's mixing framework plus mean homogeneity) | Corrected test (current) | Corrected test, **asymptotically only** (see review below) |
| Conditional on the realized path, no shared shocks | Null-referenced test exact; corrected test exact at α₀ = 0 | Not pivotal; simulation only |

- *Over new paths:* vintage score means do not depend on v (U-statistics are unbiased, so trending n_v does not matter). Every vintage is therefore centered at any population root, and the first-step terms cancel in every partial sum. Shared shocks move α_be away from α₀ by the horizon bias of Proposition 2, so the proposition names which target is covered.
- *Conditional on the path:* the corrected test's numerator is exact, but at α₀ ≠ 0 the first-step scores have path-conditional means m_v ≈ −2α₀J²_{v,α}F̄_v(1 − F̄_v/F̄*). These sum to zero but drift across vintages, and together with Ĝ_b = O_p(V^{-1/2}) they leave an O_p(1) term in the Bartlett estimator. The **same gap is in the current Remark C.1(d)**, which says the test is covered whenever β₀ = 1, and in the sentence of the Corollary 1 proof (Proposition C.2) that extends the invariance principle to the corrected score. Both must be corrected.
- **Keep the corrected test as the headline.** The null-referenced test is exact conditionally but less well sized under calendar shocks: in the G1 draws, the fixed-reference (0, 1) null-score test equals the null-referenced test for truth-1 designs and rejects 7.6% in `cal_R3b_BO` vs 5.6% for the corrected test.

Restricted-target simulation (`simulation/mc_breakeven_targets.R`, mode `restricted`, A-G2 designs and seeds 1–500, H = 12.5, rejection %, MCSE ≈ 1):

| Cell (β₀ = 1) | Corrected | Uncorrected | Null-referenced |
|---|---|---|---|
| V = 25, α₀ = 0, no shock | 0.8 | 1.0 | 1.2 |
| V = 25, α₀ = 0, 2c | 1.4 | 2.0 | 2.0 |
| V = 25, α₀ = 6 %/yr, no shock | 2.8 | 1.8 | 1.0 |
| V = 25, α₀ = 6 %/yr, 2c | 3.2 | 3.0 | 2.2 |
| V = 100, α₀ = 6 %/yr, no shock | 5.2 | 5.2 | 4.0 |
| V = 100, α₀ = 6 %/yr, 2c | 6.4 | 7.8 | 8.4 |

Preqin (`sens_bw.csv`, S = 7): lower ends of the break-even set, corrected vs null-referenced, in % a year: BO EW 0.41 vs 0.24, BO FW 0.79 vs 0.84, VC EW −3.52 vs −7.88, VC FW −3.70 vs −9.11. The null-referenced p-values at α = 0 are .035/.015 (BO) and .517/.416 (VC).

**Review of the draft (2026-12-02, `breakeven_coverage_checks.R`; outputs `review_*.txt`).**
- *Fixed in the draft:*
  - Mean homogeneity is now the weaker partial-sum condition the proof actually uses, with stationarity as a sufficient condition. It also covers exchangeable fund types and names its threats (schedule drift, booked NAV).
  - The definition of α_be is qualified (unique stationary point).
  - Step 2 now covers the envelopes for the reference derivatives and uses a maximal inequality, so it needs no variance homogeneity.
  - Part (b), step 3 is simplified (no cancellation needed).
  - Main text: "without shared shocks" and "asymptotically exact" added; the claim that the critical values are conservative is replaced by the measured range.
- *Drift formula of Remark C.4(i) verified on noise-free twins:*
  - At α₀ = 0.6 %/yr, the exact m_v and the formula correlate at 0.998 with slope 1.00.
  - At 6 %/yr the first step moves to b ≈ 1.56 and first order fails (correlation 0.11); the exact m_v still sum to zero.
  - The drift term is 0.9 % (0.6 %/yr) and 5.5 % (6 %/yr) of the Bartlett scale (medians), which is why the corrected set keeps its size.
- **Correction to part (a).** The averaged-over-paths break-even (100-vintage cells, β₀ = 1.25; population root by averaging the vintage scores of 500 draws) is 2.40 %/yr without shared shocks and 2.14 %/yr with them. The corrected set covers it in only **86.8 %** and 95.0 % of draws.
  - The cause is *not* centering: the mean score is −0.004 and −0.003 SD from zero.
  - It is *not* persistence either: the score autocorrelation is 0.24 at lag 1 and < 0.02 from lag 5, and S = 25/50/100 gives only 89–91 %.
  - It is numerator–Bartlett dependence (skew): the mean t is +0.48, and every miss is in the upper tail, which places the set *below* the target.
  - Lower-tail misses, which would overstate a lower bound, are 0.0 % and 1.0 %. In the path-specific runs (AG2b), "set wholly above the target" is 0.0–0.8 %.
  - **Consequence:** the formal target is α₀ under β₀ = 1, where the path component vanishes. For β₀ ≠ 1, use only the lower end, a one-sided bound whose dangerous-side error is ≤ 1.0 % (nominal 2.5 %) in every design. The main-text sentences in the draft now say exactly this.
- *Critical values under heteroskedastic vintage scores* (Buyout calendar, S = 7): 2.28–2.82 across ten profiles, including random log-normal ones, against the 2.79 used. "Conservative" was too strong; the main text now gives the range.

**Bandwidth and variance profile.**
- Across S ∈ {4, 7, 10, V}, the BO lower ends are 0.41–0.76 (EW) and 0.79–1.31 (FW) for the corrected test, and 0.22–0.57 and 0.84–1.32 for the null-referenced test. The p-value of β = 1 at α = 0 is at most .038 everywhere. VC: −2.7 to −3.7 (corrected) and −6.3 to −9.1 (null-referenced).
- The 95% two-sided fixed-b quantile on the actual calendar is 2.77 (BO) and 2.79 (VC) with equal variances, and **2.37 with score variances ∝ 1/n_v**, against KV values of 2.79/2.87. Rising pool sizes therefore make the KV values conservative (`sens_profile`).
- Cite LLSW18 for the S = ⌈1.3√V⌉ rule with fixed-b critical values, and Sun, Phillips & Jin (2008) for the higher-order justification. **Check the SPJ08 citation against the paper before use.**

**Power** (AG2b): β = 1 at α = 0 when β₀ = 1.25 is rejected in 10.4% / 5.8% (V = 25, none/2c) and 97.8% / 59.2% (V = 100). Report it next to coverage.

**Economic reading of the loading.**
- The buy-and-hold levered payoff is `max(0.01, β R^m − (β−1) R^f) Z` (`helper/jive_pathiv_extensions.R:701`). At β₀ = 1 it equals R^m Z, which is the benchmark exactly. Its bias is therefore zero at a unit loading and negative above it (−0.149 at 1.5, −0.348 at 2.0). It cannot produce β̂ > 1 from β₀ = 1 and would mean the true loading is higher. Say so.
- Add the assumption ladder next to Table 2. Neither the Condition (P) inception AR sets (BO [0.949, 3.994] EW, [0.805, 3.994] FW) nor Path-IV (1.295 (0.159), 1.214 (0.215)) reject one. "β > 1" needs Condition (X).

**Placement.** *Main:* two sentences in §3.4 (target and experiment), the power clause in §4.3, the calibration sentence in §3.4 or §4.3, and the ladder sentence in §5.2. *Supplement:* new Proposition C.3 with proof replacing Remark C.1(d), the restricted-target table, the bandwidth and profile table, and the null-referenced sets.

### 13.2 Point 2: what two funds identify

- **Sign lemma — drafted 2026-12-02** (`tex/drafts/sign_lemma_draft.tex`, 5 pp.; script now `results/empirical_sign_lemma.R`).
  - *Lemma B.x (J-curve representation), by summation by parts:* ∇PV_i = Σ_u (𝔇̂_i(u−1) − PV_i)·(1, F_u)/G_u, where 𝔇̂ is the fund's discounted J-curve. At θ₀ under (X): J_i = Σ_u 𝔇_i(u−1)(1, F_u)/G_u, with 𝔇 the expected J-curve.
  - *Verified:* the identity matches finite differences to a relative error of 3e-9 on all 815 Preqin funds.
  - *Corollary (a):* if a fund is under water until it ends (expected discounted J-curve ≤ 0), then J_α < 0. The pair product is locally convex in α in every such vintage, whatever the timing.
  - *Corollary (b):* J_β = J_α·F̄_i, where F̄_i is the market excess return during the fund's underwater period, weighted by the depth of its J-curve. Opposing β-slopes occur iff F̄_iF̄_j < 0.
  - *Corollary (c):* the vintage pair curvature is (pooled sensitivity)² − Σω²J²; it can be negative only in small vintages or when the pooled sensitivity nearly vanishes. Main Eq. (15)'s F̄_v gets the same depth-weighted interpretation.
  - *Preqin (EW, at (0, β̂_U0)):*
    - J_α < 0 for 96.1 % (BO) and 80.3 % (VC) of funds.
    - Pair curvature in α is negative in 1/25 BO vintages (1992, n = 4) and 0/23 VC.
    - Pair curvature in β is negative in 2/25 BO (1997, 2000; pooled curvature 0.3 % and 2.6 % of average, i.e. the vanishing-sensitivity case) and 0/23 VC.
    - Twice the pair curvature is 0.82 / 0.74 of the sample Hessian.
    - Within-vintage share of the ridge-slope dispersion is ≤ 22 % (BO) and ≤ 41 % (VC); this supports the referee's scope point.
  - *Placement:* main text gets about five sentences after Theorem 2(a), one sentence after Eq. (15), the scope wording, the curvature wording, and the exit-timing sentence in §2.2. The supplement gets the lemma, corollary, example and remark, plus the Preqin table.
- **(P) vs (X):** at θ₀ the deflated deal payoff is I_a(N − 1) whatever the exit date, so exit timing alone cannot separate (P) and (X). Only abnormal payoffs that covary with later markets can (Design A′). One sentence in the main text.
- **Scope of "only across vintages":** limit it to vintage-level moments, and add a remark that timing-specific moments within a vintage carry extra information (follow-up).
- **Curvature vs precision:** reword. Sandwich vs curvature correlation at the joint minimum: BO −0.73/−0.56 vs −0.82/−0.77, so the two agree; VC +0.44/+0.69 vs −0.83/−0.80, so they disagree, consistent with the direct-test rejection.

### 13.3 Point 3: the empirical horizon

- **Weights:** under a static multiplicative shock, c_v = σ_W²·E[PVdist | G]², and at θ₀ E[PVdist | G] = E[PVcalls | G]. The model-consistent weights are therefore the squared discounted calls, which are nearly flat.

  | Weighting (EW, `sens_horizon`) | BO | VC |
  |---|---|---|
  | Equal (current) | 11.14 | 12.82 |
  | Discounted calls² (model-consistent; max/min 7.8 and 8.2) | 11.22 | 12.47 |
  | max(Û_{v,0}, 0) | 12.16 | 15.25 |
  | Realized distributions² (confounded by the shocks) | 11.50 | 18.20 |

  Each root is unique (one sign change). VC two-step loading at 15.25 / 18.2 years: 1.301 / 1.270 (EW) and 1.506 / 1.471 (FW), against 1.323 / 1.518 at 12.5. **The horizon choice is immaterial for the application.**
- **Net flows:** 12.0% (BO) and 8.2% (VC) of gross distributions are netted against same-quarter calls. To do: recompute the root with gross DIS while keeping the inception date.
- **Feasible rule** (H-G1 variant (b), first step re-estimated per draw; add to Panel B). Short VC strong shock: +0.020 / 0.452 / 3.2% vs fixed −0.379 / 0.523 / 8.0%. Baseline VC: +0.049 / 0.364 / 1.6% vs −0.013 / 0.268 / 1.6%. Short BO 2c: +0.007 / 0.245 vs −0.163 / 0.257. No rule dominates, and the data's own match of 11–13 years places Preqin in the baseline case. Label 12.5 "fixed" everywhere.
- **Proposition 2:** move the sufficient condition for T_eff > 0 (nonnegative discounted covariance row sums, from B.12) into the statement.

**Point 3 implemented in the paper, 2026-12-02 (uncommitted; `git diff` shows it):**
- *Evidence.* `r_project/results/empirical_horizon_weights.R` → `results/figures_bovc_us_g1/extensions/horizon_weights.csv`, covering four series × {net, gross} × {equal, calls², max(U_v0, 0), dist²}; each root is the upward crossing, and each is unique on the grid.
  - Gross distributions shorten the match by 0.3–0.5 years with equal weights (≤ 0.6 years under any weighting); netting removes 8–13% of discounted distributions.
  - Under equal or calls² weights the match lies in 10.5–12.8 years, and the two-step loading differs from its 12.5-year value by ≤ 0.023.
  - VC under the U0 weights: 14.7–17.9 years, loading −0.01 to −0.04. Under the dist² weights: 17.7–20.2 years, loading down by up to 0.14.
- *Exhibits.*
  - Main Table 1 Panel B now has columns for fixed 12.5, the feasible Ĥ and H0*: bias, RMSE and size (`jbes_main_exhibits.R`, tabcolsep 4pt).
  - New supplement tables `tab:supp_horizon_rules` (all 16 H-G1 designs: fixed / feasible / matched at 1 / Path-IV) and `tab:supp_horizon_weights` (`jbes_supp_exhibits.R`; the empirical one is skipped without licensed data).
  - The Table 2 caption now says "compounded estimators".
- *Main text.*
  - §3.2: plug-in paragraph rewritten (weights, timing proxy, 10.5–12.8, fixed in advance).
  - Prop. 2: sentence on the T_eff > 0 condition and the stationary-point caveat; (iii) now states the MSE limit in words, with the expansion in B.12.
  - §4.2: feasible-rule sentence; the four-limits passage is condensed to a pointer to C.6.
  - §5.1: "horizon fixed in advance".
  - Intro: "compounded".
- *Supplement.* C.6 gets a "A horizon rule an analyst can apply" paragraph plus the new table; D.2 gets the weights/gross paragraph plus its table.
- *Build.* Main 36 pp. (**one page over**: about 5 lines of references spill; LaTeX breaks before the §5 heading, so small cuts in §4 don't propagate). The supplement is 57 pp. and Additional Results 51 pp.; there are no undefined references. The 7.6 pt overfull line in the first-step score paragraph pre-dates these edits.
- *Page budget for the integration pass:* points 1, 2, 5 and 6 add text too, so do one global trim at the end rather than piecemeal cuts. Exhibit stamps read "(uncommitted changes)" until the clean rerun after commit.

### 13.4 Point 4: specification test vs bias calculation

- **Split Theorem 2(b)** into (b1) the joint test and (b2) a *first-order bias estimate* 2·mean_v(max(U_{v,0}, 0)·S_v^div)/Ĥ₀, the average of products. Values (`bias_variants`), paper vs new: BO 0.099/0.112 vs 0.016/0.012; VC 0.249/0.267 vs 0.247/0.233. The VC low end stays about 1.25/1.51. A true first-order bound with max|S_v| exists but is uselessly loose (0.50–1.23), so drop the word "bound". To do: rerun the bias column of Table C.2 for the new estimate.
- **Power:** HAC power is 46.7% at the moderate BO shock (Table C.2). At that shock the headline two-step estimator still has bias −0.0015 and score size 1.3% (H-G1 `m4_shared`), while U_{v,0} has +0.038. The non-rejection does not carry the headline result; say so.

**Point 4 implemented in the paper, 2026-12-02 (uncommitted):**
- *Code.* `helper/jive_pathiv_extensions.R::direct.cv.diagnostics` now also returns `bias.avgprod` (2·mean(U_v0·S_v^div)/H̄) and `bias.avgprod.pos` (U_v0 truncated at 0); `simulation/mc_extensions.R` run_A3 records both, with per-draw RMSEs. A3 was rerun (log `results/mc_extensions/A3_rerun_2026-12-02.log`); **every existing column reproduces exactly (max diff 0)**.
- *Result (Table C.2).* The untruncated average of products is 0.99–1.09× the actual U_v0 bias under the Buyout shocks and 0.75× under the strong VC shock, with the correct sign in the null designs. The product of averages overstates the bias by 40–62% and has the wrong sign under the null (its truncation at zero). The truncated per-vintage version is biased upward. Paper: untruncated.
- *Preqin (helper, at β̂_U0):* the bias estimate is −0.098 / −0.144 (BO) and +0.138 / +0.166 (VC). Corrected U_v0 is 1.24 / 1.34 (BO) and 1.36 / 1.58 (VC), against two-step 1.25 / 1.35 and 1.32 / 1.52; **the two corrections agree**. VC's old "low end" (1.244 / 1.475) is replaced in D.2.
- *Text.*
  - Main Thm 2(b) is split into *Test* (joint specification) and *Bias* (the average-of-products estimate, "an estimate, not a bound").
  - Intro: "the cohort pair products estimate the remaining first-order bias".
  - §4.2: power of 46.7–83.0% plus "tracks the actual bias".
  - §5.2 Buyout: the test detects the moderate shock in 47%, but at that shock Ŭ₁₂.₅ is unbiased (−0.001, H-G1 `m4_shared`), so the estimate doesn't rest on the non-rejection.
  - Supplement: the proof paragraph (B.3) is rewritten with the derivation and why no bound exists (S_v^div changes sign on Preqin); C.6 and D.2 are updated.
  - Table C.2 is regenerated by `make_upgraded_exhibits.R` (note ratios computed from the CSV); only its content changed.
- *Build.* Main 36 pp. (unchanged overflow), supplement 57 pp.; no undefined references.
- *Still to do at packaging:* replication README lines 62 and 93 still say "bias bound"; add `results/empirical_horizon_weights.R` to the README; Additional Results Table E1 (`main_exhibits_u.R`, "c_v bound" column) still uses the old wording (not submitted).

### 13.5 Point 5: strength and sensitivity of the Buyout result

| Check (`sens_loo`, `bo_influence_*`, `nav_haircut`) | β̂(0) | Break-even (%/yr) | β = 1 at α = 0 |
|---|---|---|---|
| Leave one vintage out | 1.17–1.30 EW, 1.26–1.42 FW | 1.69–2.82 EW, 2.53–3.70 FW | rejected in 23/25 (EW), 24/25 (FW); fails without 1987, and without 1991 in EW |
| All funds, incl. early stoppers | 1.209 / 1.346 | | p .014 / .005 |
| NAV-20 screen | 1.288 / 1.397 | | p .023 / .019 |
| NAV written down 25 / 50 / 100 % | EW 1.218 / 1.186 / 1.119; FW 1.328 / 1.302 / 1.248 | EW 2.04 / 1.74 / 1.10; FW 2.96 / 2.73 / 2.24 | EW p .037 / .066 / .237; FW p .021 / .029 / .064 |

- Lower ends of the leave-one-out sets: −0.28 to 1.17 (EW) and −0.08 to 1.28 (FW).
- **Framing:** lead with the robust object, a loading above one and a break-even of about 2–3% a year in every check. Then give the formal bound (0.41 / 0.79) with its two sensitivities: the late-1980s vintages and NAV haircuts of 50% or more.
- Change the intro's "birth-to-liquidation" to "seasoned cash flows with booked terminal NAV", and name the selected population (complete reporting histories; the all-funds sample shows it is not driving the result).
- **To check in the local PDF library:** evidence on how conservative mature-fund NAVs are, before citing any.

**Point 5 implemented in the paper, 2026-12-02 (uncommitted):**
- *Evidence.* `r_project/results/empirical_buyout_robustness.R` → `extensions/buyout_robustness.csv`, for EW and FW across main, all funds, the NAV-20 screen, NAV haircuts of 25/50/100%, and 25 leave-one-out samples. Both stages are refitted each time, giving the loading at α = 0, the score p for β = 1, the break-even, and the set's lower end. The built-in check reproduces Tables 2–3.
  - New: all funds gives break-even 1.98 / 3.17 with sets from 0.54 / 1.25; the NAV-20 screen gives 2.69 / 3.62 with sets from 0.45 / 0.74.
  - The other rows equal the earlier checks and the referee's numbers.
- *Vintage contributions (verified).* At (0, 1), 1987 (4 funds) contributes 27% / 24% of the corrected score sum and 1991 (3 funds) 12% / 13%. The October-1987 explanation was *not* verified, so it is not used.
- *Exhibit.* New supplement table `tab:supp_buyout_robustness` (Panel A: samples and NAV; Panel B: 25 leave-one-out rows), with a note generated from the CSV.
- *Text.*
  - Intro: "long, seasoned cash-flow histories" replaces "birth-to-liquidation".
  - §5.1: seasoned cash flows with booked terminal NAV (9.6% / 15.7% of value); the benchmark prices funds with complete histories.
  - §5.2: the lower bound "is the fragile part" (1987 / 1991 deletions, NAV write-downs), while the break-even stays at 1.7–3.7% under single-vintage deletions and both screens.
  - The robustness paragraph now points to the table, with "on request" kept only for fund-size imputation and FF factors; the closing sentence says "break-even at about two to three percent a year".
  - Supplement D.2 gets a "Robustness of the Buyout result" paragraph plus the table.
- *Build.* Main 36 pp. (about 12 lines over 35); supplement 59 pp.; no undefined references.

### 13.6 Point 6: full sets and the matched VC comparison

- **Table 3 / note:** report full sets, e.g. VC EW [−24, −19.5] ∪ [−3.52, 24], where ±24 is the bound of Θ. Fix "bounded below".
- **§5.2 VC:** report the matched gap with its jackknife SE, 0.435 (0.331) / 0.551 (0.426), next to the gap predicted by the variance trap, 0.194 / 0.222 (`iv_comparison_rows.csv`, `pred.l2u`). Drop the link to p = 0.007. The matched-vintage table moves from Additional Results to the core supplement.
- **FW wording:** say "size-weighted" instead of "average dollar", with a footnote that pair products weight fund i ∝ ω_i(1 − ω_i)/(1 − h_v), equally in two-fund vintages.

**Point 6 implemented in the paper, 2026-12-02 (uncommitted):**
- *Table 3* (`pillar3_figure.R`) reports the full sets over Θ: Buyout [0.41, 24] and [0.79, 24]; VC EW [−24, −19.5] ∪ [−3.52, 24]; VC FW [−3.70, 24]. The note states the ±24 bound, says every set reaches the upper bound without rejection, and gives the 0.5% grid below −15%. "Bounded below and open above" is gone.
- *Table 2 details* (core supplement, `jbes_main_exhibits.R`, reading `iv_comparison_rows.csv`):
  - VC L2 uses 27 vintages and U uses 23; matched L2 is 1.928 / 2.293.
  - The gap is 0.435 (jackknife SE 0.331) and 0.551 (0.426), against 0.194 / 0.222 predicted by the variance trap alone (data-shaped MC without shared shocks). The direct test concerns shocks and heterogeneity, not the gap.
  - Condition-(P) AR sets: BO [0.95, 3.99] and [0.80, 3.99]; VC [−0.24, 3.99] and [−0.55, 3.99]. BO Path-IV is 1.9 / 1.0 SE above one. So the BO rejection rests on (X) plus the sharper pair-product estimators. *This also covers the point-1 "assumption ladder".*
  - The matched-vintage numbers now live in the core supplement, so Additional Results are no longer needed for them.
- *Main text.*
  - §5.1: FW "weights funds by size (pair weight ∝ ω(1−ω), equal in two-fund vintages)" replaces "average dollar".
  - §5.2: the ladder sentence after the BO score test; the VC gap with jackknife SEs and "two to two and a half times" the trap-only prediction; "Separately, … the direct test rejects"; VC set clause "(nor, with equal weights, below −19.5%)".
- *Build.* Main 36 pp. (last page ~1500 chars, about 2/3 page over 35); supplement 58 pp.; no undefined references.

### 13.7 Work order and status

| Step | Status |
|---|---|
| Verify all referee claims; reproduce the referee's reruns | done 2026-12-02 |
| Sensitivity runs (restricted-target MC, bandwidth, profile, horizon weights, LOO break-even, NAV haircut, bias variants) | done 2026-12-02 |
| Proposition C.3 (break-even coverage) and proof; Remark C.2; Table C.14 | done; integrated as Supplement C.3 (`3290fd4`) |
| J-curve lemma (point 2): Lemma B.2, Corollary B.1, Example B.1, Remark B.2; Table D.3 (moved to Additional Results Table S.12 on 2026-12-03) | done; integrated as Supplement B.11 (`3290fd4`) |
| MC: path-averaged target (AG2b V = 100 cells) | done: 86.8 % / 95.0 %, lower-tail misses ≤ 1.0 % |
| Table C.2 bias column (average of products) | done (A3 rerun, exact reproduction of old columns) |
| Exhibits and text for points 3–6 | done (`3290fd4`) |
| Neutral script names, null-referenced Preqin sets | done (`6106ae8`) |
| Page budget: main back to 35 pp. by moves (public-SDF paragraph → Appendix A; Table 1 Panel C → `tab:supp_mc_curve`; Prop. 2(iii) and Thm 2(c) in words; roadmap and Supplementary Materials statement shortened) | done (`3290fd4`) |
| Clean rerun of all generators after commit | done (`bd0b2ca`; stamps only, plus a stale FF table note) |
| Blind PDFs (35 / 68 pp.), leak scan, README renumbered, cover letter page count, replication zip (166 files, verified from a fresh unzip) | done (`ef26024`) |
| Point-by-point response record | done 2026-12-03 (`response_to_referee_2026-12-02.md`) |
| Check citations (SPJ08; NAV-conservatism literature) | considered, none added; open for the authors |
| Author review of C.3, B.11 and the §5.2 Buyout wording | open |
| Inflation check and trims (2026-12-03): power sentence §5.2 → Supplement C.6; Table D.3 → Additional Results Table S.12 (numbers kept in B.11 text, as main §3.3 quotes them); `\clearpage` before the supplement bibliography (tables had floated into the References); README D and S numbers updated; blind PDFs and archive rebuilt (35 / 68 pp., 166 files, leak scan clean) | done |
| Second-round mock report of 2026-12-03 (minor revision; `output/pdf/jbes_referee_report_2026-12-03.pdf`): Theorem 2(b) sample bias formula narrowed to a calibrated diagnostic (two-fund counterexample, limit −1/169, verified exactly; B.3); Table C.14 averaged rows now locate sets directly (new mode `endpoints`: wholly above 0/500 and 1/500, matching the referee); C.3(b) mean-zero condition given all vintage designs; main §3.4 target, §3.1 J-curve condition, abstract "fitted", conclusion "under the stated conditions"; README S numbers re-checked after the authors' Additional Remarks split. Record: `response_to_referee_2026-12-03.md` | done, uncommitted; needs commit + clean rerun of `make_upgraded_exhibits.R` and `jbes_supp_exhibits.R` |
| Push | open (authors) |

*Side effect:* the 2026-12-02 runs added cached fixed-b ω tables for new b values to the tracked `r_project/helper/fixedb_q1_omega.rds`. This is a cache, so keep it or restore it.
