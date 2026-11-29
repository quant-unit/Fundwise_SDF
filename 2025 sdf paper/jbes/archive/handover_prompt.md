# Handover: from the finished revision plan to the rewritten JBES paper

*Written 2026-11-29 for a model taking over the work. Paste it as the first message of a new session, or point the model to this file.*

---

You are taking over the revision of an econometrics working paper for submission to the *Journal of Business & Economic Statistics* (JBES). The paper is "Cash-Flow Pricing of Non-Traded Assets: Finite-Pool Identification, Horizon Selection, and Inference". Over several mock referee rounds the authors and an earlier model settled the content: the estimators, the Monte Carlo evidence, the empirical results and every main exhibit. All of it is recorded in a revision plan. **What remains is mostly writing.** The text has not been touched since the plan was made, and it now has to be rewritten once, around a new storyline, in clear and natural prose.

The authors chose you partly because you write well. They want two things from you: first, a fresh, critical look at the plan, and then the rewrite.

## 1. Ground rules (non-negotiable)

- **Work in `~/github/Fundwise_SDF`, branch `revision-2026`.** An iCloud folder with the same project name is a different repository; do not use it.
- **Blind, private submission.** Do not add author names, affiliations or anything identifying to the paper. Do not send the manuscript, the data or any result file to an external service. The Preqin data are proprietary. Web searches for literature are fine, but keep project details out of them. Many cited papers exist locally as PDFs: `similar_papers/` next to the plan holds the JBES benchmark papers, and the authors keep a private-equity library at `~/Library/Mobile Documents/com~apple~CloudDocs/Science Finance/QF Library/Private Equity/`. Read PDFs with Python's PyPDF2, because `pdftotext` is not installed.
- **Git.** Do not push. Commit only when the authors ask. The working tree has about 50 uncommitted paths that belong to the finished analysis and the plan (the plan's header lists them). One of them, the deletion of `2025 sdf paper/tex/subproject_rules.md`, was not made by us: leave it out of any commit unless the authors say otherwise.
- **Do not change the analysis.** The estimators, the Monte Carlo designs and every number are settled. Each number you write must come from an output file or a generated exhibit; check the file rather than trusting the plan or your memory. If you think a result is wrong or a new computation is needed, say so and ask; do not run new analysis on your own initiative. The plan's scope rule is "one in, one out": nothing new without something removed.
- **Generated exhibits.** Tables and figures, including their captions and notes, are written by R scripts. To change a note, edit the generator and rerun it; never hand-edit the generated `.tex`.
- **Ask when a decision is not in the plan.** Recommend an option, and let the authors decide.

## 2. What to read, in this order

1. **`2025 sdf paper/jbes/revision_plan.md`**, the working plan (about 1,150 lines). Read "Read first", then Sections 0A (scope rules) and 0B (writing guidance), then Section 1A (storyline, paper outline, main exhibits, fit with the editorial recipe, and the "Refinements after the pillar-3 runs"). Then read Section 1 (decisions D1–D5) and Section 1B (pillar 3 in detail). Sections 2, 3 and 4 are the evidence and the list of claim fixes; use them while you rewrite.
2. **`2025 sdf paper/jbes/archive/jbes_revision_recipe.md`**, the editorial guide distilled from benchmark JBES papers: structure, proportions, and the moves of the abstract and the introduction. It now sits in the archive, but it is still the guide; the plan's Section 1A summarises its targets. Its links resolve from there; the papers it cites are in `jbes/similar_papers/`.
3. **The paper.** The main text is `2025 sdf paper/tex/sdf_paper.tex` (about 800 lines; start with the guardrail comments at lines 70–98). The supplement is `sdf_paper_online_appendices.tex`, which inputs `sdf_paper_appendix_sdf.tex` and is compiled through `sdf_paper_appendix.tex`. The plan's line references (`sdf_paper.tex:NNN`) are to commit `ef3eca0`, which is the current text; they will drift once you edit, so search by content after that.
4. **`2025 sdf paper/tex/drafts/prop_A_draft.tex`.** Proposition A, the new identification result. Part 1 is the block for the new Section 3.3, Part 2 the proof for the supplement. It compiles on its own. The authors have not yet reviewed it: you may use it as it stands, but bring any change to its statement back to them.
5. **The built exhibits** in `r_project/results/figures_bovc_us_g1/`:
   - `jbes_main/`: the three-panel Monte Carlo table and Table 5;
   - `pillar3/`: Table 6 and the trade-off figure, with its LaTeX wrapper;
   - `jbes_supp/`: the supplement's schedule and direction tables and the Proposition 2 Panel C wrapper;
   - also `exhibits_v2/table_mc_horse_race.tex`, `step5/table_published_estimates.tex` and `main_u/`.

   The Proposition 2 figure, Panels A–B, is `2025 sdf paper/tex/figure/figure_optimal_H_theory_AB.pdf`. The text must agree with every number and note in these files.
6. **Only when you need the history:** `2025 sdf paper/jbes/archive/revision_plan_record_2026-11-29.md`, the frozen full record (every gate's design and results, the round-1 history, the verification log, the reasoning behind each decision).

## 3. Task 1: a fresh look at the plan (report this before you edit the paper)

The plan was built over a long session, and fresh eyes will help. Read the plan, the recipe, the paper and the exhibits, then send the authors a short, ranked list covering:
- anything in the plan that is inconsistent, out of date, or contradicted by an output file or exhibit;
- decisions that look wrong to you, with your reasons. The authors may keep them, so flag them rather than reopening them;
- places where the planned storyline will be hard to tell in natural prose, and how you would tell it instead;
- anything the rewrite needs that the plan does not say.

Keep the report short and concrete, with file and line references. Then wait for the authors' reply before any large edit.

## 4. Task 2: the rewrite (Phase 3 of the plan, with the Phase 4 claim fixes folded in)

The target structure is in plan Section 1A, "Streamlined paper outline". In short:
- Section 2 is the model and the finite-pool trap (Theorem 1).
- Section 3 is the main section. It answers three questions in turn: what within-vintage pair products fix (3.1); how compounding to the duration-matched horizon offsets shared-shock bias, and what the optimal horizon is (3.2); and what pooled cash flows identify about market risk, which is Proposition A (3.3). Section 3.4 covers inference, which is one-dimensional only.
- Section 4 is the Monte Carlo, built around the one three-panel table.
- Section 5 is the application: Table 5, Table 6 and the trade-off figure.
- Section 6 is the conclusion: two short paragraphs ending on cash-flow pricing.

Suggested order:
1. **Section 3 first,** because it sets the voice. Fold Table 1 (the estimator hierarchy) into the text. Move Theorem 2(c)(ii) to a supplement remark with softened wording. Insert Proposition A. Reorganise Proposition 2 as the theory of the optimal horizon, and keep the short "Empirical plug-in duration matching" paragraph. **Show this section to the authors before going on.**
2. **Section 2** as needed, then **Section 4** and **Section 5.**
3. **The introduction, the abstract and the conclusion last,** so that they summarise what the body actually says.
4. **The supplement:** take in the material moved out of the main text, the new supplement exhibits, the Proposition A proof and the Theorem 2(c)(ii) remark.

While you rewrite each passage, apply the claim fixes that concern it: R2-1 to R2-11 in plan Section 3, and S1 to S14 in Section 4. A final sweep catches the rest. `\input` the generated exhibit files rather than pasting their content. Once Proposition A has its label, replace the placeholder "Proposition~[A]" in the exhibit notes (written by `r_project/results/pillar3_figure.R`, so fix it there and rerun) and "Table~[6]" in the Proposition A draft.

### How the authors want it written

Plan Section 0B is the guide. The spirit is this:
- **Pleasant readability matters more than staying under 40 pages.** A draft over 40 pages is fine. The trim is the last step, before submission. It moves material to the supplement or removes repetition, and it never compresses prose.
- **No compressed, technical or unnatural language.** Write full sentences with ordinary connectives. Give the intuition before a formal statement. Use few numbers per sentence and no slash pairs or stacked parentheticals. Define terms once, in words, and use them consistently.
- **No notation in the abstract, the introduction or the conclusion.** No internal labels anywhere: gates, R2-x, "pillar", "pre-registered", design codes.
- **Keep what already reads well,** including the authors' voice, the project-bundle opening of the introduction and the worked example "One vintage, two funds". Rewrite because something is wrong, unclear or misplaced, not for its own sake.
- **Do not lift wording from the plan.** It is written in working shorthand.

### Points the text must get right

Each is explained in the plan; the section is given in brackets.
1. **The Buyout score–Wald gap at zero abnormal return.** The null-score test rejects a unit loading (p = 0.023 equal-weighted, 0.015 fund-size-weighted), while the approximate Wald interval just covers it. Explain why (D4), then let the break-even result carry the conclusion.
2. **The Buyout takeaway.** The market loading exceeds one unless the abnormal return is at least about 0.4–0.8% a year, and the break-even point estimate is 2.3–3.2% a year. For VC, a unit loading is consistent with any abnormal return above about −3.5% a year. (1A, refinement 1; 1B, A-G3.)
3. **The break-even abnormal return** is where the loading curve crosses one, the root of the β-score. It is not the PME-style abnormal return implied by imposing a unit loading; that quantity is not reported. (Q10.)
4. **Identification strength is local.** It depends on where it is evaluated. The Buyout-versus-VC separability contrast holds at zero abnormal return, not at the joint minima. The robust evidence for the contrast is the width of the bands and of the break-even sets. (1A, refinement 3.)
5. **The precise combination r_⊥** is an illustration only, with no standard error. Write "pinned down more precisely than the abnormal return, the more so the steeper the ridge", not "precisely". (Q13; 1A, refinement 4.)
6. **First-order conversions are local approximations.** This covers "total loading ≈ β + α/F̄*" and the implied rates in the published-estimates table. Label them as such, or read values off the estimated curve. (1A, refinement 5.)
7. **The ridge explains only part of the disagreement with published estimates.** Part is the abnormal-return assumption, which moves an estimate along the curve; part is sample and vendor, which shifts the curve's level. Of the published points, only ACGP18's lie inside our bands, and for Buyout only inside the fund-size-weighted one. (1A, refinement 2.)
8. **Present 12.5 years as the data's duration match,** not as a universal constant. A horizon tuned to one deal schedule over- or under-corrects for another. State the limitations plainly: the bias at a true loading of 1.5, the residual over-correction under strong shocks, and the longer optimal horizon under calendar shocks. The direction-specific duration match gets one sentence in the main text, with the numbers in the supplement. Drop the old α-root claim (12.0–12.4 years) from the plug-in paragraph. Data-driven horizon selection is one plain future-research sentence in the conclusion. (1A, "Pillar 2 decided"; Section 2.)
9. **For VC, write "shared shocks or vintage heterogeneity".** The direct test is a joint specification test. Ŭ's VC adjustment assumes the positive U level comes from shared shocks. Report the estimators as a range and do not pick a point inside it. (D3; Section 2, G2; R2-2.)
10. **Do not call Ŭ the lowest-error estimator.** Write "near-zero bias and competitive error": raw compounding wins under persistent, strong and calendar shocks. (R2-3.)
11. **One-dimensional inference only.** Remove the QLR and two-dimensional AR material and the "two-tier inference" language. The current abstract still says "two-tier finite-sample inference" and "Venture Capital's shared-shock structure"; both must go. (0A, D4, R2-5, R2-8.)
12. **Known false text.** `sdf_paper.tex:719` repeats hard-coded intervals and says the score tests never reject a unit loading. That is false for the main estimator. (1A, last line of the refinements; R2-8.)
13. **No process narrative,** but no pretence either. Some choices were made after seeing simulation results. Justify them by the evidence, and do not present them as fixed in advance. (0A.)
14. **The conclusion ends on cash-flow pricing,** not on a private-equity question, and gives no numbers. (1A, "Fit with the editorial recipe".)

## 5. Building and checking

- **R scripts** run from `r_project/`: `LANG=en_US.UTF-8 Rscript results/<script>.R`. The exhibit generators are listed in plan Section 7, "Exhibit build".
- **LaTeX**, from `2025 sdf paper/tex/`. The main text and the supplement cross-reference each other through `xr-hyper`, and the blind JBES mode is the default in both. Run `pdflatex` on `sdf_paper_appendix` and `sdf_paper`, then `bibtex` on both, then `pdflatex` on both twice more. Aim for zero undefined references and no overfull lines in the exhibits. The submission PDFs `jbes_main_blind.pdf` and `jbes_supplement_blind.pdf` are refreshed in Phase 5, not now.
- **Read the PDF text** with PyPDF2 to check page counts and wording. The blind leak scan in Phase 5 uses the term list in plan Section 7.
- **After each section,** compile, check the page count (as information, not as a target), and update the plan's Section 7 checklist.

## 6. How the authors like to work

- **Candour over comfort.** If something in the plan or the paper is wrong, say so plainly, including things this handover asserts.
- **Verify before claiming.** Recompute or look up every number before you state it. Keep "verified", "consistent with" and "not tested" apart.
- **Record in the plan, not only in chat.** Tick the Section 7 items, record new decisions in one line, and keep the plan short. The full history lives in the archived record.
- **Fundamental results first.** Detail goes to the supplement or to follow-up papers.
- **Short, clear reports.** Lead with what changed and what needs the authors' decision.

Start with Task 1.
