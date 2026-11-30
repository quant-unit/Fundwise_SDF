# Online Supplement audit

Started 2026-11-30. Baseline: commit `12c0dd8` (branch `revision-2026`); supplement `tex/sdf_paper_appendix.pdf`, 92 pages; main text `tex/sdf_paper.pdf`, 42 pages.
Sources under review: `tex/sdf_paper_online_appendices.tex` (1,181 lines), `tex/sdf_paper_appendix_sdf.tex` (123 lines, Appendix B), the generated exhibit files the supplement inputs, and the note strings in their generator scripts.
Scan tool: `python3 "2025 sdf paper/jbes/appendix_audit_scan.py"` (compile both documents first; it reads the `.aux` files).

---

## 1. Goal

1. Find errors that survived: wrong or unsupported mathematics, numbers that do not match the outputs, broken or misdirected references.
2. Find outdated content: superseded estimators, horizons or inference rules, exhibits the text no longer uses, statements the main text has since changed.
3. For every fix, record whether the main paper must change, and how.

Out of scope: numbers inside generated tables (their scripts reproduce them; see the replication archive tests of 2026-11-30). In scope: every number typed into prose or into a table note.

---

## 2. Protocol

### 2.1 Passes

Each unit gets the passes that apply to it.

| Pass | Question | Method |
| :--- | :--- | :--- |
| **M** math | Is every statement true and every step justified? | Check each statement against the main-text statement it proves (same assumptions, same conclusion, same notation). Check each step: which assumption or earlier result it uses; edge cases ($H=0$, $n_v=2$, boundary of $\Theta$, $\alpha_0 \neq 0$, $c_v>0$). Where possible, verify numerically with a short script (identity, closed form, bound, lookup value). |
| **N** numbers | Does every typed number match an output file? | Find the source file (CSV, log, script output), recompute, record the file. Numbers with no traceable source are findings. |
| **X** cross-consistency | Does the supplement agree with the main text? | Compare definitions, notation, assumption labels, claims, and every main-text sentence that cites this unit (Section 4). |
| **C** currency | Is the content still current? | Does it use the headline estimator (two-step $\breve U_{v,12.5}$, reference $(0,\hat\beta_{U,0})$, null-score tests, Wald labelled approximate)? Is each exhibit referenced and still needed? Has the main text changed what this unit supports? |
| **P** presentation | Can a referee follow it? | Placement (proof sits where the section title says), notation per the Notation Guide, typos, prose references ("Panel C of Table D.1"). |

### 2.2 Evidence standard

Every finding and every "checked" mark carries one of: **Verified** (recomputed or re-derived here), **Consistent** (agrees with another source, not independently recomputed), **Not tested**. Never write "correct" without one of these.

### 2.3 Codes

- Severity: **S1** a result is false or a proof gap affects a main-text statement; **S2** an unsupported or wrong claim or number, or outdated content that contradicts the main text; **S3** imprecise, stale but harmless, orphaned, notation drift; **S4** cosmetic.
- Main-paper impact: **none**; **ref** (a label or reference changes); **wording**; **number**; **statement** (a theorem, proposition, assumption or headline claim changes).

### 2.4 Workflow per sitting

1. Take the next unit in Section 3 and mark it *in review*.
2. Run its passes; log every finding in Section 6 with an ID.
3. Fix in batches: supplement text; generator note strings (rerun the generator, restore files whose only change is the stamp header); main-text edits listed in Section 7.
4. Recompile: `pdflatex` appendix, main; `bibtex` both; `pdflatex` both twice. Require zero undefined references and zero overfull boxes. Rerun the scan tool.
5. Commit per batch, naming the finding IDs.
6. At the end: rebuild the blind PDFs, rebuild the replication archive if a generator script changed, update memory.

---

## 3. Units, review order and status

Order: theory that backs main-text results first, in dependency order; then the remaining theory; then exhibits; then cross-cutting checks. Pages refer to the compiled supplement.

| Unit | Supplement | Pages | Source | Content | Passes | Main-text dependants | Status |
| :--- | :--- | :---: | :--- | :--- | :---: | :--- | :--- |
| **Tier 1: proofs of main-text results** |
| U1 | C.1 | 10–11 | onl:97–142 | Lemma C.1 (deal-level timing), proof of Proposition 1 | M X P | Prop. 1; Lemma C.1 (×2) | done 2026-11-30 |
| U2 | C.2–C.7 | 11–15 | onl:143–253 | Proofs of Theorem 1 (a)–(d) | M X P | Thm 1 (cited 26× in the supplement) | done 2026-11-30: AUD-008–011 |
| U3 | C.8–C.9 | 15–17 | onl:254–288 | Proofs of Theorem 2 (a)–(b); Remark C.1 (heterogeneity target) | M X P | Thm 2 (33×); Remark C.1 | done 2026-11-30: AUD-012, AUD-013 |
| U4 | C.10 | 17–20 | onl:289–356 | Lemmas C.2 (coercivity), C.3 (infill), C.4 (multiple roots); Remark C.2; Figure C.2 | M X C P | Lemmas C.2, C.3, C.4; Fig. C.2; eq. (Path-IV proxy) | done 2026-11-30: AUD-014, AUD-006, AUD-009 |
| U5a | C.11 Part (i) | 20–24 | onl:357–452 | Prop. 2(i): duration-matching score, closed form, bounds, comparative statics | M N X | Prop. 2; eqs. (duration matching), (exact $\bar\tau$), ($H^\ast$ bounds) | done 2026-11-30: AUD-015 |
| U5b | C.11 Part (ii) | ~24–26 | onl:453–520 | Prop. 2(ii): dependence structure | M N X | Prop. 2(ii); Table C.3 | done 2026-11-30: AUD-016 |
| U5c | C.11 Part (iii) | ~26–27 | onl:521–550 | Prop. 2(iii): direction, MSE expansion | M X | Prop. 2(iii); eq. ($H_{\mathrm{MSE}}$) | done 2026-11-30 |
| U5d | C.11 last paragraph | ~27–28 | onl:551–580 | Scale-normalized $\breve U$; first-step-corrected score; **proof of Theorem 2(c)** | M X P | Thm 2(c); main eq. (first-step score); Section 3.4 claim on first-step error | done 2026-11-30: AUD-006 |
| U5e | C.11 remarks and tables | 28–30 | onl:581–673 | Remarks C.3–C.4; Tables C.1–C.4; Figure C.3 (139 numbers in C.11 prose overall) | M N C | Remark C.3; Tables C.3, C.4; Fig. C.3 | done 2026-11-30: AUD-016–019 |
| U6 | C.12 | 30–35 | onl:674–750 | Proof of Proposition 3 and Remark 1; Remark C.5 | M X | Prop. 3; Remark 1; Remark C.5 | done 2026-11-30 |
| U7 | D.1 | 35–39 | onl:755–846 | Assumptions A1–A5; Lemma D.1 | M X | Assumption ref. (×5); Lemma D.1 | done 2026-11-30: AUD-020 |
| U8 | D.2 | 39–43 | onl:847–962 | Proofs of Proposition 4 and Corollary 1; Proposition D.2 (fixed-$b$ AR); Remark D.2 | M X | Prop. 4; Cor. 1; Prop. D.2 (×2); Remark D.2 | done 2026-11-30: AUD-004 confirmed, AUD-021 |
| **Tier 2: remaining theory and diagnostics** |
| U9 | B | 2–9 | sdf:1–123 | When the deflator prices PE cash flows; Table B.1; log-linear deflator | M N X | eq. (log-linear deflator) ×4; Table B.1; Section B.4 | done 2026-11-30: AUD-022–024 |
| U10 | D.3–D.5 | 43–48 | onl:963–1013 | Specification tests; LLSW bandwidth; large-$V$ studentization (Remarks D.3–D.4; Tables D.1–D.4) | M N C | Remarks D.2, D.4; Tables D.1, D.2, D.4 | done 2026-11-30: AUD-002, AUD-003 refined |
| **Tier 3: exhibits and data** |
| U11 | D.6 | 48–65 | onl:1014–1038 | Tables D.5–D.22, Figure D.1 | N C X | Tables D.5–D.12, D.14, D.17 | done 2026-11-30: AUD-025, AUD-028 |
| U12 | E | 65–67 | onl:1039–1051 | Comparison to DLP12; Table E.1 | N C | none directly | done 2026-11-30 |
| U13 | F | 67–84 | onl:1052–1132 | Data construction (51 numbers in prose); Tables F.1–F.16; Figures F.1–F.5 | N C X | 17 exhibits | done 2026-11-30 |
| U14 | G | 84–92 | onl:1133–1181 | Fama–French robustness; Tables G.1–G.4; Figures G.1–G.3 (53 numbers in prose) | N C | Section G (×1) | done 2026-11-30: AUD-026 |
| U15 | front, A | 1–2 | onl:1–90 | Overview list; Notation Guide (Tables A.1–A.2) | C X P | Table A.1 | done 2026-11-30: AUD-027, AUD-002 |
| **Cross-cutting** |
| X1 | — | — | sdf_paper.tex | The 16 main-text sentences that cite the supplement and state numbers (Section 4.2) | N X | themselves | done 2026-11-30: AUD-013, -014, -018, -023, -028 |
| X2 | — | — | r_project generators | About 114 hard-coded numbers in table-note strings: `make_upgraded_exhibits.R` 58, `jbes_supp_exhibits.R` 18, `table_published_estimates.R` 16, `main_exhibits_u.R` 9, `mc_paper.R` 8, `step5_diagnostics.R` 3, `mc_v400_table.R` 2 | N | through the notes | done 2026-11-30 (presence level) |
| X3 | — | — | — | Orphaned exhibits and remarks (AUD-001) | C | none | done 2026-11-30: AUD-001 |

---

## 4. Main text ↔ supplement dependencies

### 4.1 Supplement items the main text cites (58 labels, 91 citations; scan section 2)

- Proofs and theory: Section C (×3), C.1 proof of Prop. 1, C.11 (×3), Section D (×3), D.1; Lemma C.1 (×2), C.2 (×2), C.3, C.4 (×3), D.1; Remarks C.1, C.3, C.5, D.2, D.4; Prop. D.2 (×2); Assumptions A1–A5 (×5); eqs. log-linear deflator (×4), Path-IV proxy.
- Exhibits: Tables A.1, B.1, C.3 (×2), C.4 (×2), D.1, D.2, D.4 (×2), D.5, D.6 (×2), D.7 (×3), D.8 (×3), D.9 (×2), D.10, D.11 (×3), D.12, D.14 (×2), D.17, F.1 (×2), F.3, F.4, F.5, F.8, F.9, F.10, F.13, F.14, F.15, F.16; Figures C.2, C.3 (×2), F.1, F.2 (×2), F.4, F.5.

A finding with impact **statement** in a unit whose items appear here triggers a main-text check.

### 4.2 Main-text sentences that cite the supplement and state numbers (X1)

| Line | Cites | Status |
| :--- | :--- | :--- |
| 319 | Fig. C.2 (positivity floor 0.08) | checked; AUD-014 fixed |
| 471 | Table C.3 (Figure 1 note: roots 12.65, 14.78–15.02) | checked (Table C.3 reproduced); AUD-016 pending |
| 478 | Fig. F.2 (flat between 10 and 15 years, moves ≤ 0.02) | **Consistent** |
| 485 | Lemma C.4, Table D.9 | **Consistent** |
| 622 | Remark D.2 | checked |
| 647 | Table D.5 | checked: traces to main Table 1 (AUD-028) |
| 652 | Tables D.6, D.7 | **Consistent** |
| 672 | Table D.7 | **Consistent** |
| 683 | Table D.12 (added 2026-11-30; numbers **Verified** against `AG2b_breakeven_offtruth.csv`) | checked |
| 687 | Table D.11 | **Consistent** |
| 692 | Table D.7 | **Consistent** |
| 739 | Fig. F.2, Tables F.3, F.4 | **Verified** (1.244, 1.475) and **Consistent** |
| 741 | Table D.8 | **Consistent** (1.19/1.52 are main Table 2) |
| 764 | Prop. 3, Table D.11 ($r_\perp$ 9.8/9.4/6.0/6.4: **Verified** 2026-11-30 against `pillar3_summary.csv`) | partly checked |
| 765 | Table F.1 (slopes within 2–13%, roots within 0.21 pp: **Verified** 2026-11-30) | partly checked |
| 777 | Table D.14 | **Consistent** |

---

## 5. Automated scan baseline (2026-11-30)

- No undefined references; no overfull boxes; no leftover markers (TODO, ??); no hard-coded exhibit numbers in prose; no old main-table numbers; no review-process words.
- 15-year material: overview list (onl:17), D.4 (onl:996), D.5 (onl:1007–1008), G (onl:1167, by design), C.10 Figure C.2 note (onl:307, by design).
- Unreferenced labels: Tables C.1, D.18, D.19, D.20; Remarks C.2, C.4; three equation labels (harmless).
- 453 decimals or percentages in supplement prose: C.11 139, D.5 67, D.4 65, G 53, F.1 51, D.3 34, B.4 15, other 29.

---

## 6. Findings log

| ID | Unit | Location | Pass | Sev | Impact | Finding | Evidence | Fix | Status |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- | :--- | :--- | :--- |
| AUD-001 | X3 | Table C.1; Remarks C.2, C.4 | C | S3 | none | Never referenced in either document. (Tables D.18–D.20, flagged by the scan, are referenced through the range "Tables D.15–D.22" in D.6 and the overview.) | scan, read | Reference each from the text it supports (Table C.1 and Remark C.4 from the C.11 opening; Remark C.2 from the Path-IV paragraph in C.10). | fixed 2026-11-30 (Table C.1, Remark C.4 cited from the C.11 opening; Remark C.2 from C.10) |
| AUD-002 | U10, U15 | overview onl:17; D.5 onl:999–1013 | C | S3 | none | D.5's numbers are all consistent (58 of 60 found in Tables D.3, D.16 and the v400 outputs; the other two verified: $k s^2 = 138\log(1.0169) = 2.31$, empirical $N_{\mathrm{eff}}$ 5.30/8.89/4.53/4.90 vs L2 5.12/8.41/2.87/1.92). Currency: (i) the overview says the appendix "resolves large-$V$ studentization distortion via scale-normalized $\breve U_{v,15}$", but D.5 attributes the fix to null-evaluated score tests, and Table D.4 shows kurtosis stabilization; (ii) D.5 item 4 recommends "reporting $N_{\mathrm{eff}}$ alongside fixed-$b$ Wald SEs ..., preferring $H=0$ when $c_v=0$, and pairing Wald intervals with the AR set", which predates the paper's inference rule (two-step $\breve U_{v,12.5}$ for both strategies; null-score tests carry formal inference; Wald approximate). | numbers **Consistent/Verified** | Reword the overview item; rewrite item 4 as the bridge to the paper's rule (null-score tests remove the $H=15$ over-rejection, hence the main-text rule). | fixed 2026-11-30 (overview reworded; D.5 item 4 now bridges to the main-text inference rule) |
| AUD-003 | U10 | Remark D.4 onl:990–996 | C | S3 | none | All numbers **Verified** against `calendar_vs_index_shac.csv` (SE shifts, $p$-values, AR shifts −0.005/−0.008/−0.018/−0.023, exactly five threshold crossings in 40 cells). Currency: the 40 cells cover raw $U_{v,H}$ and L2 at $H\in\{0,5,10,15,30\}$ only, not the headline two-step $\breve U_{v,12.5}$ with null-score tests. | **Verified** | Either extend `calendar_vs_index_shac.R` to the headline estimator and add one sentence, or state the scope explicitly. | fixed 2026-11-30: `results/calendar_vs_index_unorm.R` (calendar column reproduces `G1_empirical_unorm.csv` exactly); index-lag weighting lowers the corrected SE by 0.003/0.001 (BO) and 0.052/0.056 (VC), $\beta=1$ score $p$ 0.023→0.021, 0.015→0.015, 0.419→0.360, 0.292→0.253; no score or Wald $p$ crosses 1/5/10%; sentence added to Remark D.4 |
| AUD-004 | U8 | main §3.4 (sdf_paper.tex:608, :611); Remark D.1 | M X | S2 | wording | **Confirmed.** Corollary 1 is correct as stated (it assumes $\mathbb{E}[c_{v,H}(\beta^\dagger_H;\alpha)] = 0$ for every $v$), and Remark D.1 lists where that fails (L2; shared-shock fits) but not the case used for the break-even score sets: on the trade-off curve away from $\theta_0$, $\mu_v(\alpha,\beta^\dagger(\alpha)) \neq 0$, so each vintage's mean score is nonzero even under Theorem 2(a); only the average vanishes. Corollary 1 therefore covers the break-even set only where $\alpha_{\mathrm{be}} = \alpha_0$ ($\beta_0 = 1$); elsewhere validity rests on Table D.12 (coverage 95.6–99.2%; the centered Bartlett estimator absorbs the spread of the vintage means). The same applies to the pointwise Wald bands away from $\alpha_0$ (already labelled approximate). Remark D.1 is never cited from the main text. | proof read 2026-11-30; Table D.12 | Add Remark D.1(d) on off-truth points of the trade-off curve; in main §3.4 qualify the break-even sentence (valid at the truth by Corollary 1; away from it supported by simulation, Remark D.1, Table D.12). | fixed 2026-11-30 (Remark D.1(d) added; main §3.4 qualifier added) |
| AUD-005 | X2 | generator note strings | N | — | depends | About 114 hard-coded numbers in table notes do not update with the outputs. | scan | verify each against its CSV | closed: presence check 397/397 (X2), **Consistent** |
| AUD-006 | U5d | onl:95, 349, 551–580 | P X | S3 | ref (prov.) | Appendix C opening (onl:95) says Theorem 2(a)–(c) are proved in C.2–C.9, and C.10 (onl:349) says the cross-cohort result is "proved next"; in fact the proof of Theorem 2(c) (cross-cohort impossibility) is in C.11, under a paragraph titled "Scale-normalized $\breve U_{v,H}$ invariance", together with the derivation of the first-step-corrected score (main eq. (first-step score)). C.8–C.9 cover only Theorem 2(a)–(b). Hard to find; consider a subsection C.9b for Theorem 2(c) and a labelled paragraph for the first-step correction. | read 2026-11-30 | decide in U5d | pointers fixed 2026-11-30 (C opening, C.10, C.11 paragraph title); moving the proof to C.9 left as an option |
| AUD-007 | U6 | C.12 | M | — | — | Prop. 3(a)–(d) re-derived 2026-11-30: curvature, $\rho$, profile slope $-1/\bar F^\ast$, break-even expansion all **Verified**. Still to check: part (e), the proof of Remark 1, Remark C.5. | derivation 2026-11-30 | — | closed: all of C.12 **Verified** (U6) |
| AUD-008 | U2 | C.4 onl:190 | X P | S4 | none | The proof refers to "the first equality of Theorem 1(c)" and "the second equality"; the main statement of Theorem 1(c), first part, now has a single equality $\nabla\mathbb{E}[PV_v^2] = \nabla\mathbb{E}[\operatorname{Var}(PV_v\mid\mathcal{F}_{t_v^0})]$ at $\theta_0$. | read | Reword: "which gives Theorem 1(c); ..." | fixed 2026-11-30 |
| AUD-009 | U2–U4 | C.5 onl:201; C.8–C.9; Remark C.2 | P | S4 | none | Notation drift: Herfindahl index written $H_v$ in C.5 (clashes with the horizon $H$; main text and Lemma C.3 use $h_v$); funds indexed $PV_{v,i}$, $\bar\epsilon_{v,i,H}$ in C.3–C.9 versus $PV_i$, $\bar\epsilon_{i,H}$ in the main text; Remark C.2 writes $A_{v,H}(1)/A_{v,0}(1)$, which equals $A_{v,H}$ at $(0,1)$ because $A_{v,0}\equiv 1$. | read | $H_v\to h_v$; state the $(v,i)$ convention once in Section C's opening paragraph; simplify the Remark C.2 instrument. | fixed 2026-11-30 ($h_v$; $(v,i)$ convention sentence; $T^{\max}$; instrument $A_{v,H}(0,1)$) |
| AUD-010 | U2 | C.5 onl:208; C.7 onl:228–237 | X | S3 | none | C.5 says "the $c_v\equiv 0$ case ... gives the finite-$n_v$ decomposition in Theorem 1(c); the general case is used for Theorem 2(b)", but main Theorem 1(c) now states the general case $c_v + h_v(\sigma_v^2 - c_v)$. C.7 proves Theorem 1(d) at $\theta_0$ only for $c_v\equiv 0$ and equal weights, while the main statement uses $\sigma^2_{\mathrm{eff},v}$ with $c_v$. The extension is immediate (replace $n_v^{-1}\sigma_v^2$ by $\sigma^2_{\mathrm{eff},v}$) but not written. | derivation **Verified** | Update both sentences; state the general-$c_v$ step in C.7. | fixed 2026-11-30 |
| AUD-011 | U2 | C.7 onl:252 | C P | S4 | none | "(for $\alpha$ under $G_u\equiv 1$, at $2T+1$ valuation dates; Section 2.2)": Section 2.2 no longer contains this statement, and the sign reverses only beyond $2T+1$ dates ($\bar S^{\alpha}_{v,H} = (K-1)/2$ exceeds $T$ when $K > 2T+1$). | derivation **Verified** | "once the number of valuation dates exceeds $2T+1$"; drop the section pointer or point to the two-fund paragraph. | fixed 2026-11-30 |
| AUD-012 | U3 | main Thm 2(b) (sdf_paper.tex:375), intro :153, :739; C.9 | M X | S3 | wording | The static bias bound $+2\max(0,\widehat U_0)\bar S^{\mathrm{div}}/\hat{\mathcal H}_0$ is called "conservative" in the theorem statement and intro, but C.9 derives only a first-order approximation; the plug-in $\widehat U_0(\hat\theta_0^U)\le\widehat U_0(\theta_0)$ would, if anything, understate $\bar c$. "Conservative" rests on simulation: the bound exceeds the true bias by 39.9–61.9% in all four shared-shock designs (A3 output). | derivation; `A3_direct_cv_test.csv` **Verified** | Theorem 2(b): "first-order static bias bound (conservative in simulations, Table D.2)"; add one sentence in C.9. | fixed 2026-11-30 (C.9 sentence; main Thm 2(b) and intro qualified) |
| AUD-013 | X1 | main sdf_paper.tex:658 | N | S4 | number | "exceeding true $U_{v,0}$ bias by 40% to 60%": recomputed 39.9%, 52.3%, 59.4%, 61.9% → "40% to 62%". | `A3_direct_cv_test.csv` **Verified** | Edit main text. | fixed 2026-11-30 |
| AUD-014 | X1 | main sdf_paper.tex:319 | X | S4 | ref | "positivity floor $\underline G = 0.08$ (Online Supplement Figure C.2)": Figure C.2 illustrates the large-$\alpha$ ridge that the $\alpha$ box rules out, not the floor value. | read | Move the citation after the $\alpha$ box bounds. | fixed 2026-11-30 |
| AUD-015 | U5a | C.11 onl:391 | P | S4 | none | "Notice two structural limits" is followed by First, Second and Third. | read | "three" | fixed 2026-11-30 |
| AUD-016 | U5b, U5e | Table C.3; C.11 onl:480; main Figure 1 note (sdf_paper.tex:471) and :673 | N | S3 | number | Table C.3 is computed on a coarse 21×25 deal grid (`verify_optimal_H_regimes.py`, `compute_T_eff_mechanisms`), while the caption describes continuous uniform timing. Reproduced exactly on that grid (8.09/12.87/12.65; 9.77/14.78; 9.76/14.77). On a 61×58 grid: static $T_{\mathrm{eff}}$ 8.108 (continuous closed form 8.117), $H_0^{\ast,\mathrm{stoch}}$ 12.67; i.i.d. calendar 9.70, $H_0^\ast$ 14.70; idiosyncratic 9.71, 14.71. So the calendar-shock lengthening is about 1.6 yr in $T_{\mathrm{eff}}$ and 2.0 yr in $H_0^\ast$, against the stated 1.7–1.9 and 2.1–2.4 (C.11 onl:480; Table C.3 caption; main :673). The qualitative result is unchanged. | rerun of the script's function at both grids **Verified** | Refine the grid (check convergence, AR(1) rows included), rerun the script, update Table C.3, C.11, the Table C.3 caption, the main Figure 1 note and main :673; or state the grid. | fixed 2026-11-30: `compute_T_eff_mechanisms` now uses a 90×100 midpoint grid with exact overlap and AR(1) covariance formulas (converged to 0.0004 yr). Core: static 8.12/12.91/12.68, calendar and idiosyncratic $T_{\mathrm{eff}}$ 9.65–9.80, $H_0^{\ast,\mathrm{stoch}}$ 14.63–14.82; shifts 1.5–1.7 yr ($T_{\mathrm{eff}}$) and 2.0–2.1 yr ($H_0^\ast$). Updated Table C.3, its caption, C.11, main Figure 1 note and markers (figure recompiled), main :673, Table C.4 note (`mc_paper.R`). |
| AUD-017 | U5e | Remark C.3 onl:584; Table C.1 Regime 3 row | N | S4 | none | Remark C.3: "collapses to $\partial\Theta$ in 78%–100% of draws" holds for Regime 1 only (Table C.4 Panel C: 77.6/100/100); across regimes the range is 42.0–100%. Table C.1, Regime 3 row: "42%–100% bound hits", but the Regime 3 rows give 42.0–95.0%. | Table C.4 **Consistent** | "in 78%–100% of draws under i.i.d. noise (42%–100% across regimes)"; Table C.1: "42%–95%". | fixed 2026-11-30 |
| AUD-018 | X1 | main sdf_paper.tex:673 | X | S3 | ref | "overlapping calendar shocks lengthen the optimal horizon by 2.1 to 2.4 years and leave a small positive bias (+0.024) at 12.5 years (Table C.4)": the 2.1–2.4 comes from Table C.3, and +0.024 is the feasible two-step $\breve U_{v,12.5}$ bias in the G1 calendar design (`G1_feasible_unorm.csv`, cal_R3b_BO, Utwo.H125 = 0.0242; Table D.7). Table C.4 contains neither number. | **Verified** | Cite Tables C.3 and D.7 (and revisit the 2.1–2.4 under AUD-016). | fixed 2026-11-30 (cites Tables C.3 and D.7) |
| AUD-019 | U5e | Remark C.3 onl:588 | N | S4 | none | The single-draw numbers ($(\bar g_0)^2 = +0.54$, $U_{v,0} = +784.7$, cross criterion $-34.3/-208.2/-213.5$) match the archived revision-plan record of the `optH_cross_R1_BO` draw-1 diagnostic, but no archived script regenerates them. | plan record **Consistent** | Either add a short script to the archive or label the numbers as an illustration from one stored draw. | fixed 2026-11-30: `simulation/mc_remark_c3_draw.R` reproduces all five numbers (0.5429, 784.71, −34.32, −208.18, −213.54) **Verified**; remark now names the first replication; script and output archived |
| AUD-020 | U7 | A1 onl:768 | P | S4 | none | A1 names the factor bound $\bar F$, which also denotes the ridge slope $\bar F_v$, $\bar F^\ast$ (Prop. 3) and the constant excess return (Prop. 2 proof). Add to AUD-009. | read | rename the bound (e.g. $\bar\Phi$) | fixed 2026-11-30 (bound renamed $\bar\Phi$) |
| AUD-021 | U8 | Remark D.1(c) onl:888 | C | S3 | none | "Any tests attached to the calibrated $H=12.5$~yr VC sensitivity estimates": $\breve U_{v,12.5}$ is now the headline estimator for both strategies, not a VC sensitivity. | read | "Tests on the Venture Capital headline estimates at $H = 12.5$ years, where the direct test rejects, therefore carry ..." | fixed 2026-11-30 |
| AUD-022 | U9 | Appendix B eq. (B.2) onl/sdf:59–67 | P | S3 | none | Appendix B calls the affine public kernel $m_F$, the same symbol as Proposition 3's weighted mean ridge slope $m_F$ (used throughout §3.3, §5.3 and Table F.1). | read | Rename, e.g. $m^{\mathrm{aff}}$. | fixed 2026-11-30 ($m^{\mathrm{aff}}$) |
| AUD-023 | X1 | main sdf_paper.tex:217 | X | S4 | wording | "Online Supplement Appendix B (Table B.1) proves that distinct loadings ... remain compatible with a single economy-wide public SDF": the proof is the optional-stopping argument in B.3; Table B.1 is a taxonomy. | read | "Online Supplement Appendix B.3 proves ..." | fixed 2026-11-30 |
| AUD-024 | U9 | Table B.1, row Inference | N | S4 | none | KN16's spatial GMM (Conley-type) is confirmed in the 2016 paper; for KN24 (RFS 2025) the text reports GMM standard errors for the GPME and bootstrap simulations, and no spatial HAC was found. | local PDFs, keyword search **Not tested** in full | Check KN24's inference method; adjust the cell if needed. | fixed 2026-11-30: KN24 §A (standard errors) reads GMM SEs for the expected GPME, delta method for the loadings, simulation for fund-level measures; cell rewritten accordingly |
| AUD-025 | U11 | whole supplement | C | S3 | none | The supplement is 92 pages; the revision plan's target for `jbes_supplement_blind.pdf` is at most 65. Trim candidates (no number cited individually from the text): Tables D.15–D.16 and D.18–D.22 and Figure D.1 (older Step-4 auxiliary exhibits, cited only as a range); Table C.1 (orphan); Table F.12's 15-year columns. | page count | Author decision (Phase 5 trim). | fixed 2026-11-30: author chose L + T1–T4 (§9); supplement 95 → 70 pp., cut exhibits printed in the archive's `archive_exhibits.pdf` (Tables R.1–R.14, Figures R.1–R.5) |
| AUD-026 | U14 | Appendix G onl:1150, :1180 | C | S3 | wording | "the VC sensitivity estimates at $H=12.5$~yr are 1.378/1.579 ($q^5$: 1.382/1.583)": these are raw $U_{v,12.5}$ (Table D.1), not the headline two-step $\breve U_{v,12.5}$ (1.323/1.518), which Appendix G does not recompute; the Scope paragraph does not list it among the omissions. Main §5.4's claim (Fama–French shifts at most 0.004 at inception) is **Verified** (0.003 in all four series). | read; Table D.1 | Reword to raw $U_{v,12.5}$ and add the two-step headline to the Scope list (or rerun it with Fama–French factors). | fixed 2026-11-30: `results/empirical_g1_unorm.R ff5` → `G1_empirical_unorm_ff5.csv`; two-step headline 1.246/1.350 (BO), 1.321/1.517 (VC), shifts ≤ 0.003; corrected score $p$ ($\beta=1$) 0.024/0.016/0.423/0.294; no score or Wald decision changes at $H\in\{10,12.5,15\}$; sentence added to Appendix G, Scope updated, main :779 updated; q5 output byte-identical after the change |
| AUD-027 | U15 | Tables A.1–A.2 | C | S3 | none | The Notation Guide predates Proposition 3 and the inference rule: no entries for the trade-off curve $\hat\beta(\alpha)$/$\beta^\dagger(\alpha)$, $\alpha_{\mathrm{be}}$, $\bar F_v$, $m_F$, $s_F$, CV, $\bar F^\ast$, $r_\perp$, the first-step-corrected score $c_{v,H}(\beta;\alpha)$, $D_{v,t}$, $S_{v,t}$, $\bar S^{\mathrm{comp}}$, $\bar S^{\mathrm{eff}}$, $T_{\mathrm{eff}}$, or Conditions (P) and (X). Existing entries are correct. | read | Add rows. | fixed 2026-11-30 (rows added to Tables A.1–A.2) |
| AUD-028 | X1 | Table D.5 vs main Table 1, Panel A | X | S4 | none | The same estimators and core designs appear in two Monte Carlo runs with different values: L2 vintage-portfolio bias at $H=0$ is +0.075/+0.177 in Table D.5 (Step-4 run) but +0.077/+0.198 in main Table 1 (horse-race run, 300 reps, `A1_horse_race.csv`); $U_{v,0}$ −0.007/−0.017 vs −0.003/−0.014. Differences are within Monte Carlo error but unexplained. | outputs **Verified** | One sentence in the Table D.5 note that it is a separate run (replications) from main Table 1. | fixed 2026-11-30: sentence added to the Table D.5 note in `mc_paper.R`; `table_S1_core.tex` regenerated |
| AUD-029 | U11 | Table D.4 (now D.3) note, `make_upgraded_exhibits.R` | N | S3 | none | Found while writing the D.5 bridge paragraph: the note said $\breve U_{v,15}$ "doubles median $N_{\mathrm{eff}}$, halves score kurtosis ..., lowers estimation SD, and eliminates the $H=15$ Wald over-rejection". The table shows Wald$_{\mathrm{HAC}}$ 7.3% (LN, $V=400$) and 8.0% unchanged (LightSym, $V=400$); SD equal at $V=400$; $N_{\mathrm{eff}}$ ratio 1.2 and kurtosis −18% at $V=25$. | statement | Note now says it raises median $N_{\mathrm{eff}}$, lowers median kurtosis, and lowers Wald$_{\mathrm{HAC}}$ in the LN designs, though not to 5% at $V=400$; new D.5 text gives the ranges (factor 1.8–3.0, −42% to −66% at $V\ge100$; Wald 10.7–11.5% → 6.0–7.3%), recomputed from the table. Main text :402 claims only "inflating finite-sample kurtosis" (unaffected). | fixed 2026-11-30 |
| — | U11–U15, X1–X3 | D.6, E, F, G, front, A; main text | N X C | — | — | **Verified**: Table D.7 has 12 designs (10 under (X) + 2 Design A$'$), horse race 10 designs; Table D.21 L2 bias falls with $n_v$, not $V$; Table E.1 19 scenarios, 1,000 samples each; sample arithmetic 383 + 432 = 815 of 1,033 = 495 + 538; q5 two-factor interior range [0.931, 1.099]; Design B sdlog 1.19/0.90; VC static-bound low ends 1.244 = 1.493 − 0.249 and 1.475 = 1.742 − 0.267; main :647 numbers trace to main Table 1 (A1). **Consistent** (presence check): Appendix F terminal-NAV and CV numbers (22/22), Appendix G numbers (52/53, the other verified), X1 main-text sentences (12 of 16 fully; the rest design constants, hand-written Table C.3, $r_\perp$, or main Table 2), X2 table-note numbers (397/397 present in table bodies or output CSVs). **Not tested**: imputation weights 92.8/51.5/87.3% and SD(log $S$) 1.185/0.941 (need the raw export). | | | done |
| — | U9–U10 | B, D.3–D.5 | M N | — | — | **Verified**: B.1 deal example; B.2 one-period minimizer $z=1/(1+\sigma_N^2)$, $R^\dagger$, mean error; B.3 public-kernel algebra ($\mathbb{E}[MF]=0\Rightarrow\alpha=0$; PE error $(\beta_{\mathrm{PE}}-\beta)\mathbb{E}[MF]$), optional stopping, affine kernel prices $R_f$ and $R_M$; B.4 Taylor wedge and the rolling 84-month ratios 1.020/1.065/1.187 (SD 0.062, exact ratio); Remarks D.2–D.3 logic; D.3 text numbers vs Tables D.1–D.2 (HI size 1.4–3.8%/3.4–7.0%, SE/SD 0.64–0.72, power 8.4/15.6/20.8/33.2%, Preqin $p$ values, direct-test size/power ranges); $S=7$; KV05 cubic 2.812/2.887/2.749; calendar-span critical values 2.753 (7/26) and 2.665 (7/29); Remark D.4 numbers. **Consistent**: D.5 numbers (see AUD-002). **Not tested**: Design A$'$ target shifts +0.32/+0.35. | | | done |
| — | U6–U8 | C.12, D.1, D.2 | M N | — | — | **Verified**: Prop. 3 proof Steps 1–6 as written (third-order remainder, weights, IFT slope, variance ratio, substitution to $\alpha_{\mathrm{be}}$, part (e) weights incl. bounded reweighting when $\alpha_0\neq 0$); Remark 1 Hessian term; Remark C.5 gap $(s_F^2/m_F)(\beta^\ast-1)$; main §3.3 numbers $F/G$ 0.552%/mo vs $F$ 0.793%/mo (q5, 1985–2021, $\beta = 1.15$); A3 mixing-size algebra; Lemma D.1(a) gap argument, (b) four-factor Leibniz envelope and both Hölder (2,4,4) splits; Prop. D.1 (i)–(ii) and Prop. D.2 (i)–(ii) structure (bridge limit, Bartlett identity, AR). **Consistent**: pool sizes 2→41 (BO, 2006) and 56 (VC, 2000) from the sample funnel; Table D.5 $U_{v,0}$ size 4.6%/6.4% and $H=0$ RMSE minima; fixed-$b$ critical values 2.790/2.867/2.722 (checked by `run_synthetic_verification.R`). | | | done |
| — | U5 | C.11 | M N | — | — | **Verified**: score identity (app_score_general); $\nabla\log A = \bar S^{\mathrm{comp}}$; symmetry of the pair-weighted $\Sigma$; $\nabla\sigma^2_{\mathrm{eff}} = -2\sigma^2_{\mathrm{eff}}\bar S^{\mathrm{eff}}$; $T_{\mathrm{eff}}=-2$ counterexample; constant-return reduction; discrete and continuous $\bar\tau$ monotonicity; closed form of $\bar\tau(H;r)$; $\partial_r\bar\tau = \operatorname{Var}_\pi$; $\partial_r T_{\mathrm{eff}} = -\tfrac12\operatorname{Var}_w$; bounds (a)–(c); small-$r$ expansion; lognormal $\mathbb{E}[R_sR_t]$ and FKG step; Part (ii) PSD argument, calendar identity and its 5.0/4.4 example, score decomposition and $\sum\tilde\omega = 1$, linear-score covariance, second-order bias formula, multiplicative-shock $s^{\mathrm{quad}}$, Isserlis; Part (iii) score identity, two-fund example ($s_0$, $s_{\mathrm{later}}$, Hessians 2, $V_0$, $V_{\mathrm{later}}$), MSE shift and $b_1$ correction; first-step expansion and the cross-derivative at $\theta_0$; Theorem 2(c) band identity and rank-one Hessian; $M^{\mathrm{in}}$ and $M_m$ eigenvalues (consecutive 25-year calendar); all 35 entries of Table C.2 (deterministic within ±0.005; lognormal column exact with $r_{\mathrm{arith}} = \ln 1.133$). **Consistent**: Remark C.4 with Table C.4 Panels A–B; Table C.4 Panel C shares; eq. (AR set) exists (D.3). | | | done |
| — | U1–U4 | C.1–C.10 | M | — | — | Checked and **Verified** by re-derivation: Lemma C.1 (1)–(3), Prop. 1 deal-sum identity; Thm 1(a) rescaling identity; Thm 1(b) wedge and (X) mean preservation; Thm 1(c) tilt and $h_v$ decomposition; two-fund gradient and $R^\dagger = R_0(1+\sigma_N^2/n)^{1/T}$; Thm 1(d) product rule; single-exit $\sigma_v^2(\theta)$ and its gradient; joint-tilt signs; Thm 2(a) pair identity, two-fund cancellation, $\pm 1$ counterexample, sign-aligned bound; Thm 2(b) $A^2(\mu^2+c)$, gradient, direct-test validity, static-shock bias formula; Remark C.1 target; Lemma C.2 limits and growth exponents; Lemma C.3; Lemma C.4 factorization, monotonicity, pole, $5/12$ example; eq. (Path-IV proxy) sign from the deal-level derivative. **Consistent**: Table F.12 cross term positive in all four series (32.9, 29.9, 99.0, 181.6); DLP12 p. 522 states the small-sample underestimation of $\beta$. | | | done |

---

## 7. Main-paper changes triggered by the audit

| From | Main-text location | Change | Status |
| :--- | :--- | :--- | :--- |
| AUD-012 | sdf_paper.tex:153 (intro), :375 (Thm 2(b)) | "conservative" bias bound qualified as conservative in simulations (Table D.2) | done 2026-11-30 |
| AUD-013 | :658 | 40%–60% → 40%–62% | done 2026-11-30 |
| AUD-014 | :319 | Figure C.2 citation moved to the $\alpha$ box | done 2026-11-30 |
| AUD-018 | :673 | cites Tables C.3 and D.7 instead of C.4 | done 2026-11-30 |
| AUD-023 | :217 | Appendix B proves; Table B.1 contrasts | done 2026-11-30 |
| AUD-004 | :608 | break-even score set: Corollary 1 covers it at the truth; elsewhere validity rests on simulation (Remark D.1, Table D.12) | done 2026-11-30 |
| AUD-016 | Figure 1 note :471 and Panel B markers; :673 | 12.65 → 12.68; 14.78–15.02 → 14.63–14.82; 2.1–2.4 → 2.0–2.1 years | done 2026-11-30 |
| AUD-026 | :779 | Fama–French robustness clause now covers the two-step headline $\breve U_{v,12.5}$ (shift ≤ 0.004 overall) and states that no test decision changes | done 2026-11-30 |

---

## 8. Session log

| Date | Work | Commit |
| :--- | :--- | :--- |
| 2026-11-30 | Phase 0: inventory, cross-reference map, sweeps, numeric-claim counts, scan tool, this tracker. Seeded AUD-001 to AUD-007. | — |
| 2026-11-30 | Full pass over U1–U15 and X1–X3 (all passes). Findings AUD-008 to AUD-028. Applied 37 unambiguous fixes (supplement, Appendix B, main text); both documents compile with no errors, overfull boxes, or undefined references (main 42 pp., supplement 94 pp.). Open: AUD-003, -016, -019, -024, -025, -026 (rerun), -028; AUD-006 restructuring optional. | ff492a4 |
| 2026-11-30 | AUD-016 fixed (converged Table C.3 durations and roots; main Figure 1 updated). Archive rebuilt (3 files refreshed; leak scan clean). | ff492a4 |
| 2026-11-30 | Open points: AUD-028 (Table D.5 note), AUD-024 (KN24 cell), AUD-019 (script reproduces Remark C.3 draw), AUD-003 (calendar vs index for the two-step headline), AUD-026 (Fama–French two-step headline). Main 42 pp., supplement 95 pp.; clean compile; blind PDFs and archive rebuilt (leak scan clean). Remaining: AUD-025 (trim, author decision); AUD-006 optional. | uncommitted |
| 2026-11-30 | AUD-025 trim applied (L + T1–T4): body single-spaced, 19 exhibits (14 tables, 5 figures) and the D.5 text moved to `tex/archive_exhibits.tex` → `jbes_replication/archive_exhibits.pdf` (cited via xr prefix `R-`), D.5 replaced by a short kurtosis subsection, citing sentences and 6 exhibit notes (5 generators) repointed, bibliography spacing 2pt. AUD-029 fixed. Main 42 pp., supplement 70 pp., archive exhibits 18 pp.; 0 undefined refs, 0 overfull; scan: no undefined refs; blind PDFs and archive rebuilt, leak scans clean. Generator outputs carry "(uncommitted changes)" stamps until committed and restamped. | — |
| 2026-11-30 | Supplement split (author request): core Online Supplement (A notation, B functional form = former B.4, C proofs, D asymptotics/inference/Monte Carlo evidence, E data construction + 4 horizon exhibits) and Supplementary Results `tex/sdf_paper_supplementary_results.tex` (S.1 deflator vs public SDF = former B.1–B.3, S.2 large-$V$ diagnosis, S.3 auxiliary Monte Carlo, S.4 DLP12 = former E, S.5 calendar vs index lag = former Remark D.4, S.6 empirical robustness = former F robustness + archive empirical exhibits, S.7 Fama–French = former G with its own exhibits). `archive_exhibits.pdf` retired (merged into S). Criterion: the core holds every proof and the evidence behind every number the main text uses; S holds what is cited without a proof or headline number resting on it. Core → S references: 8, all pointers or empirical asides (checked). xr without prefix; build order core → S → core → main → S. Main 42 pp., core 50 pp., S 39 pp.; 0 undefined refs, 0 overfull; 6 exhibit notes repointed (4 generators); blind PDFs (3) and archive rebuilt, leak scans clean. | — |
| 2026-11-30 | Former core Appendix B (functional-form derivation) moved to Supplementary Results S.1.4 (author request); the log-linear deflator definition stays in the core as eq. (A.1) in Appendix A, which the main text cites four times. `sdf_paper_appendix_sdf.tex` removed. Core letters shift (old C/D/E → B/C/D; numbers within each appendix unchanged, 26 labels verified); main Supplementary Materials paragraph, S intro and README relettered. Main 42 pp., core 50 pp. (freed space absorbed by float placement in Appendix C), S 40 pp.; 0 undefined refs, 0 overfull; blind PDFs and archive rebuilt, leak scans clean. | — |

---

## 9. AUD-025 trim proposal (measured 2026-11-30; L + T1–T4 applied 2026-11-30, result 70 pp.)

Page counts come from scratch builds of the supplement with the listed floats or text removed; the source files are untouched. Current: **95 pp.** Target in the revision plan: **≤ 65**.

| Step | What | Main-text citations | Measured pages |
| :--- | :--- | :--- | :--- |
| L | Body text single-spaced instead of 1.5 (tables and figures already single) | — | 95 → 87 alone |
| T1 | Older Step-4 auxiliary Monte Carlo exhibits → replication archive: Tables D.13, D.15–D.16 (one file), D.18–D.22, Figure D.1. One sentence in D.5 pointing to the archive. | none (cited in the supplement only, mostly as a range) | −8 |
| T2 | Appendix G down to its text and Table G.2: drop Table G.1 (factor correlations → one sentence), Figure G.1, Table G.3, Figures G.2–G.3, Table G.4 (two-factor results, already summarized in the text). | main cites Appendix G only as a whole | −4 |
| T3 | Appendix F: drop Figure F.3 (duplicates Table F.14), Table F.6 (IV comparison), Table F.11 (Jacobian). | none | −2 |
| T4 | D.5 text and Table D.3 (large-$V$ studentization; partly predates the inference rule, AUD-002); keep Table D.4, which the main text cites, and move it to D.4. | none | −2 |
| F | 11 pt instead of 12 pt | — | about −6; 8 text lines then overflow and need small rewording |

Combined: L + T1–T3 = 72; L + T1–T4 = 70; L + T1–T4 + F = **64**. Without F, reaching 65 needs about 5 more pages from the text: shortening C.11 (10 pp.; Remarks C.2–C.4 and the regime discussion), C.12 (6 pp.), or Appendix B (8 pp.).
Figures F.4–F.5 save no page (they share pages with tables). Every main-text citation of the dropped exhibits was checked: none of T1–T4 is cited by the main text.

**Applied (2026-11-30): L + T1–T4.** The first build gave 71 pp. (the last page held one reference); `\bibsep` 2pt gave 70. The new D.5 ("Compounding kurtosis and scale normalization") keeps Table D.3 (former D.4) with a bridge paragraph; the former D.5 text is Section R.1 of `archive_exhibits.pdf`. Old → new numbers: D.4–D.12 → D.3–D.11, D.14 → D.12, D.17 → D.13; F.4–F.5 (figures) → F.3–F.4; F.7–F.10 → F.6–F.9; F.12–F.16 → F.10–F.14; G.2 → G.1. Archive: D.3 → R.1, D.13 → R.2, D.15–D.16 → R.3–R.4, D.18–D.22 → R.5–R.9, F.6 → R.10, F.11 → R.11, G.1 → R.12, G.3 → R.13, G.4 → R.14; Figures D.1 → R.1, F.3 → R.2, G.1–G.3 → R.3–R.5. Not done: 11 pt (F); reaching 65 pp. would need F or about 5 pp. of text cuts.

**Superseded by the split (2026-11-30):** the auxiliary exhibits (R.x) now live in the Supplementary Results (S.x) together with former B.1–B.3, E, Remark D.4, the F robustness material and G; the core Online Supplement is 50 pp. (A–E). Exhibit numbers in this tracker before this point refer to the pre-split supplement.
