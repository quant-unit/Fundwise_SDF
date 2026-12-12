# Main paper on public data: plan

Decision (author, 2026-12-12): the main paper and the Online Supplement rest on public, non-commercial data.
The Preqin results move to the Additional Results. The Preqin files stay in the repository as they are.

Status: plan only. No text, table or simulation of the paper has been changed yet.

On hold (author, 2026-12-12): start none of the work packages until WSIB has answered the follow-up of 2026-12-12. It asks for dated cash flows, above all of funds started before October 1995. Such funds could add vintages, which would change the sample and the fund counts of the simulations.

## 1. Recommended choices

| Question | Recommendation | Why |
|---|---|---|
| Which data? | WSIB alone, buyout, vintages 1995–2015 (145 funds, 21 vintages), data to June 2026 | One investor, every fund from its first capital call, finished funds kept, quarterly, same accounting for all funds. The sample rules were fixed before estimation (`r_project/empirical/public/wsib/README.md`) |
| Combine several public investors? | Not in this paper | The number of vintages stays at 21, and vintages limit the precision. See section 2 |
| What replaces venture capital as the second sample? | All WSIB private equity funds (buyout, growth, venture): 199 funds, 21 vintages | WSIB holds too few venture funds, and the combined public venture sample is too imprecise (1.77, standard error 1.23) |
| Market factor | Fama–French market, to June 2026. q5 (to 2024) as robustness | The q5 factors end in 2024. Buyout with q5: 1.24 (0.30) |
| Weights | Equal and by WSIB's commitment | Commitment weights answer the investor's own question |
| Simulations | Same designs, with WSIB's fund counts per vintage | Otherwise the paper's simulations still rest on the Preqin sample |

The seasoning rule stays the same: the main paper uses vintages at least 11 years old at the end of the data (2010 with data to 2021, 2015 with data to 2026).

## 2. Why not combine public investors

Coverage only, no estimates were compared. Buyout funds of vintages 1995–2015 whose first report comes within one year after the start year, from the fund library on 2026-12-12:

- WSIB 152, all public investors together 195. Labels of the fund library, before the filters of `prep_wsib.R` (145 funds).
- CalPERS and Minnesota print no strategy. Roughly 300 more funds would need a label by hand, most of them CalPERS vintages 2002–2008.
- CalPERS has no reports for 2012–2015 and sold stakes in 2022 and 2024. Minnesota (as loaded so far) and SERS have one report a year.
- Thin early vintages gain little: 2001 goes from 3 to 4 funds, 1995–1997 gain none.

A combined panel is a good follow-up, not a condition for the switch.

## 3. What the results say

alpha = 0, H = 12.5 years, normalized U, equal weights / fund-size or commitment weights.

| | Preqin buyout (now in the paper) | WSIB buyout | WSIB all private equity |
|---|---|---|---|
| Funds, vintages | 383, 25 | 145, 21 | 199, 21 |
| L2 | 1.28 / 1.22 | 1.17 / 1.24 | 1.18 / 1.14 |
| U at inception | 1.15 / 1.20 | 1.16 / 1.24 | 1.14 / 1.10 |
| Normalized U (SE) | 1.25 (0.10) / 1.35 (0.14) | 1.22 (0.30) / 1.28 (0.36) | 1.09 (0.16) / 1.11 (0.17) |
| Score p, beta = 1 | .023 / .015 | .511 / .464 | .564 / .524 |
| Path-IV | 1.30 / 1.21 | 0.56 / 0.60 | 0.98 / 0.95 |
| Direct test p | .253 / .311 | .102 / .101 | .068 / .103 |
| Break-even abnormal return, % a year | 2.3 / 3.2 | 2.4 / 3.0 | 0.9 / 1.1 |
| Score set for the break-even starts at | 0.4 / 0.8 | −4.8 / −5.7 | −1.8 / −1.8 |

WSIB break-even numbers are a first run of 2026-12-12 with the existing engine (`run_cf_benchmark(do_curve = TRUE)`), not yet in a result file. The other numbers are in the result files.

**What stays:** the break-even return of buyout is two to three percent a year in both sources.

**What the paper can no longer say:**
1. "Buyout's loading exceeds one unless abnormal returns are positive." The WSIB data do not reject a loading of one, and the break-even set includes zero.
2. "The direct test rejects in venture capital." In the WSIB samples it does not reject at 5 percent (one-sided p between .07 and .10).
3. "Squared loss reports more risk than pairing." In the WSIB sample both give the same number (1.17 and 1.16), so the application no longer shows the variance trap. The simulations do.

**What the paper gains:** every number can be reproduced from public records. The replication archive can hold the data itself instead of synthetic panels.

## 4. Test simulation with WSIB's fund counts (2026-12-12)

500 draws per row, WSIB buyout counts (2 to 12 funds, 21 vintages), Fama–French market to June 2026, payoff shock as in the paper's buyout design (0.130 a month). Exploratory.

| True beta | Shared shock | L2 bias | U inception bias | Normalized U bias | Score test size (nominal 5%) | Rejects beta = 1 |
|---:|---:|---:|---:|---:|---:|---:|
| 1.00 | 0 | +0.069 | −0.009 | −0.005 | 3.2% | 3.2% |
| 1.00 | 0.153 | +0.094 | +0.027 | −0.003 | 1.8% | 1.8% |
| 1.00 | 0.306 | +0.160 | +0.102 | −0.014 | 1.4% | 1.4% |
| 1.25 | 0 | +0.058 | −0.010 | −0.005 | 3.0% | 11.2% |
| 1.50 | 0 | +0.044 | −0.010 | −0.006 | 2.8% | 12.0% |
| 1.50 | 0.153 | +0.052 | +0.008 | −0.012 | 1.2% | 16.2% |

- The main simulation results carry over: squared loss is biased, pairing removes the bias, the horizon offsets shared shocks, and the score test keeps its size.
- The corrected Wald test rejects a true null in 11 to 13 percent of draws, so the score test stays the headline test.
- Power is low: a true loading of 1.5 is told apart from one in about one draw in eight. The text must say this.
- The shock size fits WSIB without a new calibration: fund errors within a vintage have a standard deviation of 0.40 in the simulation and 0.44 in the data.

## 5. Work packages

| | Step | Files | Computing |
|---|---|---|---|
| A | WSIB versions of main Tables 2 and 3 and Figure 2, with break-even sets and published estimates | new generator next to `run_wsib_benchmark.R` | minutes |
| B | WSIB versions of the empirical exhibits in Supplement D, Panel B of the functional-form table and the horizon-invariance panels on data | `jbes_supp_exhibits.R`, `make_upgraded_exhibits.R`, `main_exhibits_u.R`, `horizon_invariance_tables.R` | minutes |
| C | Simulations: fund counts from a new public file instead of `preqin_sample_funnel_North America.csv`; buyout design, and a second design with larger and stronger shocks in place of venture capital | `config/mc_designs.yaml`, `mc_driver.R`, `mc_generate.R`, all `mc_*` runs | up to about 18 hours by the logged times: main table 3.8, the other studies about 4, the grid of all 72 designs 9.6 (fewer if designs used only in the Additional Results are left as they are) |
| D | Main text: abstract, introduction (application paragraph), Sections 3 (two Preqin sentences), 4, 5, conclusion, supplementary-material and data statements | `cash_flow_pricing_paper.tex` | – |
| E | Online Supplement: Appendix D (data construction, robustness), every simulation number in Appendix C, the Preqin remarks in Appendices B and C | `online_supplement.tex` | – |
| F | Additional Results: one section with the present Preqin application (data, Tables 2–3, Figure 2, Appendix D). S.9 keeps only the comparison of WSIB with Preqin | `additional_results.tex` | – |
| G | Cover letter, title page, replication archive with the WSIB data, revision plan | `jbes/` | – |

Order: A and C first, since every number in D and E depends on them. Then B, D, E, F, G. Each step ends with a check of every number in the text against the result files.

Rules that stay: the main text does not refer to the Additional Results; score tests carry the inference; all rules are fixed before estimation; robustness rows are reported whether or not they agree.

## 6. Points to watch

- **WSIB's answer is still open.** Dated cash flows per fund, if they arrive, would replace the quarterly differences. Steps A to C are scripts, so the numbers can be rerun; the text should be frozen only after the answer or a deadline set by the author.
- **Vintage 2001** (two funds) raises the standard error from 0.16 to 0.30. It stays in the sample; the leave-one-out row goes into the supplement.
- **Managers outside the United States** run almost two fifths of the buyout funds. The row with U.S. managers only (88 funds, 18 vintages) gives 1.14 (0.08) and stays as robustness.
- **Reports of 1995–2002 are not online.** They came by records request. The archive must include them or the parsed table, with the request number.
