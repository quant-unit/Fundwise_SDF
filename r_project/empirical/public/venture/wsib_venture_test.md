# Venture test repeated with WSIB 1995–2002, 2026-12-12

> **Corrected on 2026-12-12 (same day).** New Enterprise Associates 10 changed its name in the December 2010 report. The first version
> took the renamed stake for a second one and left it out, which ended the fund in September 2010 with its NAV as the last payment.
> Corrected in `wsib/parse_wsib.py`. Betas of samples A, C, L and E move by at most 0.02 and the verdict is the same. WSIB alone changes: its
> estimate no longer jumps to a beta near 4 (first version: 3.98 with doubled values).

## Result

**Public data still do not replace Preqin for venture, but they now support it.** Over vintages 1985–2005 the public beta is
1.41 (standard error 0.72, 121 funds) and hardly depends on final values any more. Preqin gives 1.52 (0.56). Three limits remain:

- The short sample 1997–2005 fails the final-value gate as before: the beta moves from -0.25 to 0.54.
- The long estimate is imprecise. On the 17 vintages both sources cover it is 1.77 with a standard error of 1.23, and the
  criterion is nearly flat between betas of 1 and 2.5. Leaving out one vintage moves the estimate between 1.05 and 1.85.
- Before 1997 each vintage has only two to four funds, 25 in total, 14 of them from WSIB alone.

**Recommendation:** keep Preqin as the venture benchmark. The public sample can serve as a check that needs no licensed data.

| Gate | Outcome |
|---|---|
| 1. Five or more funds in 7 of 9 vintages 1997–2005 | **Passed**, 9 of 9 (6 to 20 funds) |
| 2. Beta moves by at most 0.20 between Zero and High | **Failed** for A (0.78) and C (0.72). **Passed** for the long samples L (0.12) and E (0.09), and for WSIB alone (less than 0.01) |
| 3. Beta moves by at most 0.20 between the timing rules | No effect in A and C. **Failed** for L (0.38) and E (0.64); WSIB alone moves by 0.22 |
| Public beta within the 5–95% range of random Preqin samples | **Yes** for A (8th percentile), C (10th) and L (84th) |

**Normalized U beta (SE), equal weights, alpha = 0, H = 12.5**

| Sample | Vintages | Funds | Zero | Reference | High | All zero | All double |
|---|---:|---:|---:|---:|---:|---:|---:|
| A, 1997–2005 | 9 | 96 | -0.25 (0.24) | 0.19 (0.27) | 0.54 (0.19) | -0.36 (0.24) | 0.56 (0.30) |
| C, 1997–2008 | 12 | 120 | 0.02 (0.28) | 0.54 (0.29) | 0.73 (0.22) | -0.24 (0.25) | 1.04 (0.30) |
| L, 1985–2005 | 19 | 121 | 1.42 (0.74) | 1.41 (0.72) | 1.30 (0.70) | 1.43 (0.74) | 1.41 (0.67) |
| E, 1981–2005 | 23 | 135 | 1.16 (0.79) | 1.16 (0.75) | 1.07 (0.64) | 1.18 (0.79) | 1.18 (0.68) |
| W, WSIB alone 1981–2001 | 14 | 47 | | 0.35 (0.30) | | 0.37 (0.34) | 0.37 (0.26) |

W has only known final values, so "as reported" stands under Reference. Vintages with one fund are left out.

**Against Preqin on the vintages both sources cover** (two or more funds in each; September 2017, values as reported)

| Sample | Vintages | Source | Funds | L2 | U at H = 0 | Normalized U |
|---|---:|---|---:|---:|---:|---:|
| A | 9 | Public | 96 | 0.41 | 0.34 | 0.19 (0.27) |
| | | Preqin | 253 | 1.12 | 0.93 | 0.80 (0.58) |
| C | 12 | Public | 120 | 0.62 | 0.56 | 0.54 (0.29) |
| | | Preqin | 364 | 0.95 | 0.87 | 0.81 (0.14) |
| L | 17 | Public | 117 | 1.67 | 1.44 | 1.77 (1.23) |
| | | Preqin | 300 | 2.13 | 1.61 | 1.52 (0.56) |

400 random Preqin samples with the public number of funds per vintage (Preqin has fewer funds than the public sample only in 1987):

| Sample | Estimator | Public | Preqin draws, 5% to 95% | Share of draws below public |
|---|---|---:|---:|---:|
| A | Normalized U | 0.19 | 0.14 to 3.84 | 8% |
| C | Normalized U | 0.54 | 0.48 to 1.22 | 10% |
| L | Normalized U | 1.77 | 0.95 to 1.98 | 84% |
| A | L2 | 0.41 | 0.51 to 1.63 | 3% |
| C | L2 | 0.62 | 0.69 to 1.36 | 2% |
| L | L2 | 1.67 | 1.52 to 2.71 | 10% |

## Reading

- **More old vintages solve the final-value problem, more funds do not.** Nineteen more funds in 1997–2005 leave the gap at
  0.78 (pilot 0.89). Adding 25 finished funds of 1985–1996 cuts it to 0.12. Preqin shows the same: no effect of doubling or
  dropping final values in L, a gap of 0.61 in A.
- **The public funds of 1997–2008 did worse than Preqin's.** Their betas lie in the lower tail of the random Preqin samples,
  for L2 below the 5th percentile. Most are SERS funds. With alpha fixed at zero, weak payouts show up as a low beta.
- **Neither zero nor one is rejected clearly in L.** For a beta of zero p is 0.08 with Reference values, 0.16 with Zero and 0.01
  with High; for one it is 0.6 to 0.7. Preqin gives 0.08 for zero and 0.44 for one.
- **The pilot's High case was far too high for old funds.** It assumed a final value of 76% of paid-in capital for every fund.
  Public reports for autumn 2017 show 3% to 12% on average for vintages 1997–2001, 16% for 2002 and 34% to 45% for 2003–2005
  (few stakes, 1 to 9 per vintage, averaged over neighbouring vintages). This does not rescue sample A, because the young vintages still matter.
- **WSIB alone is too small.** Its estimate moves between 0.09 and 1.02 with the choice of funds (robustness table).
- Agreement with Preqin is not independent evidence: some funds are in both, and how many cannot be told from the licensed
  file, which has no names.

## Data checks

**Rebuilt against printed IRRs (WSIB, percentage points).** These show whether the spreading of early flows is right.

| Funds | At | Funds compared | "irr" rule: median, largest gap | Even spreading: median, largest gap |
|---|---|---:|---:|---:|
| First seen more than a year after the start | Dec 1995 | 23 | 0.00, 0.23 (matched by construction) | 6.64, 27.7 (5 without a solution) |
| | Dec 2002 | 25 | 0.05, 1.07 | 3.58, 83.9 (4 without) |
| | Sept 2017 | 25 | 0.02, 0.83 | 3.65, 83.9 (4 without) |
| Seen from within a year | Sept 2017 | 34 | 0.06, 8.02 | the same |

The largest gap of a fund seen early is Menlo Ventures VII (143.6% rebuilt, 135.6% printed), where a few weeks matter.

- **Change to the plan, made before any beta was computed:** where tilting the payouts did not reach the printed IRR, the pay-in
  period is adjusted too (19 funds). Without it six of the old WSIB stakes missed their December 1995 IRR by 3 to 6 points.
- **Added after the plan:** Gate 3 compares with even spreading, which the printed IRRs contradict. Among rules that match the
  IRR (paid in over three, five or eight years) the estimate for L stays at 1.41, E ranges from 1.04 to 1.28 and W from 0.31 to
  0.41. The eight-year rule misses the IRR of some funds.
- **June 1992 adds a date.** WSIB's annual report gives funded, distributed and market value for 19 of the old venture stakes
  used here. The amounts fit the 1995 reports: nothing falls in between.
- **The script reproduces the pilot** when it gets the pilot's funds: A -0.41 and 0.48, C -0.17 and 0.71.
- **Errors found in the pilot's Minnesota rows before 1997** (they touch only pilot sample D): First Century III was read as
  $59.0m paid in for September 1992 instead of $9.0m, which booked a false call and refund of about $50m on a $10m fund, and
  the 1991 row of Matrix III was filed under Matrix II, which moved that fund to vintage 1990. The fund library now holds both
  pages as read from the images, checked against the printed totals. Pilot samples A to C are not affected.

## Robustness (Reference values)

| Change | A | L | E | W |
|---|---:|---:|---:|---:|
| None | 0.19 (0.27) | 1.41 (0.72) | 1.16 (0.75) | 0.35 (0.30) |
| With growth and multi-stage funds | 0.18 (0.25) | 1.39 (0.72) | 1.14 (0.74) | 1.02 (0.67) |
| Without the Evergreen partnerships | | 1.46 (0.79) | 1.18 (0.81) | 0.09 (0.53) |
| WSIB data to June 2026 | 0.19 (0.26) | 1.41 (0.72) | 1.16 (0.76) | 0.34 (0.31) |
| Even spreading | no effect | 1.79 (0.77) | 1.79 (0.74) | 0.56 (0.68) |

L without one vintage: normalized U from 1.05 (without 1994) to 1.85 (without 1989), U at H = 0 from 1.28 to 1.76, L2 from
1.51 to 2.05.

## Not checked

- The calendar of payouts before June 1992 is an assumption; only totals and the IRR are known.
- SERS funds that left the active list still lack their last payments (8 in sample A, see the pilot).
- SERS funds of 1985–1989 with PSERS's final IRR are not used: their first report is 1992, and no IRR is known before 2013.

## Files

`prep_vc_wsib.R` builds the series and flows, `run_vc_wsib.R` the estimates (about 10 minutes). Public tables:
`results/figures_public_vc/wsib_test_*.csv`. Fund-level files and Preqin figures stay in the git-ignored `vc_public` folder
(`wsib_test_*.csv`).

## Plan (written before any estimate)

Same method as the pilot of 2026-12-07 (`PILOT_BRIEF.md`): equal fund weights, alpha = 0, H = 12.5 years, at least two funds
per vintage, normalized U, data end September 30, 2017.

**Funds.** Each fund counts once: WSIB first (quarterly, with values), then Minnesota, then SERS.

| Source | Funds used |
|---|---|
| WSIB | Class "VC" in the December 2002 report, and the venture funds added later up to vintage 2008. Left out: managed accounts (INVESCO, Pathway), Cornerstone IV (buyout), TA/Advent VIII, Spectrum IV, Warburg Pincus Ventures and Oak XI (growth or multi-stage, as in the pilot), second stakes and side funds |
| Pilot, vintages 1997–2008 | SERS and Minnesota funds exactly as in the pilot, without the funds WSIB holds |
| Minnesota before 1997 | The funds of pilot sample D |
| SERS 1990–1996 | Venture funds whose first report comes at most 33 months after the start (the longest delay in the pilot) |

**Flows before the first report.** More than a year: paid in over five years, payouts tilted so that the IRR at the first
report with a printed IRR is matched ("irr" rule of `sources/first_report_test.R`). Second version: evenly.

**Samples.** A = 1997–2005, C = 1997–2008 (as in the pilot), W = WSIB alone 1981–2001, L = all sources 1985–2005,
E = all sources 1981–2005. Preqin: the same vintages, same data end.

**Final values.** Known values (WSIB, Minnesota, or another investor's value of the same fund within 100 days of September 2017)
and unknown ones (the other active SERS funds).

| Case | Unknown | Known |
|---|---|---|
| Zero | 0 | as reported |
| Reference | average NAV / paid-in of all public venture stakes in the library, vintage ±1, autumn 2017 | as reported |
| High | twice SERS's pro rata value, as in the pilot | as reported |
| All zero, all double | 0, twice the reference | 0, twice |

**Gates.**
1. As in the pilot: at least 7 of the 9 vintages 1997–2005 with five or more funds.
2. As in the pilot: the beta moves by at most 0.20 between Zero and High. For W, between all zero and all double.
3. New: the beta moves by at most 0.20 between the two timing rules.

**Agreement with Preqin.** Draw Preqin venture funds at random, as many per vintage as the public sample has. The public beta
agrees if it lies between the 5th and the 95th percentile of these draws.

**Robustness.** WSIB's own label (adds Warburg Pincus Ventures, TA/Advent VIII, Spectrum IV, Oak XI), without the five
Evergreen partnerships (WSIB's own vehicles), WSIB data to June 2026, one vintage left out at a time.
