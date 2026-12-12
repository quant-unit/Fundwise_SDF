# Public venture cash-flow pilot

2026-12-07 · `revision-2026`

Gate 1 passed with 8 of 9 vintages at five or more usable venture funds. Gate 2 failed because the main normalized U beta moved from -0.41 to 0.48 between Zero and High, a 0.89-point gap against the 0.20 limit. SERS can support the paper, and the pilot leaves Preqin as the venture benchmark.

> **Repeated on 2026-12-12 with WSIB's reports of 1995–2002:** [wsib_venture_test.md](wsib_venture_test.md). Samples A and C still depend on final values. A longer sample, 1985–2005, does not and agrees with Preqin, but is imprecise.
>
> **Sample D below is superseded.** Two Minnesota rows of 1991 and 1992 were misread (First Century III paid in $59.0m instead of $9.0m; a Matrix III row filed under Matrix II). Samples A to C do not use them.

## Review, 2026-12-07 (second AI)

**The verdict stands: keep Preqin for venture.** The errors below are corrected in `prep_vc_public.R`, and every figure in this file comes from the corrected run. The first run gave -0.55 (Zero) and 0.40 (High) with 78 funds.

**Corrections**
- **SERS amounts printed in the wrong rows.** The 2002 report swaps NEA VII and NEA X. The 2011 report swaps Austin VIII and IX, swaps InterWest VIII and IX, and rotates Morgenthaler VII, VIII and IX. The first run booked these as real flows, with false payouts and refunds above $80m for each of the two NEA funds. After moving the amounts back, the histories fit the neighbouring years.
- **Wrong row in 2008.** An unfunded $20m row labelled Morgenthaler VIII (it fits Morgenthaler IX) is dropped.
- **Renamed SERS funds.** Ignition II and III continue as IP II and III, and PA Early Stage III continues as Novitas III: start dates and commitments match, apart from a few restatements, and the amounts run on. The first run counted Ignition II / IP II and PA Early Stage III / Novitas III twice. Summit Partners Venture Capital Fund II was split over two names and cut off in 2011. It runs to 2017, with $28.1m distributed.
- **Renamed Minnesota funds.** Piper Jaffray Healthcare II, III and IV continue as Sightline Healthcare II, III and IV. The first run cut off II and III early and missed IV.
- **Last Minnesota NAV.** Funds that leave the Minnesota schedules now end with their last reported NAV on that report's date, not with zero.

**Normalized U beta (SE), equal weights, alpha = 0, H = 12.5**

| Final values | Public, 1997–2005 | Public, 1997–2008 | Preqin, 1997–2005 | Preqin, 1997–2008 |
|---|---:|---:|---:|---:|
| Zero | -0.41 (0.18) | -0.17 (0.25) | 0.47 (0.68) | 0.21 (0.22) |
| Plausible | 0.12 (0.27) | 0.64 (0.36) | 0.80 (0.58) | 0.81 (0.14) |
| High | 0.48 (0.15) | 0.71 (0.24) | 1.09 (0.58) | 1.26 (0.13) |

"Plausible" is the reported NAV for Preqin, and for SERS the average Preqin NAV / paid-in ratio of active funds of the same vintage, so the public row is not independent of Preqin. "High" is twice the reported NAV for Preqin and twice pro rata for SERS. `run_vc_public.R` computes the Preqin and plausible figures where the licensed file is present and keeps them in the git-ignored data folder.

**Reading**
- **Gate 2 was too strict for this sample.** Preqin fails it too: 0.61 for 1997–2005 and 1.04 for 1997–2008. Final values matter a lot for the venture beta of these vintages in both datasets.
- **Nine vintages are too few.** Dropping 1997 alone (sample B) moves the Preqin estimate from 0.80 to 0.45.
- A low or negative beta here is not evidence of low risk. Alpha is fixed at zero, so weak payouts can show up as a low beta. SERS funds started in 1999 and 2000 paid back 0.57 and 0.55 of paid-in capital on average by September 2017.
- **SERS fund values are withheld.** Its [June 2018 board report](https://sers.pa.gov/pdf/Investments/2018-06-30-Private-Equity-Semi-Annual-Board.pdf) blacks out market value, IRR and multiple per fund (PDF pp. 43–47). The table does show lifetime contributions and distributions, finished funds included. It may help to close the 8 open exits (not done).

## Coverage

Counts are **usable / found** among linked records with an assigned start year. “Found” includes other strategies on the schedules. “Usable” requires two dated paid-in and distribution observations and a funded start. Minnesota takes precedence for matched funds, and unresolved years are in the exclusions file. Size is the first reported positive commitment. Minnesota inception or the report’s measurement period dates the first payment when a daily start is unavailable. Whole vintages enter each sample. Fund classification uses names and stated mandates, including the pension plans’ published strategy descriptions. [SERS portfolio classifications](https://sers.pa.gov/pdf/Investments/2018-06-30-Private-Equity-Semi-Annual-Board.pdf) · [Minnesota manager descriptions](https://www.lrl.mn.gov/docs/2003/mandated/030072.pdf#page=73) · [Coral mandate](https://www.rio.nd.gov/sites/www/files/documents/PDFs/SIB/Board/Materials/sibmat20210723.pdf#page=81)

| Vintage | SERS | Minnesota | Combined usable |
|---:|---:|---:|---:|
| 1997 | 4/8 | 2/6 | 6 |
| 1998 | 2/6 | 2/18 | 4 |
| 1999 | 9/13 | 1/10 | 10 |
| 2000 | 16/27 | 1/9 | 17 |
| 2001 | 11/13 | 0/12 | 11 |
| 2002 | 5/5 | 1/8 | 6 |
| 2003 | 6/7 | 1/3 | 7 |
| 2004 | 7/11 | 1/6 | 8 |
| 2005 | 7/11 | 1/25 | 8 |
| 2006 | 5/12 | 3/9 | 8 |
| 2007 | 7/12 | 0/14 | 7 |
| 2008 | 5/7 | 2/16 | 7 |

Sample D adds Minnesota vintages 1984 (2), 1985 (2), 1990 (3). Sample A exclusions by reason are account 1, buyout 10, debt 7, fewer than two complete reports 4, fund of funds 10, growth/later 15, other / unclassified 71, secondaries 3. [All vintages and source counts](../../../results/figures_public_vc/fund_counts.csv) · [Exclusions by source and vintage](../../../results/figures_public_vc/exclusions.csv)

## Extraction and timing

- **Sources.** The 51 PDFs total 718.8 MB. Including discarded attempts, the conservative tally was 953.8 MB against the 1.5 GB cap. The first portfolio distributions column verified is in the June 1990 packet. December 1988 manager reviews show individual distributions, while the 1988 and 1989 portfolio schedules supply commitments and funding. The December 1990 table mixes annual review dates. The first common-date schedule extracted is September 1991. Years without extracted Minnesota flows are 1986, 1987, 1988, 1989, 1990. [June 1990 table](https://www.msbi.us/sites/default/files/2022-06/sbi_board_iac_meeting_materials_june_1990.pdf#page=199) · [Minnesota archive](https://www.msbi.us/historical%20board%20meeting%20materials)
- **Checks.** SERS active schedules reconcile except the malformed source cell in 2003, the $2 distribution differences in 2002 and 2012, and the $2 paid-in and $4 distribution differences in 2013. The 2003 paid-in cell is unresolved and the $8,115,000 subtotal shortfall does not identify a safe correction. Its fund history bridges that snapshot. Minnesota has 499 incomplete OCR rows, 246 failed funded-plus-unfunded checks and 25 failed multiple checks. The report-level audit lists every check and the ignored source audits preserve page, row and discrepancy. Signed changes preserve the 65 decreases in paid-in and 39 decreases in distributions that remain across the linked schedules. Their cause remains unverified except where the printed source clarifies it. [All report checks](../../../results/figures_public_vc/report_checks.csv) · [Decreases by report](../../../results/figures_public_vc/flow_decreases.csv) · [Malformed SERS cell](https://sers.pa.gov/pdf/ACFR/2003_SERS_ACFR.pdf#page=64)
- **Timing.** Differences across as-of dates are evenly divided across eligible quarter-ends, or booked at the report end in the late case. The opening stock is spread from the first payment for the main rule. First observations several years after inception widen uncertainty. Minnesota rebuilt-minus-printed IRR absolute gaps are 1.07 pp median and 74.02 pp maximum for 23 even-rule funds, and 1.80 pp and 62.79 pp for 23 late-rule funds. The largest even-rule gap is Matrix II (1985), which enters sample D only. WSIB’s quarterly comparison was 0.14 and 1.55 pp. [WSIB comparison](../wsib/README.md)
- **SERS exits.** The printed inactive pool identifies the Point Ventures II exit in the named schedules. In Sample A, 0 exit tails are recovered and 8 remain unresolved, with $203.5m last paid in. By vintage (funds, last paid-in) they are 1997 (1, $15.1m), 1998 (1, $25.0m), 1999 (3, $79.6m), 2000 (3, $83.8m). Of these, 6 with $176.8m left after the last published 2013 inactive total. Earlier changes in inactive totals did not reconcile to the departing balances in Sample A. Those balances remain unresolved. [Exit audit by vintage](../../../results/figures_public_vc/sers_exits.csv) · [Inactive pool checks](../../../results/figures_public_vc/sers_exit_interval_checks.csv)

## Estimates

Equal fund weights, alpha zero, 12.5-year horizon, at least two funds per vintage, cutoff 2017-09-30. Each case shows **L2 / U at H=0 / normalized U (SE) / score p at beta 0 / score p at beta 1**. The cohort counts are small and the score tests have limited power.

| Sample, timing | V / funds | Zero | Pro rata | Borrowed | High |
|---|---:|---|---|---|---|
| A, even | 9/77 | -0.23 / -0.42 / -0.41 (0.18) / 0.25 / 0.21 | 0.22 / 0.12 / 0.13 (0.15) / 0.54 / 0.10 | 0.49 / 0.43 / 0.48 (0.28) / 0.35 / 0.26 | 0.55 / 0.47 / 0.48 (0.15) / 0.12 / 0.07 |
| B, even | 8/71 | -0.40 / -0.49 / -0.48 (0.19) / 0.09 / 0.13 | 0.11 / 0.06 / 0.07 (0.17) / 0.78 / 0.03 | 0.43 / 0.40 / 0.44 (0.30) / 0.42 / 0.20 | 0.46 / 0.42 / 0.43 (0.17) / 0.18 / 0.02 |
| C, even | 12/99 | -0.02 / -0.20 / -0.17 (0.25) / 0.62 / 0.07 | 0.41 / 0.32 / 0.35 (0.23) / 0.29 / 0.06 | 0.83 / 0.78 / 0.91 (0.32) / 0.20 / 0.83 | 0.74 / 0.67 / 0.71 (0.24) / 0.05 / 0.31 |
| D, even | 12/84 | 1.48 / 1.32 / -0.28 (0.26) / 0.41 / 0.20 | 1.46 / 1.28 / 0.02 (0.23) / 0.94 / 0.06 | 1.47 / 1.30 / 0.33 (0.33) / 0.56 / 0.15 | 1.47 / 1.29 / 0.35 (0.20) / 0.28 / 0.04 |
| A, late | 9/77 | -0.33 / -0.45 / -0.46 (0.21) / 0.18 / 0.12 | 0.20 / 0.13 / 0.13 (0.17) / 0.61 / 0.04 | 0.51 / 0.46 / 0.50 (0.32) / 0.38 / 0.18 | 0.55 / 0.49 / 0.50 (0.18) / 0.11 / 0.05 |

SERS pro rata uses the $967.3m reported year-end venture NAV over $2,562.6m paid in across the entire active venture schedule, including funds of funds, and overallocates NAV to older funds. High doubles that allocation. Borrowed uses the closest same-fund ratio first, then the median among matched funds within three vintage years, with the full matched median for empty age groups. Matches and fallbacks in the estimated venture vintages are age-matched median 61, WSIB 7, UC 8. Minnesota uses the last reported NAV on its own date. In the main sample 6 funds end before September 2017, with $3.6m of NAV in total. The unresolved SERS tails keep the estimates provisional. [2017 SERS report](https://sers.pa.gov/pdf/ACFR/2017_SERS_ACFR.pdf) · [All estimates](../../../results/figures_public_vc/beta_estimates.csv) · [Minnesota terminal coverage](../../../results/figures_public_vc/mn_terminal_coverage.csv)

The local licensed Preqin comparison uses the same vintage sets, exact cutoff NAV for active records, and original flows for already finished records. One D vintage has fewer than two eligible Preqin funds. Normalized U is A 0.80 (SE 0.58, V=9, n=253), B 0.45 (SE 0.22, V=8, n=240), C 0.81 (SE 0.14, V=12, n=364), D 0.73 (SE 0.30, V=11, n=264). Shared holdings limit the independence of that comparison.

**Next step.** None recommended for venture: SERS withholds fund values, and 9 to 12 vintages would be too few even with them.
