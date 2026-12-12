# Washington State Investment Board (WSIB)

Private equity funds of one public pension investor. Used in Section S.9 of the additional results.

Source: quarterly PDF reports of the Washington State Investment Board, from its website and the Internet Archive (85 of the 95 quarter-ends from 2002-12 to 2026-06), and 25 older reports (1995-12 to 2002-06) received by records request on 2026-12-11 and read by `fund_library/adapters/wsib_early.py`. Cash flows are changes in cumulative paid-in and distributed capital. `parse_wsib.py` checks every report against its printed totals (two misprinted totals remain: 2005-06 and 2007-09). `prep_wsib.R` checks the rebuilt flows against the printed fund IRRs (288 funds of vintages 1995–2021: median gap 0.11 percentage points; three funds with IRRs above 45% miss by 4 to 8 points, all others by at most 1.55). Liquidated funds stay in the reports, so there is no survivorship within the portfolio. U.S. buyout uses WSIB's "International" label until 2010 and manager names afterwards.

| Step | Script | Writes |
|---|---|---|
| 1 | `fetch_wsib.py` | Report PDFs and `sources.csv` |
| 2 | `parse_wsib.py` | `wsib_snapshots.csv` (one row per fund and quarter), `wsib_links.csv`, `wsib_reconciliation.csv` |
| – | `python3 -m fund_library all` (repo root) | Reports 1995-12 to 2002-06; run it after step 2, because it uses the fund keys of `wsib_snapshots.csv` |
| 3 | `prep_wsib.R` | Dated cash flows in `prepared/` |
| 4 | `match_wsib_preqin.R` | Link to the same funds in Preqin (licensed) |
| 5 | `run_wsib_benchmark.R` | Tables and CSVs in `results/figures_public_wsib/` |

Steps 1 to 4 write to the git-ignored folder `empirical/data_in/public_datasets/wsib_pe/`.

**Open:** a follow-up for dated flows and reports before December 1995 was sent on 2026-12-12 (see [`../sources/README.md`](../sources/README.md), section 4).

## Results (2026-12-12)

Normalized U beta (SE) for buyout, equal weights, alpha = 0, H = 12.5 years:

| Vintages | Funds | Beta | p for beta = 0 | p for beta = 1 |
|---|---:|---:|---:|---:|
| **1995–2015 (baseline)** | 145 | 1.22 (0.30) | 0.002 | 0.51 |
| 2003–2015 (baseline until 2026-12-12) | 92 | 0.94 (0.12) | 0.001 | 0.72 |
| 1995–2002 | 53 | 1.91 (0.43) | 0.22 | 0.39 |
| 1995–2015 without 2001 | 143 | 1.04 (0.16) | | |

- **The longer sample is less precise, because the periods differ.** At beta one the average fund of 1995–2002 has discounted net
  cash flows of 49% of its commitment, the average fund of 2003–2015 of 2%. With alpha fixed at zero this shows up as a higher beta.
- **Vintage 2001 matters most.** It has two funds (First Reserve IX and Apax Europe V), both far better than the market. One vintage left out at a
  time gives 1.04 to 1.30 (`wsib_leave_one_out.csv`; added after the first estimates, to explain the larger standard error).
- **Preqin agrees.** Same vintages and data end: 1.28 (WSIB) and 1.21 (Preqin); same 129 funds: 1.26 and 1.17.
- The cash flows of vintages from 2003 on did not change with the extension.

## Extension to vintages 1995–2002 (rules fixed on 2026-12-12, before any estimate)

- **Data:** reports December 1995 to June 2002 from the fund library, then the reports used so far. September 2002 is left out (another
  valuation basis), June 1996 and September 2000 were destroyed; flows of these gaps are spread evenly, as for the other gaps.
- **Baseline:** vintages 1995–2015. 1995 is the first year whose funds are seen from their first calls. All other choices stay:
  filters by name and by the strategy of the latest report, commitment of the first report with paid-in capital, two funds per vintage,
  alpha = 0, H = 12.5 years, data to June 2026, Preqin comparison to December 2021.
- **Added rules:** GTCR VII and VII-A are one fund (the reports of 2006–2010 print them together). The Pathway and Invesco accounts hold many funds and are left out.
- **Robustness rows:** final NAV at 50% and at zero, gaps booked late, vintages 1995–2010 and 1995–2019, the old sample 2003–2015 and
  the new vintages 1995–2002 alone, horizon 8 years, q5 market factor to 2024, U.S. managers only.
- All results are reported, whether or not they agree with the old sample.
