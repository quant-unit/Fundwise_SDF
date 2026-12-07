# Washington State Investment Board (WSIB)

Private equity funds of one public pension investor. Used in Section S.9 of the additional results.

Source: quarterly PDF reports of the Washington State Investment Board, from its website and the Internet Archive (85 of the 95 quarter-ends from 2002-12 to 2026-06). Cash flows are changes in cumulative paid-in and distributed capital. `parse_wsib.py` checks every report against its printed totals (two misprinted totals remain: 2005-06 and 2007-09). `prep_wsib.R` checks the rebuilt flows against the printed fund IRRs (203 funds: median gap 0.14 percentage points, largest 1.55). Liquidated funds stay in the reports, so there is no survivorship within the portfolio. U.S. buyout uses WSIB's "International" label until 2010 and manager names afterwards.

| Step | Script | Writes |
|---|---|---|
| 1 | `fetch_wsib.py` | Report PDFs and `sources.csv` |
| 2 | `parse_wsib.py` | `wsib_snapshots.csv` (one row per fund and quarter), `wsib_links.csv`, `wsib_reconciliation.csv` |
| 3 | `prep_wsib.R` | Dated cash flows in `prepared/` |
| 4 | `match_wsib_preqin.R` | Link to the same funds in Preqin (licensed) |
| 5 | `run_wsib_benchmark.R` | Tables and CSVs in `results/figures_public_wsib/` |

Steps 1 to 4 write to the git-ignored folder `empirical/data_in/public_datasets/wsib_pe/`.

**Open:** a public-records request for the fund cash flows before 2003 was sent on 2026-12-07
(see [`../sources/README.md`](../sources/README.md), section 4). Save the answer in `wsib_pe/records_request/`.
