# Public sources of private equity and venture capital fund cash flows

What we know about public, shareable fund-level cash flows, so that nobody searches twice.
State: 2026-12-07. **Add new findings here**, with date, URL and what you saw in the file itself.

| File | Content |
|---|---|
| `README.md` | Findings (this file) |
| [`PILOT_BRIEF.md`](PILOT_BRIEF.md) | Task: build and test a public venture capital panel from SERS and Minnesota |
| [`search_report_2026-12-07.md`](search_report_2026-12-07.md) | Full report of the second search (another AI), with page-level links and dead ends |
| [`sample_files_2026-12-07.csv`](sample_files_2026-12-07.csv) | URL, report date and table page of the sample files of that search |
| [`ocr_pdf.swift`](ocr_pdf.swift) | Text recognition for scanned PDFs (macOS, nothing to install) |

Raw samples are in `empirical/data_in/public_datasets/pe_foia_scout/` (git-ignored, on the author's machine only).

## 1. Summary

- **Buyout: solved.** Washington State (WSIB), quarterly from December 2002, vintages 2003–2015. Built and used in Section S.9; see [`PUBLIC_DATASETS_GUIDE.md`](../PUBLIC_DATASETS_GUIDE.md).
- **Venture: no single source is enough.** Pennsylvania SERS has the most funds (annual from 1999). Minnesota has the longest history (quarterly from 1984) but few venture funds.
- **A solid venture sample starts with vintage 1997**, with a thin extension back to 1984. No source found fills 1987–1996.
- **Next step:** the pilot in `PILOT_BRIEF.md`. Not started on 2026-12-07.

Venture funds by start year. Counts come from a few sample reports, not from the full archives:

| Started | Minnesota | SERS | SEC filings |
|---|---|---|---|
| 1984–1986 | 8 | – | – |
| 1987–1993 | 4 | – | 2 (ML Oklahoma 1989, Technology Funding Medical Partners I 1993), perhaps a few more |
| 1994–1996 | 1 | 8, payouts before September 1999 not dated | – |
| 1997–1999 | at least 5 | at least 21, including funds of funds | 1 (FBR 1997) |
| 2000–2002 | at least 1 | many, not counted | 1 (Excelsior III 2001) |

## 2. What makes a source usable

The method discounts every payment with the market return up to its date. Reports give running totals since a fund's start, so the difference between two reports gives the payments in between.

1. **One report cannot date anything.** UC's list of March 2003 shows Kleiner Perkins VIII (1996) with $20.0m paid in and $329.9m paid out. It does not say when.
2. **The date of the earliest report counts, not the age of the oldest fund.** The exception is a filing that states the dates itself: ML Oklahoma (1989) reports one closing and no payouts through 1993, so it is fully dated although its first electronic filing is from 1994.
3. **Never keep or drop a fund because of how much it had paid out before the first report.** That removes the early winners. Include or exclude whole vintages.
4. **Finished funds must stay traceable** until little value is left.
5. **The same fund at two investors counts once.**
6. **Overlap with Preqin is large** (91 of 92 WSIB buyout funds are in our Preqin export), so agreement with Preqin is not independent evidence.

## 3. Main sources

### Minnesota State Board of Investment: longest history
- Board packets 1984–2023, about four a year: <https://www.msbi.us/historical%20board%20meeting%20materials>. Newer ones: <https://www.msbi.us/board-meetings>. Annual reports from 1960: <https://www.msbi.us/annual-reports> (the 2000 report is a scan without text; its tables were not read).
- Three packets opened:

| Packet | Table as of | PDF page | Fund columns |
|---|---|---|---|
| [December 1985](https://www.msbi.us/sites/default/files/2022-06/sbi_board_iac_meeting_materials_december_1985.pdf) | Sept 1985 | 148 | Commitment, funded |
| [December 1995](https://www.msbi.us/sites/default/files/2022-06/sbi_board_iac_meeting_materials_december_1995.pdf) | Sept 1995 | 198, 200 | Start month, commitment, funded, market value, distributions, unfunded, IRR, years |
| [December 2009](https://www.msbi.us/sites/default/files/2022-05/3q2009_sbi_board_meeting_materials_december_14_2009.pdf) | Sept 2009 | 239–242 | As 1995 without start month, plus multiple |

- **Not checked:** when the distributions column first appears (between 1985 and 1995).
- About 13 venture funds in 1995 (own classification), at most four per start year. KKR buyout funds from 1984.
- Finished funds drop off the list, apparently only when almost nothing is left (DSV Partners IV was still listed after 24 years with $33,000).
- Traps: the 1995 packet has two tables (Basic Funds, p. 198; Post Fund, p. 200), and a fund can be in both. "Total venture capital" in 1995 includes KKR. The "T. Rowe Price" line appears to be an account that sells distributed shares, not a fund. Scans: the 1985 and 2009 packets have no text layer. Size 6–41 MB each, the whole archive roughly 3–4 GB.

### Pennsylvania SERS: most venture funds
- Annual reports 1999–2024: `https://sers.pa.gov/pdf/ACFR/{YYYY}_SERS_ACFR.pdf`. Text layer in all samples (1999, 2002, 2004, 2008, 2013, 2017).
- Per fund: first funding date, commitment, drawn, distributed. Buyout and other private equity funds are listed too (227 in 2008).
- Venture funds by first funding year in the 1999 report: 1985 5, 1987 4, 1989 2, 1990 2, 1992 2, 1993 4, 1994 4, 1995 3, 1996 1, 1997 7, 1998 6, 1999 8 (two of them funds of funds), not yet funded 2. Later reports: about 5–25 per vintage 1997–2008.
- **No NAV per fund.** Only totals, e.g. venture $691.5m at end 2002 and $967.3m at end 2017.
- **The cash-flow date is in the footnote, not in the page title.** September 30 in the 1999, 2008, 2013 and 2017 reports; December 31 in 2002 and 2004. Intervals between reports are therefore 9, 12 or 15 months.
- **Inactive funds:** named in 1999, 2002 and 2004, only a total in 2008 and 2013, no total found in 2017. The change in the total gives the lifetime drawn and distributed amounts of the funds that became inactive in between (checked 2002 to 2004: the change equals Point Ventures II).
- "T. Rowe Price Stock Distribution" is a stock liquidation account (footnote, 2013 and 2017). Exclude it. In 2008 it is part of the printed venture total. Distributions to SERS include stock, and fees can appear as negative distributions (2013 and 2017 footnotes).
- First funding dates and commitments are sometimes restated. From 2018 most old funds are merged into the "Keystone Legacy Fund".
- Before 1999: the Pennsylvania State Library catalogs SERS annual reports from 1981 and PSERS "Investment portfolio" 1990–94 on paper. Contents not checked.

### Washington State (WSIB)
- Quarterly reports from December 2002: built, see `fetch_wsib.py`, `parse_wsib.py`, `prep_wsib.R`. Very few venture funds in vintages from 2003 on.
- Older annual reports: only June 1992 shows funded and distributed amounts per fund ([PDF p. 163](https://churchofthegardens.org/pdf/archive/WSIB_1992_Report.pdf#page=163), 24 venture lines, one of them natural resources). The fund tables of 1988–1991, 1993, 1994 and 2000 show holdings and values but no payouts. **Dead end for dated flows before 2002.**

### University of California: supplement only
- Lists from [March 2003](https://regents.universityofcalifornia.edu/regmeet/nov03/603spreadsheetnov.pdf), [December 2010](https://www.ucop.edu/investment-office/_files/invinfo/ICC_12-31-10%20Master%20by%20Type.pdf), [June 2015](https://www.ucop.edu/investment-office/_files/updates/pe_irr_06_30_15.pdf) and roughly 30 irregular dates in total, up to 2025. NAV and IRR per fund, 66 venture funds in 2003, vintages from 1979.
- Against it: first report only in 2003; Accel, Kleiner Perkins and Sequoia are frozen at March 2003; by simple name matching, only 18 of the 53 venture funds of vintages 2003–2010 in the 2010 list are still in the 2015 list.
- Use: NAVs and IRRs of funds that SERS also holds.

### SEC filings of venture partnerships
Single funds, mostly sold to private investors, with very different outcomes. Add-on only, not a sample.

| Fund | Started | Paid in | Paid out / paid in | Note |
|---|---|---|---|---|
| Technology Funding Medical Partners I | 1993 | $7.9m | 0.32 | Complete to liquidation in 2004; sales commissions; adviser involved in an SEC case on false reports |
| FBR Technology Venture Partners | 1997 | $43.0m | 7.7 | Mostly in-kind payouts in 2000–01; $3.0m NAV left at end 2002 |
| Excelsior Venture Partners III | 2001 | $147.6m | 0.53 | Complete to 2018 |
| ML Oklahoma Venture Partners | 1989 | $10.2m (LPs) | not computed | Final in-kind payout unknown |

Not checked for stated payment dates: ML Venture Partners II (1987), Westford Technology Ventures (1988), Technology Funding III, IV and V (1987, 1989, 1991). sec.gov refuses download tools that do not identify themselves (error 403).

## 4. Rejected or incomplete

| Source | Finding |
|---|---|
| CalPERS | Web tables from 2003 (archive), at most 68 of 91 quarters, active funds only, no strategy labels. 112 of 290 fund names vanish between 2014Q4 and 2016Q2 |
| LACERS | Excel only from 2017 (PDFs from 2001). The December 2024 file forbids reproduction |
| CalSTRS, Florida, San Francisco (SFERS), Rhode Island, NYC Comptroller | Fund tables only as PDF; early years not checked |
| Oregon | Quarterly PDFs 2021–2026 checked, finished funds kept at zero NAV; no early reports found |
| Colorado | December 2025 schedule with contributions and distributions, one date only |
| Connecticut, Wisconsin | Values or commitments per fund, no flows |
| UTIMCO (Texas) | Board books from 1995; commitments and some values, no repeated flow table found |
| LACERA | Flows only for the whole asset class |
| UK listed vehicles (Quester, Prelude) | Payments to shareholders of traded companies, not fund investors |
| EIF, Sweden AP6, Australia IIF, Canadian programs | Commitments or program totals, no public flows per fund |
| Academic data (Robinson–Sensoy, Driessen et al., Begenau et al.) | Proprietary or licensed, not shared |
| Harvard Dataverse, Zenodo | Code with mock or pseudo data only |
| [GitHub CalPERS compilation](https://github.com/Manceff/calpers-pe-deep-dive) | 20 of 44 quarters 2014–2025, looks scraped; cross-check only |

**No audit of early fund tables yet:** Michigan, Illinois, Iowa, Ohio, Virginia, Kansas, Florida, Alaska, New York State and City, Texas Teachers, CalSTRS, Los Angeles Fire and Police, PSERS.

## 5. Search tips
- Go to an agency's own "historical" or "board meeting materials" page. Minnesota's scans were missed by a first search for fund-level spreadsheets.
- Tables are called "alternative investments", "venture capital", "private equity" or "limited partnerships". Look for "funded", "drawn", "distributions".
- Open the file before you believe a search summary. Read the footnotes: dates and special lines hide there.
