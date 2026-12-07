# Public sources of private equity and venture capital fund cash flows

What we know about public, shareable fund-level cash flows, so that nobody searches twice.
State: 2026-12-07. **Add new findings here**, with date, URL and what you saw in the file itself.

| File | Content |
|---|---|
| `README.md` | Findings (this file) |
| [`../venture/PILOT_BRIEF.md`](../venture/PILOT_BRIEF.md) | Pilot specification |
| [`../venture/pilot_results.md`](../venture/pilot_results.md) | Coverage, data checks, estimates and both gates |
| [`search_report_2026-12-07.md`](search_report_2026-12-07.md) | Full report of the second search (another AI), with page-level links and dead ends |
| [`sample_files_2026-12-07.csv`](sample_files_2026-12-07.csv) | URL, report date and table page of the sample files of that search |
| [`first_report_test.R`](first_report_test.R) | Test of how early the first report must be (needs the licensed Preqin file) |
| [`ocr_pdf.swift`](ocr_pdf.swift) | Text recognition for scanned PDFs (macOS, nothing to install) |

Raw samples are in `empirical/data_in/public_datasets/pe_foia_scout/` (git-ignored, on the author's machine only).

## 1. Summary

- **Buyout: solved.** Washington State (WSIB), quarterly from December 2002, vintages 2003–2015. Built and used in Section S.9; see [`../wsib/README.md`](../wsib/README.md).
- **Venture: no single source is enough.** Pennsylvania SERS has the most funds (annual from 1999). Minnesota has the longest history (quarterly from 1984) but few venture funds.
- **A usable venture sample starts with vintage 1997.** No source found fills 1987–1996; Minnesota adds only three usable venture funds from 1990 and one from 1994.
- **Venture pilot, 2026-12-07.** Gate 1 passed in 8 of 9 cohorts. Gate 2 failed with a 0.89-point Zero-to-High normalized beta gap against the 0.20 limit. The public sample supports the paper and the venture benchmark remains Preqin. [Pilot results](../venture/pilot_results.md)
- **Review of the pilot, same day.** Verdict confirmed after correcting misprinted SERS rows and renamed funds (all figures are from the corrected run, 77 funds in 1997–2005). Preqin fails Gate 2 on the same vintages too, so the limit is the sample, not only SERS. **Recommendation: keep Preqin for venture and stop searching for more websites.** If a public venture sample is still wanted, ask for the old cash flows (section 4).

Linked pilot records by first funding year, **usable venture / all found**. The Minnesota table can include buyout and other strategies. Counts and exclusions for every vintage are in the [pilot outputs](../../../results/figures_public_vc/fund_counts.csv).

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

The thin Minnesota extension contributes vintages 1984 (2), 1985 (2), 1990 (3) with two or more usable funds. The single-fund SEC examples remain outside this pilot.

Reproduce from `r_project/` with `python3 empirical/public/venture/fetch_vc_public.py`, `python3 empirical/public/venture/parse_vc_public.py --ocr`, `LANG=en_US.UTF-8 Rscript empirical/public/venture/prep_vc_public.R` and `LANG=en_US.UTF-8 Rscript empirical/public/venture/run_vc_public.R`. Raw PDFs, source-page checks and fund-level files are git-ignored.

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

- The pilot verified a portfolio distributions column in the [June 1990 packet, PDF p. 199](https://www.msbi.us/sites/default/files/2022-06/sbi_board_iac_meeting_materials_june_1990.pdf#page=199). The December 1990 packet combines different manager review dates, and the first common-date flow schedule extracted is September 1991.
- About 13 venture funds in 1995 (own classification), at most four per start year. KKR buyout funds from 1984.
- Finished funds drop off the list, apparently only when almost nothing is left (DSV Partners IV was still listed after 24 years with $33,000).
- Renamed funds: Piper Jaffray Healthcare II, III and IV became Sightline Healthcare II, III and IV.
- Traps: the 1995 packet has two tables (Basic Funds, p. 198; Post Fund, p. 200), and a fund can be in both. "Total venture capital" in 1995 includes KKR. The "T. Rowe Price" line appears to be an account that sells distributed shares, not a fund. Scans: the 1985 and 2009 packets have no text layer. Size 6–41 MB each, the whole archive roughly 3–4 GB.

### Pennsylvania SERS: most venture funds
- Annual reports 1999–2024: `https://sers.pa.gov/pdf/ACFR/{YYYY}_SERS_ACFR.pdf`. Text layer in all samples (1999, 2002, 2004, 2008, 2013, 2017).
- Per fund: first funding date, commitment, drawn, distributed. Buyout and other private equity funds are listed too (227 in 2008).
- Venture funds by first funding year in the 1999 report: 1985 5, 1987 4, 1989 2, 1990 2, 1992 2, 1993 4, 1994 4, 1995 3, 1996 1, 1997 7, 1998 6, 1999 8 (two of them funds of funds), not yet funded 2. Later reports: about 5–25 per vintage 1997–2008.
- **No NAV per fund.** Only totals, e.g. venture $691.5m at end 2002 and $967.3m at end 2017.
- **The cash-flow date is in the footnote, not in the page title.** September 30 in the 1999, 2008, 2013 and 2017 reports; December 31 in 2002 and 2004. Intervals between reports are therefore 9, 12 or 15 months.
- **Inactive funds:** named in 1999, 2002 and 2004, only a total in 2008 and 2013, no total found in 2017. The change in the total gives the lifetime drawn and distributed amounts of the funds that became inactive in between (checked 2002 to 2004: the change equals Point Ventures II).
- "T. Rowe Price Stock Distribution" is a stock liquidation account (footnote, 2013 and 2017). Exclude it. In 2008 it is part of the printed venture total. Distributions to SERS include stock, and fees can appear as negative distributions (2013 and 2017 footnotes).
- **Misprinted rows:** the 2002 and 2011 reports print amounts of sister funds in the wrong rows (NEA, Austin, InterWest, Morgenthaler). Cumulative amounts that fall are the warning sign. Corrected in `prep_vc_public.R`; details in [pilot_results.md](../venture/pilot_results.md).
- **Renamed funds:** Ignition II and III became IP II and III, and PA Early Stage III became Novitas III. Match by start date and commitment, then check that the amounts run on: Grotech V and Polaris II share both but are different funds.
- **Fund values are withheld.** The [June 2018 board report](https://sers.pa.gov/pdf/Investments/2018-06-30-Private-Equity-Semi-Annual-Board.pdf) (scan, PDF pp. 43–47) blacks out market value, IRR and multiple per fund. It does show lifetime contributions and distributions, finished funds included.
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

## 4. Can several pension funds be combined?

Yes, and the 1990s are the right target. Tested on 2026-12-07 with Preqin venture funds, data to December 2021, normalized U, alpha = 0, H = 12.5 ([`first_report_test.R`](first_report_test.R)).

**Older vintages remove the final-value problem.** Beta when the remaining NAV is counted 0, 1 and 2 times:

| Vintages | 0 | 1 | 2 |
|---|---:|---:|---:|
| 1997–2005 | 0.21 | 0.88 | 1.58 |
| 1985–2005 | 1.48 | 1.54 | 1.60 |

**The first report must be from 2000 or earlier.** Beta (SE) for vintages 1985–2005 if all earlier flows are known only as totals. With all dates known it is 1.54 (0.50).

| First report | Early flows spread evenly | Early payouts timed to match the fund's IRR |
|---|---:|---:|
| Sept 1997 | 2.51 (0.41) | 1.55 (0.54) |
| Sept 1999 | 1.13 (0.96) | 1.52 (0.52) |
| Dec 2000 | -0.07 (0.24) | 1.44 (0.56) |
| Dec 2002 | -0.07 (0.22) | 0.72 (0.32) |
| March 2003 | -0.06 (0.22) | 0.63 (0.29) |

So one report from 2000 or earlier, the IRR and yearly reports afterwards are enough. The test uses exact IRRs and flows; published ones are rounded.

**Combine by fund, not by pension.** All investors in a fund receive nearly the same cash flows per dollar. One can supply the flows, another the IRR or the final value. This needs shared funds: only 15 of the 76 active SERS venture funds (vintages 1997–2008) matched WSIB or UC.

**The funds exist, the dates are missing.** WSIB (December 2002), UC (March 2003), SERS and Minnesota together hold roughly 65 different venture funds of vintages 1985–1996 (count by hand), at least three in every year except 1991. Preqin has 57 in the vintages with two or more funds. But WSIB and UC, which hold most of them, start too late. UC's funds are unusually good (Kleiner Perkins, Sequoia), many SERS funds of that time are small and regional.

Trial with SERS funds before 1997 added to the pilot: 29 funds, vintages 1984–1996, not cleaned (at least two funds are in it twice). Normalized U is about 1.3, but L2 moves from 3.0 to 0.9 with the timing rule. Not usable without IRRs.

**Request sent to WSIB on 2026-12-07** (by the author, by email): dated contributions and distributions of all private equity and venture funds that started before 2003 or, if not available, the portfolio reports before December 2002. First reply due within five business days. Nothing sent to California yet.

**Why ask for the old cash flows.** WSIB's June 2026 report still lists 30 of its 31 venture funds from 1981–1996, so the flows behind their IRRs may still be on file.
- **WSIB:** request by email, no form needed, answer within five business days ([rules](https://www.sib.wa.gov/docs/info/records_request_info.pdf)). It must release existing records but does not have to create new ones, and it can withhold data that would harm the fund or the manager ([policy](https://www.sib.wa.gov/docs/policies/2_00_250.pdf)). Paper files and consultant reports may be destroyed after six years ([schedule](https://www.sos.wa.gov/sites/default/files/2025-06/state-investment-board-records-retention-schedule.docx)), so ask for an export from the system that computes the IRRs.
- **California (UC, CalPERS, CalSTRS):** [section 7928.710(c)](https://california.public.law/codes/government_code_section_7928.710) makes contributions since inception, distributions "on a fiscal year-end basis" and IRR per fund public. Capital call and distribution notices are exempt, so ask for yearly totals. Whether old years are still on file is unknown.
- **Who may ask (the author is not a US citizen):** Washington may [not distinguish among requesters](https://app.leg.wa.gov/RCW/default.aspx?cite=42.56.080). California is [open to non-residents](https://www.dmlp.org/node/1417); no source found states the rule for foreigners. Minnesota has [no citizenship rule](https://www.muckrock.com/place/united-states-of-america/minnesota/). **Pennsylvania (SERS) only answers [legal residents of the United States](https://www.openrecords.pa.gov/rtkl/about.cfm).** Check this first for any other state.

## 5. Rejected or incomplete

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

## 6. Search tips
- Go to an agency's own "historical" or "board meeting materials" page. Minnesota's scans were missed by a first search for fund-level spreadsheets.
- Tables are called "alternative investments", "venture capital", "private equity" or "limited partnerships". Look for "funded", "drawn", "distributions".
- Open the file before you believe a search summary. Read the footnotes: dates and special lines hide there.
