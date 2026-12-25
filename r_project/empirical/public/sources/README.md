# Public sources of private equity and venture capital fund cash flows

What we know about public, shareable fund-level cash flows, so that nobody searches twice.
State: 2026-12-16. **Add new findings here**, with date, URL and what you saw in the file itself.

| File | Content |
|---|---|
| `README.md` | Findings (this file) |
| [`../venture/PILOT_BRIEF.md`](../venture/PILOT_BRIEF.md) | Pilot specification |
| [`../venture/pilot_results.md`](../venture/pilot_results.md) | Coverage, data checks, estimates and both gates |
| [`../venture/wsib_venture_test.md`](../venture/wsib_venture_test.md) | The test repeated on 2026-12-12 with WSIB's reports of 1995–2002: plan, results, checks |
| [`search_report_2026-12-07.md`](search_report_2026-12-07.md) | Full report of the second search (another AI), with page-level links and dead ends |
| [`sample_files_2026-12-07.csv`](sample_files_2026-12-07.csv) | URL, report date and table page of the sample files of that search |
| [`foia_record/foia_record.pdf`](foia_record/foia_record.pdf) | Full record of the search and the records requests to 2026-12-24 (LaTeX source and redacted screenshots in the same folder): online collection, request and answer texts, portal timeline, summary statistics of the fund library and the IPERS file. Holds no contact details or staff names; keep it that way |
| [`foia_record/file_manifest.csv`](foia_record/file_manifest.csv) | One row per downloaded or received file (506 files, 1.63 GB, on the author's machine): original address, Internet Archive address, download date, bytes, SHA-256, real content type, identical copies. Rebuild with [`foia_record/build_file_manifest.py`](foia_record/build_file_manifest.py) from the repo root (`python3 -I ...`) after new downloads |
| [`foia_record/search_log.csv`](foia_record/search_log.csv) | Every web search and page read of the work (66 calls, 7–15 December), with result domains and what each led to; recovered from the session transcripts on 2026-12-16 |
| [`first_report_test.R`](first_report_test.R) | Test of how early the first report must be (needs the licensed Preqin file) |
| [`ocr_pdf.swift`](ocr_pdf.swift) | Text recognition for scanned PDFs (macOS, nothing to install) |

Raw samples are in `empirical/data_in/public_datasets/pe_foia_scout/` (git-ignored, on the author's machine only).

## 1. Summary

- **Buyout: solved.** Washington State (WSIB), quarterly from December 2002 online and from December 1995 by records request (2026-12-11), vintages 1995–2015 (145 buyout funds). Built and used in Section S.9; see [`../wsib/README.md`](../wsib/README.md).
- **Venture: no single source is enough.** Pennsylvania SERS has the most funds (annual from 1999). Minnesota has the longest history (quarterly from 1984) but few venture funds.
- **A usable venture sample starts with vintage 1997.** No source found fills 1987–1996; Minnesota adds only three usable venture funds from 1990 and one from 1994.
- **Venture pilot, 2026-12-07.** Gate 1 passed in 8 of 9 cohorts. Gate 2 failed with a 0.89-point Zero-to-High normalized beta gap against the 0.20 limit. The public sample supports the paper and the venture benchmark remains Preqin. [Pilot results](../venture/pilot_results.md)
- **Fund library, 2026-12-10.** All public sources now sit in one Python library with provenance, checks and links across investors: [`fund_library/`](../../../../fund_library/README.md), findings in section 7. CalPERS added (56 quarterly dates, 2003–2025, mostly buyout).
- **Target registry, 2026-12-10.** Every candidate investor is now a row in `fund_library/registry/targets.csv` (section 8). The first sweep found per-fund venture tables of Pennsylvania SERS for 1992–1995, final IRRs and multiples of 36 PSERS funds of vintages 1985–1996, and New York State partnership lists from 2005 with 37 partnerships begun 1985–1996.
- **Pennsylvania loaders, 2026-12-10.** The SERS tables of 1992–1995 (read from scans, every column checked against the printed totals) and 48 archived PSERS quarterly reports (2013-12 to 2023-09) are in the fund library. Eleven funds of vintages 1985–1995 now have SERS's early reports and PSERS's final results. For the eight that SERS reported past 2003, SERS's last DPI and PSERS's 2013 figure differ by 0.022 or less (seven funds) or 0.11 (NEPA Venture Fund I, last SERS report 2004). Venture funds of vintages 1990–94: 25 in the library, 11 with a report within two years of the vintage (before: 17 and 3). Details in section 7.
- **WSIB answered, 2026-12-11.** 27 quarterly private equity reports, 4Q95 to 4Q02, with cumulative paid-in, distributed and value of every stake in whole dollars. **108 stakes begun between June 1995 and December 2002 are now followed from their first six months or earlier** to their last report (June 2026 for 101 of them); for 101 the remaining value is below 1% of total value. 31 are venture stakes (first investments 1996–2001, four to six per year). The 31 older venture stakes (1981–1996) now meet the first-report rule of section 4, so the venture test was repeated (next point). Still missing: dated cash flows, and anything before 4Q95. Details in section 7.
- **Venture test repeated, 2026-12-12. Keep Preqin for venture; the public data now support it.** With WSIB's old funds the public sample covers vintages 1985–2005 (19 vintages, 121 funds). Normalized U beta 1.41 (0.72), and final values hardly matter any more (1.42 with zero, 1.30 with high ones). Preqin: 1.52 (0.56). But the estimate is imprecise (same vintages: 1.77 with a standard error of 1.23), the years before 1997 have two to four funds each, and 1997–2005 alone still fails the final-value gate (-0.25 to 0.54). [Plan and results](../venture/wsib_venture_test.md)
- **IPERS answered, 2026-12-15: paid-in only, no use for pricing.** Quarterly sheets 2Q2013–2Q2026 with commitment and cumulative paid-in of all 269 partnerships IPERS committed to in 1985–2014, finished ones included. No distributions, no values, no returns. Details in section 8.
- **Massachusetts PRIM answered, 2026-12-16: no records.** One-page letter: "there are no records responsive to your request in PRIM's custody and control", neither the 2004 release on the 103 venture funds of 1986–1998 nor any per-partnership figures for commitments of 1986–1998. No exemption cited, no fee. Details in section 8.
- **WSIB answered the follow-up, by 2026-12-20.** Treated as a new request; update or first installment on or before 2027-01-08. "These records" and "installment" suggest something was found, but no question is answered yet. The switch of the main paper to public data stays on hold until then. Details in section 4.
- **New York acknowledged, 2026-12-17.** One-page letter from the Comptroller's Records Access Officer on the fifth business day: the request is FOIL Request #2026-1289, staff were asked to gather the records "to the extent that it is kept or held by this agency", and the Office will write within twenty business days with its determination or a date for it (about 2027-01-19, skipping the holidays of 25 December, 1 January and 18 January). No determination, fee or exemption yet. Letter in `fund_library/data/requests/ny_osc/` (git-ignored); redacted copy in the [FOIA record](foia_record/foia_record.pdf), section on New York.
- **New York is in the fund library, 1995–2026 (2026-12-24).** The Comptroller answered on 2026-12-23 with nine annual supplements (1995–2003); the asset listings 2004–2026 and the 2003 web supplement were then downloaded from the Internet Archive. Together: 32 yearly lists, 8,301 rows, **848 partnerships**, 715 of them with contributions within one year of inception, 249 of these finished or nearly so. 597 partnerships are held by no other investor in the library. Printed totals match; 102 rows that the state itself misprinted are flagged and left out of the panels. No IRR, flows known to the year only, strategy printed only up to 2004. No beta estimated yet. Details in section 8, "New York answer".
- **Review of the pilot, same day as the pilot.** Verdict confirmed after correcting misprinted SERS rows and renamed funds (all figures are from the corrected run, 77 funds in 1997–2005). Preqin fails Gate 2 on the same vintages too, so the limit is the sample, not only SERS. **Recommendation: keep Preqin for venture and stop searching for more websites.** If a public venture sample is still wanted, ask for the old cash flows (section 4).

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
6. **Overlap with Preqin is large** (138 of 145 WSIB buyout funds of 1995–2015 are in our Preqin export), so agreement with Preqin is not independent evidence. Nine of the 138 stop in Preqin within five years of their vintage, some after a few weeks (Madison Dearborn IV, KKR European Fund, Hellman & Friedman VI and others), although WSIB still lists them in 2026: a sign that such stops come from the vendor's collection, not from the funds.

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
- Before 1999: the annual reports for 1992–1995 have per-fund venture tables (Internet Archive copies, section 8), loaded into the fund library on 2026-12-10 (section 7). 1996–1998 are only on paper (the Pennsylvania State Library catalogs SERS annual reports from 1981 and PSERS "Investment portfolio" 1990–94).

### Washington State (WSIB)
- Quarterly reports from December 2002: built, see `fetch_wsib.py`, `parse_wsib.py`, `prep_wsib.R`. Very few venture funds in vintages from 2003 on.
- **Quarterly reports 4Q95 to 4Q02: received by records request on 2026-12-11** (27 PDFs, 154 pages; 2Q96 and 3Q00 no longer exist). In the fund library, adapter `wsib_early` (section 7). Not online; the files are on the author's machine only (`fund_library/data/`).
- Older annual reports: only June 1992 shows funded and distributed amounts per fund ([PDF p. 163](https://churchofthegardens.org/pdf/archive/WSIB_1992_Report.pdf#page=163), 24 venture lines, one of them natural resources). In the fund library since 2026-12-12 (22 stakes): the columns add up to the printed totals, and no amount falls between June 1992 and December 1995. The fund tables of 1988–1991, 1993, 1994 and 2000 show holdings and values but no payouts. No flows per fund online between June 1992 and December 2002; the records request filled 4Q95 to 4Q02.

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

**The funds exist, the dates are missing.** WSIB (December 2002), UC (March 2003), SERS and Minnesota together hold roughly 65 different venture funds of vintages 1985–1996 (count by hand), at least three in every year except 1991. Preqin has 57 in the vintages with two or more funds. But WSIB and UC, which hold most of them, started too late when this was written. **Changed on 2026-12-12:** WSIB's 31 venture stakes of 1981–1996 now have quarterly reports from 4Q95 with value and IRR, so they meet the rule above (one report from 2000 or earlier, the IRR, regular reports afterwards). By first year: 1981–89 22, 1990–92 none, 1993–95 four, 1996 five. SERS's 1992–1995 tables cover part of the gap. The venture test was repeated with these funds on 2026-12-12 ([results](../venture/wsib_venture_test.md)): matching the printed IRR works (rebuilt against printed IRR in 2017: median gap 0.02 points), and the estimate no longer depends on final values, but it stays imprecise. UC's funds are unusually good (Kleiner Perkins, Sequoia), many SERS funds of that time are small and regional.

Trial with SERS funds before 1997 added to the pilot: 29 funds, vintages 1984–1996, not cleaned (at least two funds are in it twice). Normalized U is about 1.3, but L2 moves from 3.0 to 0.9 with the timing rule. Not usable without IRRs.

**Request sent to WSIB on 2026-12-07** (by the author, by email): dated contributions and distributions of all private equity and venture funds that started before 2003 or, if not available, the portfolio reports before December 2002. Nothing sent to California yet.

**WSIB's reply, 2026-12-11 (request PRR 26-161).** Sent: the 27 private equity performance reports 4Q95–4Q02. 2Q96 and 3Q00 were destroyed under the retention schedule. WSIB calls this "all responsive, non-exempt records" and considers the request closed; questions are welcome within two weeks (by 2026-12-25), and the one-year period for court review has started (RCW 42.56.550(6)). What the reply leaves open:
- It does not mention the first wish, dated contributions and distributions per fund. It says the performance figures are calculated by Hamilton Lane from information of the general partners "(e.g. cash flows and valuations)", so a dated record exists at least at the consultant.
- It does not say whether reports before 4Q95 exist.
- The rest of each quarterly report is withheld as commercial information (RCW 42.56.270(6) and (11)(a)).
- For September 2002 only the "Post Venture" exhibit was sent, not the standard one.

**Follow-up sent on 2026-12-12** (by the author, by email): dated flows per fund, reports before 4Q95, the standard exhibit for September 2002, and which exemption applies if records with flows were withheld. **WSIB answered (date not in the paste; passed on 2026-12-20):** it treats the follow-up as a new request, is "still working with appropriate staff to compile and review these records", and will send "an update or installment on or before Friday, January 8, 2027". Nothing answered yet. Texts, with the sent follow-up's header: `fund_library/data/requests/wsib/` (git-ignored).

**Requests sent on 2026-12-10** (by the author): New York State Comptroller (partnership listings as of March 31, 1995–2004), Massachusetts PRIM (the 2004 release on 103 venture funds of 1986–1998 and yearly flows per partnership), Iowa IPERS (yearly flows per partnership committed 1985–1996). Details and due dates in section 8. Answers so far: IPERS 2026-12-15 (paid-in from 2013 only), PRIM 2026-12-16 (no records); New York 2026-12-23 (FOIL Request #2026-1289: supplements 1995–2003, results in section 8).

**Why ask for the old cash flows.** WSIB's June 2026 report still lists 30 of its 31 venture funds from 1981–1996, so the flows behind their IRRs may still be on file.
- **WSIB:** request by email, no form needed, answer within five business days ([rules](https://www.sib.wa.gov/docs/info/records_request_info.pdf)). It must release existing records but does not have to create new ones, and it can withhold data that would harm the fund or the manager ([policy](https://www.sib.wa.gov/docs/policies/2_00_250.pdf)). Paper files and consultant reports may be destroyed after six years ([schedule](https://www.sos.wa.gov/sites/default/files/2025-06/state-investment-board-records-retention-schedule.docx)), so ask for an export from the system that computes the IRRs.
- **California (UC, CalPERS, CalSTRS):** [section 7928.710(c)](https://california.public.law/codes/government_code_section_7928.710) makes contributions since inception, distributions "on a fiscal year-end basis" and IRR per fund public. Capital call and distribution notices are exempt, so ask for yearly totals. Whether old years are still on file is unknown.
- **Who may ask (the author is not a US citizen):** Washington may [not distinguish among requesters](https://app.leg.wa.gov/RCW/default.aspx?cite=42.56.080). California is [open to non-residents](https://www.dmlp.org/node/1417); no source found states the rule for foreigners. Minnesota has [no citizenship rule](https://www.muckrock.com/place/united-states-of-america/minnesota/). **Pennsylvania (SERS) only answers [legal residents of the United States](https://www.openrecords.pa.gov/rtkl/about.cfm).** Checked in the law texts on 2026-12-10: New York's FOIL makes "all records" available to "the person requesting it", with no residency rule ([Public Officers Law §§ 87, 89](https://dos.ny.gov/COOG/foil2.html)); Massachusetts accepts "any person or entity", needs no reason and treats all requesters alike ([Secretary of the Commonwealth guide, 2022](https://www.sec.state.ma.us/divisions/public-records/download/guide.pdf)); Iowa gives "every person" the right to copy public records ([Iowa Code § 22.2](https://www.legis.iowa.gov/docs/code/22.2.pdf)), but IPERS investment information is not public where disclosure could cause a loss ([§ 97B.17(2)(e)](https://www.legis.iowa.gov/docs/code/97B.17.pdf)). Check this first for any other state.

## 5. Rejected or incomplete

| Source | Finding |
|---|---|
| CalPERS | **In the fund library since 2026-12-10** (section 7). Web tables from 2003 (archive), active funds only, no strategy labels. 112 of 290 fund names vanish between 2014Q4 and 2016Q2 |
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

**Early fund tables audited on 2026-12-10** (section 8): Illinois, Ohio, Kansas, New York State, PSERS. **Not yet audited:** Michigan, Iowa, Massachusetts, Virginia, Florida, Alaska, New York City, Texas Teachers, CalSTRS, Los Angeles Fire and Police.

## 6. Search tips
- Go to an agency's own "historical" or "board meeting materials" page. Minnesota's scans were missed by a first search for fund-level spreadsheets.
- Tables are called "alternative investments", "venture capital", "private equity" or "limited partnerships". Look for "funded", "drawn", "distributions".
- Open the file before you believe a search summary. Read the footnotes: dates and special lines hide there.
- Old annual reports of US plans: the Internet Archive copies of publicplansdata.org (section 8). Scans: [`ocr_pdf.swift`](ocr_pdf.swift) reads them far better than their text layer.
- The Internet Archive throttles: after a few dozen quick requests it refuses connections or answers "Temporarily Offline" for some minutes. Pause between requests and retry later.
- Archive index query: `https://web.archive.org/cdx/search/cdx?url=<address or folder/*>&output=json&filter=statuscode:200` (add `filter=mimetype:application/pdf`, `collapse=digest`). Raw copy, without the archive banner: `https://web.archive.org/web/<timestamp>id_/<original address>`.
- Check what a download really is: a file named `.pdf` can be a web page (PSERS, below). The library's fetcher refuses non-PDFs; ad-hoc commands do not.
- After any new download, add it to the manifest: run `foia_record/build_file_manifest.py` and give addresses not in the library table in its `KNOWN` list.

## 7. Fund library (from 2026-12-10)

All sources are loaded into one Python library at the repo root, [`fund_library/`](../../../../fund_library/README.md): one table of investor reports with the document behind each number, accounting checks, and links that put the stakes of different investors in the same fund together. Run `python3 -m fund_library all` from the repo root (about 90 seconds, most of it for the WSIB scans). Raw files and built tables are in `fund_library/data/` (git-ignored); hand-checked links are in `fund_library/curation/`.

### Content on 2026-12-24 (after New York)

| Source | Reports | Stakes | Dates | First | Last |
|---|---:|---:|---:|---|---|
| WSIB | 28,466 | 486 | 112 | 1992-06 | 2026-06 |
| CalPERS | 16,944 | 993 | 56 | 2003-09 | 2025-09 |
| PSERS | 10,039 | 411 | 38 | 2013-12 | 2023-09 |
| **New York State (new)** | 8,301 | 848 | 32 | 1995-03 | 2026-03 |
| Pennsylvania SERS | 2,094 | 211 | 23 | 1992-12 | 2017-09 |
| Minnesota SBI | 1,718 | 480 | 27 | 1991-09 | 2017-09 |
| UC Regents | 186 | 153 | 3 | 2003-03 | 2015-06 |
| Total | 67,748 | 3,582 | | | |

3,582 stakes form 2,856 funds: 319 held by two investors, 88 by three, 28 by four or five. By strategy: 541 buyout, 422 venture, 84 growth, 64 special situations, 61 distressed, 1,528 without a label (CalPERS, Minnesota and New York's lists after 2004 print none). Same fund, same date: 6,291 DPI pairs, median gap 0.008, 62% within 0.02. The table below is the state before New York; its 492 WSIB stakes count six keys of renamed stakes that are now merged (486).

Venture funds by vintage now (funds / first report within two years / held by 2+ investors): 1985–89 32/0/4, 1990–94 26/15/8, 1995–96 14/9/5, 1997–99 45/38/6, 2000–02 58/53/16, 2003–05 37/29/10, 2006–10 41/33/12. New York helps most for 2000–02 and hardly before 1997.

### Content on 2026-12-12 (after the WSIB reports of 1995–2002)

| Source | Reports | Stakes | Dates | First | Last |
|---|---:|---:|---:|---|---|
| WSIB (June 1992 and 1995–2002 new) | 28,466 | 492 | 112 | 1992-06 | 2026-06 |
| CalPERS | 16,944 | 993 | 56 | 2003-09 | 2025-09 |
| PSERS (new) | 10,039 | 411 | 38 | 2013-12 | 2023-09 |
| Pennsylvania SERS (1992–1995 new) | 2,094 | 211 | 23 | 1992-12 | 2017-09 |
| Minnesota SBI | 1,718 | 480 | 27 | 1991-09 | 2017-09 |
| UC Regents | 186 | 153 | 3 | 2003-03 | 2015-06 |

2,734 stakes form 2,268 funds; 235 funds are held by two investors and 46 by three or more. By strategy: 390 venture, 491 buyout, 85 growth, 1,089 without a label (CalPERS and Minnesota print none, nor PSERS in 2020).

Venture funds by vintage, with the first report of any investor. In brackets: before the WSIB reports of 1995–2002, then before the Pennsylvania loaders:

| Vintage | Funds | First report within 2 years | Held by 2+ investors |
|---|---:|---:|---:|
| 1985–89 | 29 (30, 27) | 0 (0, 0) | 4 (4, 0) |
| 1990–94 | 25 (25, 17) | 15 (11, 3) | 6 (6, 1) |
| 1995–96 | 12 (12, 9) | 8 (3, 0) | 3 (3, 2) |
| 1997–99 | 41 (42, 34) | 33 (21, 20) | 6 (5, 3) |
| 2000–02 | 45 (46, 44) | 39 (41, 42) | 13 (10, 8) |
| 2003–05 | 34 (34, 28) | 26 (26, 25) | 9 (9, 8) |
| 2006–10 | 42 (42, 37) | 34 (34, 34) | 13 (13, 11) |

Small falls come from four links added by hand on 2026-12-12 (U.S. Venture Partners VII and VIII, TL Ventures III–V) and from corrected Minnesota names (Matrix II): one fund instead of two.

**WSIB stakes split by a change of name (found on 2026-12-12).** Five stakes had two or three keys because their printed name changed: Madison Dearborn IV (2004), NEA 10 and the Pathway account (2010), Cinven Third Fund and Thomas Weisel / TWCP (2011). They now have one key each (`CONTINUED` in `wsib/parse_wsib.py`). GTCR VII and VII-A are printed as one stake from December 2006 to June 2010 and keep their keys in the library; `wsib/prep_wsib.R` adds them up. No fund of vintage 2003 or later is affected.

CalPERS adds little to venture (19 linked venture funds; most CalPERS funds are buyout or unlabelled). The Pennsylvania loaders narrow the gap before 1997 but do not close it: no public report before 1991, so no fund of 1985–89 has a report within two years of its vintage.

### WSIB 1995–2002 (added 2026-12-12)

Adapter `adapters/wsib_early.py`; source: the 27 PDFs of request PRR 26-161. 2,791 new rows for 154 stakes at 26 dates (the 27th report, December 2002, was already loaded and agrees in all 156 rows).

**What the reports contain.** Every stake, finished ones included: commitment, invested, value, distributions, total value, gain, in whole dollars, cumulative. First investment month and IRR in most reports. Three layouts: a summary by class and a "Venture and other account" table with the same amounts (1995Q4–2000Q4), and one overview by strategy (2001Q1–2002Q4).

**How near to the start the stakes are seen:**

| First investment | Stakes | Median age at first report | Seen within 12 months |
|---|---:|---:|---:|
| 1981–89 | 32 | 129 months | 0 |
| 1990–94 | 9 | 23 months | 0 |
| 1995–96 | 21 | 2 months | 21 |
| 1997–2002 | 92 | 0 months | 92 |

Seen within 6 months: 108 stakes (31 venture, 26 international, 15 small and medium buyout, 13 large buyout, 8 distressed, 7 mezzanine, 8 other). For funds begun before 1995 the flows up to 4Q95 are known only as one cumulative amount plus the IRR.

**How the scans were read and checked**
- Each page is read several times at different scales and in strips, plus the PDF's own text layer. Per row the values are chosen that add up (total = value + distributions, gain = total − invested).
- The columns add up to the printed section and grand totals, for all amounts except "unfunded", up to a few printed totals that are misread or misprinted (2001Q3, 2001Q4). Where one cell stood between the column and its printed total, another reading of that cell was chosen (noted in `flags`).
- Cells read wrongly were corrected from the enlarged page image: table `FIXES` in the adapter.
- The account table also prints each stake's previous total value plus new investments: 1,269 comparisons with the report before, one difference above $2 (Astorg II, June 1999, $21).
- Other investors at the same date (19 funds without KKR, Minnesota and SERS): 29 pairs of DPI, median gap 0.0001, largest 0.09.
- IRRs have no such arithmetic check. They were compared over time, and weak readings were checked on the image.

**Traps**
- **September 2002 is on another basis.** Only Exhibit I-B "Post Venture" was sent: distributed shares count at WSIB's sale price, not at the manager's value. Austin Ventures IV distributions: $116.7m (June), $100.3m (September), $117.0m (December 2002). These 154 rows are flagged (`other_basis`) and left out of the panels.
- **December 2001** is also titled "Post Venture" but prints the standard amounts and three IRR columns (standard, post venture, difference). The library keeps the standard one. It has no total, gain or unfunded column, so its amounts are checked only by multiples and column totals.
- **Two quarters are missing** (2Q96, 3Q00), so flows there are half-yearly. With September 2002 left out, the last step of 2002 is half-yearly too.
- **KKR was restated in June 1998.** Invested and distributed fall together (KKR 1987: invested $1,072m to $662m, distributed $1,131m to $732m; also KKR 1986 and 1993). Do not difference across that date.
- Cumulative amounts fall in some quarters (36 times invested, 11 times distributed, of about 2,640 steps), mostly returned capital that is netted afterwards.
- Printed returns of stakes held under one year are the change in value over invested capital, not IRRs; they are left out.
- Some stakes have earlier names: Sovereign Financial Services is today INVESCO Private Capital, SOFTBANK Technology Ventures VI is Mobius VI, CSFB Global Opportunities is Matlin Patterson, John Hancock Venture Capital Fund is HarbourVest. List: `OLD_NAMES` in the adapter.

### Pennsylvania SERS 1992–1995 and PSERS 2013–2023 (added 2026-12-10)

- **SERS 1992–1995** (`adapters/pa_sers_early.py`): 7 tables, 140 rows: venture 1992–1995 and alternative investments 1993–1995 (labelled by region, e.g. National, UK, France, plus Secondaries and Distressed Debt), in $ millions to one decimal, as of December 31, no values. Each table is read from the scan (macOS Vision with tilt correction, `fund_library/ocr.py`) and from the PDF's text layer; the kept reading adds up to the printed totals in every column. Two cells are corrected after checking the page image: 1993 Healthcare Ventures III paid-in is printed $2.5m, but the total implies $8.1m (1992: 5.8, 1994: 12.1); 1995 APAX Capital Risque III distributions are $1.1m (OCR read "SIT"). The 1995 venture table is kept from the text layer (its scan reading misses the totals), the other six from the scan.
- **SERS stakes run on.** All 27 venture stakes of 1995 that SERS still reported in 1999 keep their 1999 keys, and their amounts run on from 1995 to 1999 with two exceptions: the 1999+ reports print CEO S with an $8m commitment, the 1992–1995 tables with $1m (paid-in $0.98m); Zero Stage II distributions fall from $0.4m (1995) to $0.3m (1999).
- **PSERS** (`adapters/pa_psers.py`): 48 PDFs from the Internet Archive (38 private equity quarters 2013-12 to 2023-09, missing 2015-06 and 2021-06; 10 private credit schedules 2021-03 to 2023-09), 10,039 rows, every row with an amount read. Four layouts: name, strategy, vintage, dollars (2013–2019); no strategy (2020); Hamilton Lane schedules with multiple and IRR (2021–2022); $ millions to one decimal (credit from 2021-12, equity from 2022-09). Some files split numbers inside the text layer ("113,976 ,971"), so each file is read with two PDF readers and repaired. Against the printed totals of 2021–2023: equity 2021–2022 falls short by exactly the internal co-investment subtotal (printed without fund rows); credit commitments match (2021-03 after the internal subtotal) and 2022-09 to 2023-03 match within rounding; credit paid-in and distributions fall short in 2021-12 to 2022-06 (−$114m, −$183m) because those totals include closed positions (footnote), and in 2023-06/09 distributions are $75–85m short. The 2021-09 credit schedule repeats the 2021-03 grand total.
- **PSERS renames stakes between layouts.** Names and vintages change (Franklin Capital Partners III → Franklin Capital Associates III; Crestview Partners II vintage 2009 → 2007 in 2022-09), so the adapter carries each stake's first key forward by name, fund number, vintage (±2 years) and amounts: 592 keys become 411 stakes.
- **PSERS reporting changes.** From 2018-09 to 2019-12 the reports leave out 93 finished funds (87 with NAV zero); 92 return in 2020-03 under the same keys. The credit funds of the 2021+ schedules (Sankaty, LBC, Cerberus Levered Loan and others) never appear in the 2013–2020 reports. At 2022-09 paid-in and distributions fall together for about 15 funds (Quaker Bio-Ventures both by $6.5m), apparently recalled capital now netted, and some commitments differ between layouts (ABS Capital Partners II: $39.3m, but $40m in the 2021-03 to 2022-06 schedules).
- **PSERS sales.** Cinven Fund (Sixth) was sold in 2020-Q4 (NAV $121.4m to zero, distributions up $99.6m, commitment down): flagged as a sale. Sixteen stakes have a quarter where NAV goes from over $5m to zero and distributions rise by at least 70% of that NAV, 2015–2023 (Baring Asia V and VI 2021-12, Whitehorse IV and V 2023-03, Bain Capital Credit Managed Account 2022-12). Without a commitment drop the library does not flag them; treat them as sales or final liquidations.
- **Early funds in both systems.** SERS supplies the early path, PSERS the final result (2013 report, NAV zero):

  | Fund | Vintage | SERS reports | SERS last DPI | PSERS final DPI |
  |---|---:|---|---:|---:|
  | NEPA Venture Fund I | 1985 | 1992–2004 | 5.97 | 6.08 |
  | APA/Fostin Venture Fund I | 1987 | 1992–2005 | 3.85 | 3.86 |
  | CEO Venture Fund II | 1989 | 1992–2004 | 0.69 | 0.71 |
  | NEPA Venture Fund II | 1992 | 1992–2017 | 4.65 | 4.65 |
  | Grotech Capital Partners IV | 1993 | 1993–2006 | 1.75 | 1.77 |
  | Keystone Venture Fund IV | 1993 | 1993–2007 | 0.75 | 0.76 |
  | P/A Fund | 1993 | 1992–2012 | 2.21 | 2.23 |
  | Edison Venture Fund III | 1994 | 1993–2009 | 1.94 | 1.94 |

  Also linked: Genesis Seed Fund (SERS 1992–1993), Landmark Equity Partners IV and V (SERS 1995). Links by hand, with evidence in `curation/links.csv`: NEPA I, APA/Fostin I, the P/A Fund (three SERS spellings), and SERS's own splits of Advent VII and Grotech III. **CEO Venture Fund-S is not shown to be PSERS's CEO Venture Fund I** (DPI 1.26 in SERS 2004, 1.10 final in PSERS), so it stays apart; so does SERS's 1992 TDH-III row (an unfunded commitment).
- Same-date pairs of SERS and PSERS (2014–2017 September dates) exist for only five funds (median DPI gap 0.000). PSERS against WSIB: 597 pairs, 28 funds, median DPI gap 0.015; against CalPERS: 512 pairs, 37 funds, 0.016.

### Findings

- **Investors in the same fund report nearly the same numbers.** In 2,644 pairs of reports on the same fund at the same date, the median gap in DPI (distributed / paid-in) is 0.007 and in IRR 0.1 points; 144 of 215 linked fund pairs agree within 0.02 in DPI. Same-date matching is best: shifting Minnesota's September dates by a quarter against WSIB raises the median DPI gap from 0.009 to 0.033–0.036, so Minnesota does not report with a lag.
- **Paid-in per dollar committed differs more than DPI**, because investors count commitments differently (Austin Ventures VIII: SERS and WSIB agree on DPI, but SERS's paid-in is 60% of its commitment and WSIB's 106%). Compare funds on DPI and RVPI, not on paid-in per commitment.
- **CalPERS sold stakes in 2022 and 2024.** The printed commitment falls (Carlyle Partners VII from $600m to $300m, Blackstone Capital Partners VIII from $750m to $262.5m, TPG Partners VIII from $500m to $150m, all 2022) and "cash out" then includes the sale price. A commitment can also fall for other reasons: exchange rates (euro funds shown in dollars), released unused commitments, restatements. The library calls a drop below 90% a **sale** only if the commitment goes to zero or cash out rises by 15% of the old commitment within one or two quarters, and not if paid-in falls with the commitment. Sales: CalPERS 50 stakes (32 in 2022, 17 in 2024, 1 in 2008), WSIB 2, Minnesota 1; reports from the sale on are left out of the fund panel. Other drops (CalPERS 67 stakes, WSIB 22, SERS 21, Minnesota 11) keep their flows. Drops across the 2011–2014 CalPERS gap cannot be classified and are treated as non-sales.
- **KKR's funds of 1986–1996 are not comparable across investors.** Minnesota and WSIB differ by up to 2.4 in DPI because each investor's share of the deals differed. Do not combine them.
- **Minnesota, September 1991 and 1992, corrected on 2026-12-12.** The text recognition had read "$" as "5" (First Century paid in $59.0m instead of $9.0m) and lost decimal points in IRRs. Both venture tables are now read from the page images and add up to the printed totals within $2 (`MN_1991_1992` in `adapters/legacy.py`), plus five single cells of 1998 and 1999. The fund printed as "Matrix II, 5/90" is Matrix Partners III; IAI Ventures II became Coral Partners II. **Other Minnesota years of the 1990s can hold the same errors**; 1994 has misread columns. Check the image before using a Minnesota row.
- **Minnesota scans:** single printed start years are misread (1952 for 2000), so the library uses each stake's most common year. Several buyout funds are split under misread names (Golder Thoma Cressey, Hellman & Friedman); 42 candidate links remain for review in `link_candidates`.
- **Venture pilot alias missed:** SERS's 1999 row "New Enterprise Assoc. VI" is NEA VI (fixed in `fund_library/curation/links.csv`, not yet in `prep_vc_public.R`).
- **CalPERS archive coverage:** 56 of 89 quarters from 2003-09 to 2025-09. The 2012–2015 captures of the old address show only a "CalPERS On-Line Has Changed" page; in 2013 the table moved to an address under `index.jsp?bc=/investments/assets/equities/pe/private-equity-review/` that is not fetched yet. The Internet Archive refuses connections after a few dozen quick requests and was offline on 2026-12-10 after the download; the fetcher now pauses 4 seconds and retries after 1, 2 and 4 minutes.
- **CalPERS fund-of-funds pages** (`aim-detail.xml&FundOfFunds=1..9`, 2004–2014; `fund&id=N` from 2015) list the underlying funds of CalPERS's fund-of-funds and separate accounts. Not fetched yet; they may add smaller venture funds.

### How the files were collected (rebuilt 2026-12-16)

Full account: `foia_record.pdf`, section "How the files were collected", with the manifest and search log above. Findings:

- **SERS 1999, 2002 and 2008 had the wrong address (fixed 2026-12-16).** `fetch_vc_public.py` copied these from the search samples, which are Internet Archive copies of the investment section on the old site (`sers.state.pa.us/sers/lib/sers/publications/<YYYY>_cafr_investment.pdf`, captured 2006 and 2009), but `sources.csv` and the library recorded the live ACFR address (the live 1999 file is 1,073,570 bytes, ours 622,062). The fetcher now records the archive address (`SERS_ARCHIVED`) and would fetch the same copy if the sample were missing; the library's venture loader splits it into original and archive address. The three archive copies were downloaded again on 2026-12-16 and are byte-identical to ours. After the fix the rebuilt library tables equal those of 2026-12-12 cell by cell, except these three addresses.
- **PSERS's old document addresses forward to the Commonwealth's site search** (`www.pa.gov/search`, status 200, an HTML page titled "Search | Commonwealth of Pennsylvania"; checked 2026-12-16). This is why scripts got a web page; the two PSERS search samples of 2026-12-07 are that page. The library uses archive copies.
- **WSIB's 4Q2002 PDF from the records request is byte-identical** to the archive copy of `ir123102.pdf` (captured 2016): WSIB sent the file it had posted in 2003.
- **Recheck 2026-12-16** (library client name): one entry page and one file per source; every file compared has the manifest's SHA-256, except SERS 1999 (above). Gone: WSIB's old folder `financial/pdfs/quarterly/` (404) and `publicplansdata.org/reports/` (404).
- **Client names.** The generic name `fund-library/0.1 (academic research on public pension records)` is used from 2026-12-10. On 2026-12-07 `fetch_wsib.py` and most typed commands sent curl's default name, `fetch_vc_public.py` sent `Fundwise public-source research`, and 8 exploratory commands sent `Mozilla/5.0` (CalSTRS, WSIB, Oregon, LACERA, Rhode Island, TCDRS, LACERS, SERS, PSERS, sec.gov). Use the generic name from now on.
- **Search counts.** 58 web searches and 8 page reads in six rounds (7, 10 and 15 December). Round 2b (another AI, 2026-12-07) left no query log; its folder manifests give address and date per file.

### Next steps for the library

0. Done 2026-12-12: venture test repeated with WSIB's reports ([results](../venture/wsib_venture_test.md)). What would help most now: more venture funds of vintages 1985–1996 with regular reports, not more funds after 1996. New York's answer of 2026-12-23 adds few of them: 15 venture partnerships begun by 1996, first seen with flows in March 1996, without IRRs (section 8).
1. Find and fetch the 2012–2015 CalPERS table (address above) and the fund-of-funds pages.
2. Review the 95 candidate links (Minnesota scan splits; PSERS parallel vehicles such as Bridgepoint Europe III A vs CalPERS's III 'D').
3. Add Oregon (quarterly PDFs 2021–2026 keep finished funds at zero NAV) and the remaining UC dates (about 30).
4. Export the combined fund panel in the cash-flow format of `helper/public_cf_engine.R`.
5. Flag sales without a commitment drop (PSERS: NAV to zero with a matching distribution).
6. SERS 1987–1995 asset lists: per-partnership values (1995 PDF p. 18) as NAV for the early tables.

## 8. Target registry (from 2026-12-10)

[`fund_library/registry/targets.csv`](../../../../fund_library/registry/targets.csv) has one row per investor that may hold per-fund records: every state, key cities and university funds (72 rows). Each row says whether the investor held venture funds before 1997, the earliest per-fund table online, its format and fields (S start, V vintage, C commitment, P paid-in, D distributed, N NAV, I IRR, M multiple), where it is, who may file a records request, status, priority, the next step, and the file that shows it (evidence, with page). `python3 -m fund_library targets` checks the file and prints status by priority.

Priority A: helps the venture funds of 1985–1996 directly, either with per-fund records from 2000 or earlier (online, or by a request we may file), or with final results of funds whose early reports another investor supplies. B: records after 2000 only, or doubtful. C: little private equity, no per-fund flows, or no right to ask.

### First sweep, 2026-12-10

- **Archive of old annual reports.** publicplansdata.org no longer serves its report PDFs (404), but the Internet Archive kept about 5,800 of them (captured 2022): `https://web.archive.org/web/2022/https://publicplansdata.org/reports/<ST>_<PLAN>_CAFR_<YYYY>_<id>.pdf`. Annual reports before 2001 are there only for Illinois (SERS, SURS, TRS, IMRF), Ohio (PERS, Police & Fire, SERS, STRS) and Pennsylvania (SERS, PSERS, Municipal); all other plans start in 2001. Many are image scans.
- **Pennsylvania SERS, 1992–1995: per-fund venture tables.** Each annual report has the table "Venture Capital Committed, Drawn and Distributed": first funding date, commitment, drawn and distributions per partnership (20 rows in 1992, 23 in 1993 and 1994, 28 in 1995; PDF pages 23, 16, 29 and 33). From 1993 the same table covers the alternative investments (buyout). The 1995 asset list also values each partnership (estimates, PDF p. 18). Before 1992 there are only totals and manager lists (1987 with a value per partnership, apparently at cost). The 1996–1998 reports are neither in the archive nor on the SERS site. OCR traps: "TDH-11" is TDH-II, "PIA Fund" is the P/A Fund. "CEO Venture Fund-S" ($1m, 1987) is **not** shown to be PSERS's "CEO Venture Fund I" (DPI 1.26 in SERS 2004 vs 1.10 final in PSERS; corrected 2026-12-10). Loaded on 2026-12-10 (section 7).
- **PSERS: final results of 36 funds of vintages 1985–1996.** The archived report "PSERS PE VC PD Data as of 12/31/2013" lists about 210 partnerships with vintage, commitment, contributions, distributions, value, IRR and multiple, finished funds included: 36 of vintages 1985–1996, 22 of them venture. Eleven are in the SERS tables and now linked (section 7: APA/Fostin I, CEO II, Edison III, Genesis Seed, Grotech IV, Keystone IV, Landmark Equity IV and V, NEPA I and II, P/A Fund), so SERS gives the early path and PSERS the end. The archive has 38 quarterly reports from 2013-12 to 2023-09 (no 2015-06 or 2021-06), plus 10 private credit schedules from 2021-03, all loaded; the PSERS site returns a web page instead of the PDF to scripts. The PSERS annual reports of 1990, 1995 and 1999 list advisors and totals only. Pennsylvania answers requests only from US residents.
- **New York State Common Retirement Fund: partnership lists from 2005.** Archived scans "Alternative Investment Assets as of March 31" (2005 and 2006; the 2003 list is linked from the archived page but was not captured) give inception date, contributions, distributions, remaining value and total value per partnership, no commitment. The 2005 list has about 160 partnerships, 37 begun 1985–1996: mostly buyout (KKR 1987 and 1996, Warburg Pincus, Kelso, Blackstone, Hellman & Friedman), venture Menlo VI, Healthcare Ventures II and III, Warburg Pincus Ventures, TA/Advent VIII. New York's FOIL is open to any person (verified 2026-12-10 in the statute, section 4), so a request for the same list as of March 1995–2004 is the most promising new request. It goes to the Comptroller's records access officer (foil@osc.ny.gov, [2 NYCRR 110.3](https://www.law.cornell.edu/regulations/new-york/2-NYCRR-110.3)); copies cost 25 cents a page. Risks: the exception for commercial information whose release would cause substantial competitive injury (§ 87(2)(d)), and lists from 1995–2004 may no longer be kept. KKR caveat from section 7 applies. **Update 2026-12-24:** all lists 1995–2026 read and loaded ("New York answer" below).
- **Downgraded:** Ohio PERS (private equity $24.5m in June 2003, a program still being built); Kansas (direct placements in the 1980s, fund commitments from vintage 1997; press only, not checked in files). Illinois TRS, SURS and SERS and Ohio STRS, SERS and Police & Fire: their 1990s annual reports show totals and manager names only, so only a request could give per-fund history (Ohio Police & Fire names five venture partnerships in 1995).
- **Still unchecked, priority A:** Michigan (no per-fund file before 2006 in the archive of michigan.gov/treasury), University of Michigan (a 2023 records release showed commitments only; check Michigan's law shielding venture data first).

### Second check, 2026-12-10: Iowa, Massachusetts, New York

- **Iowa (IPERS): nothing per fund online; a request is open to anyone.** The FY1999 and FY2001 annual reports (archived copies of the State Library's PDFs) give totals only: private equity/debt since 1986, $1.34bn committed to 67 partnerships by June 1999 and $2.27bn to 104 by June 2001, IRR since inception 16.3% (June 1999), managed by Pathway and Warburg Pincus. No partnership list. FY2000, 2002 and 2003 were not opened (the archive refused the lookups; publications.iowa.gov refuses access from here). Iowa Code § 22.2 gives "every person" the right to copy public records, but [§ 97B.17(2)(e)](https://www.legis.iowa.gov/docs/code/97B.17.pdf) takes IPERS records with "financial or commercial information that relates to the investment of retirement system funds" out of public access if disclosure "could result in a loss" to IPERS or to the provider. A request should argue that funds of 1986–1996 are long finished. Requests go through Iowa's portal (iowaopenrecords.nextrequest.com). Status `to_request`, weaker than Massachusetts.
- **Massachusetts (PRIM): nothing per fund online; a request is open to anyone.** The 2004 release on PRIM's 103 venture funds of 1986–1998 is known only from the press (PlanSponsor, 2004). PRIT's annual reports (FY2005, FY2012) list managers without figures, and the archived PRIM website of 2003–2007 has no per-fund page. The Secretary of the Commonwealth's guide (2022) accepts "any person or entity" and lists no exemption for investment data. Status `to_request`: ask for the 2004 release and yearly paid-in and distributions per fund. **Requested 2026-12-10; answered 2026-12-16: no responsive records** (section 8, "PRIM answer"); status now `rejected`.
- **New York:** FOIL open to any person, verified in the statute (section 4). The request for the March 1995–2004 lists is ready to draft. **Requested 2026-12-10; answered 2026-12-23** ("New York answer" below); loaded 2026-12-24, status `in_library`.
- New registry status `to_request`: checked, nothing per fund online, but a request we may file could give it.

Downloaded files are in `fund_library/data/raw/ppd/`, `raw/pa_psers/`, `raw/nys_common/` and `raw/ma_prim/` (git-ignored).

### IPERS answer, 2026-12-15 (Iowa request 26-5797)

IPERS sent one Excel file through Iowa's portal: `IPERS PMP Commitment Summary 2013-current.xlsx` (3.7 MB, SHA-256 `ad4270eb0a0b496e…`), saved in `fund_library/data/requests/ipers/` (git-ignored). **IPERS closed the request on 2026-12-15 as "Fulfilled": "We released all of the requested documents."** So IPERS considers the request answered, although distributions, values and returns are missing; anything more needs a new message or a new request. The full portal timeline was read on 2026-12-15: IPERS offered records from 2Q2013 on 2026-12-10 (portal time); the author accepted on 2026-12-11 and asked three questions (do the 2Q2013 figures run since inception, are liquidated partnerships included, do earlier records exist in another form). **IPERS answered none of the three and cited no exemption.** It released the file on 2026-12-15 with the message "All documents responsive to your request are provided" and closed the request four minutes later.

**What the file holds.** 53 sheets, one per quarter end from 2Q2013 to 2Q2026. Each lists every private equity partnership IPERS has committed to since 1985, finished ones included: 269 partnerships of vintages 1985–2014 (43 of 1985–1996, 75 up to 1999), plus one row for Pathway Private Equity Fund XXV (PPEF XXV), the single account through which all commitments since 2014 run ($9.44bn committed, $7.60bn paid in by 2Q2026; the underlying funds are not shown). From 2014 the sheets also list real estate debt, later private credit (25 rows in 2Q2026) and real assets (5 rows).

Fields: short partnership name, commitment date (sheets up to 2Q2024), vintage year (from 1Q2014), commitment and cumulative contributions, in dollars. **No distributions, no net asset value, no IRR or multiple, no strategy label.**

**Asked for and missing.** The request asked for yearly contributions and distributions, NAV and final IRR and multiple of the partnerships committed 1985–1996. The file gives only paid-in since inception, and only at quarter ends from 2Q2013. The 43 partnerships of 1985–1996 were fully paid in by then, so for them the file gives commitment, commitment date and total paid-in, nothing on timing or returns.

**Use for the paper: none.** Cash-flow pricing needs distributions, so the file can neither be a pricing sample nor fill WSIB's early vintages. What it does add:

- A complete list of IPERS's partnerships 1985–2014 with vintage, commitment date and commitment, to target requests and to link with other investors (for example the KKR 1986, 1987, 1993 and 1996 "IPERS" vehicles, Menlo, WCAS, TA/Advent, Summit, InterWest).
- Quarterly capital calls 2Q2013–2Q2026: 134 partnerships paid in more at the end than at their first listing, $1.62bn in all, 78% of it in vintages 2011–2014. None of vintage 1998 or earlier.

**Traps for a loader** (none written yet; the counts above come from a check run on 2026-12-15):

1. **Dates.** The workbook uses Excel's 1904 date system. Up to 2Q2022 the commitment dates are right in that system. From 3Q2022 to 2Q2024 the cells hold serial numbers 1,462 larger, so Excel shows them four years and one day late; read those in the 1900 system. 2Q2022 shows old and new serials side by side in a second copy of the table (columns H–N). After this correction the commitment year equals the vintage year or the year before in 95% of rows and the year after in 3%. Secondary purchases carry the purchase date (11–12 years after vintage). One date reads 1905.
2. **Columns move.** Headers span two rows ("Commitment / Date", "Vintage / Year", "Commitment / Amount", "Cumulative / Contributions"), the table starts in row 4, 5 or 6 and has four to six columns. Map columns by header text.
3. **Renamed partnerships.** 21 renames between quarters, each matched on unchanged commitment and paid-in (for example Trident VI (Stone Point) → Stone Point VI, Matrix III → Matrix Partners III, Exponent Partners → Exponent I). "Centerbridge CP" means Fund II in 3Q–4Q2021 and Fund I in 1Q2023–4Q2024. After linking, all 269 partnerships are listed from 2Q2013 (262) or from 3Q/4Q2013 (7) to 2Q2026; none drops out.
4. **Temporary rows:** "H&F VI - SPV" (3Q2018–2Q2022), "SL SPV-2" (1Q2019–2Q2022) and "Warburg Post Distribution" (2Q2023 only). One stray cell in 3Q2022 holds all partnership names in one string.
5. **Two summary sheets.** 4Q2025 and 1Q2026 show the private equity program as two rows only, "Pathway - IPERS, 1985–2014" and PPEF XXV. Their 1985–2014 paid-in ($8,112m and $8,118m) is about $255m above the sum of the partnership rows in the neighbouring quarters ($7,857m in 3Q2025, $7,859m in 2Q2026), while commitments agree ($7,637m against $7,636m). Not explained. PPEF XXV's paid-in in 4Q2025 ($6,887m) is below 3Q2025 ($7,018m). Skip both sheets.
6. **Paid-in is not monotone:** 100 quarterly decreases in 45 partnerships (largest −$2.7m, Nordic VIII, 1Q2014), presumably returned capital. In 2Q2026 paid-in exceeds commitment for 90 of 269 partnerships (KKR 1987 IPERS: $328m on $307m).
7. **Commitments change** for 25 partnerships: 24 European funds shown in dollars (exchange rates), and GTCR XI.
8. In 2Q2026 one private credit row is named "f" (vintage 2019, $350m); 4Q2025 calls it "KKR". Cell notes explain commitment changes of private credit funds only.

**Possible next step (the author decides):** ask IPERS on the same request whether the same quarterly summary exists with cumulative distributions and market value per partnership from 2Q2013. That would give final multiples of the 43 partnerships of 1985–1996, as PSERS's final figures do, but still no timing before 2013.

### PRIM answer, 2026-12-16 (Massachusetts request of 2026-12-10)

PRIM's records access officer sent a short email with a one-page letter dated December 16, 2026 (`2083.pdf`, SHA-256 `b8b8b3a1…`, saved with the email in `fund_library/data/requests/ma_prim/`, git-ignored), four business days after the request. The letter restates both items of the request word for word (the 2004 release on the 103 venture partnerships of 1986–1998; per partnership committed 1986–1998 name, vintage, commitment, first call, yearly contributions and distributions, NAV, IRR and multiple) and answers: **"Please be advised that there are no records responsive to your request in PRIM's custody and control."**

- No exemption cited and no fee: PRIM says it holds nothing, not that it withholds something.
- Not said: whether the records were destroyed under a retention schedule, whether a consultant holds them, or whether later per-fund reports (the 2010 disclosure of 187 venture and buyout funds reported by Fortune) still list partnerships of 1986–1998.
- **Use for the paper: none.** Massachusetts gives nothing for the venture funds of 1985–1996. Registry row `rejected` (2026-12-16).

**Possible next step (the author decides):** ask the records access officer whether records were disposed of under a retention schedule, and which is the oldest per-partnership private equity performance report PRIM still holds. If that report still lists funds of 1986–1998 with cumulative figures, it would give final multiples, not timing.

### New York answer, 2026-12-23 (FOIL Request #2026-1289)

**The answer.** One-page letter, nine business days after the request, plus an email with a Google Drive link (open two weeks; everything is saved). From 2004 on, the letter points to the annual report and its Asset Listing, which report "at the fund level". Before 2004 "the data you seek was published in the Supplement to the Annual Report each year"; the supplements of 1995–2003 were sent. For years with fewer fields: "we have no further data responsive to your request". No fee, no exemption cited. Commitments per partnership, the optional wish, were not mentioned. Files: `fund_library/data/raw/nys_common/<year> Supplement.pdf` (1,126 scanned pages, 182 MB) and `fund_library/data/requests/ny_osc/` (both git-ignored); letter text and redacted image in the [FOIA record](foia_record/foia_record.pdf).

**What the lists hold** (as of 31 March, $ millions; committed capital only as a total by category):

| Year | Rows | Committed | Contributed | Distributed | Value | Fields per partnership |
|---|---:|---:|---:|---:|---:|---|
| 1995 | 45 | 2,614 | 1,885 | | | market value only |
| 1996 | 50 | 3,037 | 2,111 | 1,510 | 2,008 | contributed, value, total value |
| 1997 | 61 | 3,916 | 2,444 | 2,406 | 2,087 | same |
| 1998 | 72 | 5,424 | 2,778 | 2,941 | 2,640 | same |
| 1999 | 89 | 7,780 | 3,501 | 3,445 | 3,109 | same |
| 2000 | 115 | 10,711 | 6,096 | 4,632 | 6,109 | same |
| 2001 | 141 | 13,729 | 7,778 | 5,756 | 6,892 | start month, contributed, distributed, value, total |
| 2002 | 156 | 15,850 | 8,754 | 5,844 | 6,480 | same |
| 2003 | 162 | 16,637 | 10,024 | 6,557 | 6,396 | **list left out in print**, totals only |
| 2005 | 164 | | 12,201 | 9,316 | 8,064 | same as 2002, start day (found online 2026-12-10) |
| 2006 | 182 | | 14,682 | 11,637 | 9,747 | same |

Distributions of 1996–2000 are total value minus market value, as defined in print. March 2004 was asked for but not sent.

**Reader:** [`fund_library/adapters/nys_crf.py`](../../../../fund_library/adapters/nys_crf.py). It reads the scans, links partnerships across renames and, with [`nys_listings.py`](../../../../fund_library/adapters/nys_listings.py), returns all 32 lists; part of the library build since 2026-12-24. Checks of the first ten lists:
- All 111 printed column totals of 1995–2002 matched within $2; row counts equal the printed summary in 1996–2002 (1995: 45 rows, summary says 47).
- Distributions plus value equal total value in 642 of 643 rows of 2001–2006. Exception: a misprint, Colony Investors III in 2002 ($629,511).
- Six cells corrected from the page image. Three misprints of 1996 corrected by comparison with 1997: total values of two Equitable funds swapped, Hellman & Friedman III printed as a second "II".
- Contributions fall in 18 of 795 yearly steps, distributions in 6 (by more than $60,000); 8 and 6 of these between 2000 and 2001, when the layout changed.
- Against WSIB and CalPERS at the same date, without KKR (185 pairs, 76 funds): median DPI gap 0.001, 71% within 0.02. KKR differs, as always (section 7).

**Partnerships by inception:**

| Inception | Buyout | Venture | Special | International | Real estate | No label | All | First flows within two years |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| no date, listed in 1995 | 6 | 4 | 3 | 0 | 0 | 0 | 13 | – |
| 1983–1989 | 6 | 6 | 2 | 0 | 0 | 0 | 14 | 0 |
| 1990–1994 | 8 | 3 | 6 | 0 | 0 | 0 | 17 | 5 |
| 1995–1997 | 14 | 2 | 5 | 5 | 10 | 0 | 36 | 26 |
| 1998–2000 | 23 | 15 | 14 | 8 | 7 | 0 | 67 | 66 |
| 2001–2003 | 4 | 3 | 11 | 4 | 3 | 17 | 42 | 33 |
| 2004–2006 | 0 | 0 | 0 | 0 | 0 | 45 | 45 | 45 |
| all | 61 | 33 | 41 | 17 | 20 | 62 | 234 | 175 |

The two tables above describe the first ten lists. In the library the rows of 1995 and 1996 are one lower each (one Forstmann Little fund has two rows).

**Asset listings 2003–2026 (downloaded and loaded 2026-12-24).** 24 files, 40 MB, from the Internet Archive, because the live site refuses scripts (403). In `fund_library/data/raw/nys_common/asset_listings/`; addresses and captures in `adapters/nys_listings.py` and the manifest.
- **Seven copies at the new address are cut off at exactly 1 MiB** (2005, 2006, 2007, 2010, 2012, 2015, 2017). The older address `osc.state.ny.us/retire/word_and_pdf_documents/publications/cafr/asset_listings_<YY>.pdf` has complete copies. Always check for `%%EOF`.
- 2005–2007 are scans; all others have a text layer. The 2003 web supplement holds the list that the printed one leaves out.
- Fields: inception date, contributions, distributions, value, total value; **commitment from 2007**. Never an IRR.
- Categories (venture, corporate finance, special situations, international) end with 2004. After that one alphabetical private equity list, later joined by opportunistic funds, real assets and credit.

Partnerships per list: 1995 44, 1996 49, 1997 61, 1998 72, 1999 89, 2000 115, 2001 141, 2002 156, 2003 139, 2004 150, 2005 164, 2006 182, 2007 189, 2008 210, 2009 220, 2010 226, 2011 234, 2012 249, 2013 256, 2014 270, 2015 289, 2016 314, 2017 318, 2018 340, 2019 367, 2020 389, 2021 416, 2022 459, 2023 496, 2024 529, 2025 575, 2026 593. On 2026-03-31: $130.2bn committed, 109.1 paid in, 82.3 distributed, 78.0 value.

**Checks of the full series**
- Text lists: 299 of 301 printed column totals matched within $5. The other two are one cause: the 2023 opportunistic total leaves out AC Side Fund III. Scans: all 124 totals within $2.
- 2005 and 2006 read twice from different copies: 339 partnerships, no difference in any column.
- Same fund, same date, without KKR: 892 pairs with CalPERS (median DPI gap 0.008), 1,058 with WSIB (0.006), 250 with PSERS (0.014).

**Misprints in the state's own lists.** 102 of 8,301 rows contradict the years before and after; flagged `out of line` (check `out_of_line`), left out of the panels, kept in the table. Most are amounts printed in the row of a sister fund:
- **2025 credit list (25 rows):** contributions and distributions sit two rows too low from Bridgepoint Credit Empire to ESC Sustainable Solutions, and are rotated among the Blackstone Tactical Opportunities funds.
- 2019: HarbourVest VI and VII swapped, Performance Venture Capital I and II, EQT V and VII distributions. 2020 and 2022: PEG Pooled Corporate Finance shows the Direct fund's amounts. 2017: Fairview Ventures I shows Fairview Capital's. 2013: zero contributions for Blackstone VI, SAIF IV, Pioneer B.
- 2007: values of the J.P. Morgan venture funds in the wrong rows; corrected in `FIXES`.
- Printed totals of 2023 (private equity, real assets) and 2025 (credit) have commitment and paid-in swapped.
- After the flags about 51 of 7,317 yearly steps still show contributions falling by more than 5%, 17 of them in 2012, where the lower level lasts (a restatement).

**Partnerships by inception, all 32 lists.** "From the start": contributions within one year of inception. "Over": gone from the 2026 list, or value below 5% of total value.

| Inception | All | From the start | of these over |
|---|---:|---:|---:|
| to 1989 | 14 | 0 | 0 |
| 1990–1994 | 17 | 0 | 0 |
| 1995–1999 | 81 | 62 | 62 |
| 2000–2004 | 82 | 74 | 73 |
| 2005–2009 | 96 | 79 | 67 |
| 2010–2014 | 85 | 81 | 35 |
| 2015–2019 | 164 | 155 | 7 |
| 2020–2026 | 296 | 264 | 5 |
| no date | 13 | – | – |
| all | 848 | 715 | 249 |

**Linking.** 251 partnerships are also held by another investor in the library (CalPERS 161, WSIB 115, PSERS 45, Minnesota 39, SERS 13, UC 4), 597 only by New York. Parallel vehicles (Apax IV vs IV-A, Bridgepoint, TA XII-A, Vista VII-Z, Blackstone Tactical Opportunities N vs C) are kept apart as elsewhere, in `curation/not_linked.csv` with their DPI gaps, so the 597 include some funds the library knows through a sister vehicle.

**What it means.**
- New York is the second source, next to WSIB, that follows many funds from the 1990s to 2026 with paid-in, distributions and value: yearly from 1996 (WSIB: quarterly).
- Best for vintages 1995–2009: 215 partnerships followed from the start, 202 of them over. This is where WSIB alone is thin (1995–2002).
- Weak points: flows known to the year, no IRR to check them, no strategy label after 2004 (of the 715, New York itself labels 23 venture and 47 corporate finance). With the labels of other investors 300 of the 848 have one: 145 buyout, 43 venture.
- Little for old venture: 15 venture partnerships begun by 1996, 13 already running in March 1996.
- No estimate was run.

**Traps.**
- Market values may be three months old: from 1998 to 2002 they fit WSIB's December report better than its March report (2001 and 2002: median gap in value over paid-in 0.016 and 0.012 against 0.074 and 0.033), while distributions fit March. In 2005 March fits better. Not tested for later years.
- Start dates of the 2002 list are often months later than in 2001 and 2005. Use 2005/2006 (day), then 2001.
- Commitments of euro funds change with the exchange rate.
- Finished partnerships drop off the list, so the last row is often not the final value.
- The lists also hold lines that are not partnerships (accruals, stock received, NY Business Development Corporation notes, Franklin Resources). Hedge fund lists (value only) are not loaded. Opportunistic real estate is listed in 2000–2002 only.
- Each supplement prints fees paid per partnership or manager (PDF pages 103, 109, 128, 133, 135, 148, 135, 134, 73 for 1995–2003). Not extracted.

### Next steps for the registry

1. ~~Adapters for the SERS 1992–1995 tables and the PSERS quarterly reports; link the shared Pennsylvania funds.~~ Done 2026-12-10 (section 7).
2. ~~New York: draft the FOIL request; load the lists.~~ Done 2026-12-24: all 32 lists 1995–2026 are in the library. **Next: repeat the buyout and venture tests with New York's funds.** The lists after 2004 name no strategy, so labels come first: 300 of the 848 partnerships have one today, from New York's early lists or from another investor (145 buyout, 43 venture); 548 have none.
3. ~~Iowa's 1999 report and the Massachusetts 2004 release.~~ Done 2026-12-10: both need records requests (above).
4. ~~Records requests to New York, Massachusetts PRIM and Iowa IPERS.~~ Sent by the author on 2026-12-10 (drafts in `fund_library/data/requests/`, git-ignored because they hold the sender's address); registry rows set to `requested`. Replies due: New York acknowledgment within 5 business days (2026-12-17), Massachusetts within 10 business days (about 2026-12-24), Iowa without a fixed date. **Iowa replied on 2026-12-10, portal time (2026-12-11 in Munich)** (portal message): IPERS "can provide this information from 2Q2013", nothing earlier offered. Answer drafted the same day: accept, and ask whether the 2Q2013 figures run since inception (older partnerships included) and whether earlier records exist in any other form. Save answers next to the drafts. Then the priority-B rows. **IPERS delivered on 2026-12-15** (above): commitments and paid-in from 2Q2013 only; registry row set to `partial`. **PRIM answered on 2026-12-16** (above): no responsive records; registry row set to `rejected`. **New York acknowledged on 2026-12-17** (above): FOIL Request #2026-1289; determination or a date due within twenty business days (about 2027-01-19). **New York answered on 2026-12-23** (above): supplements 1995–2003; registry row set to `usable`, and to `in_library` on 2026-12-24 after the listings were loaded.
