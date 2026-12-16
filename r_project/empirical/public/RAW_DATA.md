# Raw public data

Everything in `empirical/data_in/public_datasets/`, downloaded from 2026-12-06 on. The folder is git-ignored.

**Privacy.** Do not commit or share `bondora_repayments/`, `prosper_p2p/`, `sba_7a/` or `sba_504/`: they hold data on single
borrowers. Share links, scripts and aggregate results instead.

## Private equity and venture capital

| Folder | Content | Source |
|---|---|---|
| `wsib_pe` | Quarterly reports of the Washington State Investment Board 2002–2026 (`raw/`), parsed tables, prepared flows | `wsib/fetch_wsib.py`; links in `sources.csv` |
| `vc_public` | Pennsylvania SERS annual reports 1999–2017 and Minnesota board packets 1986–2017 (`raw/`), recognized text (`ocr/`), linked fund histories, flows | `venture/fetch_vc_public.py`; links in `sources.csv` |
| `fund_library/data/` (repo root, not in this folder) | WSIB quarterly reports 4Q95–4Q02, received by records request and not online; PSERS and CalPERS reports; built tables | [`fund_library/README.md`](../../../fund_library/README.md) |
| `pe_foia_scout` | Sample files from the source search (CalPERS, CalSTRS, LACERS, UC, SEC and others); `fetch_vc_public.py` and the UC final values use some of them | [`sources/README.md`](sources/README.md) |

Every private equity file above (and in `fund_library/data/`) is listed with its address, download date and SHA-256 in [`sources/foia_record/file_manifest.csv`](sources/foia_record/file_manifest.csv).

## Loans, insurance, real assets

| Folder | Asset class and coverage | Units and cohorts | Cash flows and gaps | Source |
|---|---|---|---|---|
| `bondora_repayments/` | European P2P unsecured consumer loans (EE, FI, ES, NL, SK; EUR; 2009–2024) | 435,334 loans total; **130,132 loans in 2009–2019** (11 annual / **44 quarterly cohorts**; `min n_v = 38`, `median = 1,713`); 2009–2016 is >98% resolved (`<2%` current). Avg payoff duration **1.4–2.2 yrs** | **Complete, exact dated transactions**: `LoanData.zip` (369 MB CSV) + **`RepaymentsData.zip`** (784 MB CSV, **7,936,785 dated payment rows**, 96.7% join overlap, €750.4M observed inflows). Zero imputation needed. | `https://files.bondora.com/marketing/media/LoanData.zip` and `RepaymentsData.zip` |
| `cas_schedule_p/` | U.S. P&C insurance underwriting / claim pools (6 lines: Personal Auto, Commercial Auto, Workers' Comp, Other Liability, Product Liability, Medical Malpractice; USD; 1988–2007) | **20 consecutive annual accident-year cohorts (1988–2007)** × 17–221 insurers/cohort depending on line; 10 annual development lags per insurer. Paid-loss duration **1.66 yrs** (Personal Auto) to **4.17 yrs** (MedMal) | **Complete 10-year realized paid losses** + earned premium at inception + lag-10 ending incurred/bulk reserve (direct analogue of Preqin terminal NAV: <1% tail in Auto, 5–15% in long-tail lines). Missing: underwriting expense ratio (acts like a constant fee/alpha wedge). Note: `1988–1997` files use line-suffixed headers (`CumPaidLoss_D`), `1998–2007` files use unsuffixed headers (`CumPaidLoss`). | `https://www.casact.org/publications-research/research/research-resources/loss-reserving-data-pulled-naic-schedule-p` |
| `sec_cmbs_absee/` | U.S. Commercial Real Estate whole mortgages inside SEC-registered conduit CMBS trusts (USD; 2017–2026) | 6 trusts across **2017–2021** (`WFCM_2017_RC1`, `CGCMT_2017_P7`, `WFCM_2018_C43`, `WFCM_2019_C49`, `WFCM_2020_C55`, `WFCM_2021_C59`): **407 parent CRE loans** ($5.51B original balance), **56,404 loan-months** through Dec 2026 across RT/OF/MF/LO/SS/MH/IN | **Exact monthly actual cash flows** directly from SEC EDGAR `Form ABS-EE` EX-102 XMLs (scheduled interest/principal, unscheduled principal/prepayments, yield maintenance, realized credit losses, plus property NOI & appraisals). Reusable script `cmbs/fetch_cmbs_absee.py` (set `SEC_USER_AGENT` first) scales to 39+ trusts. Caveat: Reg AB II starts Nov 2016 so 10-yr loans still carry large remaining balances (terminal NAV analogue); 5-yr CMBS or Auto ABS `ABS-EE` are fully liquidated. | SEC EDGAR (`https://data.sec.gov`, `https://www.sec.gov/Archives/edgar/data/...`) |
| `sodir_ncs_fields/` | Norwegian Continental Shelf offshore oil & gas fields (real-asset capital projects; NOK/USD; 1970–2026) | **142 offshore fields** (29 shut down / fully liquidated, 103 producing, 10 approved); **132 fields with BOTH historical annual CAPEX and production** across **47 first-CAPEX cohorts (1970–2023)**, **30 cohorts with `n_v >= 2`** (small `n_v = 2–6` per cohort!). Median production-weighted duration **6.6 yrs** (shut-down fields, range 2.6–14.6 yrs) | **Actual historical annual CAPEX** (`field_investment_yearly.csv`, 1970–2026) + **monthly & yearly oil/gas/NGL/condensate production** + remaining reserves & expected future CAPEX + FRED Brent crude (`1987–2026`), EU gas, USD/NOK (`1971–2026`). Missing: field-level OPEX and Norwegian petroleum tax (so yields gross pre-OPEX project cash flows unless benchmark NCS OPEX/boe is deducted). | Norwegian Offshore Directorate FactPages (`https://factpages.sodir.no/`) + FRED |
| `prosper_p2p/` | U.S. P2P consumer loans (USD; 2005–2014, spanning the 2008 GFC) | 113,937 loans total; **36,639 fully resolved loans in 2005–2010** (`99.5%–100%` resolved across ~21 quarterly cohorts; Net TVPI swings from `0.890` in 2007 to `1.122` in 2010) | Exact investor net cumulative cash flows (`LP_CustomerPayments`, `LP_ServiceFees`, `LP_CollectionFees`, `LP_NonPrincipalRecoverypayments`), origination date, closed date, rate, monthly payment, and default cycle number; monthly cash-flow timing is reconstructed from the fixed contractual schedule through `ClosedDate` / default cycle. | `https://s3.amazonaws.com/udacity-hosted-downloads/ud651/prosperLoanData.csv` |
| `sba_7a/` | U.S. SBA 7(a) small-business loans (USD; FY2010–FY2019 block + official data dictionary; FY1991–2026 available at source) | **545,751 small-business loans** across 10 FYs (2010–2019), **100.0% populated `InitialInterestRate`** (~21% fixed-rate, ~79% variable-rate), exact `FirstDisbursementDate`, `TermInMonths`, `PaidInFullDate`, `ChargeOffDate`, `GrossChargeOffAmount` | Summary event fields + fixed/variable rate & term (unlike SBA 504, `InitialInterestRate` is populated, enabling scheduled amortization reconstruction for fixed-rate term loans `FixedorVariableInterestInd == 'F' & RevolverStatus == '0'`). Missing: exact monthly curtailment/recovery ledger and variable-rate reset history; ~1–25% recent loans are still `EXEMPT` (active). | `https://data.sba.gov/dataset/7a-504-foia` |
| `freddie_mac_sample/` | U.S. Freddie Mac Single-Family 15/30-yr residential mortgages (schema sample: 2020Q1; full 1999–2022Q2 archive on Zenodo `8401978`) | Sample contains 9,572 loans (223,833 loan-months, 2020–2022Q3) from **1 quarter** (`V = 1`, schema/pipeline test only). Full Zenodo `8401978` (~31 GB) or Freddie Mac's free registered 50k/yr Standard Sample spans **24+ annual / 94+ quarterly cohorts (1999–2022+)** | **Exact monthly loan-level balance, coupon, zero-balance payoff/foreclosure code, net sale proceeds, MI/non-MI recoveries, expenses, modification costs, and actual loss**. Complete cash flows reconstruct directly from monthly UPB changes + coupon + liquidation proceeds/costs. | `https://github.com/akmalf/freddie-mac-sample` (derived from `https://zenodo.org/records/8401978` / Freddie Mac SFLLD) |

## Other datasets, validation and prices

| Folder | Content | Source | Missing for a net cash flow |
|---|---|---|---|
| `offshore_leases` | US Gulf of Mexico oil and gas leases: winning bonus bid, sale date, royalty rate, monthly production 1947-2026, wells with spud dates | https://www.data.boem.gov/Main/RawData.aspx | Drilling, platform, operating and abandonment costs; gas prices before 1976 |
| `commodity_prices` | WTI (1946-2026), Henry Hub (1997-2026), US wellhead gas (1976-2012), CPI | FRED; EIA series N9190US3 | |
| `french_validation` | 49 industry portfolios with and without dividends, market factor, 1926-2026 | https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html | Nothing: buy, collect dividends, sell gives exact cash flows with a beta known from returns |
| `whaling` | American whaling voyages: dates out and in, sperm oil, whale oil, bone, tonnage, losses (CC BY 4.0) | https://whalinghistory.org/participate/download/ | Outfitting costs, crew shares, product prices (Tower 1907, Starbuck) |
| `old_nyse` | Price-weighted NYSE index returns 1815-1925; annual series | https://som.yale.edu/centers/international-center-for-finance/data/historical-financial-research-data/new-york-exchange | Dividends and a short rate |
| `sba_504` | 230,665 US small-business loans FY1991-2026: amount, term, payoff and charge-off dates | https://data.sba.gov/dataset/7a-504-foia | Interest rates and recoveries, so payments cannot be rebuilt from this file |

`french_validation/checks/` holds the author's small check scripts on the pseudo-funds.

`cas_schedule_p`: the raw files have two breaks. `medmal` changes at accident year 2000 (looks like a switch from claims-made
to occurrence), and `wkcomp` premiums are corrupted in 2001. Only insurers with complete later filings are included.

Offshore notes: 29,679 issued leases have a bonus and sale date. Drop the six leases whose first output precedes
their sale date (reissued or consolidated numbers: G06766, G36945, G38002, G37175, G37176, G37456).
205 producing leases, with about 12% of output, have no matching bonus record.

## Factors

| Folder | Content | Coverage | Note | Source |
|---|---|---|---|---|
| `factors_extra/` | Auxiliary public pricing factors for non-US & credit datasets | Monthly series: Ken French **Europe 5 Factors** (`1990-07..2026-10`), FRED **USD/EUR FX** (`1999-01..2026-11`), **10Y Treasury yield** (`1953-04..2026-11`), **Moody's Baa–10Y spread** (`1953-04..2026-11`), **ICE BofA HY OAS** | Ready-to-merge public factor series supplementing `r_project/empirical/data_prepared_2026/{q_factors,ff5_factors,ff3_factors}.csv`. | Ken French Data Library + FRED |
