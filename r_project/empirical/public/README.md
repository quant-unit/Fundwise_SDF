# Public cash-flow datasets

One folder per dataset. Raw and fund-level files are git-ignored in `empirical/data_in/public_datasets/`;
only code, notes and aggregate results are tracked.

| Folder | Dataset | Status | Results |
|---|---|---|---|
| [`wsib/`](wsib) | Private equity funds of the Washington State Investment Board, buyout vintages 1995–2015 | **In the paper:** additional results, S.9 | `results/figures_public_wsib/` |
| [`insurance/`](insurance) | US insurance claims (CAS / NAIC Schedule P), 1988–2007 | **In the paper:** additional results, S.8 | `results/figures_public_cas/` |
| [`french/`](french) | 49 industry portfolios turned into pseudo-funds with known beta | Check of the method, not in the paper | `results/figures_public_french/` |
| [`venture/`](venture) | Venture funds of WSIB, Pennsylvania SERS and Minnesota, vintages 1981–2008 | Supports the Preqin venture estimate but is too imprecise to replace it, not in the paper: [`wsib_venture_test.md`](venture/wsib_venture_test.md) (2026-12-12), [`pilot_results.md`](venture/pilot_results.md) (2026-12-07) | `results/figures_public_vc/` |
| [`bondora/`](bondora) | European consumer loans, 2009–2019 | Tested and rejected: [`BONDORA_NOTES.md`](bondora/BONDORA_NOTES.md) | `results/figures_public_bondora/` |
| [`cmbs/`](cmbs) | US commercial mortgages (SEC filings) | Download script only | – |

| Document | Content |
|---|---|
| [`sources/README.md`](sources/README.md) | Every public private equity and venture source checked, what was rejected, open requests |
| [`RAW_DATA.md`](RAW_DATA.md) | All downloaded raw data: content, source, gaps, privacy |
| [`ADDING_A_DATASET.md`](ADDING_A_DATASET.md) | Data format, estimation engine, steps for a new dataset |

## Run

From `r_project/`. Run times are from the author's machine.

```bash
export LANG=en_US.UTF-8

# WSIB (about 10 minutes after the download)
python3 empirical/public/wsib/fetch_wsib.py            # downloads the reports
python3 empirical/public/wsib/parse_wsib.py            # about 2 minutes
(cd .. && python3 -m fund_library all)                 # reports 1995-2002, received by records request, not online
Rscript empirical/public/wsib/prep_wsib.R
Rscript empirical/public/wsib/match_wsib_preqin.R      # needs the licensed Preqin export
Rscript empirical/public/wsib/run_wsib_benchmark.R     # skips the Preqin comparison without it

# Insurance (about 3 minutes)
Rscript empirical/public/insurance/prep_cas_schedule_p.R
Rscript empirical/public/insurance/run_cas_benchmark.R

# French pseudo-funds (about 55 minutes)
Rscript empirical/public/french/run_french_pseudo_funds.R

# Venture pilot (under a minute once the text recognition is done; text recognition needs macOS)
python3 empirical/public/venture/fetch_vc_public.py
python3 empirical/public/venture/parse_vc_public.py --ocr
Rscript empirical/public/venture/prep_vc_public.R
Rscript empirical/public/venture/run_vc_public.R

# Venture test with WSIB 1995–2002 (about 10 minutes; needs the venture pilot and the WSIB records in fund_library/data/)
(cd .. && python3 -m fund_library all)
Rscript empirical/public/venture/prep_vc_wsib.R
Rscript empirical/public/venture/run_vc_wsib.R         # skips the Preqin comparison without the licensed file

# Bondora (about 13 minutes)
Rscript empirical/public/bondora/prep_bondora.R
Rscript empirical/public/bondora/run_bondora_benchmark.R
```
