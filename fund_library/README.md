# Fund library: public records of private capital funds

A Python pipeline that collects what public investors (state pensions,
university endowments) publish about their private equity and venture fund
stakes, and turns it into one checked, linked table.

- One **observation** is what one investor reports about its stake in one fund
  at one date: cumulative paid-in, distributed, NAV, commitment, IRR.
- One **position** is one investor's stake in one fund over time.
- One **fund** links the positions of all investors in the same fund.

Every investor in a fund gets nearly the same cash flows per dollar, so a fund
held by several investors counts once, and their reports fill each other's
gaps (earlier first reports, later last reports).

Only public records are stored. Licensed data (Preqin, PitchBook) never goes
in here.

The whole search so far (online collection, records requests and answers,
summary statistics of this library) is written up in
[`foia_record.pdf`](../r_project/empirical/public/sources/foia_record/foia_record.pdf),
with its LaTeX source in the same folder. The running log of findings is
[`sources/README.md`](../r_project/empirical/public/sources/README.md).

## Commands

Run from the repo root:

```bash
python3 -m fund_library all
```

| Step | What it does | Writes to `data/tables/` |
|---|---|---|
| `fetch calpers` | Lists Internet Archive captures of the CalPERS fund table and downloads one per quarter, then probes gaps (about 5 minutes) | `data/raw/calpers/` |
| `fetch pa_sers` | Downloads the four SERS annual reports 1992-1995 (archive copies of publicplansdata.org files) | `data/raw/pa_sers/` |
| `fetch pa_psers` | Downloads the archived PSERS quarterly fund reports 2013-12 to 2023-09 (48 files, about 10 minutes); a rerun fetches only what is missing | `data/raw/pa_psers/` |
| `fetch nys_common` | Downloads New York's Asset Listings 2004-2026 and the 2003 web supplement (24 files, 40 MB, archive copies); a rerun fetches only what is missing. The supplements 1995-2002 came by records request | `data/raw/nys_common/asset_listings/` |
| `fetch wsib_early` | Unpacks the WSIB reports 4Q95-4Q02 from the zip files in `data/requests/wsib/` (received by records request, not online) | `data/raw/wsib/` |
| `ingest` | Runs every adapter | `observations`, `documents` |
| `check` | Accounting checks; flags only, changes nothing | `checks` |
| `link` | Builds positions, links them into funds, lists doubtful links | `positions`, `funds`, `link_candidates` |
| `build` | Amounts per dollar committed, agreement between investors, combined fund panel | `per_dollar`, `agreement`, `fund_panel` |
| `all` | `ingest`, `check`, `link`, `build` (about 100 seconds; the first run on a new machine also recognises all scans) | |
| `status` | Counts per source and per strategy | |
| `targets` | Checks `registry/targets.csv` and prints status by priority and the unchecked priority-A investors | |

Each table is written as Parquet and, except `per_dollar`, as CSV.

Python 3.11 with pandas, pyarrow, requests, beautifulsoup4 and lxml.

Scanned reports: use the text recognition in
`r_project/empirical/public/sources/ocr_pdf.swift` (macOS Vision, nothing to
install; usage in its header). It reads old scans far better than their text
layer and prints one table row per line, cells separated by ` | `. For
tilted scans, `ocr.py` calls it with `--tsv` (one cell per line with its box),
estimates the tilt and rebuilds the rows; it compiles the tool into
`data/bin/` and caches each page's cells in `data/ocr/`. `ocr.band_cells` reads a
page in enlarged strips, which helps with small print; `adapters/wsib_early.py`
combines several such readings and keeps the values that add up. An adapter that reads
a scan checks every column against the printed totals (see
`adapters/pa_sers_early.py`).

## Layout

| Path | Tracked | Content |
|---|---|---|
| `__main__.py` | yes | command line |
| `config.py` | yes | paths, download pause and client name |
| `schema.py` | yes | columns of `observations` and `documents` |
| `adapters/` | yes | one loader per source: returns observations and their documents |
| `names.py` | yes | fund name to match key (`Austin Ventures IV, L.P.` -> `austin4`) |
| `ocr.py` | yes | text recognition of scanned pages with tilt correction (macOS only) |
| `strategy.py` | yes | printed strategy labels to classes |
| `checks.py`, `link.py`, `build.py` | yes | the steps above |
| `registry/sources.csv` | yes | one row per source: investor, law, coverage, fields, status |
| `registry/targets.csv`, `targets.py` | yes | candidate investors not yet loaded: what is online, who may file a records request, status, priority, next step, and the file that shows it |
| `curation/links.csv` | yes | hand-checked links: position -> fund id, with the evidence |
| `curation/not_linked.csv` | yes | pairs checked and kept apart, with the reason |
| `data/` | **no** | raw downloads (`raw/<source_id>/`), records requests and replies (`requests/`), built tables (`tables/`), OCR cache (`ocr/`) and the compiled OCR tool (`bin/`) |

Sources parsed before this library existed (WSIB, Minnesota, SERS, UC) stay
where they are, in `r_project/empirical/data_in/public_datasets/`. Their
adapters (`adapters/legacy.py`) read the parser outputs in place. The WSIB
reports of 1995-2002 came later, by records request: `adapters/wsib_early.py`,
same `source_id` and position keys.

New York State (`source_id` `nys_common`) needs two files: `adapters/nys_listings.py`
downloads the yearly asset listings and reads those with a text layer;
`adapters/nys_crf.py` reads the scans (1995-2002, 2005-2007), follows each
partnership across renames and returns all 32 lists. Both have a `check()` against
the printed totals. The state's lists hold misprints, mostly rows shifted or
swapped between sister funds; `out_of_line()` flags rows that contradict the years
before and after. Findings: `r_project/empirical/public/sources/README.md`, section 8.

## Tables

`observations`: obs_id, source_id, doc_id, page, as_of, position_key, name
(as printed), section, strategy_raw, start, vintage, commitment, paid_in,
unfunded, distributed, nav, total_value, irr (percent), multiple, currency,
flags. Amounts in US dollars.

`documents`: doc_id, source_id, as_of, url, archive_url, retrieved_at, path
(from the repo root), bytes, sha256, kind, parser. Every observation points to
one document.

`checks`: obs_id, check, severity (error, warn, info), detail. Observations
with an error (negative paid-in, amounts above 20 billion dollars, WSIB's
September 2002 report on another basis, New York rows flagged `out_of_line`) stay in
`observations` but are left out of the panels, and so do a stake's reports
from a sale on (`stake_sale`: commitment below 90% of the last report and
set to zero, or cash out up by 15% of the old commitment within two
quarters; the investor's cash out then includes the sale price). Other
commitment drops (exchange rates, released commitments) are only noted.

`positions`: source_id, position_key, printed names, match key, start year
(most common printed year), commitment, strategy, first and last date, fund_id,
link_method (match key, single source, curated).

`funds`: fund_id, name (best printed name), vintage (earliest start year of
its positions), strategy (most common class), sources, first and last date.

`agreement`: pairs of investors reporting the same fund at the same date, with
the differences in paid-in, distributed and NAV per dollar committed (pic,
dic, nic), DPI, RVPI and IRR.

`fund_panel`: one series per fund. The primary position is the one with the
earliest first report; other investors' reports are added only before its
first or after its last report. Columns pic, dic, nic per dollar committed.

## Rules

1. Raw files are never edited. Each download is recorded with its address,
   archive address, date and SHA-256.
2. Fixes go into `curation/` with the page or numbers that justify them.
3. Links are automatic only on equal match keys with start years at most two
   years apart. Parallel vehicles (GPE VI vs GPE VI-A) and feeder funds stay
   apart. `link_candidates` lists blocked and near matches for review; record
   each decision in `links.csv` or `not_linked.csv`.
4. Downloads go one at a time with a pause and a generic client name, without
   personal details. Do not bypass logins, paywalls or CAPTCHAs.
5. Findings about sources (what exists, what failed) go into
   `r_project/empirical/public/sources/README.md`.

## Adding a source

1. Add a row to `registry/sources.csv`.
2. Write `adapters/<source>.py` with `load()` returning
   `(observations, documents)` conformed to `schema.py`, and, if it
   downloads, a `fetch()` that saves into `data/raw/<source_id>/`.
3. Register it in `adapters()` in `__main__.py`, run `all`, and review
   `checks`, `link_candidates` and `agreement`.

## State on 2026-12-24

Seven investors, 67,748 observations, 3,582 stakes, 2,856 funds (435 held by two or
more investors), 307 documents.

See the section "Fund library" in
`r_project/empirical/public/sources/README.md` for counts and findings.
