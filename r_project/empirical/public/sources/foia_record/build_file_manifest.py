"""Build file_manifest.csv: one row per file we downloaded or received.

Run from the repo root:  python3 -I r_project/empirical/public/sources/foia_record/build_file_manifest.py

The raw files themselves are git-ignored. This manifest is tracked so that
anyone can see where each file came from and check a copy against its
SHA-256. Sources of the address columns, in this order:

1. the fund library's document table (fund_library/data/tables/documents.parquet),
2. the folder manifests written by the scouts (pe_foia_scout/**/manifest.csv),
3. the CalPERS capture list (fund_library/data/raw/calpers/captures.csv),
4. KNOWN below: addresses recorded nowhere else, recovered on 2026-12-16
   from the session logs of 7, 10 and 12 December 2026,
5. the previous file_manifest.csv (so that a rebuild keeps them).

Hashes and sizes are always recomputed from the files on disk. A file that
is no longer on disk keeps its row from the previous manifest, marked
on_disk = no. retrieved_on comes from the library table where it has one,
otherwise from the file's modification date (to the day; copies made later
carry the copy date).

Received records (records requests) are listed by file name, size and hash
only; the correspondence notes in fund_library/data/requests/*.md are not
listed because they hold personal contact details.
"""
import csv
import datetime as dt
import hashlib
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[5]
OUT = Path(__file__).resolve().parent / "file_manifest.csv"
PUB = "r_project/empirical/data_in/public_datasets"
WA = "https://web.archive.org/web/{}id_/{}"

FOLDERS = [  # (folder, group); files under one folder share a group unless set below
    ("fund_library/data/raw", "library_extra"),
    (f"{PUB}/wsib_pe/raw", "library_extra"),
    (f"{PUB}/vc_public/raw", "library_extra"),
    (f"{PUB}/pe_foia_scout", "search_sample"),
    ("fund_library/data/requests", "request"),
]
EXTRA_FILES = [f"{PUB}/vc_public/mn_index.html"]
SKIP_NAMES = {"manifest.csv", ".DS_Store"}
SKIP_SUFFIX = {".md", ".part"}

REQ_WSIB = "records request PRR 26-161 to WSIB (Box link of 2026-12-11)"
REQ_IPERS = "records request 26-5797 to IPERS (portal, 2026-12-15)"
REQ_PRIM = "records request to Massachusetts PRIM (letter of 2026-12-16)"
REQ_NY = "FOIL request 2026-1289 to the New York State Comptroller (letter of 2026-12-17)"
REQ_NY2 = "FOIL request 2026-1289 to the New York State Comptroller (delivery of 2026-12-23)"

# path relative to the repo -> (as_of, original_url, archive_url, group, note)
KNOWN = {
    # Received records
    "fund_library/data/requests/wsib/PRR 26-161-selected.zip": ("", REQ_WSIB, "", "request", "zip of 4Q95-4Q02 quarterly reports, part 1"),
    "fund_library/data/requests/wsib/PRR 26-161-selected-2.zip": ("", REQ_WSIB, "", "request", "zip of 4Q95-4Q02 quarterly reports, part 2"),
    "fund_library/data/requests/ipers/IPERS PMP Commitment Summary 2013-current.xlsx": ("", REQ_IPERS, "", "request", "paid-in by fund and quarter from 2Q2013"),
    "fund_library/data/requests/ma_prim/2083.pdf": ("2026-12-16", REQ_PRIM, "", "request", "answer: no responsive records"),
    "fund_library/data/requests/ny_osc/2026-1289 First By Time.pdf": ("2026-12-17", REQ_NY, "", "request", "acknowledgment; determination within twenty business days"),
    "fund_library/data/requests/ny_osc/2026-1289 Response.pdf": ("2026-12-23", REQ_NY2, "", "request", "determination: supplements 1995-2003 delivered, nothing withheld by name"),
    **{f"fund_library/data/raw/nys_common/{y} Supplement.pdf":
       (f"{y}-03-31", REQ_NY2, "", "request", "Supplement to the Annual Report; " + ("list of partnerships left out in print (web version only)" if y == 2003 else "image scan with the list of partnerships"))
       for y in range(1995, 2004)},
    # Minnesota index page reused by fetch_vc_public.py
    f"{PUB}/vc_public/mn_index.html": ("", "https://www.msbi.us/historical%20board%20meeting%20materials", "", "index_page", "list of board packets 1984-2017; copy of the scout's hist.html"),
    # Registry sweep of 2026-12-10: Massachusetts PRIM and New York State reports
    "fund_library/data/raw/ma_prim/2005results_20051017.pdf": ("2005", "http://www.mapension.com:80/2005results.pdf", WA.format("20051017", "http://www.mapension.com:80/2005results.pdf"), "sweep", "PRIM 2005 results; no per-fund cash flows"),
    "fund_library/data/raw/ma_prim/detail_19971114.pdf": ("1997", "http://www.mapension.com:80/detail.pdf", WA.format("19971114", "http://www.mapension.com:80/detail.pdf"), "sweep", "PRIM detail report 1997"),
    "fund_library/data/raw/ma_prim/summary_19971114.pdf": ("1997", "http://www.mapension.com:80/summary.pdf", WA.format("19971114", "http://www.mapension.com:80/summary.pdf"), "sweep", "PRIM summary report 1997"),
    "fund_library/data/raw/nys_common/alterinvestprivateequityinvest3315.pdf": ("", "http://www.osc.state.ny.us:80/pension/alterinvestprivateequityinvest3315.pdf", WA.format("20060524", "http://www.osc.state.ny.us:80/pension/alterinvestprivateequityinvest3315.pdf"), "sweep", "NY Common partnership list"),
    "fund_library/data/raw/nys_common/alterinvestprivateequityinvest3316.pdf": ("", "http://www.osc.state.ny.us:80/pension/alterinvestprivateequityinvest3316.pdf", WA.format("20070221", "http://www.osc.state.ny.us:80/pension/alterinvestprivateequityinvest3316.pdf"), "sweep", "NY Common partnership list"),
    # Search samples of 2026-12-07 not in a folder manifest
    f"{PUB}/pe_foia_scout/calpers/calpers_pep_live_2026-12-07.html": ("", "https://www.calpers.ca.gov/investments/about-investment-office/investment-organization/pep-fund-performance-print", "", "search_sample", "live CalPERS fund table"),
    f"{PUB}/pe_foia_scout/calpers/calpers_aim_wayback_20040607.html": ("2003-09-30", "http://www.calpers.ca.gov:80/index.jsp?bc=/investments/assets/equities/aim/private-equity-review/aim-perform-review/home.xml", WA.format("20040607184115", "http://www.calpers.ca.gov:80/index.jsp?bc=/investments/assets/equities/aim/private-equity-review/aim-perform-review/home.xml"), "search_sample", "first archived AIM fund table"),
    f"{PUB}/pe_foia_scout/github_calpers_compiled/calpers_pe_funds.xlsx": ("", "https://raw.githubusercontent.com/Manceff/calpers-pe-deep-dive/HEAD/calpers_pe_funds.xlsx", "", "search_sample", "third-party compilation of the live CalPERS table"),
    f"{PUB}/pe_foia_scout/calstrs/calstrs_pe_table_live_2026-12-07.pdf": ("", "https://www.calstrs.com/private-equity-portfolio-performance-table", "", "search_sample", "served as PDF; no cash flows"),
    f"{PUB}/pe_foia_scout/lacers/pe_2017-0331.xlsx": ("2017-03-31", "https://www.lacers.org/sites/main/files/file-attachments/yr_cont_dist_comt_multi_irr_-_pe_2017-0331.xlsx", "", "search_sample", "LACERS fund table"),
    f"{PUB}/pe_foia_scout/lacers/pe_latest.xlsx": ("2024-12-31", "https://www.lacers.org/sites/main/files/file-attachments/yr_cont_dist_comt_multi_irr_-_pe_-_2024.12.31.xlsx", "", "search_sample", "LACERS fund table"),
    f"{PUB}/pe_foia_scout/wsib/ir033103.pdf": ("2003-03-31", "http://www.sib.wa.gov/financial/pdfs/quarterly/ir033103.pdf", WA.format("20041016040809", "http://www.sib.wa.gov/financial/pdfs/quarterly/ir033103.pdf"), "search_sample", "first WSIB sample"),
    f"{PUB}/pe_foia_scout/wsib/ir063026.pdf": ("2026-06-30", "https://www.sib.wa.gov/docs/reports/quarterly/ir063026.pdf", "", "search_sample", "latest live WSIB report at the time"),
    f"{PUB}/pe_foia_scout/vc/uc_2003-11.pdf": ("2003-06-30", "https://regents.universityofcalifornia.edu/regmeet/nov03/603spreadsheetnov.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/uc_2010-12.pdf": ("2010-12-31", "https://www.ucop.edu/investment-office/_files/invinfo/ICC_12-31-10%20Master%20by%20Type.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/uc_2015-06.pdf": ("2015-06-30", "https://www.ucop.edu/investment-office/_files/updates/pe_irr_06_30_15.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/uc_2021-06.pdf": ("2021-06-30", "https://www.ucop.edu/investment-office/_files/updates/pe_irr_06-30-21.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/uc_reports.html": ("", "https://www.ucop.edu/investment-office/investment-reports/index.html", "", "index_page", ""),
    f"{PUB}/pe_foia_scout/vc/sers_2024.pdf": ("2024", "https://sers.pa.gov/pdf/Investments/DetailedHoldings-Private-2024.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/sers_1999.pdf": ("1999", "http://www.sers.state.pa.us/sers/lib/sers/publications/1999_cafr_investment.pdf", WA.format("20061010155901", "http://www.sers.state.pa.us/sers/lib/sers/publications/1999_cafr_investment.pdf"), "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/sers_2002.pdf": ("2002", "http://www.sers.state.pa.us/sers/lib/sers/publications/2002_cafr_investment.pdf", WA.format("20061005084502", "http://www.sers.state.pa.us/sers/lib/sers/publications/2002_cafr_investment.pdf"), "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/sers_2008.pdf": ("2008", "http://www.sers.state.pa.us:80/sers/lib/sers/publications/2008_sers_cafr.pdf", WA.format("20090711020414", "http://www.sers.state.pa.us:80/sers/lib/sers/publications/2008_sers_cafr.pdf"), "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/a2002.pdf": ("2002", "https://sers.pa.gov/pdf/ACFR/2002_SERS_ACFR.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/a2004.pdf": ("2004", "https://sers.pa.gov/pdf/ACFR/2004_SERS_ACFR.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/a2013.pdf": ("2013", "https://sers.pa.gov/pdf/ACFR/2013_SERS_ACFR.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/a2017.pdf": ("2017", "https://sers.pa.gov/pdf/ACFR/2017_SERS_ACFR.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/h2015.pdf": ("2015", "https://sers.pa.gov/pdf/Investments/DetailedHoldings-Private-2015.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/h2018.pdf": ("2018", "https://sers.pa.gov/pdf/Investments/DetailedHoldings-Private-2018.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/h2021.pdf": ("2021", "https://sers.pa.gov/pdf/Investments/DetailedHoldings-Private-2021.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/fee2019.pdf": ("2019", "https://sers.pa.gov/pdf/Investments/2019%20-%20Investment-Manager-Expense-and-Fee-Report.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/sers_board_2018-06.pdf": ("2018-06-30", "https://sers.pa.gov/pdf/Investments/2018-06-30-Private-Equity-Semi-Annual-Board.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/psers2014.pdf": ("2014-12-31", "https://www.psers.pa.gov/About/Investment/Documents/PEVCPD%20Report%20as%20of%2012.31.14.pdf", "", "search_sample", "not a PDF: the address returned the Commonwealth search page (title \"Search | Commonwealth of Pennsylvania\")"),
    f"{PUB}/pe_foia_scout/vc/psers2019.pdf": ("2019-09-30", "https://www.psers.pa.gov/About/Investment/Documents/performance/PMREreports/2019%203Q%20-%20PEVCPDPEIP%20%20FINAL.pdf", "", "search_sample", "not a PDF: the address returned the Commonwealth search page (title \"Search | Commonwealth of Pennsylvania\")"),
    f"{PUB}/pe_foia_scout/vc/t.html": ("", "https://sers.pa.gov/", "", "index_page", "last of five SERS pages read in one loop"),
    f"{PUB}/pe_foia_scout/vc/mn/hist.html": ("", "https://www.msbi.us/historical%20board%20meeting%20materials", "", "index_page", ""),
    f"{PUB}/pe_foia_scout/vc/mn/histiac.html": ("", "https://www.msbi.us/historical%20iac%20meeting%20materials", "", "index_page", ""),
    f"{PUB}/pe_foia_scout/vc/mn/ar.html": ("", "https://www.msbi.us/annual-reports", "", "index_page", ""),
    f"{PUB}/pe_foia_scout/vc/mn/bm.html": ("", "https://www.msbi.us/board-meetings", "", "index_page", ""),
    f"{PUB}/pe_foia_scout/vc/mn/board-meetings.html": ("", "https://www.msbi.us/board-meetings", "", "index_page", ""),
    f"{PUB}/pe_foia_scout/vc/mn/IAC-meetings.html": ("", "https://www.msbi.us/IAC-meetings", "", "index_page", ""),
    f"{PUB}/pe_foia_scout/vc/mn/other-meetings.html": ("", "https://www.msbi.us/other-meetings", "", "index_page", ""),
    f"{PUB}/pe_foia_scout/vc/mn/a2000.pdf": ("2000-06-30", "https://www.msbi.us/sites/default/files/2021-02/2000msbiannual_report.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/mn/q1985-12.pdf": ("1985-09-30", "https://www.msbi.us/sites/default/files/2022-06/sbi_board_iac_meeting_materials_december_1985.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/mn/q1995-12.pdf": ("1995-09-30", "https://msbi.us/sites/default/files/2022-06/sbi_board_iac_meeting_materials_december_1995.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/mn/q2009-12.pdf": ("2009-09-30", "https://www.msbi.us/sites/default/files/2022-05/3q2009_sbi_board_meeting_materials_december_14_2009.pdf", "", "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/wsib_annual/wsib_annual_1988.pdf": ("1988-06-30", "http://www.sib.wa.gov/financial/pdfs/annual/ar88.pdf", WA.format("20100114093500", "http://www.sib.wa.gov/financial/pdfs/annual/ar88.pdf"), "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/wsib_annual/wsib_annual_1989.pdf": ("1989-06-30", "http://www.sib.wa.gov/financial/pdfs/annual/ar89.pdf", WA.format("20100114093843", "http://www.sib.wa.gov/financial/pdfs/annual/ar89.pdf"), "search_sample", ""),
    f"{PUB}/pe_foia_scout/vc/wsib_annual/wsib_annual_1990.pdf": ("1990-06-30", "http://www.sib.wa.gov/financial/pdfs/annual/ar90.pdf", WA.format("20100114093414", "http://www.sib.wa.gov/financial/pdfs/annual/ar90.pdf"), "search_sample", ""),
    # Internet Archive index queries saved as text (search output, not documents)
    f"{PUB}/pe_foia_scout/vc/uc_cdx.txt": ("", "https://web.archive.org/cdx/search/cdx?url=ucop.edu*&matchType=domain", "", "index_query", "filter on irr|ICC_|private equity|alternative, PDFs"),
    f"{PUB}/pe_foia_scout/vc/uc1.txt": ("", "https://web.archive.org/cdx/search/cdx?url=ucop.edu/treasurer/*", "", "index_query", "PDFs, status 200, one row per address"),
    f"{PUB}/pe_foia_scout/vc/uc2.txt": ("", "https://web.archive.org/cdx/search/cdx?url=ucop.edu/investment-office/*", "", "index_query", "PDFs, status 200, one row per address"),
    f"{PUB}/pe_foia_scout/vc/sers_new.txt": ("", "https://web.archive.org/cdx/search/cdx?url=sers.pa.gov/*", "", "index_query", "PDFs, status 200, one row per address"),
    f"{PUB}/pe_foia_scout/vc/sers_old.txt": ("", "https://web.archive.org/cdx/search/cdx?url=sers.state.pa.us/*", "", "index_query", "PDFs, status 200, one row per address"),
}
# Registry sweep of 2026-12-10: annual reports from the Internet Archive copy of
# publicplansdata.org (capture time stamps from its index, read on 2026-12-10)
PPD = {
    "IL_IL-SERS_CAFR_1995_33.pdf": "20220309052830", "IL_IL-SURS_CAFR_1990_35.pdf": "20220309053013",
    "IL_IL-TRS_CAFR_1995_34.pdf": "20220309053213", "OH_OH-OPF_CAFR_1995_86.pdf": "20220309052600",
    "OH_OH-SERS_CAFR_1996_87.pdf": "20220309052632", "OH_OH-STRS_CAFR_1995_88.pdf": "20220309052514",
    "PA_PA-PSERS_CAFR_1990_92.pdf": "20220309052457", "PA_PA-PSERS_CAFR_1995_92.pdf": "20220309052600",
    "PA_PA-PSERS_CAFR_1999_92.pdf": "20220309052607", "PA_PA-SERS_CAFR_1985_93.pdf": "20220309052457",
    "PA_PA-SERS_CAFR_1986_93.pdf": "20220309052650", "PA_PA-SERS_CAFR_1987_93.pdf": "20220309052601",
    "PA_PA-SERS_CAFR_1988_93.pdf": "20220309052550", "PA_PA-SERS_CAFR_1990_93.pdf": "20220309052633",
    "PA_PA-SERS_CAFR_1991_93.pdf": "20220309052516", "PA_PA-SERS_CAFR_1992_93.pdf": "20220309052537",
    "PA_PA-SERS_CAFR_1993_93.pdf": "20220309052532", "PA_PA-SERS_CAFR_1994_93.pdf": "20220309053118",
    "PA_PA-SERS_CAFR_1995_93.pdf": "20220309053102",
}
for name, ts in PPD.items():
    u = f"http://publicplansdata.org/reports/{name}"
    KNOWN[f"fund_library/data/raw/ppd/{name}"] = (name.split("_")[3], u, WA.format(ts, u), "sweep",
                                                  "annual report, read by OCR for per-fund tables")

COLS = ["source", "group", "path", "as_of", "original_url", "archive_url", "retrieved_on",
        "bytes", "sha256", "format", "content", "reader", "same_as", "note", "on_disk"]


def content_of(path: Path) -> str:
    """What the first bytes say the file is, whatever its name says."""
    with path.open("rb") as f:
        head = f.read(512)
    if head.startswith(b"%PDF"):
        return "pdf"
    if head.startswith(b"PK"):
        return "zip" if path.suffix.lower() == ".zip" else "office (zip)"
    low = head.lstrip().lower()
    if low.startswith((b"<!doctype html", b"<html")) or b"<html" in low:
        return "html"
    if low.startswith(b"<"):
        return "xml/html"
    if low.startswith((b"{", b"[")):
        return "json"
    return "text"


def source_of(path: str) -> str:
    p = path.lower()
    if "/ppd/" in p:  # sweep files are named STATE_PLAN_KIND_YEAR_ID.pdf
        return Path(p).name.split("_")[1].replace("-", "_")
    for key, src in [("/calpers", "calpers"), ("/calstrs", "calstrs"), ("/lacers", "lacers"), ("/ma_prim", "ma_prim"),
                     ("/nys_common", "nys_common"), ("/ny_osc", "nys_common"), ("/ipers", "ipers"), ("/pa_psers", "pa_psers"), ("psers", "pa_psers"),
                     ("/pa_sers", "pa_sers"), ("sers_", "pa_sers"), ("/wsib", "wsib"), ("wsib_pe", "wsib"),
                     ("/mn/", "mn_sbi"), ("vc_public/raw/mn_", "mn_sbi"), ("mn_index", "mn_sbi"), ("/uc", "uc_regents"),
                     ("/utimco", "utimco"), ("/uk_prelude", "uk_prelude"), ("/uk_quester", "uk_quester"),
                     ("/edgar", "sec_edgar"), ("/ppd/", "publicplansdata")]:
        if key in p:
            return src
    name = Path(p).name
    if name[:1] in "ah" and name[1:5].isdigit() or name.startswith("fee2019") or name == "t.html":
        return "pa_sers"
    return "other"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    os.chdir(REPO)
    docs = pd.read_parquet("fund_library/data/tables/documents.parquet")
    docs = {r.path: r for r in docs.itertuples()}
    folder_man = {}
    for m in Path(f"{PUB}/pe_foia_scout").rglob("manifest.csv"):
        with m.open(encoding="utf-8") as f:
            for row in csv.DictReader(f):
                k = {kk.lower().replace(" ", "_"): v for kk, v in row.items()}
                if k.get("file"):
                    folder_man[str(m.parent / k["file"])] = k
    caps = pd.read_csv("fund_library/data/raw/calpers/captures.csv", dtype=str)
    caps = dict(zip(caps.timestamp, caps.original))
    previous = {}
    if OUT.exists():
        with OUT.open(encoding="utf-8") as f:
            previous = {r["path"]: r for r in csv.DictReader(f)}

    files = []
    for folder, group in FOLDERS:
        for p in sorted(Path(folder).rglob("*")):
            if p.is_file() and p.name not in SKIP_NAMES and p.suffix not in SKIP_SUFFIX:
                files.append((p, group))
    files += [(Path(f), "index_page") for f in EXTRA_FILES if Path(f).exists()]

    rows = []
    for p, group in files:
        s = str(p)
        row = dict.fromkeys(COLS, "")
        row.update(path=s, source=source_of(s), group=group, format=p.suffix.lstrip(".").lower(), on_disk="yes")
        d = docs.get(s)
        if d is not None:
            row.update(source=d.source_id, group="library", as_of=str(d.as_of)[:10] if pd.notna(d.as_of) else "",
                       original_url=d.url if pd.notna(d.url) and d.url not in ("NA", "") else "",
                       archive_url=d.archive_url if pd.notna(d.archive_url) else "",
                       retrieved_on=str(d.retrieved_at)[:10], reader=d.parser)
            if not row["original_url"] and "/raw/wsib/" in s:
                row["original_url"] = REQ_WSIB
        elif s in KNOWN:
            as_of, url, arch, grp, note = KNOWN[s]
            row.update(as_of=as_of, original_url=url, archive_url=arch, group=grp, note=note)
        elif s in folder_man:
            k = folder_man[s]
            url = k.get("url", "")
            row.update(as_of=k.get("report_date", ""), note=(k.get("fund_table_page") or k.get("page_of_the_fund_table")
                                                             or k.get("fund_table_pdf_page") or ""))
            if "web.archive.org/web/" in url:
                row.update(archive_url=url, original_url=url.split("id_/", 1)[-1])
            else:
                row["original_url"] = url
        elif "/raw/calpers/calpers_" in s:
            ts = p.stem.split("_")[1]
            u = caps.get(ts, "")
            row.update(group="library_extra", original_url=u, archive_url=WA.format(ts, u) if u else "",
                       note="capture with the same reporting date as one that is read; not read")
        elif p.name == "captures.csv":
            row.update(group="index_query", original_url="https://web.archive.org/cdx/search/cdx (CalPERS page addresses)",
                       note="list of Internet Archive captures written by fund_library/adapters/calpers.py")
        elif s in previous:
            pr = previous[s]
            row.update({c: pr[c] for c in ("as_of", "original_url", "archive_url", "group", "note", "source")})
        if not row["retrieved_on"]:
            row["retrieved_on"] = dt.date.fromtimestamp(p.stat().st_mtime).isoformat()
        row["bytes"] = p.stat().st_size
        row["sha256"] = sha256(p)
        row["content"] = content_of(p)
        if row["group"] in ("search_sample", "library_extra", "sweep") and not row["reader"]:
            row["reader"] = {"search_sample": "read by hand", "sweep": "OCR, read by hand"}.get(row["group"], "")
        rows.append(row)

    seen = {r["path"] for r in rows}
    for s, pr in previous.items():
        if s not in seen:
            rows.append({**pr, "on_disk": "no"})

    by_hash = {}
    for r in rows:
        by_hash.setdefault(r["sha256"], []).append(r["path"])
    for r in rows:
        r["same_as"] = "; ".join(x for x in by_hash[r["sha256"]] if x != r["path"])
        if r["format"] == "pdf" and r["content"] != "pdf" and not r["note"]:
            r["note"] = "not a PDF: the site answered with a web page"
    rows.sort(key=lambda r: (r["source"], r["group"], r["path"]))
    with OUT.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    missing = [r["path"] for r in rows if not r["original_url"]]
    print(f"{len(rows)} rows -> {OUT.relative_to(REPO)}; without address: {len(missing)}")
    for m in missing:
        print("  ", m)


if __name__ == "__main__":
    sys.exit(main())
