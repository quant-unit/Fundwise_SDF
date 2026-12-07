#!/usr/bin/env python3
"""Download the quarterly private equity reports of the Washington State Investment Board.

WSIB posts one PDF per quarter-end, ir{MMDDYY}.pdf ("Portfolio Overview by Strategy"). Its site
keeps about three years; older reports come from the Wayback Machine. Where the archive holds
several versions of a report, the last captured one is used.

Usage (from r_project/):  python3 empirical/public/wsib/fetch_wsib.py
Writes empirical/data_in/public_datasets/wsib_pe/raw/ir_YYYY-MM-DD.pdf (git-ignored) and sources.csv.
"""
import csv, pathlib, re, subprocess, time, urllib.parse

OUT = pathlib.Path("empirical/data_in/public_datasets/wsib_pe")
LIVE = "https://www.sib.wa.gov/docs/reports/quarterly/"
FOLDERS = ("sib.wa.gov/financial/pdfs/quarterly/", "sib.wa.gov/docs/reports/quarterly/")


def curl(url, tries=5):
    for k in range(tries):
        r = subprocess.run(["curl", "-sSfL", "-m", "180", url], capture_output=True)
        if r.returncode == 0:
            return r.stdout
        time.sleep(8 * (k + 1))
    raise RuntimeError(f"{url}: {r.stderr.decode().strip()}")


def main():
    (OUT / "raw").mkdir(parents=True, exist_ok=True)
    src = {}
    for folder in FOLDERS:
        q = urllib.parse.urlencode([("url", folder), ("matchType", "prefix"), ("fl", "timestamp,original"),
                                    ("filter", "statuscode:200"), ("filter", "mimetype:application/pdf")])
        for line in curl("https://web.archive.org/cdx/search/cdx?" + q).decode().splitlines():
            ts, url = line.split()
            m = re.search(r"/ir(\d\d)(\d\d)(\d\d)\.pdf$", url)
            if m:
                asof = f"20{m[3]}-{m[1]}-{m[2]}"
                src[asof] = max(src.get(asof, ("", "")), (ts, f"https://web.archive.org/web/{ts}id_/{url}"))
    for m in re.finditer(r"ir(\d\d)(\d\d)(\d\d)\.pdf", curl("https://www.sib.wa.gov/reports.html").decode()):
        src[f"20{m[3]}-{m[1]}-{m[2]}"] = ("live", LIVE + m[0])
    with open(OUT / "sources.csv", "w", newline="") as f:
        csv.writer(f).writerows([("asof", "captured", "url")] + [(a, *src[a]) for a in sorted(src)])
    for asof in sorted(src):
        p = OUT / "raw" / f"ir_{asof}.pdf"
        if p.exists():
            continue
        data = curl(src[asof][1])
        if not data.startswith(b"%PDF"):
            print("not a PDF:", asof, src[asof][1])
            continue
        p.write_bytes(data)
        time.sleep(1.5)
    print(len(list((OUT / "raw").glob("*.pdf"))), "of", len(src), "reports on disk")


if __name__ == "__main__":
    main()
