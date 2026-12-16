#!/usr/bin/env python3
"""Fetch the annual SERS and Minnesota pilot PDFs, from r_project/."""
import argparse
import csv
import re
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urljoin

from bs4 import BeautifulSoup

ROOT = Path("empirical/data_in/public_datasets")
OUT = ROOT / "vc_public"
SCOUT = ROOT / "pe_foia_scout/vc"
ARCHIVE = "https://www.msbi.us/historical%20board%20meeting%20materials"
LIMIT = 1_500_000_000
PAUSE = 2
SERS_LOCAL = {
    1999: "sers_1999.pdf", 2002: "sers_2002.pdf", 2004: "a2004.pdf",
    2008: "sers_2008.pdf", 2013: "a2013.pdf", 2017: "a2017.pdf",
}
# The 1999, 2002 and 2008 samples are not the live annual reports: they are
# Internet Archive copies of the investment section on the old SERS site.
# Record that origin, and fetch the same copy if the sample is missing, so a
# fresh run gets the bytes the analysis used (SHA-256 checked 2026-12-16).
SERS_ARCHIVED = {
    1999: "https://web.archive.org/web/20061010155901id_/http://www.sers.state.pa.us/sers/lib/sers/publications/1999_cafr_investment.pdf",
    2002: "https://web.archive.org/web/20061005084502id_/http://www.sers.state.pa.us/sers/lib/sers/publications/2002_cafr_investment.pdf",
    2008: "https://web.archive.org/web/20090711020414id_/http://www.sers.state.pa.us:80/sers/lib/sers/publications/2008_sers_cafr.pdf",
}
MN_LOCAL = {1995: "q1995-12.pdf", 2009: "q2009-12.pdf"}


def minnesota(index):
    meetings = {}
    for link in BeautifulSoup(index, "html.parser").find_all("a", href=True):
        date = link.get_text(" ", strip=True)
        href = link["href"]
        match = re.fullmatch(r"(October|November|December) \d+, (\d{4})", date)
        if match and href.lower().endswith(".pdf") and "meeting" in href.lower():
            year = int(match[2])
            # Late-year meetings typically review the September quarter.
            rank = ("3q" not in href.lower(), -("October", "November", "December").index(match[1]))
            meetings.setdefault(year, []).append((rank, urljoin(ARCHIVE, href), date))
    for year in range(1986, 2018):
        _, url, meeting = min(meetings[year])
        yield "mn", year, url, meeting, MN_LOCAL.get(year)


def fetch(url, target, remaining):
    if remaining <= 0:
        raise RuntimeError("1.5 GB download budget exhausted")
    result = subprocess.run(
        ["curl", "-fsSL", "--max-time", "300", "--max-filesize", str(remaining),
         "--user-agent", "Fundwise public-source research", url, "-o", str(target)],
        capture_output=True, text=True,
    )
    if result.returncode:
        raise RuntimeError(result.stderr.strip())
    with target.open("rb") as f:
        if f.read(4) != b"%PDF":
            raise RuntimeError("response is not a PDF")


def download(item, raw, budget):
    source, year, url, meeting, old = item
    path = raw / f"{source}_{year}.pdf"
    previous = (SCOUT / ("mn" if source == "mn" else "") / old) if old else None
    status, attempts = "cached", 0
    if not path.exists():
        if previous and previous.exists():
            shutil.copyfile(previous, path)
            status = "reused"
        else:
            temp = path.with_suffix(".part")
            try:
                fetch(url, temp, budget)
                temp.replace(path)
                status = "downloaded"
            except RuntimeError as err:
                attempts = temp.stat().st_size if temp.exists() else 0
                status = str(err)
            finally:
                temp.unlink(missing_ok=True)
    size = path.stat().st_size if path.exists() else 0
    return (source, year, meeting, url, path.name, size, status, attempts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prior-attempt-bytes", type=int, default=0,
                        help="count bytes from earlier partial attempts that were removed")
    args = parser.parse_args()
    raw = OUT / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    index = OUT / "mn_index.html"
    if not index.exists():
        cached = SCOUT / "mn/hist.html"
        if cached.exists():
            shutil.copyfile(cached, index)
        else:
            subprocess.run(["curl", "-fsSL", ARCHIVE, "-o", str(index)], check=True)
            time.sleep(PAUSE)
    sers = [
        ("sers", y, SERS_ARCHIVED.get(y, f"https://sers.pa.gov/pdf/ACFR/{y}_SERS_ACFR.pdf"), "", SERS_LOCAL.get(y))
        for y in range(1999, 2018)
    ]
    used = sum(p.stat().st_size for p in raw.glob("*.pdf")) + args.prior_attempt_bytes
    items = [*sers, *minnesota(index.read_bytes())]
    cached = [i for i in items if (raw / f"{i[0]}_{i[1]}.pdf").exists()]
    missing = [i for i in items if i not in cached]
    with (OUT / "sources.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(("source", "year", "meeting", "url", "file", "bytes", "status", "partial_bytes"))
        writer.writerows(download(item, raw, 0) for item in cached)
        file.flush()
        # Start published URLs at least two seconds apart. Reserve an equal
        # share of the remaining budget for each request in a batch.
        with ThreadPoolExecutor(max_workers=4) as executor:
            missing.reverse()
            for start in range(0, len(missing), 4):
                batch = missing[start:start + 4]
                budget = (LIMIT - used) // len(batch)
                futures = []
                for item in batch:
                    futures.append(executor.submit(download, item, raw, budget))
                    time.sleep(PAUSE)
                for future in futures:
                    result = future.result()
                    writer.writerow(result)
                    file.flush()
                    used += result[5] + result[7]
                    print(result[0], result[1], result[5], result[6], flush=True)


if __name__ == "__main__":
    main()
