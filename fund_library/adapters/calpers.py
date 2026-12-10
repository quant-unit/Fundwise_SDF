"""CalPERS private equity fund performance tables, from Internet Archive captures.

The page has had three addresses: the AIM "Fund Performance Review" (data as
of September 2003 to about 2015), then the PEP fund performance page under
asset-classes (2015-2022) and under investment-organization (2022 on). Each
capture shows one reporting date for all funds CalPERS still holds:
vintage, capital committed, cash in, cash out, cash out plus remaining value,
net IRR and multiple. Remaining value (NAV) = cash out & remaining - cash out.

Only the main table is read. The fund&id=N pages (underlying funds of
CalPERS' fund-of-funds and separate accounts) are not fetched yet.

fetch() takes the last capture in each calendar quarter, reads its reporting
date, then looks for captures between consecutive captures whose reporting
dates are more than one quarter apart. load() keeps one capture per date.
"""
import datetime as dt
import re

import pandas as pd
import requests
from bs4 import BeautifulSoup

from .. import documents
from ..config import RAW, USER_AGENT
from ..names import match_key
from ..schema import OBSERVATIONS, conform

DIR = RAW / "calpers"
CDX = "https://web.archive.org/cdx/search/cdx"
PATTERNS = [
    "calpers.ca.gov/index.jsp?bc=/investments/assets/equities/aim/private-equity-review/aim-perform-review/home.xml",
    "calpers.ca.gov/page/investments/asset-classes/private-equity/pep-fund-performance",
    "calpers.ca.gov/page/investments/about-investment-office/investment-organization/pep-fund-performance",
    "calpers.ca.gov/investments/about-investment-office/investment-organization/pep-fund-performance",
    "calpers.ca.gov/investments/about-investment-office/investment-organization/pep-fund-performance-print",
]
MONTHS = {m: i for i, m in enumerate(["january", "february", "march", "april", "may", "june", "july", "august",
                                      "september", "october", "november", "december"], 1)}


def captures() -> pd.DataFrame:
    rows = []
    for p in PATTERNS:
        r = requests.get(CDX, params={"url": p, "output": "json", "filter": "statuscode:200", "collapse": "digest",
                                      "fl": "timestamp,original,digest,length"},
                         headers={"User-Agent": USER_AGENT}, timeout=120)
        r.raise_for_status()
        data = r.json() if r.text.strip() else []
        rows += [dict(zip(data[0], x)) for x in data[1:]]
    c = pd.DataFrame(rows).drop_duplicates("timestamp").sort_values("timestamp").reset_index(drop=True)
    DIR.mkdir(parents=True, exist_ok=True)
    c.to_csv(DIR / "captures.csv", index=False)
    return c


def _file(ts: str):
    return DIR / f"calpers_{ts}.html"


def _get(row) -> bool:
    url = f"https://web.archive.org/web/{row.timestamp}id_/{row.original}"
    try:
        documents.fetch(url, _file(row.timestamp), pause=4.0)
        return True
    except requests.RequestException as e:
        print(f"    failed {row.timestamp}: {e}")
        return False


def as_of(html: bytes):
    text = BeautifulSoup(html, "lxml").get_text(" ", strip=True)
    m = re.search(r"\b(?:as of|As of)\s+([A-Z][a-z]+)\s+(\d{1,2}),\s+(\d{4})", text)
    if not m or m.group(1).lower() not in MONTHS:
        return None
    return dt.date(int(m.group(3)), MONTHS[m.group(1).lower()], int(m.group(2)))


def _quarter(d) -> int:
    return d.year * 4 + (d.month - 1) // 3


def fetch(max_rounds: int = 6) -> None:
    try:
        c = captures()
    except requests.RequestException as e:
        print(f"  capture list not refreshed ({e.__class__.__name__}); using captures.csv")
        c = pd.read_csv(DIR / "captures.csv", dtype=str)
    print(f"  {len(c)} distinct captures of the main table")
    c["q"] = pd.to_datetime(c["timestamp"].str[:8]).dt.to_period("Q")
    first = c.groupby("q").tail(1)
    for row in first.itertuples():
        _get(row)
    for rnd in range(max_rounds):
        have = sorted((ts, as_of(_file(ts).read_bytes())) for ts in c.timestamp if _file(ts).exists())
        have = [(ts, d) for ts, d in have if d]
        extra = []
        for (t0, d0), (t1, d1) in zip(have, have[1:]):
            if _quarter(d1) - _quarter(d0) > 1:
                between = c[(c.timestamp > t0) & (c.timestamp < t1)]
                between = between[[not _file(t).exists() for t in between.timestamp]]
                if len(between):
                    extra.append(between.iloc[len(between) // 2])
        print(f"  round {rnd + 1}: {len(have)} captures read, {len(extra)} gaps to probe")
        if not extra:
            break
        for row in extra:
            _get(row)


_NUM = re.compile(r"^\(?-?\$?[\d,]*\.?\d+\)?%?x?$")


def _num(s: str):
    s = s.replace("\xa0", " ").strip().split(" ")[0]
    if not s or not _NUM.match(s):
        return None
    neg = s.startswith("(") or s.startswith("-")
    v = float(re.sub(r"[^\d.]", "", s) or "nan")
    return -v if neg else v


def parse(html: bytes) -> list[dict]:
    soup = BeautifulSoup(html, "lxml")
    out = []
    for tr in soup.find_all("tr"):
        if tr.find("table"):
            continue                                  # outer layout rows of the AIM pages
        cells = [td.get_text(" ", strip=True) for td in tr.find_all(["td", "th"])]
        if len(cells) < 7 or not re.fullmatch(r"(19[6-9]\d|20[0-4]\d)", cells[1].strip()):
            continue
        nums = [_num(x) for x in cells[2:]]
        money = [v for v, raw in zip(nums, cells[2:]) if v is not None and not raw.strip().endswith(("%", "x"))][:4]
        if len(money) < 4:
            continue
        rest = cells[6:]
        irr = None if (not rest or "N/M" in rest[0] or "NM" in rest[0]) else _num(rest[0])
        mult = next((_num(x) for x in rest if x.strip().endswith("x")), None)
        out.append({"name": re.sub(r"\s+", " ", cells[0]).strip(), "vintage": int(cells[1]),
                    "commitment": money[0], "paid_in": money[1], "distributed": money[2],
                    "total_value": money[3], "irr": irr, "multiple": mult,
                    "irr_raw": " ".join(x for x in rest if "N/M" in x or "NM" in x)[:20]})
    return out


def load():
    files = sorted(DIR.glob("calpers_*.html"))
    caps = pd.read_csv(DIR / "captures.csv", dtype=str).set_index("timestamp") if (DIR / "captures.csv").exists() else None
    best = {}
    for f in files:
        html = f.read_bytes()
        d = as_of(html)
        rows = parse(html) if d else []
        if not rows:
            continue
        ts = f.stem.split("_")[1]
        if d not in best or len(rows) > len(best[d][2]):
            best[d] = (f, ts, rows)
    docs, obs = [], []
    for d, (f, ts, rows) in sorted(best.items()):
        original = caps.loc[ts, "original"] if caps is not None and ts in caps.index else None
        rec = documents.record("calpers", f, as_of=d, url=original,
                               archive_url=f"https://web.archive.org/web/{ts}id_/{original}" if original else None,
                               parser="calpers")
        docs.append(rec)
        seen = {}
        for i, r in enumerate(rows, 1):
            key = f"{match_key(r['name'])}|{r['vintage']}"
            seen[key] = seen.get(key, 0) + 1
            if seen[key] > 1:
                key = f"{key}#{seen[key]}"
            flags = "position key = name key|vintage; NAV = cash out & remaining - cash out"
            if r["irr_raw"]:
                flags += "; IRR marked N/M"
            obs.append({"obs_id": f"calpers:{f.stem}:{i}", "source_id": "calpers", "doc_id": rec["doc_id"],
                        "as_of": d, "position_key": key, "name": r["name"], "vintage": r["vintage"],
                        "start": str(r["vintage"]), "commitment": r["commitment"], "paid_in": r["paid_in"],
                        "distributed": r["distributed"], "total_value": r["total_value"],
                        "nav": r["total_value"] - r["distributed"], "irr": r["irr"], "multiple": r["multiple"],
                        "currency": "USD", "flags": flags})
    if not obs:
        return conform(pd.DataFrame(), OBSERVATIONS), documents.table([])
    return conform(pd.DataFrame(obs), OBSERVATIONS), documents.table(docs)
