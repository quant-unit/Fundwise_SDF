"""New York State Common Retirement Fund: yearly Asset Listings (text PDFs), March 31, 2003 to 2026.

Used by nys_crf.py, which adds the scanned lists (1995-2002 and 2005-2007) and
links the years. This module downloads all listings from 2003 on. The live site
refuses scripts, so the files come from the Internet Archive. Seven copies of
the osc.ny.gov addresses are cut off at exactly 1 MiB (2005, 2006, 2007, 2010,
2012, 2015, 2017); for these years the older osc.state.ny.us address has a
complete copy. fetch() refuses a PDF without its end marker.

2003 is the web version of the Supplement to the Annual Report, whose printed
version leaves the list out. 2003 and 2004 print four categories and no
commitment; commitments start in 2007. From then on there is one alphabetical
private equity list, later joined by opportunistic funds, real assets and
credit, each with commitment, contributions, distributions, value, total value
and a printed total. "N/A" is read as zero.
"""
import re

import pypdfium2

from .. import documents
from ..config import RAW

DIR = RAW / "nys_common" / "asset_listings"
NEW = "https://www.osc.ny.gov/files/retirement/resources/pdf/asset-listing-{y}.pdf"
OLD = "http://www.osc.state.ny.us/retire/word_and_pdf_documents/publications/cafr/asset_listings_{yy}.pdf"
CAPTURES = {  # as of March 31 of the year: archive capture, address
    2003: ("20061005222326", "http://www.osc.state.ny.us/retire/aboutus/annrep03/2003supplement.pdf"),
    2004: ("20240420063232", NEW), 2005: ("20070221165643", OLD), 2006: ("20070221165713", OLD),
    2007: ("20101220190407", OLD), 2008: ("20240420063917", NEW), 2009: ("20240420074341", NEW),
    2010: ("20101220200459", OLD), 2011: ("20240420072550", NEW), 2012: ("20150121221158", OLD),
    2013: ("20240420072734", NEW), 2014: ("20240420061934", NEW), 2015: ("20170217074542", OLD),
    2016: ("20250320231407", NEW), 2017: ("20180417030015", OLD), 2018: ("20240318224440", NEW),
    2019: ("20240420073217", NEW), 2020: ("20240328060721", NEW), 2021: ("20240403190742", NEW),
    2022: ("20231205223134", NEW), 2023: ("20240105041826", NEW), 2024: ("20241111171846", NEW),
    2025: ("20251118102651", NEW), 2026: ("20261010195732", NEW),
}


SCANS = (2005, 2006, 2007)    # no text layer: read by nys_crf.py with text recognition


def path(year: int):
    return DIR / ("2003supplement.pdf" if year == 2003 else f"asset-listing-{year}.pdf")


def address(year: int) -> tuple[str, str]:
    """Original address and archive address."""
    ts, u = CAPTURES[year]
    u = u.format(y=year, yy=f"{year % 100:02d}")
    return u, f"https://web.archive.org/web/{ts}id_/{u}"


def fetch() -> None:
    for year in CAPTURES:
        try:
            p = documents.fetch(address(year)[1], path(year), timeout=240, pause=10.0)
            if b"%%EOF" not in p.read_bytes()[-2048:]:
                p.unlink()
                raise ValueError("copy is cut off")
            print(f"  {year}: {p.stat().st_size:,} bytes", flush=True)
        except Exception as e:                      # keep going; a rerun fetches what is missing
            print(f"  {year}: FAILED {type(e).__name__} {e}", flush=True)


_AMT = r"\(?\$?\s?\(?-?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d{0,2})?\)?|\$?\s?-(?=\s|$)"
_DATE = r"(?:\d{1,2}/\d{1,2}/\d{2,4}|(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Sept|Oct|Nov|Dec)-\d\d)"
_EARLY = [("venture", r"VENTURE CAPITAL( PARTNERSHIPS.*)?$"), ("buyout", r"CORPORATE FINANCE( PARTNERSHIPS.*)?$"),
          ("special", r"SPECIAL SITUATIONS?( PARTNERSHIPS.*)?$"), ("international", r"INTERNATIONAL( PARTNERSHIPS.*)?$")]
_LATE = [("private_equity", r"(ALTERNATIVE INVESTMENTS? ASSETS|PRIVATE EQUITY INVESTMENTS?)\b|PRIVATE EQUITY$"),
         ("opportunistic", r"OPPORTUNISTIC"), ("real_assets", r"REAL ASSETS"), ("credit", r"CREDIT( INVESTMENTS.*)?$")]
NOT_FUNDS = re.compile(r"business development|small business|^pursuit \(formerly", re.I)
FIXES = {  # printed errors, shown by the row identity and the printed column total together
    (2004, "APA Excelsior IV"): {"total_value": 46871024.0, "fix": "total value misprinted as 6,871,024"},
    (2004, "Hudson River Fund II"): {"nav": 18286627.0, "fix": "value misprinted as 8,286,627"},
}
# printed totals with commitment and paid-in in each other's column (the rows are right)
SWAPPED = {(2023, "private_equity"), (2023, "real_assets"), (2025, "credit")}


def _num(s: str) -> float:
    s = re.sub(r"[$\s]", "", s)
    neg = "(" in s or (s.startswith("-") and len(s) > 1)
    s = s.strip("()-.").replace(",", "")
    return (-1 if neg else 1) * float(s) if s else 0.0


def _amounts(s: str) -> list[float]:
    s = re.sub(r"(,\d{3}|(?<!\S))0000$", r"\1 0 0 0 0", s or "")      # four zeros printed without spaces
    s = re.sub(r"\bN/A\b", "0", s)
    return [_num(m.group()) for m in re.finditer(_AMT, s)]


def columns(year: int) -> list[str]:
    return (["paid_in", "distributed", "nav", "total_value"] if year < 2005 else
            ["commitment", "paid_in", "distributed", "nav", "total_value"])


def read(year: int) -> tuple[list[dict], list[dict], list[tuple]]:
    """Rows, printed totals, and lines left over (for review)."""
    cols, heads, k = columns(year), _EARLY if year < 2005 else _LATE, len(columns(year))
    rows, totals, odd, sec = [], [], [], None
    doc = pypdfium2.PdfDocument(str(path(year)))
    for i in range(len(doc)):
        t = doc[i].get_textpage().get_text_range().replace("\r", "").replace("\t", " ").replace("\xa0", " ")
        listed = re.search(r"distribut", t, re.I) and re.search(r"contribut", t, re.I)
        # a page may continue a section without repeating the column heads (2026 p. 150)
        goes_on = sec and any(n == sec and re.match(r, t.strip().split("\n")[0].strip(), re.I) for n, r in heads)
        if i < 60 or not (listed or goes_on or (year < 2005 and sec)):
            continue
        lines, j = [x for x in (re.sub(r"\s+", " ", x).strip() for x in t.split("\n")) if x], 0
        orphans = []                                    # names printed apart from their row (2004)
        while j < len(lines):
            ln = lines[j]
            j += 1
            h = next((n for n, r in heads if re.match(r, ln, re.I) and not re.search(_DATE + r"|\d{4}", ln)), None)
            if h:
                sec = h
                continue
            if not sec:
                continue
            m = re.match(rf"^(.*?)\s?({_DATE})(?:\s+(.*))?$", ln)
            if m:
                a = _amounts(m[3])
                while len(a) < k and j < len(lines) and re.fullmatch(rf"(?:(?:{_AMT})\s*)+", lines[j]):
                    a += _amounts(lines[j])
                    j += 1
                if NOT_FUNDS.search(m[1]) and k - 2 <= len(a) < k and year >= 2008:
                    a = [0.0, a[-1], 0.0, a[-1], a[-1]]
                if len(a) == k - 1 and year >= 2008 and a[-1] == a[-2]:
                    a.insert(k - 3, 0.0)                # zero distributions left out in print
                if len(a) == k - 2 and year >= 2008 and a[-1] == a[-2]:
                    a[1:1] = [0.0, 0.0]                 # paid-in left out too (Silver Rock Empire (B) 2025: the printed total counts it as zero)
                if len(a) == k:
                    rows.append({"page": i + 1, "section": sec, "name": m[1].strip(), "date": m[2], **dict(zip(cols, a))})
                    continue
            if re.match(r"(sub)?-?total", ln, re.I):
                if len(_amounts(ln)) >= k:
                    totals.append({"section": sec, "label": re.split(r"\s\$?\s?\d", ln)[0], **dict(zip(cols, _amounts(ln)[-k:]))})
                continue
            m = re.match(rf"^(.*?[A-Za-z).])\s+((?:(?:{_AMT})\s*){{{k}}})$", ln) if year >= 2022 else None
            if m:                                       # new commitments without inception date
                rows.append({"page": i + 1, "section": sec, "name": m[1], "date": None, **dict(zip(cols, _amounts(m[2])))})
                continue
            if not re.search(r"\d", ln) and year == 2004:
                orphans.append(ln)
            odd.append((i + 1, sec, ln))
        empty = [r for r in rows if r["page"] == i + 1 and not r["name"]]
        names = [o for o in orphans if re.search(r"(I|V|L\.P\.)$", o)]
        if empty:
            if len(empty) != len(names):
                raise ValueError(f"{year} p. {i + 1}: {len(empty)} rows without name, {len(names)} names without row")
            for r, n in zip(empty, names):
                r["name"] = n
    for r in rows:
        r.update(FIXES.get((year, r["name"]), {}))
        r["name"] = re.sub(r"\s*\(\d\)$", "", r["name"])
    return rows, totals, odd


def check(years=None) -> list[dict]:
    """Column sums minus printed totals; rows whose distributions and value do not add up.

    Known gap: the 2023 total of the opportunistic funds leaves out AC Side Fund III (15,000,000 committed, 278,312 paid in).
    """
    out = []
    for year in years or [y for y in CAPTURES if y not in SCANS and path(y).exists()]:
        rows, totals, _ = read(year)
        for t in totals:
            part = [r for r in rows if r["section"] == t["section"]]
            if "PARTNERSHIP INV" in t["label"].upper():
                part = rows
            if year == 2026 and t["label"] == "Total Private Equity Investments":
                part = [r for r in part if not NOT_FUNDS.search(r["name"])]      # Pursuit is printed below this total
            if (year, t["section"]) in SWAPPED:
                t = {**t, "commitment": t["paid_in"], "paid_in": t["commitment"]}
            out += [{"year": year, "what": t["label"], "column": c, "gap": sum(r[c] for r in part) - t[c]} for c in columns(year)]
        off = [r["name"] for r in rows if abs(r["distributed"] + r["nav"] - r["total_value"]) > 5]
        out.append({"year": year, "what": "rows", "column": "n", "gap": 0, "n": len(rows), "off": len(off), "names": off})
    return out
