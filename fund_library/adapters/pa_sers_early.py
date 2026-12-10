"""Pennsylvania SERS annual reports 1992-1995: per-fund tables from scans.

Each report has the table "Venture Capital Committed, Drawn and Distributed"
and, from 1993, the same table for "Alternative Investments" (buyout and other
private equity): first funding date, commitment, drawn and distributions per
partnership, in $ millions to one decimal, as of December 31. The reports are
Internet Archive copies of publicplansdata.org files (the site no longer serves
them). Pages are image scans. Each table is read from the scan (ocr.py) and
from the PDF's own text layer; the first reading whose columns add up to the
printed totals is kept. Cells corrected after checking the page image are in
FIXES, with the reason in the observation flags.

Observations use source_id "pa_sers" and, where the fund is still in the 1999+
reports, the same position key as legacy.mn_sers (matched on first funding date
and name), so each stake runs on from 1992 into the later reports.
"""
import datetime as dt
import difflib
import re

import pandas as pd

from .. import documents, ocr
from ..config import RAW
from ..names import match_key
from ..schema import OBSERVATIONS, conform
from .legacy import VC

DIR = RAW / "pa_sers"
ARCHIVE = "https://web.archive.org/web/{ts}id_/https://publicplansdata.org/reports/{file}"
# year: capture timestamp, PDF pages of the venture and alternative-investment tables
REPORTS = {
    1992: ("20220309052537", {"venture": [23]}),
    1993: ("20220309052532", {"venture": [16], "alternative": [18]}),
    1994: ("20220309053118", {"venture": [29], "alternative": [31]}),
    1995: ("20220309053102", {"venture": [33], "alternative": [35, 36]}),
}
FOCUS = ["Diversified", "Minority", "Seed/Early", "Early/Later", "Middle/Later", "Later Stage", "Later",
         "Early Stage", "Seed", "National & PA", "Midwest & PA", "National", "Global", "France", "Germany",
         "UK", "Pennsylvania", "PA", "Secondaries", "Distressed Debt", "West", "Europe"]
# Corrections, each checked on the page image: (year, section, printed name) -> values and reason.
# 1993: paid-in of Healthcare Ventures III is printed as $2.5 (seen on the image), below 1992's 5.8;
# the printed total (101.0) implies 8.1, which lies between 1992 (5.8) and 1994 (12.1).
# 1995: distributions of APAX Capital Risque III are printed $1.1 (seen on the image); OCR reads "SIT".
FIXES = {
    (1993, "venture", "Healthcare Ventures III"): {
        "paid_in": 8.1, "fix": "paid-in printed 2.5; printed total implies 8.1 (1992: 5.8, 1994: 12.1)"},
    (1995, "alternative", "APAX Capital Risque III"): {
        "commitment": 5.0, "paid_in": 4.6, "distributed": 1.1, "unread": None,
        "fix": "OCR misread; $1.1 on the page image, as the printed total implies"},
}
_DATE = re.compile(r"^(\d{1,2})/(\d{1,2})/(\d{2})$")
_MONEY = re.compile(r"^(\d{1,3}(?:,\d{3})*|\d+)\.(\d)$")


def _file(year: int) -> str:
    return f"PA_PA-SERS_CAFR_{year}_93.pdf"


def fetch() -> None:
    for year, (ts, _) in REPORTS.items():
        p = documents.fetch(ARCHIVE.format(ts=ts, file=_file(year)), DIR / _file(year), timeout=180, pause=4.0)
        print(f"  {year}: {p.name} ({p.stat().st_size:,} bytes)")


def _money(s: str):
    t = s.strip().replace(" ", "")
    if t[:1] == "S":
        t = "$" + t[1:]                                    # OCR reads $ as S
    if not re.match(r"^\$?[\dOoIl]", t) or (t[:1] != "$" and not t[:1].isdigit()):
        return None
    t = t.lstrip("$").replace(":", ".").translate(str.maketrans("OoIl", "0011"))
    m = _MONEY.match(t)
    return float(m.group(1).replace(",", "") + "." + m.group(2)) if m else None


def _date(s: str):
    m = _DATE.match(s.strip())
    if not m:
        return None
    mo, d, y = int(m.group(1)), int(m.group(2)), int(m.group(3))
    return dt.date(1900 + y, mo, d)


def _split_focus(text: str):
    for f in sorted(FOCUS, key=len, reverse=True):
        if text.endswith(" " + f):
            return text[: -len(f) - 1].strip(), f
    return text.strip(), None


def parse(rows: list[tuple[int, list[str]]]) -> tuple[list[dict], dict | None]:
    """Fund rows and the printed totals of one table: rows are (page, cells) as from ocr.rows."""
    out, total, started = [], None, False
    for page, cells in rows:
        line = " | ".join(cells)
        if not started:
            started = bool(re.search(r"Limited\s*Partnership|^Partnership", line))
            continue
        if re.match(r"^\s*Total\b", line) or (cells and cells[-1].strip().lower() == "total"):
            nums = [v for v in map(_money, cells) if v is not None]
            total = dict(zip(["commitment", "paid_in", "distributed"], nums[-3:])) if len(nums) >= 3 else None
            break
        cells = [c.strip() for c in cells if c.strip() and c.strip() not in {"|"}]
        if not cells:
            continue
        nums = [(i, _money(c)) for i, c in enumerate(cells)]
        nums = [(i, v) for i, v in nums if v is not None]
        date_i = next((i for i, c in enumerate(cells) if _date(c)), None)
        unsigned = any(c in {"*", "•", "·"} for c in cells)
        if not nums and date_i is None:
            if out and not re.search(r"\d", line):          # name carried onto a second line
                out[-1]["name"] += " " + line.replace(" | ", " ")
            continue
        first_num = nums[0][0] if nums else len(cells)
        head = cells[: min(first_num, date_i if date_i is not None else len(cells))]
        head = [c for c in head if c not in {"*", "•", "·"}]
        name = re.sub(r"^[0-9Il]{1,2}\s*\.\s*", "", head[0]) if head else ""
        focus = " ".join(head[1:]) or None
        if not focus:
            name, focus = _split_focus(name)
        vals = [v for _, v in nums]
        rec = {"name": _clean(name.strip()), "focus": focus, "page": page,
               "start": _date(cells[date_i]) if date_i is not None else None,
               "no_contract": unsigned or date_i is None}
        if len(vals) >= 3:
            rec.update(commitment=vals[-3], paid_in=vals[-2], distributed=vals[-1])
        elif len(vals) == 2 and date_i is not None and nums[-1][0] == len(cells) - 1:
            rec.update(commitment=vals[0], paid_in=vals[1], distributed=0.0, blank="distributions blank")
        elif len(vals) == 1 and rec["no_contract"]:
            rec.update(commitment=vals[0], paid_in=0.0, distributed=0.0)
        else:
            rec.update(commitment=None, paid_in=None, distributed=None, unread=line)
        out.append(rec)
    return out, total


def _text_rows(pdf, page: int) -> list[tuple[int, list[str]]]:
    """Lines of the PDF's own text layer, split into name, date and amount cells."""
    from pypdf import PdfReader
    out = []
    for line in (PdfReader(pdf).pages[page - 1].extract_text() or "").splitlines():
        tok = line.split()
        i = next((k for k, t in enumerate(tok) if _date(t) or t in {"*", "•"}), None)
        j = next((k for k, t in enumerate(tok) if _money(t) is not None and k >= (i or 0)), len(tok))
        if i is None:
            i = j
        head = " ".join(tok[:i])
        out.append((page, ([head] if head else []) + tok[i:]))
    return out


def _gaps(funds: list[dict], total: dict | None) -> dict:
    """Column sum minus printed total (None if the total was not read); a missing cell counts as a gap."""
    if not total:
        return {"total": None}
    g = {k: round(sum(f.get(k) or 0 for f in funds) - total[k], 2) for k in total}
    g["unread"] = sum(1 for f in funds if f.get("unread"))
    return g


def _ok(g: dict) -> bool:
    return g.get("total", 0) is not None and g["unread"] == 0 and all(abs(v) <= 0.25 for k, v in g.items()
                                                                       if k != "unread")


def tables() -> pd.DataFrame:
    """All fund rows of the 1992-1995 tables, checked against the printed totals.

    Each table is read twice, from the scan (ocr.rows) and from the PDF's text
    layer; the first reading whose columns add up to the printed totals is kept.
    """
    recs = []
    for year, (_, sections) in REPORTS.items():
        pdf = DIR / _file(year)
        if not pdf.exists():
            continue
        for section, pages in sections.items():
            tried = []
            for how, rows in [("OCR", lambda: [(p, r) for p in pages for r in ocr.rows(pdf, p)]),
                              ("text layer", lambda: [x for p in pages for x in _text_rows(pdf, p)])]:
                funds, total = parse(rows())
                for f in funds:
                    fix = FIXES.get((year, section, f["name"]), {})
                    f.update(fix)
                    f.update(year=year, section=section, file=pdf.name, read=how)
                gaps = _gaps(funds, total)
                tried.append((how, funds, gaps))
                if _ok(gaps):
                    break
            how, funds, gaps = next(((h, f, g) for h, f, g in tried if _ok(g)), tried[0])
            if not _ok(gaps):
                print(f"  WARNING {year} {section}: no reading adds up to the printed totals: "
                      + "; ".join(f"{h} {g}" for h, _, g in tried))
            recs += funds
    return pd.DataFrame(recs)


# Printed names that the matching cannot recognise on its own -> name used for matching
ALIASES = {"CHS": "Code Hennessy & Simmons", "CHS II": "Code Hennessy & Simmons II",
           "Kelso KIA V": "Kelso Investment Associates V", "TDH-11": "TDH II", "NEAVI": "NEA VI",
           "PIA Fund": "P/A Fund", "APA/Fostin II": "P/A Fund", "Grotech PA": "Grotech PA III",
           "Edison Ventures III-PA": "Edison Ventures III"}


def _clean(name: str) -> str:
    """Roman numerals that OCR reads with lower-case l (Keystone-Il, NEPA Venture-ll)."""
    return re.sub(r"(?<=[\s-])[Il]{2,3}\b", lambda m: "I" * len(m.group()), name)


def _legacy_keys() -> pd.DataFrame:
    d = pd.read_csv(VC / "linked_snapshots.csv", dtype=str, keep_default_na=False)
    d = d[d["source"] == "sers"]
    d = d[d["start"].str.match(r"^\d{4}-\d{2}-\d{2}$")]
    g = d.sort_values("asof").groupby("key").agg(name=("name", "first"), start=("start", "first")).reset_index()
    g["start"] = pd.to_datetime(g["start"]).dt.date
    g["nk"] = g["name"].map(lambda n: match_key(ALIASES.get(n, n)))
    return g


def _number(k: str) -> str:
    m = re.search(r"(\d+)$", k or "")
    return m.group(1) if m else ""


def _sim(a: str, b: str, dated: bool = False) -> float:
    """Name similarity of two match keys; 0 if their fund numbers differ.

    With a matching date a number may be missing on one side (1992 prints
    "Grotech PA" for Grotech PA III); without one the numbers must agree.
    """
    if not a or not b:
        return 0.0
    na, nb = _number(a), _number(b)
    if na != nb and not (dated and (na == "" or nb == "")):
        return 0.0
    if a == b:
        return 1.0
    if a.startswith(b) or b.startswith(a):
        return 0.95
    return difflib.SequenceMatcher(None, a, b).ratio()


def _score(nks, start, nk2, start2) -> float:
    """Match score of a fund (keys, first funding date) against another; 0 = no match."""
    dated = bool(start and start2 and abs((start - start2).days) <= 45)
    s = max(_sim(k, nk2, dated) for k in nks)
    if dated and s >= 0.4:
        return s + 0.5
    return s if s >= 0.9 else 0.0


def keys(t: pd.DataFrame) -> pd.DataFrame:
    """One identity per fund across 1992-1995, then the legacy key where the fund runs on.

    Rows join an identity of the same table if their names agree (fund numbers
    equal) and, when both are dated, the first funding dates are within 45 days.
    Only venture rows are matched to the 1999+ keys (legacy.mn_sers has venture
    funds only); the rest get keys of the form early:<name key>|<first funding date>.
    """
    t = t.sort_values(["year", "section"]).reset_index(drop=True)
    t["nk"] = t["name"].map(lambda n: match_key(ALIASES.get(n, n)))
    ident, members = [], []
    for _, r in t.iterrows():
        best, best_s = None, 0.0
        for j, idn in enumerate(ident):
            if idn["section"] != r.section or r.year in idn["years"]:
                continue
            s = _score(idn["nks"], idn["start"], r.nk, r.start)
            if s > best_s:
                best, best_s = j, s
        if best is None:
            ident.append({"section": r.section, "start": r.start, "nks": {r.nk}, "years": {r.year},
                          "name": ALIASES.get(r["name"], r["name"])})
            best = len(ident) - 1
        else:
            idn = ident[best]
            idn["nks"].add(r.nk)
            idn["years"].add(r.year)
            idn["start"] = r.start or idn["start"]
            idn["name"] = ALIASES.get(r["name"], r["name"])
        members.append(best)
    t["ident"] = members
    leg = _legacy_keys()
    key_of = {}
    for j, idn in enumerate(ident):
        cand = [(_score(idn["nks"], idn["start"], L.nk, L.start), L.key) for L in leg.itertuples()]
        s, k = max(cand) if cand and idn["section"] == "venture" else (0, None)
        key_of[j] = k if s > 0 else f"early:{match_key(idn['name'])}|{idn['start'] or 'nodate'}"
    t["position_key"] = t["ident"].map(key_of)
    return t


def load():
    if not all((DIR / _file(y)).exists() for y in REPORTS):
        return conform(pd.DataFrame(), OBSERVATIONS), documents.table([])
    t = keys(tables())
    docs, doc_of = [], {}
    for year, (ts, _) in REPORTS.items():
        f = DIR / _file(year)
        rec = documents.record("pa_sers", f, as_of=dt.date(year, 12, 31),
                               url=f"https://publicplansdata.org/reports/{f.name}",
                               archive_url=ARCHIVE.format(ts=ts, file=f.name), parser="pa_sers_early")
        docs.append(rec)
        doc_of[f.name] = rec["doc_id"]
    obs = pd.DataFrame({
        "obs_id": [f"pa_sers:early{r.year}:{r.section[:3]}:{i}" for i, r in enumerate(t.itertuples(), 1)],
        "source_id": "pa_sers",
        "doc_id": t["file"].map(doc_of),
        "page": t["page"],
        "as_of": [dt.date(y, 12, 31) for y in t["year"]],
        "position_key": t["position_key"],
        "name": t["name"],
        "section": t["section"],
        "strategy_raw": [f"{s} capital table: {f}" if s == "venture" else f"alternative investments table: {f}"
                         for s, f in zip(t["section"], t["focus"].fillna(""))],
        "start": [d.isoformat() if d else None for d in t["start"]],
        "vintage": [d.year if d else None for d in t["start"]],
        "commitment": t["commitment"] * 1e6,
        "paid_in": t["paid_in"] * 1e6,
        "distributed": t["distributed"] * 1e6,
        "currency": "USD",
        "flags": [f"printed in $ millions (one decimal); read from the {how}"
                  + ("; no contract yet" if nc else "")
                  + (f"; {b}" if isinstance(b, str) else "")
                  + (f"; corrected: {fx}" if isinstance(fx, str) else "")
                  for how, nc, b, fx in zip(t["read"], t["no_contract"], t.get("blank", [None] * len(t)),
                                            t.get("fix", [None] * len(t)))],
    })
    return conform(obs, OBSERVATIONS), documents.table(docs)
