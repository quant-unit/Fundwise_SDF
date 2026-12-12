"""Washington State Investment Board: quarterly reports December 1995 to December 2002.

27 scanned reports released on 2026-12-11 under a records request (PRR 26-161);
June 1996 and September 2000 were destroyed under WSIB's retention schedule.
Every report lists all private equity stakes with cumulative amounts in whole
dollars. Three tables:

  summary  "Alternative investments by classification" (1995-12 to 2000-12): commitment,
           invested, valuation, distributions, total value, gain; from 1999 also start and IRR
  account  "Venture and other account" (1995-12 to 2000-12, all stakes but KKR's): IRR, first
           investment month, the same amounts and the total value one quarter before
  overview "Portfolio overview by strategy" (2001-03 to 2002-12): also unfunded and multiple

Pages are scans. Each cell is read up to five times (three band passes and one
full-page pass of ocr.py, and the PDF's own text layer). Cells are placed by
position (right edge of the column), and for each row the readings are combined
so that total = valuation + distributions and gain = total - invested hold.
Rows of the summary and account tables of one quarter are then compared.

September 2002 is the "Post Venture" exhibit: distributed shares are counted at
WSIB's sale price, not at the manager's distribution value as in all other
reports. Its distributions and IRRs do not chain with the other quarters.
"""
import datetime as dt
import re
import zipfile
from collections import Counter, defaultdict
from difflib import SequenceMatcher
from functools import lru_cache
from itertools import product

import numpy as np
import pandas as pd

from .. import documents, ocr
from ..config import DATA, LEGACY, RAW
from ..schema import OBSERVATIONS, conform

DIR = RAW / "wsib"
ZIPS = DATA / "requests" / "wsib"
NAME = re.compile(r"^PE (\d{4})Q([1-4])\.pdf$")
PASSES = [(5, 5), (6, 8), (4, 5)]           # (scale, bands) of ocr.band_cells
MORE = [(6, 12), (5, 8), (7, 9), (3, 6)]    # added for the smaller, fainter print of 2001 and 2002
MONEY = {"summary": ["commitment", "paid_in", "nav", "distributed", "total_value", "gain"],
         "account": ["commitment", "paid_in", "nav", "distributed", "total_value", "prior_total"],
         "overview": ["commitment", "paid_in", "unfunded", "nav", "distributed", "total_value", "gain"],
         "overview_2001Q4": ["commitment", "paid_in", "nav", "distributed"]}
SECTIONS = [("VENTURE CAPITAL", "venture"), ("QUISITION", "buyout"), ("BUYOUT", "buyout"), ("MEZZANINE", "mezzanine"),
            ("INTERNATIONAL", "international"), ("DISTRESSED", "distressed"), ("SPECIAL SITUATIONS", "special situations"),
            ("NATURAL RESOURCES", "natural resources"), ("REAL ESTATE", "real estate")]
MONTHS = {m: i + 1 for i, m in enumerate("jan feb mar apr may jun jul aug sep oct nov dec".split())}


def fetch() -> None:
    """Unpack the reports from WSIB's zip files in data/requests/wsib/."""
    DIR.mkdir(parents=True, exist_ok=True)
    n = 0
    for z in sorted(ZIPS.glob("*.zip")):
        with zipfile.ZipFile(z) as f:
            for m in f.namelist():
                if NAME.match(m) and not (DIR / m).exists():
                    (DIR / m).write_bytes(f.read(m))
                    n += 1
    print(f"  {n} reports unpacked, {len(list(DIR.glob('PE *.pdf')))} in {DIR.name}/")


# ---- reading cells -------------------------------------------------------

_DIGIT = str.maketrans({"O": "0", "o": "0", "Q": "0", "D": "0", "l": "1", "I": "1", "|": "1", "!": "1", "i": "1",
                        "B": "8", "Z": "2", "z": "2", "T": "7", "G": "6", "g": "9", "s": "5", "S": "5", "£": "6"})


def money(text: str) -> list[tuple[int, float]]:
    """Readings of one amount cell as (value, weight); every amount is printed with a $ sign."""
    t = text.strip().strip("_.-•*'` ")
    if not re.search(r"[\d$]|^[sS(]*[oO0]\)?$", t) or re.search(r"[A-Za-z]{4}", t) or "%" in t or "/" in t:
        return []
    neg = t.startswith(("(", "{", "[")) or t.endswith((")", "}"))
    body = t.strip("(){}[] ")
    if body[:1] == "$":
        heads = [(body[1:], 1.0)]
    elif body[:1] in "Ss":
        heads = [(body[1:], 0.9)]
    else:                                        # $ read as a digit, or lost
        heads = [(body[1:], 0.6), (body, 0.4)]
    out = []
    for h, w in heads:
        h = h.strip().replace(" ", "").replace("'", ",").translate(_DIGIT)
        if not h or re.search(r"[^\d.,:;]", h):
            continue
        groups = [g for g in re.split(r"[.,:;]+", h) if g]
        digits = "".join(groups)
        if not digits or len(digits) > 11:
            continue
        good = len(groups[0]) <= 3 and all(len(g) == 3 for g in groups[1:]) and (digits[0] != "0" or digits == "0")
        if not good:
            w *= 0.25
        v = int(digits)
        if v < 100 and v % 10 == 0:              # "$0" read as "50" or "$50"
            v = 0
        out.append((-v if neg else v, w))
    return out


def _split(text: str, x0: float, x1: float) -> list[tuple[str, float, float]]:
    """A cell that holds several amounts, cut before each $ sign (positions by character count)."""
    cuts = [m.start() for m in re.finditer(r"(?<=[\d)%x])\s*\(?\$", text)]
    if not cuts:
        return [(text, x0, x1)]
    w = (x1 - x0) / max(len(text), 1)
    ends = cuts + [len(text)]
    return [(text[a:b].strip(), x0 + a * w, x0 + b * w) for a, b in zip([0] + cuts, ends)]


def _tokens(pdf, page: int) -> pd.DataFrame:
    """All readings of the cells of one page: reader, box, tilt-corrected y, text."""
    recs = []
    passes = PASSES + (MORE if NAME.match(pdf.name).group(1) >= "2001" else [])
    reads = [(f"s{s}b{b}", ocr.band_cells(pdf, page, s, b)) for s, b in passes] + [("page", ocr.cells(pdf, page))]
    tilt = ocr.slope(reads[0][1])
    for reader, c in reads:
        for r in c.itertuples():
            for t, a, b in _split(r.text, r.x0, r.x1):
                recs.append((reader, a, b, (r.y0 + r.y1) / 2, r.y1 - r.y0, t))
    import pdfplumber
    with pdfplumber.open(pdf) as d:
        p = d.pages[page - 1]
        words = p.extract_words(x_tolerance=3.2, y_tolerance=2, keep_blank_chars=False)
        L, T, W, H = p.bbox[0], p.bbox[1], float(p.width), float(p.height)
        for w in words:
            recs.append(("text", (w["x0"] - L) / W, (w["x1"] - L) / W, ((w["top"] + w["bottom"]) / 2 - T) / H,
                         (w["bottom"] - w["top"]) / H, w["text"]))
    t = pd.DataFrame(recs, columns=["reader", "x0", "x1", "y", "h", "text"])
    t["ys"] = t.y - tilt * (t.x0 + t.x1) / 2
    return t


def _rows(t: pd.DataFrame) -> pd.Series:
    """Row number of every token: peaks of the vertical density of the amounts and dates."""
    m = t[t.text.map(lambda s: bool(re.match(r"^[($]*[$S]?[\d,.]{5,}", s)) or s in {"$0", "SO", "so", "50", "S0"})]
    grid = np.arange(0, 1, 0.0004)
    dens = np.zeros_like(grid)
    for y in m.ys:
        dens += np.exp(-0.5 * ((grid - y) / 0.0012) ** 2)
    peaks = [i for i in range(1, len(grid) - 1) if dens[i] >= dens[i - 1] and dens[i] > dens[i + 1] and dens[i] >= 1.5]
    keep = []
    for i in sorted(peaks, key=lambda i: -dens[i]):
        if all(abs(grid[i] - grid[j]) > 0.0055 for j in keep):
            keep.append(i)
    ys = np.sort(grid[keep])
    if len(ys) == 0:
        return pd.Series(-1, index=t.index)
    d = np.abs(t.ys.values[:, None] - ys[None, :])
    k = d.argmin(1)
    return pd.Series(np.where(d.min(1) < 0.005, k, -1), index=t.index), ys


def _columns(t: pd.DataFrame, k: int) -> list[float]:
    """Right edges of the k amount columns, left to right."""
    m = t[t.text.map(lambda s: bool(re.match(r"^\(?[$S5]?[\d,. ]{5,}\)?$", s)))]
    grid = np.arange(0.2, 1.0, 0.001)
    dens = np.zeros_like(grid)
    for x in m.x1:
        dens += np.exp(-0.5 * ((grid - x) / 0.006) ** 2)
    out = []
    for i in np.argsort(-dens):
        if all(abs(grid[i] - x) > 0.045 for x in out):
            out.append(float(grid[i]))
        if len(out) == k:
            break
    return sorted(out)


def kind(t: pd.DataFrame) -> str | None:
    text = " ".join(t[t.y < 0.4].text).upper()
    if "STOCK DISTRIBUTIONS" in text and "PUBLIC SECURITIES" in text:
        return None
    if "CLASSIFICATION" in text:
        return "summary"
    if "VENTURE AND OTHER" in text:
        return "account"
    return "overview" if "OVERVIEW" in text or "PORTFOL" in text else None


# ---- combining the readings of one row -----------------------------------

def _options(reads: list[tuple[str, str]]) -> dict[int, float]:
    """Value -> summed weight over readers (one vote per reader and value)."""
    best = {}
    for reader, text in reads:
        for v, w in money(text):
            best[(reader, v)] = max(best.get((reader, v), 0), w)
    out = defaultdict(float)
    for (_, v), w in best.items():
        out[v] += w
    return dict(sorted(out.items(), key=lambda kv: -kv[1])[:7])


def solve(opt: dict[str, dict[int, float]], cols: list[str]) -> dict:
    """Pick one value per amount so that the row adds up and has most support.

    A value no reader saw is allowed only if the other cells of the row imply it.
    """
    o = {c: dict(opt.get(c, {})) for c in cols}
    has_gain = "gain" in cols
    nav, dis, tot = o["nav"], o["distributed"], o.get("total_value", {})
    inv, gain = o["paid_in"], o.get("gain", {})
    res = {"ok": False}
    if "total_value" not in cols:
        for c in cols:
            res[c] = max(o[c], key=o[c].get) if o[c] else None
        return res
    best = (-1.0, None)
    N, D, T = list(nav) + [None], list(dis) + [None], list(tot) + [None]
    I, G = list(inv) + [None], (list(gain) + [None]) if has_gain else [None]
    for n, d, v in product(N, D, T):
        miss = (n is None) + (d is None) + (v is None)
        if miss > 1:
            continue
        s = nav.get(n, 0) + dis.get(d, 0) + tot.get(v, 0)
        if n is None:
            n = v - d
        elif d is None:
            d = v - n
        elif v is None:
            v = n + d
        ok1 = miss == 0 and abs(n + d - v) <= 2
        if not ok1 and miss == 0:
            s -= 2.5
        if ok1:
            s += 3
        for i, g in product(I, G):
            m2 = (i is None) + (g is None)
            s2 = s + inv.get(i, 0) + gain.get(g, 0)
            if has_gain:
                if m2 == 2:
                    continue
                if i is None:
                    i = v - g
                elif g is None:
                    g = v - i
                elif abs(v - i - g) <= 2:
                    s2 += 3
                else:
                    s2 -= 2.5
            if n < 0 and nav.get(n, 0) == 0:
                s2 -= 2
            if s2 > best[0]:
                best = (s2, dict(nav=n, distributed=d, total_value=v, paid_in=i, gain=g,
                                 ok=ok1 and (not has_gain or (m2 == 0 and abs(v - i - g) <= 2)) or
                                 (miss <= 1 and has_gain and m2 == 0 and abs(v - i - g) <= 2)))
    if best[1]:
        res.update(best[1])
    for c in cols:
        if c not in res:
            res[c] = max(o[c], key=o[c].get) if o[c] else None
    res["support"] = round(sum(o[c].get(res.get(c), 0) for c in cols), 2)
    res["seen"] = sum(1 for c in cols if o[c].get(res.get(c), 0) > 0)
    return res


def _vote(texts: list[str], pattern: str, clean=lambda s: s):
    c = Counter(clean(m.group()) for s in texts for m in [re.search(pattern, s)] if m)
    return c.most_common(1)[0][0] if c else None


def _pct(s: str):
    s = s.replace(" ", "").replace("•", "-").replace(",", ".")
    m = re.search(r"(\(?)(-?)(\d*\.\d+)%?(\)?)", s)
    if not m:
        return None
    v = float(m.group(3))
    return -v if m.group(1) or m.group(2) or m.group(4) else v


def _month(s: str):
    m = re.search(r"\b(\d{2})\s*[/{!1]\s*((?:19|20)\d{2})\b", s.replace("B", "8").replace("O", "0"))
    if m and 1 <= int(m.group(1)) <= 12:
        return f"{m.group(2)}-{m.group(1)}"
    m = re.search(r"\b([A-Z][a-z]{2})[-. ]{1,2}([\dOoBS]{2})\b", s)
    if m and m.group(1).lower() in MONTHS:
        y = int(m.group(2).translate(_DIGIT))
        return f"{1900 + y if y > 50 else 2000 + y}-{MONTHS[m.group(1).lower()]:02d}"
    return None


def read_page(pdf, page: int, stem: str) -> tuple[str | None, list[dict]]:
    t = _tokens(pdf, page)
    table = kind(t)
    if table is None:
        return None, []
    cols = MONEY["overview_2001Q4" if table == "overview" and stem == "2001Q4" else table]
    t["row"], ys = _rows(t)
    edges = _columns(t, len(cols))
    out = []
    for k in range(len(ys)):
        r = t[t.row == k]
        reads = defaultdict(list)
        rest = defaultdict(list)
        for x in r.itertuples():
            j = int(np.argmin([abs(x.x1 - e) for e in edges]))
            if abs(x.x1 - edges[j]) < 0.03 and money(x.text) and not _month(x.text):
                reads[cols[j]].append((x.reader, x.text))
            else:
                rest[x.reader].append(x)
        opt = {c: _options(v) for c, v in reads.items()}
        if sum(len(v) > 0 for v in opt.values()) < 2:
            continue
        rec = solve(opt, cols)
        others = {q: sorted(v, key=lambda x: x.x0) for q, v in rest.items()}
        left = edges[0] - 0.075
        names = {q: " ".join(x.text for x in v if x.x0 < left and not _month(x.text) and not re.search(r"\d%", x.text)
                             and re.search(r"[A-Za-z0-9]", x.text)).strip() for q, v in others.items()}
        rec["names"] = {q: n for q, n in names.items() if n}
        rec["start"] = _best([_month(x.text) for v in others.values() for x in v])
        if table == "account":
            p = [x.text for v in others.values() for x in v if "%" in x.text and x.x1 < edges[0]]
        else:
            p = [x.text for v in others.values() for x in v if re.search(r"\d%|\.\d{1,2}\)?$", x.text) and x.x0 > edges[-1]
                 and "x" not in x.text]
        reads = [v for v in map(_pct, p) if v is not None]
        rec["irr"] = _best(reads)
        if table == "overview" and stem == "2001Q4":   # three columns: standard IRR, post venture IRR, difference
            col = defaultdict(list)
            for v in others.values():
                for x in v:
                    if re.search(r"\d%|\.\d{1,2}\)?$", x.text) and "x" not in x.text and _pct(x.text) is not None:
                        off = x.x1 - edges[-1]
                        j = int(np.argmin([abs(off - o) for o in IRR_2001Q4]))
                        if abs(off - IRR_2001Q4[j]) < 0.022:
                            col[j].append(_pct(x.text))
            a, b, c = (Counter(col[j]) for j in range(3))
            fits = [(a[u] + b[v] + c[w], u) for u in a for v in b for w in c if abs(abs(v - u) - abs(w)) < 0.051]
            reads = col[0]
            rec["irr"] = max(fits)[1] if fits else _best(reads)
        rec["irr_share"] = round(sum(abs(v) == abs(rec["irr"]) for v in reads) / len(reads), 2) if reads else None
        rec["irr_reads"] = dict(Counter(reads))
        rec["held_under_1y"] = any("*" in s for s in p)
        mult = [x.text for v in others.values() for x in v if re.match(r"^\d{0,2}[.,]\d\d\s*[x*X]$", x.text)]
        rec["multiple"] = _best([float(re.sub(r"[^\d.]", "", m.replace(",", "."))) for m in mult])
        rec.update(table=table, page=page, y=float(ys[k]), opt=opt)
        out.append(rec)
    if table == "summary":                       # section headers: printed lines without amounts
        used = [r["y"] for r in out]
        heads = defaultdict(list)
        for x in t[(t.reader != "text") & (t.x0 < 0.2)].itertuples():
            up = x.text.upper()
            s = next((v for k, v in SECTIONS if k in up), None)
            if s and "TOTAL" not in up and "ALTERNATIVE" not in up and "MANAGERS" not in up and "VENTURE AND" not in up \
                    and all(abs(x.ys - u) > 0.004 for u in used):
                heads[s].append(x.ys)
        for r in out:
            above = [(float(np.median(v)), s) for s, v in heads.items() if np.median(v) < r["y"]]
            r["section"] = max(above)[1] if above else None
    return table, out


def _best(vals):
    c = Counter(v for v in vals if v is not None)
    return c.most_common(1)[0][0] if c else None


# ---- linking rows to WSIB's positions ------------------------------------

# Earlier names of stakes that the December 2002 list (legacy.wsib) shows under a new name
OLD_NAMES = {"W0019": ["Sovereign Financial Services"], "W0026": ["Menlo Venture Partners"],
             "W0033": ["SOFTBANK Technology Ventures VI"], "W0013": ["Evergreen III (Hancock)"],
             "W0024": ["Materia Ventures (formerly Pierce Nordquist Partners)"], "W0050": ["Advent VIII (TA)"],
             "W0084": ["John Hancock Venture Capital Fund II", "John Hancock Venture Cap. Fund II"],
             "W0021": ["John Hancock Venture Cap. Fund"], "W0090": ["Capital Resource Lenders IV"],
             "W0086": ["Phoenix Partners (Secondary)"], "W0148": ["Fidelity Galileo Fund"],
             "W0151": ["CSFB Global Opportunities Partners"], "W0027": ["Menlo Ventures III"],
             "W0135": ["Hancock Int'l Private Equity II - Directs", "Hancock Int'l Private Equity Partners II - Direct Fund",
                       "HarbourVest Internat'l II - Directs", "Harbourvest Int'l Private Equity Partners II-Direct Fund"],
             "W0136": ["Hancock Int'l Private Equity II - P'ships", "Hancock Int'l Private Equity Partners II-Partnership Fund",
                       "HarbourVest Internat'l II - Partnerships", "Harbourvest Int'l Private Equity Partners II-Partnership Fund"],
             "W0137": ["HarbourVest Internat'l III - Directs", "Harbourvest Int'l Private Equity Partners III-Direct Fund"],
             "W0138": ["HarbourVest Internat'l III - Partnerships",
                       "Harbourvest Int'l Private Equity Partners III-Partnership Fund"],
             "W0120": ["Apax Europe IV-A"], "W0132": ["KBEMF III"], "W0142": ["Nordic Capital Fund III Alpha"], "W0115": ["Warburg, Pincus Equity Partners"],
             "W0108": ["KKR Beatrice/ConAgra - Direct"], "W0109": ["KKR DAW Forest Products - Direct"],
             "W0111": ["KKR Red Lion Inns - Direct"], "W0060": ["Boston Ventures Limited Partnership V"],
             "W0061": ["Boston Ventures Limited Partnership VI"], "W0058": ["Banc Fund IV Trust"], "W0059": ["Banc Fund V"],
             "W0131": ["Doughty Hanson & Co. Fund III"], "W0130": ["Doughty Hanson & Co. Fund II"],
             "W0125": ["CCP VI No. 2.1", "Charterhouse Capital Partners VI"]}
_ROMAN = {"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6, "VII": 7, "VIII": 8, "IX": 9, "X": 10}


_CODE = re.compile(r"^((VC|SMCF|SMCR|SCR|MCR|LCR|LCF|OT|ORE|MZ|DST|FOF|COH|Int'l)\s+)+")


def _norm(name: str) -> str:
    """Printed name for comparison: OCR spellings of Roman numerals undone, numerals as digits."""
    name = _CODE.sub("", name)
    s = re.sub(r"\(\s*[Al1]\s*\)|,?\s*L\.?P\.?$", " ", name)
    s = re.sub(r"&l?", " and ", s)
    out = []
    for w in re.findall(r"[A-Za-z0-9!|'.]+", s):
        w = w.strip(".'")
        num = re.sub(r"[1l!|i]", "I", w).replace("v", "V").replace("x", "X")
        out.append(str(_ROMAN[num]) if num in _ROMAN and not (w.isdigit() and len(w) == 1 and w != "1") else w.lower())
    return " ".join(out)


def _reference() -> pd.DataFrame:
    """All 156 stakes of the December 2002 report as parsed before (legacy.wsib)."""
    from .legacy import WSIB
    d = pd.read_csv(WSIB / "wsib_snapshots.csv", dtype={"id": str, "start": str})
    d = d[d["asof"].astype(str) == "2002-12-31"].copy()
    d["month"] = d["start"].map(lambda s: _month(s) if isinstance(s, str) else None)
    d["norms"] = [[_norm(n)] + [_norm(o) for o in OLD_NAMES.get(i, [])] for i, n in zip(d["id"], d["name"])]
    return d


def _months_apart(a: str, b: str) -> int:
    return abs((int(a[:4]) - int(b[:4])) * 12 + int(a[5:]) - int(b[5:]))


@lru_cache(maxsize=None)
def _sim(a: str, b: str) -> float:
    m = SequenceMatcher(None, a, b)
    return m.ratio() if m.real_quick_ratio() >= 0.45 and m.quick_ratio() >= 0.45 else 0.0


def dates_from_account(summary: list[dict], account: list[dict]) -> None:
    """Start months for summary rows printed without one (1995-1998): the account row with the same amounts."""
    key = lambda r: tuple(r.get(c) for c in ["commitment", "paid_in", "nav", "distributed"])  # noqa: E731
    known = defaultdict(set)
    for r in account:
        known[key(r)].add(r.get("start"))
    for r in summary:
        hit = known.get(key(r), set())
        if not r.get("start") and len(hit) == 1:
            r["start"] = next(iter(hit))


def match(rows: list[dict], ref: pd.DataFrame, as_of: dt.date) -> None:
    """Give each fund row of one table its position id, one row per id, best scores first.

    The score adds the name agreement (best reader), an equal first investment
    month and an equal commitment.
    """
    scored = []
    now = f"{as_of.year}-{as_of.month:02d}"
    ref = ref[ref["month"].map(lambda m: isinstance(m, str) and (m <= now or _months_apart(m, now) <= 16))
              | (as_of >= dt.date(2002, 9, 30))]
    for k, r in enumerate(rows):
        if r.get("start") and not "1980-01" <= r["start"] <= f"{as_of.year + 1}-12":
            r["start"] = None                    # misread year
        names = [_norm(n) for n in r["names"].values()]
        for x in ref.itertuples():
            sims = sorted((max(_sim(a, b) for b in x.norms) for a in names), reverse=True)
            s = float(np.mean(sims[:3])) if sims else 0.0
            if s < 0.45:
                continue
            if r.get("start") and x.month:
                s += 0.5 if r["start"] == x.month else (0.2 if _months_apart(r["start"], x.month) <= 1 else -0.1)
            if r.get("commitment") and abs(r["commitment"] - x.commitment) <= 0.001 * x.commitment:
                s += 0.15
            scored.append((s, k, x.id))
    used = set()
    for s, k, i in sorted(scored, reverse=True):
        if "id" not in rows[k] and i not in used and s >= 0.55:
            rows[k]["id"], rows[k]["id_score"] = i, round(s, 2)
            used.add(i)


# Cells corrected after looking at the enlarged page image: (quarter, position) -> values.
# Each corrected row adds up (total, gain or printed multiple) and closes the printed section totals.
FIXES = {
    ("2001Q2", "W0145"): {"unfunded": 36752404},
    ("2001Q3", "W0004"): {"unfunded": 39466666},
    ("2001Q3", "W0011"): {"irr": 12.6},
    ("2001Q3", "W0013"): {"nav": 452879, "total_value": 37153923},
    ("2001Q3", "W0030"): {"unfunded": 2500000},
    ("2001Q3", "W0031"): {"unfunded": 17500000},
    ("2001Q3", "W0032"): {"unfunded": 180000000},
    ("2001Q3", "W0035"): {"unfunded": 90750000},
    ("2001Q3", "W0036"): {"unfunded": 857000},
    ("2001Q3", "W0037"): {"unfunded": 21942000, "gain": -14996164},
    ("2001Q3", "W0038"): {"nav": 8998870, "total_value": 8998870, "unfunded": 89431250, "gain": -1569880},
    ("2001Q3", "W0045"): {"irr": 5.5},
    ("2001Q3", "W0072"): {"irr": -0.2},
    ("2001Q3", "W0087"): {"unfunded": 27969056},
    ("2001Q3", "W0089"): {"distributed": 12322291},
    ("2001Q3", "W0107"): {"unfunded": 118696755},
    ("2001Q3", "W0114"): {"unfunded": 56284769},
    ("2001Q3", "W0115"): {"nav": 391972651, "total_value": 427394251},
    ("2001Q3", "W0141"): {"unfunded": 320481780},
    ("2001Q3", "W0143"): {"unfunded": 53916799},
    ("2001Q3", "W0145"): {"irr": -22.0},
    ("2001Q4", "W0019"): {"distributed": 93094585},
    ("2001Q4", "W0026"): {"distributed": 3942087},
    ("2001Q4", "W0035"): {"distributed": 2286914},
    ("2001Q4", "W0083"): {"nav": 10997668},
    ("2001Q4", "W0087"): {"nav": 26231891},
    ("2001Q4", "W0095"): {"nav": 16427797},
    ("2001Q4", "W0137"): {"multiple": 0.64},
    ("2001Q4", "W0143"): {"multiple": 0.98},
    ("2002Q1", "W0070"): {"irr": -8.9},
    ("2002Q2", "W0038"): {"unfunded": 75818750},
    ("2002Q2", "W0039"): {"unfunded": 38400000},
    ("2002Q2", "W0042"): {"unfunded": 392369706},
    ("2002Q2", "W0060"): {"commitment": 39000000},
    ("2002Q2", "W0083"): {"unfunded": 41400000},
    ("2002Q2", "W0085"): {"unfunded": 112500000},
    ("2002Q2", "W0122"): {"irr": 12.0},
    ("2002Q2", "W0127"): {"nav": 10859242, "distributed": 56621859},
    ("2002Q2", "W0128"): {"total_value": 108662679},
    ("2002Q2", "W0149"): {"unfunded": 0},
    ("2002Q2", "W0151"): {"unfunded": 31875000},
    ("2002Q2", "W0156"): {"irr": 4.9},
    ("2002Q3", "W0002"): {"nav": 12658100, "distributed": 19966526},
    ("2002Q3", "W0019"): {"unfunded": 132885350},
    ("2002Q3", "W0033"): {"gain": -14283366},
    ("2002Q3", "W0042"): {"unfunded": 384862373},
    ("2002Q3", "W0048"): {"gain": -22664479},
    ("2002Q3", "W0050"): {"nav": 7660867, "distributed": 13888118},
    ("2002Q3", "W0079"): {"gain": 11314509},
    ("2002Q3", "W0129"): {"paid_in": 17884565, "unfunded": 77891339},
    ("2002Q3", "W0134"): {"nav": 19408388},
    ("2002Q3", "W0137"): {"paid_in": 48847668, "gain": -15828159},
    ("2002Q3", "W0142"): {"unfunded": 5815894},
    ("2002Q3", "W0147"): {"nav": 30866566, "distributed": 6068735, "gain": -3064699},
    ("2002Q3", "W0149"): {"paid_in": 43785829, "gain": -9677029},
}


# ---- one report: sections, printed totals, repairs -----------------------

CODES = {"VC": "venture", "SCR": "small corporate restructuring", "SMCR": "small/medium corporate restructuring",
         "SMCF": "small/medium corporate finance", "MCR": "medium corporate restructuring",
         "LCR": "large corporate restructuring", "LCF": "large corporate finance", "SF": "SF", "SD": "SD", "OT": "other",
         "ORE": "ORE", "MZ": "mezzanine", "INTL": "international", "FOF": "fund of funds", "DST": "distressed",
         "DI": "DI", "COH": "COH"}
_TOTAL = re.compile(r"OTAL|[Ss]ub[a-z]*tal|[Ss]u[bo]o?t?[ao]|uboal|ubto|uoto|Su[bo]to|rand T|TOTAL|S?Suooal|suboali|ubrotal")
IRR_2001Q4 = [0.090, 0.136, 0.186]               # right edges of the three IRR columns, from the last amount column
_NOT_FUND = re.compile(r"STOCK|UNREAL|REALIZED|REALILED|INCLUDING|PERFORMANCE")
SUMMED = ["commitment", "paid_in", "unfunded", "nav", "distributed", "total_value", "gain"]


def _is_total(r: dict) -> bool:
    return 2 * sum(bool(_TOTAL.search(n)) for n in r["names"].values()) > len(r["names"])


def _candidates(r: dict, c: str) -> dict[int, float]:
    """Readings of a cell plus the values its row implies (small weight)."""
    out = dict(r["opt"].get(c, {}))
    v = {k: r.get(k) for k in SUMMED}
    imp = {"nav": ("total_value", "distributed"), "distributed": ("total_value", "nav"),
           "gain": ("total_value", "paid_in")}
    if c in imp and all(v[k] is not None for k in imp[c]):
        out.setdefault(v[imp[c][0]] - v[imp[c][1]], 0.2)
    if c == "total_value" and v["nav"] is not None and v["distributed"] is not None:
        out.setdefault(v["nav"] + v["distributed"], 0.2)
    if c == "paid_in" and v["total_value"] is not None and v["gain"] is not None:
        out.setdefault(v["total_value"] - v["gain"], 0.2)
    if r.get(c) is not None:
        out.setdefault(r[c], 0.0)
    return out


def _adds_up(r: dict) -> bool:
    """total = valuation + distributions and gain = total - invested; without a gain column (2001-12)
    the printed multiple = total / invested."""
    tv, n, d, i, g, m = (r.get(k) for k in ["total_value", "nav", "distributed", "paid_in", "gain", "multiple"])
    if tv is None and n is not None and d is not None:
        tv = n + d
    if tv is None or i is None:
        return False
    return (abs((n or 0) + (d or 0) - tv) <= 2 and (g is None or abs(tv - i - g) <= 2)
            and (g is not None or r.get("table") != "overview" or not m or i == 0 or abs(tv / i - m) <= 0.0151))


def _close(rows: list[dict], total: dict, c: str, tol: int) -> list[tuple[dict, int]] | None:
    """Fewest changes of cells (or of the printed total's reading) after which column c adds up."""
    gap = sum(r[c] or 0 for r in rows) - (total[c] if total[c] is not None else 0)
    if total[c] is not None and abs(gap) <= tol:
        return []
    moves = []                                   # (change of the gap, cost, row, new value)
    for r in rows:
        if r.get("corrected"):
            continue
        own = r["opt"].get(c, {}).get(r[c], 0)
        moves += [(v - (r[c] or 0), own - w, r, v) for v, w in _candidates(r, c).items()
                  if v != r[c] and _adds_up({**r, c: v}) >= _adds_up(r)]
    own = total["opt"].get(c, {}).get(total[c], 0)
    moves += [((total[c] or 0) - v, own - w, total, v) for v, w in _candidates(total, c).items() if v != total[c]]
    hit = [(m[1], [m]) for m in moves if abs(gap + m[0]) <= tol]
    if not hit:
        hit = [(a[1] + b[1], [a, b]) for i, a in enumerate(moves) for b in moves[i + 1:]
               if a[2] is not b[2] and abs(gap + a[0] + b[0]) <= tol]
    if not hit and len(moves) <= 220:
        by = defaultdict(list)
        for m in moves:
            by[round(m[0] / 1000)].append(m)
        for i, a in enumerate(moves):
            for b in moves[i + 1:]:
                want = -(gap + a[0] + b[0])
                for k in (-1, 0, 1):
                    hit += [(a[1] + b[1] + m[1], [a, b, m]) for m in by.get(round(want / 1000) + k, [])
                            if abs(want - m[0]) <= tol and len({id(a[2]), id(b[2]), id(m[2])}) == 3]
    if not hit:
        return None
    return [(m[2], m[3]) for m in min(hit, key=lambda h: h[0])[1]]


def assemble(rows: list[dict], table: str, stem: str) -> tuple[list[dict], list[str]]:
    """Fund rows of one table with their sections, after repairs; and notes on columns that do not add up."""
    cols = [c for c in SUMMED if c in MONEY["overview_2001Q4" if stem == "2001Q4" else table]]
    notes, funds, block = [], [], []
    grand, last = None, None
    for r in rows:
        up = " ".join(r["names"].values()).upper()
        if _NOT_FUND.search(up):
            continue
        if table == "summary":                   # a section running on to the next page has no header there
            r["section"] = last = r.get("section") or last
        if not _is_total(r):
            block.append(r)
            continue
        if re.search(r"ALTERNATIVE|RAND T|PARTNERSHIP INVESTMENT", up):
            grand = r
            if table == "account":
                funds += block
                block = []
            continue
        if table == "overview":
            code = Counter(m for n in r["names"].values() for k in CODES
                           for m in [k] if re.search(rf"[: ]{k}\b", n.upper().replace("'", "").replace("INT1", "INTL")))
            r["section"] = code.most_common(1)[0][0] if code else None
            for b in block:
                b["section"] = r["section"]
        label = r.get("section") or "?"
        part = [b for b in block if b.get("section") == r.get("section")] if table == "summary" else block
        for _ in range(2):                       # a repair in one column can imply one in another
            for c in cols:
                fix = _close(part, r, c, tol=len(part) + 1)
                for row, v in fix or []:
                    row.setdefault("fixed", {})[c] = (row[c], v)
                    row[c] = v
        for c in cols:
            gap = sum(b[c] or 0 for b in part) - (r[c] or 0)
            if abs(gap) > len(part) + 1:
                notes.append(f"{stem} {table} {label} {c}: columns minus printed total = {gap:,}")
        funds += block
        block = []
    funds += block
    if grand is not None:
        for c in cols:
            fix = _close(funds, grand, c, tol=2 * len(funds))
            if fix is None:
                notes.append(f"{stem} {table} all {c}: columns minus printed total = "
                             f"{sum(f[c] or 0 for f in funds) - (grand[c] or 0):,}")
            for row, v in fix or []:
                if row is not grand:
                    notes.append(f"{stem} {table} all {c}: would need {row[c]} -> {v}")
                row[c] = v if row is grand else row[c]
    for f in funds:
        f["adds_up"] = _adds_up(f)
    return funds, notes


# ---- annual report of June 1992 ------------------------------------------

# "Valuation of Alternative Investments", venture part: the only annual report online with funded and
# distributed amounts per stake. Thousands of dollars, read from the page image; the columns add up to the
# printed totals. Phoenix Partners is the primary and the secondary stake in one line (W0043 + W0086) and
# Atlantic C.P. never appears again: both are left out of the library.
# position | printed name | first investment | funded | distributed | market value
ANNUAL_1992 = """
-     | Atlantic C.P.                 | 1987-09-02 |   2467 |   796 |  1980
W0006 | Brentwood Assoc. IV           | 1983-05-18 |  15000 | 13587 | 13832
W0007 | CH Partners II                | 1981-05-20 |   3000 |  1764 |   586
W0008 | CH Transition Fund            | 1983-06-28 |   5000 |  3051 |   825
W0091 | Desai Capital Mgmt.           | 1985-04-01 |  25000 |  9493 | 30350
W0078 | Energy Recovery Fund          | 1987-11-12 | 100000 |  3402 | 93229
W0011 | Evergreen I                   | 1984-12-18 |  25000 | 24057 |  6459
W0012 | Evergreen II                  | 1984-12-12 |  25000 | 25361 |  4434
W0013 | Evergreen III                 | 1987-04-06 |  25000 | 17105 | 19146
W0014 | Evergreen IV                  | 1987-09-02 |  20514 |  6620 | 16468
W0025 | Evergreen V                   | 1988-06-03 |  16000 |  8663 |  9491
W0021 | John Hancock Partners         | 1983-02-03 |  10000 |  7891 |  3535
W0084 | John Hancock Partners II      | 1985-11-25 |  10000 |  3449 |  7745
W0022 | KBA Partners                  | 1987-03-10 |  33000 | 16380 |  9402
W0023 | KBA Partners II               | 1989-06-30 |  42600 |     0 |  1834
W0026 | Menlo Venture Partners        | 1981-11-30 |   3000 |  3235 |   148
W0027 | Menlo Ventures Partners III   | 1983-07-28 |  20000 | 16516 | 12158
W0028 | Menlo Ventures Partners IV    | 1988-09-12 |  11250 |   574 | 11528
W0040 | Paragon Partners              | 1984-01-27 |   3767 |  3262 |  3049
W0041 | Paragon Partners II           | 1989-07-06 |   1829 |     0 |  1508
-     | Phoenix Partners              | 1982-09-01 |   5923 |  3084 |  3176
W0044 | Phoenix Partners II           | 1985-02-15 |  15000 |  7020 | 10263
W0045 | Phoenix Partners III          | 1986-08-27 |  12500 |  1201 | 12059
W0024 | Pierce Nordquist Partners     | 1986-05-06 |  15000 |    11 | 12491
"""
TOTAL_1992 = [445849, 176523, 285696]
PDF_1992 = LEGACY / "pe_foia_scout" / "vc" / "wsib_annual" / "wsib_annual_1992.pdf"


def annual_1992() -> tuple[pd.DataFrame, dict]:
    rows = [[c.strip() for c in line.split("|")] for line in ANNUAL_1992.strip().splitlines()]
    d = pd.DataFrame(rows, columns=["position_key", "name", "start", "paid_in", "distributed", "nav"])
    d = d.astype({"paid_in": float, "distributed": float, "nav": float})
    assert all(abs(d[c].sum() - t) <= 1 for c, t in zip(["paid_in", "distributed", "nav"], TOTAL_1992))   # rounding
    doc = documents.record("wsib", PDF_1992, as_of=dt.date(1992, 6, 30), parser="wsib_early",
                           url="https://churchofthegardens.org/pdf/archive/WSIB_1992_Report.pdf")
    d = d[d["position_key"] != "-"].copy()
    d[["paid_in", "distributed", "nav"]] *= 1000
    d["obs_id"] = "wsib:annual_1992:" + d["position_key"]
    d = d.assign(source_id="wsib", doc_id=doc["doc_id"], page=163, as_of=dt.date(1992, 6, 30),
                 section="Valuation of Alternative Investments, venture capital",
                 vintage=d["start"].str[:4].astype(int), total_value=d["nav"] + d["distributed"], currency="USD",
                 commitment=d["position_key"].map(_reference().set_index("id")["commitment"]),
                 flags="thousands of dollars; commitment from the December 2002 report")
    return d, doc


# ---- all reports ---------------------------------------------------------

def _as_of(stem: str) -> dt.date:
    y, q = int(stem[:4]), int(stem[5])
    return dt.date(y, 3 * q, [31, 30, 30, 31][q - 1])


def _job(a):
    path, page, stem = a
    return stem, *read_page(path, page, stem)


def reports(verbose: bool = False) -> dict:
    """{quarter: {table: fund rows}} for every report, linked, corrected and repaired."""
    from concurrent.futures import ProcessPoolExecutor
    from pypdf import PdfReader
    jobs = [(f, p, NAME.match(f.name).expand(r"\1Q\2")) for f in sorted(DIR.glob("PE *.pdf"))
            for p in range(1, len(PdfReader(f).pages) + 1)]
    raw = defaultdict(lambda: defaultdict(list))
    with ProcessPoolExecutor() as ex:
        for stem, table, rows in ex.map(_job, jobs):
            if table:
                raw[stem][table] += rows
    ref = _reference()
    out = {}
    for stem, tables in sorted(raw.items()):
        for rows in tables.values():             # link the fund rows, then correct, then repair
            for r in rows:
                r["fund_row"] = not _is_total(r) and not _NOT_FUND.search(" ".join(r["names"].values()).upper())
        fund = {t: [r for r in rows if r["fund_row"]] for t, rows in tables.items()}
        if "summary" in fund:
            dates_from_account(fund["summary"], fund["account"])
        out[stem] = {}
        for t, rows in tables.items():
            match(fund[t], ref, _as_of(stem))
            for r in fund[t]:
                r.update(FIXES.get((stem, r.get("id")), {}))
                r["corrected"] = (stem, r.get("id")) in FIXES
            if t == "account" and "summary" in fund:     # names cut off in print: same amounts as the summary row
                taken = {r.get("id") for r in fund[t]}
                for r in fund[t]:
                    if "id" not in r:
                        hit = [q["id"] for q in fund["summary"] if q.get("id") and q["id"] not in taken and
                               all(q[c] == r[c] for c in ["commitment", "paid_in", "nav", "distributed"])]
                        if len(hit) == 1:
                            r["id"] = hit[0]
            out[stem][t], notes = assemble(rows, t, stem)
            if verbose:
                for n in notes:
                    print("   ", n)
                for r in out[stem][t]:
                    if "id" not in r or not r["adds_up"]:
                        print("    open", stem, t, r.get("id"), next(iter(r["names"].values()), ""),
                              [r.get(c) for c in SUMMED], r.get("multiple"))
    return out


POST_VENTURE = "2002Q3"
BASIS = "Post Venture basis: shares counted at WSIB's sale price, distributions and IRR not comparable with other reports"


def _clean_name(names: list[str]) -> str:
    """Most common reading of a printed name over all readers and quarters, without strategy codes and footnote marks."""
    def tidy(n):
        n = _CODE.sub("", n)
        n = re.sub(r"\s*\(\s*[A1]\s*\)$|\s+(N/A|Int'l)$", "", n).strip()
        words = []
        for w in n.split():
            num = re.sub(r"[l1|!i]", "I", w)
            words.append(num if len(w) > 1 and num in _ROMAN and w != "11" else w)
        return " ".join(words)
    c = Counter(t for t in map(tidy, names) if len(t) > 5)
    return c.most_common(1)[0][0] if c else names[0]


def table(out: dict) -> pd.DataFrame:
    """One row per stake and quarter: amounts from the summary or overview table, checked against the account table."""
    recs, printed = [], defaultdict(list)
    for stem, tables in out.items():
        as_of = _as_of(stem)
        account = {r.get("id"): r for r in tables.get("account", [])}
        for r in tables.get("summary") or tables["overview"]:
            a = account.get(r.get("id"))
            printed[(r.get("id"), "new" if stem >= "2001" else "old")] += list(r["names"].values())
            irr = a["irr"] if a and a["irr"] is not None else r["irr"]
            gain = (r["nav"] + r["distributed"]) - r["paid_in"]
            if irr is not None and abs(gain) > 1:    # a lost minus sign: the IRR has the sign of the gain
                irr = abs(irr) * (1 if gain > 0 else -1)
            same = None
            if a:
                same = all(abs((r[c] or 0) - (a[c] or 0)) <= 1 for c in ["paid_in", "nav", "distributed", "total_value"])
            recs.append({"stem": stem, "as_of": as_of, "page": r["page"], "id": r.get("id"), "section": r.get("section"),
                         **{c: r.get(c) for c in ["commitment", "paid_in", "unfunded", "nav", "distributed", "total_value"]},
                         "irr": irr, "star": bool(a and a["held_under_1y"]), "in_account": a is not None, "same": same, "adds_up": r["adds_up"],
                         "corrected": bool(r.get("corrected")), "repaired": ", ".join(r.get("fixed", {})),
                         "account_commitment": a["commitment"] if a and a["commitment"] != r["commitment"] else None})
    d = pd.DataFrame(recs)
    d["name"] = [_clean_name(printed[(i, "new" if s >= "2001" else "old")]) for i, s in zip(d["id"], d["stem"])]
    return d


def load():
    files = {NAME.match(f.name).expand(r"\1Q\2"): f for f in sorted(DIR.glob("PE *.pdf")) if NAME.match(f.name)}
    if not files:
        return conform(pd.DataFrame(), OBSERVATIONS), documents.table([])
    d = table(reports())
    if d["id"].isna().any():
        print("  WARNING rows without a position:", d.loc[d["id"].isna(), ["stem", "name"]].to_dict("records"))
    docs = {s: documents.record("wsib", f, as_of=_as_of(s), parser="wsib_early",
                                url="WSIB public records request PRR 26-161, released 2026-12-11 (no public address)")
            for s, f in files.items()}
    d = d[d["stem"] != "2002Q4"]                 # the same 156 rows are in legacy.wsib (2002-12-31)
    start = _reference().set_index("id")["month"]
    first = d["id"].map(start)
    held = [isinstance(m, str) and _months_apart(m, f"{a.year}-{a.month:02d}") < 12 and m <= f"{a.year}-{a.month:02d}"
            for m, a in zip(first, d["as_of"])]
    flags = []
    for r, young in zip(d.itertuples(), held):
        f = ["read from a scan; " + ("total and gain add up" if r.stem != "2001Q4" else "printed multiple fits")
             if r.adds_up else "read from a scan; amounts do not add up"]
        if r.same:
            f.append("same amounts in both tables of the report")
        elif r.same is False:
            f.append("amounts differ between the two tables of the report")
        if r.account_commitment is not None and r.account_commitment == r.account_commitment:
            f.append(f"commitment printed as {r.account_commitment:,.0f} in the account table")
        if r.corrected:
            f.append("cell corrected from the page image (wsib_early.FIXES)")
        if r.repaired:
            f.append(f"{r.repaired}: reading chosen that closes the printed section total")
        if young and r.stem < "2001":
            f.append("under one year old: printed return is the change in value over invested, not an IRR (left out)")
        if r.stem == POST_VENTURE:
            f.append(BASIS)
        flags.append("; ".join(f))
    obs = pd.DataFrame({
        "obs_id": "wsib:PE_" + d["stem"] + ":" + d["id"],
        "source_id": "wsib",
        "doc_id": d["stem"].map({s: r["doc_id"] for s, r in docs.items()}),
        "page": d["page"], "as_of": d["as_of"], "position_key": d["id"], "name": d["name"],
        "section": ["Exhibit I-B, Post Venture" if s == POST_VENTURE else pd.NA for s in d["stem"]],
        "strategy_raw": [CODES.get(s, s) if isinstance(s, str) else pd.NA for s in d["section"]],
        "start": first, "vintage": [int(m[:4]) if isinstance(m, str) else pd.NA for m in first],
        **{c: d[c] for c in ["commitment", "paid_in", "unfunded", "distributed", "nav", "total_value"]},
        "irr": [None if young else x for x, young in zip(d["irr"], held)],
        "currency": "USD", "flags": flags,
    })
    rows = list(docs.values())
    if PDF_1992.exists():
        early, doc = annual_1992()
        obs = pd.concat([early, obs], ignore_index=True)
        rows.append(doc)
    return conform(obs, OBSERVATIONS), documents.table(rows)
