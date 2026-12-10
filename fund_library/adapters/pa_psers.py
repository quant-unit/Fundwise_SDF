"""Pennsylvania PSERS quarterly per-fund reports, 2013-12 to 2023-09.

PSERS published one PDF per quarter listing every private-equity, venture and
private-debt partnership: vintage, commitment, contributions, distributions,
valuation, IRR and multiple ("PEVCPD" reports to 2020; from 2021 separate
schedules of investments for private equity (PE) and private credit (PC)). The
live site answers scripts with an HTML page, so the files come from the
Internet Archive. Quarters missing there: 2015-06 and 2021-06.

Layouts: 2013-2019 name, strategy, vintage, amounts in dollars; 2020 the same
without strategy; 2021-2023 name, [currency], vintage, [strategy], amounts,
multiple ('1.2x'), IRR ('6.7%'), and private credit adds unfunded. From
2021-12 (credit) and 2022-09 (equity) amounts are in $ millions to one decimal.
The text layer splits numbers at kerning gaps in some files ('113,976 ,971');
each file is read with pypdf and pdfplumber and the reading with no unread
rows is kept.

Checks against printed totals (2021-2023): commitments add up exactly once the
internal co-investment programs, which have a subtotal but no fund rows, are
left out. Paid-in and distributions fall short of the totals because the
totals include positions closed earlier (footnote of the credit schedules).
The 2021-09 credit schedule repeats the 2021-03 grand total.
"""
import datetime as dt
import difflib
import re

import pandas as pd

from .. import documents
from ..config import RAW
from ..names import match_key
from ..schema import OBSERVATIONS, conform

DIR = RAW / "pa_psers"
SITE = "https://www.psers.pa.gov/About/Investment/Documents/"
ARCHIVE = "https://web.archive.org/web/{ts}id_/" + SITE + "{path}"
# as of, schedule (PE = private equity and, to 2020, private debt; PC = private credit), capture, path
REPORTS = [
    ("2013-12-31", "PE", "20221001144247", "performance/PMREreports/PEVCPD%20as%20of%2012.31.13.pdf"),
    ("2014-03-31", "PE", "20221001144101", "PEVCPD%20%20Report%20Final%20as%20of%203.31.14.pdf"),
    ("2014-06-30", "PE", "20221001135616", "PEVCPD%20Report%20as%20of%206.30.14.pdf"),
    ("2014-09-30", "PE", "20220925135513", "PEVCPD%20%20Report%20as%20of%209.30.14.pdf"),
    ("2014-12-31", "PE", "20220925153845", "PEVCPD%20Report%20as%20of%2012.31.14.pdf"),
    ("2015-03-31", "PE", "20221001135657", "PEVCPD%20as%20of%203.31.15.pdf"),
    ("2015-09-30", "PE", "20220925145943", "PEVCPD-as-of-93015-2.pdf"),
    ("2015-12-31", "PE", "20220925140741", "2015%204Q%20-%20PEVCPDPEI%20%20Final.pdf"),
    ("2016-03-31", "PE", "20221001142215", "2016-Q-PEVCPDPEI-Final.pdf"),
    ("2016-06-30", "PE", "20221001142403", "performance/PMREreports/2Q%202016%20-%20PEVCPDPEI%20%20Final.pdf"),
    ("2016-09-30", "PE", "20220925143024", "performance/2016%203Q%20-%20PEVCPDPEI%20%20FINAL.pdf"),
    ("2016-12-31", "PE", "20220925135855", "performance/2016%204Q%20-%20PEVCPDPEIP%20%20FINAL.pdf"),
    ("2017-03-31", "PE", "20221001142024", "performance/2017%201Q%20-%20PEVCPDPEIP%20%20FINAL.pdf"),
    ("2017-06-30", "PE", "20220925144343", "performance/2017%202Q%20-%20PEVCPDPEI%20%20FINAL.pdf"),
    ("2017-09-30", "PE", "20220925153912", "performance/PMREreports/2017%203Q%20-%20PEVCPDPEIP%20%20FINAL.pdf"),
    ("2017-12-31", "PE", "20220925140059", "performance/PMREreports/2017%204Q%20-%20PEVCPDPEIP%20%20FINAL.pdf"),
    ("2018-03-31", "PE", "20221001141329", "performance/PMREreports/2018%201Q%20-%20PEVCPDPEIP%20%20FINAL.pdf"),
    ("2018-06-30", "PE", "20220925144455", "performance/PMREreports/2018%202Q%20-%20PEVCPDPEIP%20%20FINAL.pdf"),
    ("2018-09-30", "PE", "20210118175539", "performance/PMREreports/2018%203Q%20-%20PEVCPDPEIP%20%20FINAL.pdf"),
    ("2018-12-31", "PE", "20210118164210", "performance/PMREreports/2018%204Q%20-%20PEVCPDPEIP%2011.25.19F.pdf"),
    ("2019-03-31", "PE", "20210118163859", "performance/PMREreports/2019%201Q%20-%20PEVCPDPEIP%20%20FINAL.pdf"),
    ("2019-06-30", "PE", "20210118170837", "performance/PMREreports/2019%202Q%20-%20PEVCPDPEIP.pdf"),
    ("2019-09-30", "PE", "20221001150800", "performance/PMREreports/2019%203Q%20-%20PEVCPDPEIP%20%20FINAL.pdf"),
    ("2019-12-31", "PE", "20201123192614", "performance/PMREreports/2019%204Q%20-%20PEVCPDPEIP%20%20FINAL%2010.16.20.pdf"),
    ("2020-03-31", "PE", "20221001135738", "performance/PMREreports/2020%201Q%20-%20PE%20Final.pdf"),
    ("2020-06-30", "PE", "20220925145020", "performance/PMREreports/2020%202Q%20-%20PE%20FInal.pdf"),
    ("2020-09-30", "PE", "20221001145758", "performance/PMREreports/2020%203Q%20-%20PE%20FINAL.pdf"),
    ("2020-12-31", "PE", "20220119231749", "performance/PMREreports/2020%204Q%20-%20PE%20Final%209.9.2021.pdf"),
    ("2021-03-31", "PC", "20220924192104", "performance/PMREreports/PSERS%20PC%20-%20SOI%201q21.pdf"),
    ("2021-03-31", "PE", "20221001153134", "performance/PMREreports/PSERS%20PE%20-%20SOI%201q21.pdf"),
    ("2021-09-30", "PC", "20230203070607", "performance/PMREreports/3Q21%20PC%20-%20SOI.pdf"),
    ("2021-09-30", "PE", "20240107031835", "performance/PMREreports/3Q21%20PE%20-%20SOI.pdf"),
    ("2021-12-31", "PC", "20240107031848", "performance/PMREreports/PSERS%20PC%20-%204Q21%20-%20SOI%2012.22.2022.pdf"),
    ("2021-12-31", "PE", "20230203080257", "performance/PMREreports/4Q21%20PE%20-%20SOI.pdf"),
    ("2022-03-31", "PC", "20230610151028", "performance/PMREreports/PSERS%20PC%20-%201Q22%20-%20SOI.pdf"),
    ("2022-03-31", "PE", "20230610120651", "performance/PMREreports/PE%20SOI%20-%201Q22.pdf"),
    ("2022-06-30", "PC", "20240107031842", "performance/PMREreports/PSERS%20PC%20-%202Q22%20-%20SOI%2001.03.2023.pdf"),
    ("2022-06-30", "PE", "20240107031829", "performance/PMREreports/PSERS%20PE%20-%202Q22%20-%20SOI.pdf"),
    ("2022-09-30", "PC", "20240106023743", "performance/PMREreports/3Q22%20-%20RTK%20PC.pdf"),
    ("2022-09-30", "PE", "20240106023740", "performance/PMREreports/3Q22%20-%20RTK%20PE.pdf"),
    ("2022-12-31", "PC", "20240722095457", "performance/PMREreports/PSERS_PC_2022_Q4.pdf"),
    ("2022-12-31", "PE", "20240722111035", "performance/PMREreports/PSERS_PE_2022_Q4.pdf"),
    ("2023-03-31", "PC", "20240206021315", "performance/PMREreports/PSERS_PC_2023_Q1.pdf"),
    ("2023-03-31", "PE", "20240206021307", "performance/PMREreports/PSERS_PE_2023_Q1.pdf"),
    ("2023-06-30", "PC", "20240601054914", "performance/PMREreports/PSERS_PC_2023_Q2.pdf"),
    ("2023-06-30", "PE", "20240522204833", "performance/PMREreports/2Q23%20-%20RTK%20PE.pdf"),
    ("2023-09-30", "PC", "20240609013636", "performance/PMREreports/3Q23%20-%20RTK%20PC.pdf"),
    ("2023-09-30", "PE", "20240609013633", "performance/PMREreports/3Q23%20-%20RTK%20PE.pdf"),
]


def _file(as_of: str, kind: str) -> str:
    return f"PSERS_{kind}_{as_of}.pdf"


def fetch() -> None:
    for as_of, kind, ts, path in REPORTS:
        try:
            p = documents.fetch(ARCHIVE.format(ts=ts, path=path), DIR / _file(as_of, kind), timeout=180, pause=6.0)
            print(f"  {as_of} {kind}: {p.stat().st_size:,} bytes", flush=True)
        except Exception as e:                      # keep going; a rerun fetches what is missing
            print(f"  {as_of} {kind}: FAILED {e}", flush=True)


_ROW = re.compile(r"^(?P<head>.+?)\s+(?P<vintage>(?:19|20)\d\d)\s+(?P<tail>(?:[\d,.()\s-]|ND)*)$")
_MONEY = re.compile(r"^-?\(?(?:\d{1,3}(?:,\d{3})*|\d+)(?:\.\d+)?\)?$")
_ASOF = re.compile(r"as of (\d{1,2})/(\d{1,2})/(\d{4})", re.I)
_ASOF_LONG = re.compile(r"as of (January|February|March|April|May|June|July|August|September|October|November|"
                        r"December) (\d{1,2}), (\d{4})", re.I)
MONTHS = ["january", "february", "march", "april", "may", "june", "july", "august", "september", "october",
          "november", "december"]
# Strategy labels printed after the name (2013-2019), longest first; sometimes without a space
# ('L.PPrivate Equity') and once cut short ('Venture Capit', 2014-03)
_STRATEGY = re.compile(r"\s?(Private Equity Internal Program PEIP|Private Debt Internal Program PDIP|"
                       r"Pennsylvania Internal Program PAIP|PE - Buyout|PE - Special Situations|PE - Venture Capital|"
                       r"Special Situations|Venture Capit(?:al)?|Private Equity|Private Debt|PEIP|PDIP|PAIP)$")
# 2021 on (schedules by Hamilton Lane and later layouts): name [currency] vintage [strategy] amounts, then
# multiple ('1.2x') and IRR ('6.73%'); amounts in dollars or, where the heading says ($M), in $ millions.
# The name is greedy: the vintage is the last year before the amounts ('KKR 2006 Fund L.P. 2006 ...').
_ROW_SOI = re.compile(r"^(?P<head>.+)\s+(?:(?:USD|EUR|GBP)\s+)?(?P<vintage>(?:19|20)\d\d)"
                      r"(?:\s+(?P<strategy>[A-Za-z][A-Za-z&/,'. -]*?))?\s+(?P<tail>(?:[\d$,.()%x\s-]|ND)+)$")
_COLUMNS = re.compile(r"Commitment|Contributions|Distributions|Vintage|Year|Strategy|Currency|NAV|TVPI|IRR|"
                      r"Partnership|Investment|Valuation|Multiple|Unfunded|Paid-In|Since|Inception|"
                      r"PSERS -|Summary|Active|Liquidated", re.I)   # page titles and status groups too
_MULT = re.compile(r"^\d+(?:\.\d+)?x$")
_PCT = re.compile(r"^\(?-?[\d,]+(?:\.\d+)?%\)?$")


def _normal(line: str) -> str:
    """One spelling for dashes, brackets and 'not disclosed'; single spaces."""
    line = re.sub("[\u2010\u2011\u2012\u2013\u2014\u2212]", "-", line)
    line = re.sub(r"Not\s*Disclosed|N/?A\b|\bNM\b|N/M|\bn\.m\.\S*", " ND ", line, flags=re.I)
    line = line.replace("¹", "")
    line = re.sub(r"^.*?BY THE GENERAL PARTNER", "", line)   # disclaimer glued to the first row (2015-09)
    line = re.sub(r"\(\s+", "(", re.sub(r"\s+\)", ")", line))
    return " ".join(line.split())


def _amount(tok: str):
    if tok == "-":
        return 0.0
    if tok == "ND":
        return None
    neg = tok.startswith("-") or (tok.startswith("(") and tok.endswith(")"))
    v = float(tok.strip("-()").replace(",", ""))
    return -v if neg else v


def _repair(tok: list[str], want: int) -> list[str]:
    """Join numbers the text layer split at a kerning gap ('113,976 ,971', '1 26,292,532')."""
    out = []
    for t in tok:
        if out and out[-1] not in {"-", "ND"} and t not in {"-", "ND"} and (
                t.startswith((",", ".")) or out[-1].endswith((",", ".")) or re.search(r",\d{1,2}$", out[-1])):
            out[-1] += t
        else:
            out.append(t)
    i = 0
    while len(out) > want and i < len(out) - 1:      # '1' + '26,292,532', '5' + '1.17': only when a column is too many
        a, b = out[i], out[i + 1]
        if re.fullmatch(r"\(?-?\d{1,2}", a) and re.match(r"^\d{1,3}(?:[,.]|\)?$)", b) and _MONEY.match(a + b):
            out[i:i + 2] = [a + b]
        else:
            i += 1
    return out


def _split(head: str):
    if re.match(r"PSERS\b.*Internal", head):        # internal programs: keep the program in the name
        return head.strip(), "internal program"
    m = _STRATEGY.search(head)
    if not m or m.start() == 0:
        return head.strip(), None
    label = "Venture Capital" if m.group(1) == "Venture Capit" else m.group(1)
    return head[: m.start()].strip(), label


def _soi_row(line: str, page: int, ctx: dict):
    """A row of the 2021+ schedules: None if the line is not one, {} if it is but does not read."""
    if not re.search(r"\s(?:19|20)\d\d\s", line):
        return None
    m = _ROW_SOI.match(line.replace("$", ""))
    if not m:
        return {} if re.search(r"\d[\d,]*\.?\d*\s+\S+\s+\S+\s+\S+", line) else None
    tok = m.group("tail").split()
    n = ctx["n_money"]
    k = next((i for i, t in enumerate(tok) if _MULT.match(t) or _PCT.match(t)), len(tok))  # first ratio column
    money, rest = _repair(tok[:k], n), tok[k:]
    money, rest = money[:n], money[n:] + rest     # new funds: '135.0 - - - - N/A'
    if len(money) != n or not all(t in {"-", "ND"} or _MONEY.match(t) for t in money) or not rest:
        return {}
    rest += ["-"] * (2 - len(rest))
    v = [None if a is None else a * ctx["scale"] for a in map(_amount, money)]
    if len(v) == 5:                                  # commitment, unfunded, paid-in, distributed, NAV
        commitment, unfunded, paid_in, distributed, nav = v
    else:
        (commitment, paid_in, distributed, nav), unfunded = v, None
    return {"page": page, "name": re.sub(r"\s+(?:USD|EUR|GBP)$", "", m.group("head").strip()),
            "strategy": (m.group("strategy") or "").strip() or ctx.get("heading"),
            "vintage": int(m.group("vintage")), "commitment": commitment, "unfunded": unfunded,
            "paid_in": paid_in, "distributed": distributed, "nav": nav,
            "irr": _amount(rest[1].replace("%", "")) if _PCT.match(rest[1]) else None,
            "multiple": float(rest[0][:-1]) if _MULT.match(rest[0]) else None,
            "undisclosed": "ND" in tok}


def lines(pdf, how: str) -> list[tuple[int, str]]:
    """Text lines of each page, read by pypdf or pdfplumber (they split numbers in different files).

    pypdf keeps a trailing space where a cell wraps onto the next line (long
    names, 'U.S. Direct / Lending'); such a line is joined to the next unless
    it already ends with an amount.
    """
    if how == "pypdf":
        from pypdf import PdfReader
        pages = [p.extract_text() or "" for p in PdfReader(pdf).pages]
    else:
        import pdfplumber
        with pdfplumber.open(pdf) as doc:
            pages = [p.extract_text() or "" for p in doc.pages]
    out = []
    for n, text in enumerate(pages, 1):
        carry = ""
        for raw in text.splitlines():
            line = carry + raw
            wraps = (raw.endswith(" ") and re.search(r"[A-Za-z,(]\s*$", raw) and re.search(r"[a-z]", raw)
                     and len(raw.split()) <= 12                 # not the upper-case disclaimer
                     and not re.search(r"(?:Disclosed|N/?A)\s*$", raw)) \
                or (not re.search(r"\d", raw) and re.search(r"[A-Za-z.,]\s+[-\u2013]$", raw))   # 'Fund, L.P. -'
            if how == "pypdf" and wraps:
                carry = line
                continue
            carry = ""
            out.append((n, _normal(line)))
        if carry:
            out.append((n, _normal(carry)))
    return out


def _context(text) -> dict:
    """Columns and units of a 2021+ schedule, from its headings."""
    head = " ".join(l for _, l in text[:60])
    return {"soi": bool(re.search(r"TVPI|MoC|\(\$M\)", head)),
            "n_money": 5 if re.search(r"Unfunded", head, re.I) else 4,
            "scale": 1e6 if re.search(r"\(\$M\)|\$ ?in millions|\(\$ millions\)", head, re.I) else 1.0}


def parse(pdf) -> tuple[list[dict], str | None, list[str]]:
    """Fund rows of one report, the as-of date in its heading, and lines with amounts left unread.

    The file is read with both text readers; the reading with fewer unread
    lines (then more rows) is kept.
    """
    best, as_of = None, None
    for how in ["pypdf", "pdfplumber"]:
        got = _parse_lines(lines(pdf, how))
        as_of = as_of or got[1]
        if best is None or (len(got[2]), -len(got[0])) < (len(best[2]), -len(best[0])):
            best = got
        if not got[2] and got[0]:
            break
    return best[0], as_of, best[2]


def _parse_lines(text) -> tuple[list[dict], str | None, list[str]]:
    rows, as_of, unread, ctx = [], None, [], _context(text)
    for n, line in text:
        if as_of is None and (m := _ASOF.search(line)):
            as_of = f"{m.group(3)}-{int(m.group(1)):02d}-{int(m.group(2)):02d}"
        if as_of is None and (m := _ASOF_LONG.search(line)):
            as_of = f"{m.group(3)}-{MONTHS.index(m.group(1).lower()) + 1:02d}-{int(m.group(2)):02d}"
        if re.search(r"\bTotal\b", line):
            continue                                 # totals and subtotals
        if not re.search(r"[\d$(]", line) and 0 < len(line.split()) <= 5 and not _COLUMNS.search(line):
            ctx["heading"] = line                    # section heading: strategy where no column gives it
        if ctx["soi"] and (soi := _soi_row(line, n, ctx)) is not None:
            if soi:
                rows.append(soi)
            else:
                unread.append(f"p.{n}: {line}")
            continue
        m = _ROW.match(line)
        tok = m.group("tail").split() if m else []
        full, short = _repair(tok, 6), _repair(tok, 4)  # short: valuation, IRR and multiple not disclosed
        tok = full if len(full) == 6 else short if len(short) == 4 and short[3] == "ND" else []
        ok = m and tok and all(t in {"-", "ND"} or _MONEY.match(t) for t in tok)
        if not ok:
            if re.search(r"\d{1,3},\d{3}", line) and re.search(r"\s(?:19|20)\d\d\s", line):
                unread.append(f"p.{n}: {line}")
            continue
        vals = [_amount(t) for t in tok]
        name, strategy = _split(m.group("head"))
        vals += [None] * (6 - len(vals))
        rows.append({"page": n, "name": name, "strategy": strategy, "vintage": int(m.group("vintage")),
                     "commitment": vals[0], "paid_in": vals[1], "distributed": vals[2],
                     "nav": vals[3], "irr": vals[4], "multiple": vals[5], "undisclosed": "ND" in tok})
    for r in rows:
        r["millions"] = ctx["scale"] == 1e6
    return rows, as_of, unread


def _number(key: str) -> str:
    m = re.search(r"(\d+)$", key.split("|")[0])
    return m.group(1) if m else ""


def _close(a, b, rel: float, floor: float = 1e6) -> bool:
    if a is None or b is None or pd.isna(a) or pd.isna(b):
        return False
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), floor)


# match keys drop ordinal words, so 'Cinven Fund (Fifth)' and '(Sixth)' share a key
_ORDINAL = re.compile(r"\b(first|second|third|fourth|fifth|sixth|seventh|eighth|ninth|tenth|eleventh|twelfth)\b")


def _same_stake(old: dict, new: dict) -> bool:
    """Is `new` (a row of a later report) the stake `old` printed under another name or vintage?

    The 2022-09 layout moved many vintages by one or two years and renamed
    vehicles (Apax X -> Apax X USD); amounts then grow by a quarter's calls.
    """
    dv = abs(old["vintage"] - new["vintage"])
    a, b = old["key"].split("|")[0], new["key"].split("|")[0]
    na, nb = _number(old["key"]), _number(new["key"])
    if dv > 2 or (na and nb and na != nb) or "internalprogram" in a + b:
        return False                                 # internal programs: one row per vintage, exact keys only
    oa, ob = _ORDINAL.findall(old["name"].lower()), _ORDINAL.findall(new["name"].lower())
    if oa and ob and oa != ob:                       # 'The Fifth Cinven Fund' vs 'The Sixth Cinven Fund'
        return False
    grows = all(new[c] is not None and old[c] is not None and new[c] >= 0.85 * old[c] - 2e5
                for c in ("paid_in", "distributed"))
    if a == b:
        return grows
    prefix = a.startswith(b) or b.startswith(a)
    if dv > 1:
        return False
    if prefix:
        return grows
    sim = difflib.SequenceMatcher(None, a, b).ratio()
    tight = _close(old["paid_in"], new["paid_in"], 0.02, 2e5) and _close(old["distributed"], new["distributed"], 0.05, 2e5)
    loose = _close(old["paid_in"], new["paid_in"], 0.15) and _close(old["distributed"], new["distributed"], 0.15)
    return (sim >= 0.8 and loose) or (sim >= 0.6 and tight)


def track(obs: list[dict]) -> dict:
    """Key of the first report for every row: stakes keep one key when a later layout
    prints the name or vintage differently ('Franklin Capital Partners III' ->
    'Franklin Capital Associates III', vintage 1995 -> 1994).

    Reports are taken in date order. A row keeps the key of the same name and
    vintage seen before; a row without one is matched to a stake missing from
    this report whose name is similar (fund numbers equal), vintage within a
    year and paid-in and distributions close (_same_stake).
    """
    last, alias, out = {}, {}, {}
    for as_of in sorted({o["as_of"] for o in obs}):
        rows = [o for o in obs if o["as_of"] == as_of]
        seen, unmatched = set(), []
        for o in rows:
            ident = alias.get(o["key"], o["key"] if o["key"] in last else None)
            if ident is not None and ident not in seen:
                seen.add(ident)
                out[o["obs_id"]] = ident
                last[ident] = o
            else:
                unmatched.append(o)
        for o in unmatched:
            cand = [i for i, old in last.items() if i not in seen and _same_stake(old, o)]
            if len(cand) == 1:
                ident = cand[0]
            else:                                    # a new stake (or two rows with one key)
                ident = o["key"]
                while ident in seen or ident in last:
                    ident += "+"
            alias.setdefault(o["key"], ident)
            seen.add(ident)
            out[o["obs_id"]] = ident
            last[ident] = o
    return out


def load():
    docs, obs = [], []
    for as_of, kind, ts, path in REPORTS:
        f = DIR / _file(as_of, kind)
        if not f.exists():
            continue
        rows, printed, unread = parse(f)
        if printed and printed != as_of:
            print(f"  WARNING {f.name}: heading says as of {printed}")
        if unread:
            print(f"  WARNING {f.name}: {len(unread)} lines with amounts not read, first: {unread[0]}")
        rec = documents.record("pa_psers", f, as_of=dt.date.fromisoformat(as_of), url=SITE + path,
                               archive_url=ARCHIVE.format(ts=ts, path=path), parser="pa_psers")
        docs.append(rec)
        for i, r in enumerate(rows, 1):
            obs.append({
                "obs_id": f"pa_psers:{kind}_{as_of}:{i}", "source_id": "pa_psers", "doc_id": rec["doc_id"],
                "page": r["page"], "as_of": as_of,
                "key": f"{match_key(r['name'])}|{r['vintage']}",
                "name": r["name"], "section": kind, "strategy_raw": r["strategy"], "vintage": r["vintage"],
                "commitment": r["commitment"], "paid_in": r["paid_in"], "distributed": r["distributed"],
                "unfunded": r.get("unfunded"), "nav": r["nav"], "irr": r["irr"], "multiple": r["multiple"],
                "currency": "USD",
                "flags": "; ".join(x for x in [
                    "some values not disclosed" if r["undisclosed"] else "",
                    "printed in $ millions (one decimal)" if r.get("millions") else ""] if x) or None,
            })
    ident = track(obs)
    for o in obs:
        o["position_key"] = ident[o["obs_id"]]
    return conform(pd.DataFrame(obs), OBSERVATIONS), documents.table(docs)
