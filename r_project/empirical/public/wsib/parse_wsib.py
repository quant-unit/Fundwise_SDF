#!/usr/bin/env python3
"""Parse the WSIB quarterly private equity reports (fetch_wsib.py) into one fund-by-quarter table.

Every report lists, per fund: commitment, paid-in capital (A), unfunded commitment, market value (B),
distributions (C), total value (B+C), multiple, gain and IRR, all since inception and in USD. Each
strategy block ends with a printed subtotal, which names the strategy. Checks: B + C = total value in
each row; rows add up to each printed subtotal; rows add up to the printed grand total.

Usage (from r_project/):  python3 empirical/public/wsib/parse_wsib.py
Writes wsib_snapshots.csv, wsib_links.csv and wsib_reconciliation.csv to empirical/data_in/public_datasets/wsib_pe/.
"""
import collections, csv, difflib, logging, pathlib, re, zlib
import pdfplumber

logging.disable(logging.CRITICAL)
DIR = pathlib.Path("empirical/data_in/public_datasets/wsib_pe")
NUM = r"\(?\$? ?\(?-?[\d,]+(?:\.\d\d)?\)?|\$? ?-|NM"
ROW = re.compile(rf"^(?P<name>.*?) ?(?P<date>\d{{1,2}}/\d{{1,2}}/\d{{2,4}}|[A-Z][a-z]{{2}}-\d\d|N/A|NM)?"
                 rf" (?P<v>(?:(?:{NUM}) ){{6}})(?P<rest>(?:-?\d*\.\d+ ?[x%]?|N/?[AM]|-|0 ?x?)(?: .*)?)$")
COLS = ["commitment", "paid_in", "unfunded", "nav", "distributed", "total_value"]
CODES = r"(?:VC|SMCF|OT|MZ|LCF|Int'l|DST|DS|Secondary)"


def num(s):
    s = re.sub(r"[$, ]", "", s)
    return 0.0 if s in ("-", "NM") else (-1 if s[0] in "(-" else 1) * float(s.strip("()-"))


def lines_truncated(path):
    """Text lines of a PDF that the archive cut off at 1 MiB (three 2019 reports).

    The page streams survive but the cross-reference table and fonts are lost. The fonts number
    their glyphs as ASCII - 29. Cells are placed by their text matrix; a row shares one height.
    """
    raw, out = path.read_bytes(), []
    for m in re.finditer(rb"(?<!end)stream\r?\n", raw):
        try:
            d = zlib.decompressobj().decompress(raw[m.end():])
        except zlib.error:
            continue
        cells = []
        for bt in re.findall(rb"BT(.*?)ET", d, re.S):
            a = x = y = 0.0
            for op in re.finditer(rb"([-\d.]+) [-\d.]+ [-\d.]+ [-\d.]+ ([-\d.]+) ([-\d.]+) Tm|([-\d.]+) ([-\d.]+) T[dD]|"
                                  rb"\[([^\]]*)\] ?TJ|(<[0-9A-Fa-f]+>) ?Tj", bt):
                if op[1]:
                    a, x, y = float(op[1]), float(op[2]), float(op[3])
                elif op[4]:
                    x, y = x + a * float(op[4]), y + a * float(op[5])
                else:
                    t = "".join(chr(int(h[i:i + 4], 16) + 29) for h in re.findall(rb"<([0-9A-Fa-f]+)>", op[6] or op[7])
                                for i in range(0, len(h), 4))
                    cells.append((round(y, 1), x, t.strip()))
        rows = {}
        for y, x, t in cells:
            if t:
                rows.setdefault(next((k for k in rows if abs(k - y) < 1.5), y), []).append((x, t))
        out += [re.sub(r" +", " ", " ".join(t for _, t in sorted(rows[y]))) for y in sorted(rows, reverse=True)]
    return out


def parse(path):
    try:
        with pdfplumber.open(path) as pdf:
            lines = [l.strip() for p in pdf.pages for l in (p.extract_text() or "").splitlines()]
    except Exception:
        lines = lines_truncated(path)
    # two misprints: a detached minus sign (Silver Lake III, 2007-09) and an empty cell (Charterhouse VIII, 2019-09)
    lines = [l.replace("-461,256 - - 461,256", "-461,256 - -461,256").replace("171,675,494 462,799", "171,675,494 - 462,799")
             .replace(")N/A", ") N/A") for l in lines]
    rows, block, checks, odd, total = [], [], [], [], None
    for i, l in enumerate(lines):
        m = ROW.match(l) or ROW.match(" " + l)
        if not m:
            if len(re.findall(r"\d{1,3}(?:,\d{3})+", l)) >= 3:
                odd.append(l)
            continue
        v = [num(x) for x in re.findall(NUM, m["v"])]
        name = m["name"].strip()
        if not name:  # name wrapped over the lines above and below
            name = " ".join(x for x in (lines[i - 1], lines[i + 1]) if not ROW.match(x))
        key = re.sub(r"[^a-z]", "", name.lower())
        if key.startswith(("grandtotal", "totalportfolio")):
            total = v
        elif "primary" in key and "total" in key:
            checks.append(("Primary", len(rows), v, [sum(r[3 + j] for r in rows) for j in range(6)]))
        elif key.startswith("subtotal") or key == "dst" or (key.endswith("total") and not m["date"]):
            label = re.sub(r" 0 ?(Jan-00)?$", "", name)
            label = re.sub(r"(?i)^sub ?-?total:? ?(for)? ?|total$", "", label).strip()
            checks.append((label, len(block), v, [sum(r[2 + j] for r in block) for j in range(6)]))
            rows += [(label, re.sub(rf"^(?:{re.escape(label)}|{CODES}) ", "", r[0]), *r[1:]) for r in block]
            block = []
        else:
            irr = re.search(r"(\(?)(-?[\d.]+)%\)?$", m["rest"])
            block.append((name, m["date"] or "", *v, (-1 if irr[1] else 1) * float(irr[2]) if irr else ""))
    rows += [("", *r) for r in block]
    return rows, checks, total, odd


# Names that the rules in link() cannot match: two styles of one fund, and the report of 2006-03-31, which
# prints Warburg Pincus VIII and U.S. Venture Partners VIII under each other's name (dates, commitments and
# cash flows identify them) and a wrong name for WCAS Capital Partners III.
ALIAS = {"thefourthcinvenfund": "cinvenfourthfund"}
MISPRINT = {("2006-03-31", "usventurepartnersviii"): "Warburg,PincusPrivateEquityVIII",
            ("2006-03-31", "warburgpincusprivateequityviii"): "U.S.VenturePartnersVIII",
            ("2006-03-31", "welshcarsonandersonstoweiii"): "WCASCapitalPartnersIII"}


# Stakes that link() splits because name and format change in one report; same start day and cumulative record.
# (GTCR VII and VII-A are printed as one stake from 2006-12 to 2010-06; prep_wsib.R adds them up throughout.)
CONTINUED = {"W0168": "W0113", "W0172": "W0113",    # Madison Dearborn Capital Partners IV
             "W0265": "W0071",                      # Thomas Weisel Capital Partners, later TWCP
             "W0260": "W0129",                      # Cinven Third Fund
             "W0258": "W0035",                      # New Enterprise Associates 10
             "W0254": "W0042"}                      # Pathway account


def name_key(s):
    s = re.sub(r"\b(l\.?l?\.?p\.?|l\.?l\.?c\.?|limited partnership)(?![a-z])", "", s.lower())
    s = re.sub(r"(lp|llc)$", "", re.sub(r"[^a-z0-9]", "", s))
    return ALIAS.get(s, s)


def day(s):
    """Start date as (month, day, two-digit year); None if only a month or nothing is printed."""
    m = re.match(r"(\d+)/(\d+)/(\d+)$", s)
    return m and (int(m[1]), int(m[2]), int(m[3]) % 100)


def month(s):
    """Months since 1900 of a start date such as 8/27/2012, 08/27/12 or Nov-94; None if missing."""
    m = re.match(r"(\d+)/\d+/(\d+)$", s) or re.match(r"([A-Z][a-z]{2})-(\d\d)$", s)
    if not m:
        return None
    mo = int(m[1]) if m[1].isdigit() else 1 + "JanFebMarAprMayJunJulAugSepOctNovDec".index(m[1]) // 3
    yr = int(m[2]) % 100 if int(m[2]) < 100 or len(m[2]) == 2 else int(m[2]) - 1900
    return 12 * (yr if yr >= 60 else yr + 100) + mo


def link(snaps):
    """Give each fund one id across reports.

    1. Same cleaned name. Start months (imprecise until 2005) decide only if a name occurs twice:
       WSIB holds some funds both directly and through a secondary purchase.
    2. Otherwise a fund of the last two reports with the same cumulative record, a similar name and
       start month, or the same start day and commitment (renamed funds).
    """
    last, seen, n, log = {}, {}, 0, []      # id -> latest row; id -> index of latest report
    for t, asof in enumerate(sorted(snaps)):
        rows, used, open_rows = snaps[asof], set(), []
        names = {}
        for fid, q in last.items():
            if seen[fid] >= t - 2:
                names.setdefault(name_key(q["name"]), []).append(fid)
        count = collections.Counter(name_key(r["name"]) for r in rows)
        for r in rows:
            k, a, hit = name_key(r["name"]), month(r["start"]), None
            for fid in names.get(k, []):
                b = month(last[fid]["start"])
                if fid not in used and (count[k] == len(names[k]) == 1 or (a and b and abs(a - b) <= 1)):
                    hit = hit or fid
            if hit:
                r["id"] = hit
                used.add(hit)
            else:
                open_rows.append(r)
        cand = []
        for i, r in enumerate(open_rows):
            for fid, q in last.items():
                if fid in used or seen[fid] < t - 2:
                    continue
                a, b = month(r["start"]), month(q["start"])
                far = a and b and abs(a - b) > 1 and q["paid_in"] > 0
                c = max(q["commitment"], r["commitment"], 1.0)
                gap = (abs(r["paid_in"] - q["paid_in"]) + abs(r["distributed"] - q["distributed"])) / c
                sim = difflib.SequenceMatcher(None, name_key(r["name"]), name_key(q["name"])).ratio()
                same_day = day(r["start"]) and day(r["start"]) == day(q["start"]) and abs(r["commitment"] - q["commitment"]) < 0.01 * c
                same_record = gap < 0.005 and q["paid_in"] > 0
                if (same_record and (sim > 0.5 if far else sim > 0.35 or (a and b))) or \
                        (gap < 0.5 and not far and (sim > 0.72 or same_day)):
                    cand.append((gap + 1 - sim, i, fid))
        taken = set()
        for cost, i, fid in sorted(cand):
            if i not in taken and fid not in used:
                taken.add(i)
                used.add(fid)
                open_rows[i]["id"] = fid
                log.append((asof, fid, last[fid]["name"], open_rows[i]["name"], round(cost, 3)))
        for r in open_rows:
            if "id" not in r:
                n += 1
                r["id"] = f"W{n:04d}"
        for r in rows:
            if not month(r["start"]) and r["id"] in last:   # 2010Q4-2011Q3 print no dates
                r["start"] = last[r["id"]]["start"]
            last[r["id"]] = r
            seen[r["id"]] = t
    return log


def main():
    snaps, rec = {}, []
    for p in sorted((DIR / "raw").glob("ir_*.pdf")):
        asof = p.stem[3:]
        rows, checks, total, odd = parse(p)
        bad_rows = [r[1] for r in rows if abs(r[6] + r[7] - r[8]) > 3]
        bad_sub = [(c[0], [round(a - b) for a, b in zip(c[3], c[2])]) for c in checks
                   if max(abs(a - b) for a, b in zip(c[3], c[2])) > 50]
        gap = [round(sum(r[3 + i] for r in rows) - total[i]) for i in range(6)]
        rec.append([asof, len(rows), len(checks), len(bad_rows), len(bad_sub), len(odd), *gap])
        snaps[asof] = [dict(zip(["strategy", "name", "start", *COLS, "irr"], r)) for r in rows]
        for r in snaps[asof]:
            r["name"] = MISPRINT.get((asof, name_key(r["name"])), r["name"])
        if bad_rows or bad_sub or odd or max(map(abs, gap)) > 50:
            print(asof, len(rows), "rows; gap to total", gap, "| rows B+C!=TV", bad_rows[:3], "| subtotals", bad_sub[:4], "| odd", odd[:3])
    log = link(snaps)
    for rows in snaps.values():
        for r in rows:
            r["id"] = CONTINUED.get(r["id"], r["id"])
    with open(DIR / "wsib_snapshots.csv", "w", newline="") as f:
        csv.writer(f).writerows([["asof", "id", "strategy", "name", "start", *COLS, "irr"]] +
                                [[a, r["id"], r["strategy"], r["name"], r["start"], *(r[c] for c in [*COLS, "irr"])] for a in snaps for r in snaps[a]])
    with open(DIR / "wsib_links.csv", "w", newline="") as f:
        csv.writer(f).writerows([["asof", "id", "old_name", "new_name", "cost"]] + log)
    with open(DIR / "wsib_reconciliation.csv", "w", newline="") as f:
        csv.writer(f).writerows([["asof", "rows", "subtotals", "bad_rows", "bad_subtotals", "odd_lines", *("gap_" + c for c in COLS)]] + rec)
    print(len(rec), "reports,", sum(map(len, snaps.values())), "fund rows,", len({r["id"] for s in snaps.values() for r in s}), "funds,", len(log), "links by record")


if __name__ == "__main__":
    main()
