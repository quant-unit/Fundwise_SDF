#!/usr/bin/env python3
"""Extract public VC report snapshots and reconciliation checks, from r_project/."""
import argparse
import csv
import re
import subprocess
from collections import defaultdict
from datetime import datetime, timedelta
from pathlib import Path
from unicodedata import normalize

import pdfplumber
from pdfplumber.utils import cluster_objects

DIR = Path("empirical/data_in/public_datasets/vc_public")
RAW = DIR / "raw"
SNAP = ("source", "report", "asof", "page", "portfolio", "name", "stage",
        "start", "commitment", "paid_in", "distributed", "nav", "unfunded", "irr", "multiple", "period")
CHECK = ("source", "report", "asof", "page", "check", "detail", "observed", "printed", "gap", "status")
NUM = r"\(?\s*\$?\s*-?(?:[\d,]+(?:\.\d+)?|[-–—])\s*\)?"
VALUES = re.compile(rf"\s+(?P<commit>{NUM})\s+(?P<paid>{NUM})\s+(?P<dist>{NUM})\s*$")
FUNDED = re.compile(r"(?<!\S)(\d{1,2}/\d{1,2}/\d{2,4}|\*+|[A-Za-z]{3}-\d{2})(?=\s*$)")
STAGE = re.compile(r"(?:Seed\s*/\s*Early|Early\s*/\s*Later?|Middle\s*/\s*Later?|"
                   r"Early|Later?|Seed|Growth|Mid[ -]Stage)(?:\s+Stage)?$|"
                   r"(?:Balanced|Diversifi\s*ed|Buyouts?|Fund[ –-]+of[ –-]+Funds|"
                   r"Mezzanine|Stock Distribution|Balanced|Minority)$", re.I)
# PDF page numbers, bounded by the venture and following private equity schedules.
SERS_PAGES = {
    1999: (30, 31), 2001: (75, 77), 2002: (32, 34), 2003: (64, 66),
    2004: (67, 70), 2005: (67, 69), 2006: (64, 66), 2007: (66, 68),
    2008: (63, 66), 2009: (65, 68), 2010: (67, 70), 2011: (64, 67),
    2012: (60, 63), 2013: (67, 70), 2014: (74, 77), 2015: (67, 69),
    2016: (73, 75), 2017: (73, 75),
}
MN_PAGES = {
    # Page ranges and column right edges for the older scanned schedules.
    1991: {224: (.255, .359, .464, .559, .661, .756, .823, .951)},
    1992: {247: (.310, .402, .493, .587, .683, .780, .883, .977)},
    1993: {268: (.332, .436, .533, .622, .725, .814, .864, .922)},
    1994: {191: (.392, .465, .542, .617, .691, .768, .815, .864),
           193: (.373, .460, .554, .646, .737, .827, .880, .943)},
    1995: {198: (.377, .467, .558, .648, .732, .820, .876, .935),
           200: (.375, .468, .560, .657, .748, .834, .890, .950)},
    1996: {186: (.418, .512, .612, .702, .798, .857, .926)},
    1997: {265: (.424, .519, .616, .714, .810, .869, .929)},
    1998: {161: (.435, .539, .647, .748, .848, .902, .963),
           163: (.439, .543, .651, .752, .855, .911, .968)},
    1999: {267: (.464, .568, .655, .757, .857, .901, .958),
           268: (.460, .561, .651, .755, .857, .906, .960)},
    2000: {248: (.450, .548, .628, .729, .826, .866, .923),
           249: (.450, .548, .633, .730, .830, .867, .925)},
    2001: {248: (.427, .525, .611, .706, .795, .848, .906),
           249: (.428, .526, .613, .708, .799, .851, .911)},
    2002: {151: (.473, .557, .628, .716, .806, .864, .928),
           152: (.473, .557, .628, .716, .806, .864, .928)},
    2003: {197: (.466, .548, .625, .703, .773, .809, .861)},
    2004: {228: (.465, .554, .635, .715, .799, .860, .912)},
    2005: {204: (.455, .542, .630, .715, .802, .844, .891),
           205: (.466, .553, .640, .722, .808, .850, .900)},
    2006: {235: (.484, .569, .650, .733, .815, .866, .908),
           236: (.490, .573, .656, .737, .817, .869, .913)},
    2007: {336: (.484, .568, .646, .727, .810, .849, .895),
           337: (.484, .568, .646, .727, .810, .849, .895),
           338: (.484, .568, .646, .727, .810, .849, .895)},
    2008: {229: (.468, .560, .646, .730, .814, .864, .908),
           230: (.468, .560, .646, .730, .814, .864, .908),
           231: (.468, .560, .646, .730, .814, .864, .908)},
    2009: {240: (.455, .544, .630, .717, .805, .851, .904, .949),
           241: (.455, .544, .630, .717, .805, .851, .904, .949),
           242: (.457, .545, .632, .720, .807, .853, .906, .949)},
    2010: {213: (.471, .544, .609, .675, .743, .776, .822, .867),
           214: (.471, .545, .611, .675, .742, .775, .820, .867)},
    2011: {204: (.466, .554, .638, .724, .795, .836, .893, .932),
           205: (.466, .554, .638, .724, .795, .836, .893, .932),
           206: (.466, .554, .638, .724, .795, .836, .893, .932)},
    2012: {208: (.463, .544, .618, .693, .764, .800, .836, .879),
           209: (.461, .542, .617, .693, .763, .800, .836, .879)},
    2013: {199: (.460, .532, .604, .680, .754, .787, .829, .870),
           200: (.460, .532, .604, .680, .754, .787, .829, .870)},
}
MN_TEXT = {2014: (226, 227), 2015: (98, 101), 2016: (113, 116), 2017: (251, 255)}
# Top of the first venture/private equity block, after each preceding schedule.
MN_SECTOR_TOP = {(2008, 229): .305, (2009, 240): .555, (2010, 213): .656, (2011, 204): .597,
                 (2012, 208): .675, (2013, 199): .680}
MN_NO_DATED_FLOWS = {
    1986: "No common-date flow schedule verified",
    1987: "Commitment/funding summary; no distributions column verified",
    1988: "PDF p. 138: portfolio summary has commitment/funding only; later pages give individual manager reviews",
    1989: "PDF p. 167: portfolio summary has commitment/funding only",
    1990: "PDF p. 155 prints distributions from different manager review dates, without common as-of date",
}

# Image-checked cells on dark scans or lines where Vision joins columns.
# The original is the authority for spelling, zero cells and decimal places.
MN_CELLS = {
    # 1995 p. 198: the funded column and zeros are frequently missing in OCR.
    (1995, 198, "CORAL PARTNERS I SUPERIOR"): ([7011923, 7011923, 4175132, 4685814, 0], 4.60, 9.3, "1986-06-01"),
    (1995, 198, "CORAL PARTNERS II"): ([10000000, 8000000, 10737514, 1579857, 2000000], 8.56, 5.2, "1990-07-01"),
    (1995, 198, "CORAL PARTNERS IV"): ([15000000, 3769110, 3886022, 0, 11230890], 3.83, 1.2, "1994-07-01"),
    (1995, 198, "DSV"): ([10000000, 10000000, 10685403, 3571961, 0], 3.89, 10.5, "1985-04-01"),
    (1995, 198, "FIRST CENTURY"): ([10000000, 10000000, 8090964, 6731888, 0], 8.25, 10.8, "1984-12-01"),
    (1995, 198, "IAI VENTURES I"): ([1057744, 1057744, 553145, 1041050, 0], 13.05, 4.6, "1991-03-01"),
    (1995, 198, "INMAN BOWMAN"): ([7500000, 7500000, 4284609, 5023534, 0], 3.14, 10.3, "1985-06-01"),
    (1995, 198, "MATRIX II"): ([10000000, 10000000, 2188788, 18693728, 0], 13.74, 10.1, "1985-08-01"),
    (1995, 198, "MATRIX III"): ([10000000, 10000000, 29310957, 20819850, 0], 69.42, 5.4, "1990-05-01"),
    (1995, 198, "NORTHWEST"): ([10000000, 10000000, 1175721, 12793949, 0], 4.57, 11.7, "1984-01-01"),
    # 1999 p. 267: distributions of 0 are printed; OCR drops the zeros.
    (1999, 267, "Coral Partners Fund V"): ([15000000, 4535815, 4289493, 0, 10464185], -7.71, 1.29, ""),
    (1999, 267, "Piper Jaffray Healthcare Fund I!!"): ([9631250, 3345314, 3207146, 0, 6285936], -7.47, 0.69, ""),
    # 2000 p. 248: spacing joins the unfunded and IRR columns or drops zeros.
    (2000, 248, "Crescendo //"): ([15000000, 14994773, 11877213, 20341812, 5227], 46.85, 3.75, ""),
    (2000, 248, "Crescendo IV"): ([100000000, 32541174, 32015048, 0, 67458826], -3.09, 0.56, ""),
}
SERS_2000_CELLS = {
    # PDF pp. 65–67. Correct two dropped decimal points and the
    # columns that OCR missed entirely on these rows.
    "Grotech Partners III": ("6/29/90", "Diversified", 3, 3, 1.9),
    "JP Morgan Pooled Venture Capital": ("7/8/99", "Fund-of-funds", 100, 52.7, 1.2),
    "U.S. Venture Partners VII": ("2/18/00", "Early/Later", 15, 6.5, 0),
    "Weston Presidio III": ("3/31/99", "Diversified", 35, 19.3, 0),
    "CEO Ventures S": ("7/1/87", "Diversified", 8, 1, 1.2),
    "Fostin Capital": ("11/25/85", "Diversified", 10, 10, 10.5),
    "Keystone II": ("11/1/85", "Middle/Later", 10, 10, 22.4),
    "TDH II": ("11/25/85", "Diversified", 9, 9, 16),
    "Zero Stage II": ("4/30/87", "Seed", 2, 2, .6),
}
MONTH_DAY = re.compile(r"(January|February|March|April|May|June|July|August|September|October|November|December)\s+(\d{1,2}),?\s+(\d{4})", re.I)


def dump(path, columns, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def number(value):
    s = re.sub(r"[\s,$]", "", value).translate(str.maketrans({"–": "-", "—": "-"}))
    if s == "-":
        return 0
    return -float(s[1:-1]) if s.startswith("(") else float(s)


def start_date(value):
    if "*" in value:
        return ""
    for form in ("%m/%d/%Y", "%m/%d/%y", "%b-%y", "%m/%y"):
        try:
            dt = datetime.strptime(value, form)
            if dt.year >= 2060:
                dt = dt.replace(year=dt.year - 100)
            return dt.date().isoformat()
        except ValueError:
            pass
    return ""


def asof_line(line, year):
    match = MONTH_DAY.search(line)
    if match:
        month, day, y = match.groups()
        return datetime.strptime(f"{month} {day} {y}", "%B %d %Y").date().isoformat()
    match = re.search(r"\b(\d{1,2})/(\d{1,2})/(\d{2,4})\b", line)
    if match:
        return start_date(match[0])
    match = re.search(r"\b(September|December)\s+(\d{1,2})\b", line, re.I)
    if match:
        return datetime.strptime(f"{match[1]} {match[2]} {year}", "%B %d %Y").date().isoformat()
    return ""


def groups(page):
    return [sorted(words, key=lambda w: w["x0"])
            for words in cluster_objects(page.extract_words(x_tolerance=1.5), "top", 2.8)]


def words_text(words):
    return " ".join(w["text"] for w in words)


def check_row(source, report, asof, page, check, detail, observed="", printed="", tolerance=0):
    gap = observed - printed if observed != "" and printed != "" else ""
    status = ("unverified" if gap == "" else
              "ok" if abs(gap) <= tolerance else "failed")
    return dict(source=source, report=report, asof=asof, page=page, check=check,
                detail=detail, observed=observed, printed=printed, gap=gap, status=status)


def ocr_cells(path):
    page = None
    for line in path.read_text().splitlines():
        if line.startswith("=== p. "):
            page = int(line.split()[-1])
        elif line:
            row = []
            for cell in re.split(r" \| (?=\d\.\d+,\d\.\d+,\d\.\d+:)", line):
                position, value = cell.split(":", 1)
                x, right, y = [float(v) for v in position.split(",")]
                row.append((x, right, y, value))
            yield page, row


def sers_2000(path):
    file = DIR / "ocr/sers_2000.coords"
    asof = "2000-12-31"  # Actual amounts footnote, PDF p. 67.
    snapshots, checks, totals = [], [], []
    portfolio = "active"
    for page, row in ocr_cells(file):
        if row[0][-1] == "Inactive Funds":
            portfolio = "inactive"
        parts = [" ".join(c[-1] for c in row if a <= c[0] < b) for a, b in
                 zip([0, .35, .48, .59, .71, .82], [.35, .48, .59, .71, .82, .96])]
        name, stage, start, *amounts = parts
        name = re.sub(r"^\d+\s*\.\s*", "", name)
        if name in SERS_2000_CELLS:
            start, stage, *corrected = SERS_2000_CELLS[name]
            amounts = list(map(str, corrected))
        if not name or not all(re.fullmatch(NUM, val) for val in amounts):
            continue
        data = dict(source="sers", report=path.name, asof=asof, page=page, portfolio=portfolio,
                    **dict(zip(("commitment", "paid_in", "distributed"),
                               (number(val) * 1_000_000 for val in amounts))))
        if name.startswith("Total"):
            totals.append(dict(data, label=name))
        elif FUNDED.fullmatch(start):
            snapshots.append(dict(data, name=name, stage=stage, start=start_date(start)))
        else:
            checks.append(check_row("sers", path.name, asof, page, "unparsed row", " | ".join(parts)))
    reconcile_sers(snapshots, checks, totals, 1_000_000)
    return snapshots, checks, totals


def reconcile_sers(snapshots, checks, totals, unit):
    for total in totals:
        block = [r for r in snapshots if r["portfolio"] == total["portfolio"]]
        for field in ("commitment", "paid_in", "distributed"):
            observed = sum(row[field] for row in block) if block else ""
            checks.append(check_row("sers", total["report"], total["asof"], total["page"], field,
                                    f'{total["portfolio"]} subtotal', observed, total[field],
                                    (len(block) + 1) * 0.05 * unit if unit > 1 else 1))


def money_cell(text):
    grouped = r"\$?\s*-?\d{1,3}(?:[., ]\s*\d{3})+"
    if re.search(r"\d\s+\d", text.strip()) and not re.fullmatch(grouped, text.strip()):
        return ""
    s = re.sub(r"[\s,.$]", "", text)
    if s in ("-", "–", "—"):
        return 0
    if re.fullmatch(r"\(?-?\d+\)?", s):
        return -int(s[1:-1]) if s.startswith("(") else int(s)
    return ""


def rate_cell(text):
    s = text.strip().replace(",", ".").rstrip("%x")
    return number(s) if re.fullmatch(NUM, s) else ""


def mn_text(path, year):
    rows, checks = [], []
    start, end = MN_TEXT[year]
    columns = ("commitment", "paid_in", "nav", "distributed", "unfunded")
    digits = r"\d{1,3}(?:,\d{3})*"
    money = rf"(?:\$?\s*-?{digits}|\({digits}\)|[-–—])"
    values = re.compile(r"\s+".join([f"({money})"] * 5) + r"(?=\s+(?:-?\d+\.\d|N/A|N/M))")
    asof = ""
    in_pe = False
    with pdfplumber.open(path) as pdf:
        for page in range(start, end + 1):
            body = pdf.pages[page - 1].extract_text() or ""
            for line in body.splitlines():
                if "As of " in line:
                    asof = asof_line(line, year) or asof
                if re.match(r"\s*(?:IV|I)\.\s*PRIVATE EQUITY", line):
                    in_pe = True
                    continue
                if not in_pe:
                    continue
                match = values.search(line)
                if not match:
                    continue
                name = line[:match.start()].strip()
                if not name or not re.search(r"[a-z]", name, re.I):
                    continue
                amounts = [money_cell(v) for v in match.groups()]
                rest = line[match.end():].split()
                if name.lower().startswith("private equity total"):
                    for column, printed in zip(columns, amounts):
                        checks.append(check_row("mn", path.name, asof, page, column, name,
                                                sum(row[column] for row in rows), printed, 1))
                    return rows, checks
                # Final columns are always in accounting order and are printed
                # as N/A when the statistic is undefined.
                irr, multiple, period = (rate_cell(v) for v in (rest + [""] * 3)[:3])
                date = ""
                if period != "" and 0 < period <= 55 and asof:
                    date = (datetime.fromisoformat(asof) - timedelta(days=round(period * 365.25))).date().isoformat()
                row = dict(source="mn", report=path.name, asof=asof, page=page, portfolio="combined",
                           name=name, stage="", start=date, irr=irr, period=period, multiple=multiple,
                           **dict(zip(columns, amounts)))
                rows.append(row)
                commit, paid, nav, dist, unfunded = amounts
                checks.append(check_row("mn", path.name, asof, page, "paid plus unfunded", name, paid + unfunded, commit, 1))
                if paid and multiple != "":
                    checks.append(check_row("mn", path.name, asof, page, "multiple", name,
                                            (nav + dist) / paid, multiple, .0051))
    checks.append(check_row("mn", path.name, asof, end, "total", "No printed subtotal extracted"))
    return rows, checks


def mn(path, year):
    if year in MN_TEXT:
        data, audit = mn_text(path, year)
        if data:
            return data, audit
    report = path.name
    scan = DIR / f"ocr/{path.stem}.coords"
    layouts = MN_PAGES.get(year, {})
    if not scan.exists() or not layouts:
        detail = MN_NO_DATED_FLOWS.get(year, "Fund-level flow table not verified")
        return [], [check_row("mn", report, "", "", "table", detail)]
    rows, checks, totals = [], [], []
    portfolio, manager, sector, last_page = "", "", "", None
    # These schedules' headings state September 30. The 1995 cover
    # attachments (pp. 197, 199) resolve the faint year on the detail pages.
    asof = f"{year}-09-30"
    for page, cells in ocr_cells(scan):
        if page not in layouts:
            continue
        cuts = layouts[page]
        if page != last_page:
            portfolio, manager = "post" if page in {193 if year == 1994 else 200 if year == 1995 else 163 if year == 1998 else -1} else "basic", ""
            sector = "" if year <= 1995 else "pe"
            last_page = page
        if (year, page) in MN_SECTOR_TOP and cells[0][2] > MN_SECTOR_TOP[year, page]:
            continue
        for w in ("REAL ESTATE", "RESOURCES", "PRIVATE EQUITY", "VENTURE CAPITAL", "POST FUND"):
            first = re.sub(r"^[IVX]+\.\s*", "", cells[0][-1].strip().upper())
            first = first.replace("PRNATE", "PRIVATE").replace("EGUITY", "EQUITY")
            if first.startswith(w) and (len(cells) <= 2 or w == "POST FUND" or "CONT" in first):
                if w == "POST FUND":
                    portfolio, manager = "post", ""
                if w in ("REAL ESTATE", "RESOURCES"):
                    sector = ""
                if w in ("PRIVATE EQUITY", "VENTURE CAPITAL"):
                    sector = "pe"
        if sector != "pe":
            continue
        cells_data = [""] * (len(cuts) + 1)
        name_limit = cuts[0] - (.07 if year <= 1995 else .095)
        for x, right, y, value in cells:
            if right <= name_limit or x < .20:
                index = 0
            else:
                index = next((i + 1 for i, limit in enumerate(cuts) if right <= limit + .004), len(cuts))
            cells_data[index] += (" " if cells_data[index] else "") + value
        name, *values = cells_data
        if not name or not any(re.search(r"\d", v) for v in values):
            if name and not re.search(r"period|investment|funded|commitment|^total|as of", name, re.I):
                manager = name
            continue
        date = ""
        if year <= 1995:
            date = start_date(re.sub(r"[. ]", "-", values.pop(0))
                              .replace("Sop", "Sep").replace("Doc", "Dec").replace("Fob", "Feb"))
        raw_commit, raw_paid, raw_nav, raw_dist, raw_unfunded, raw_irr, *period_values = values
        raw_period = period_values[-1]
        multiple = rate_cell(period_values[0]) if len(period_values) == 2 else ""
        amount = [money_cell(v) for v in (raw_commit, raw_paid, raw_nav, raw_dist, raw_unfunded)]
        irr, period = rate_cell(raw_irr), rate_cell(raw_period)
        # 1999 onward the heading prints period to two places. On the
        # tight 2000–02 scans Vision routinely drops the decimal point.
        if year >= 1993:
            if year in (2000, 2001, 2002, 2003, 2004) and re.fullmatch(r"[1-9]\d{1,3}", raw_period.strip()):
                period = int(raw_period) / 100
            if re.fullmatch(r"-?\d{3,5}", raw_irr.strip()):
                # Preserve the row's cash stocks but skip an IRR whose decimal
                # was not recognized. This field is for validation only.
                irr = ""
        if re.search(r"\btotal", name, re.I):
            if amount[0] != "":
                totals.append((page, portfolio, name, amount))
                if "BASIC" in name.upper():
                    portfolio, manager = "post", ""
                elif "POST" in name.upper():
                    portfolio, manager = "combined", ""
                elif name.strip().lower() == "private equity total":
                    sector = ""
            continue
        if re.fullmatch(r"(?:fund\s*)?([IVX!/l1]+|\d{4}(?: fund)?)", name, re.I) and manager:
            name = manager + " " + name
        if amount[0] == "" and not any(a != "" for a in amount[1:]):
            continue
        if (year, page, name) in MN_CELLS:
            amount, irr, period, date = MN_CELLS[year, page, name]
        if not date and period != "" and 0 < period <= 55:
            date = (datetime.fromisoformat(asof) - timedelta(days=round(period * 365.25))).date().isoformat()
        row = dict(source="mn", report=report, asof=asof, page=page, portfolio=portfolio,
                   name=name, stage="", start=date, irr=irr, period=period, multiple=multiple,
                   **dict(zip(("commitment", "paid_in", "nav", "distributed", "unfunded"), amount)))
        rows.append(row)
        commit, paid, nav, dist, unfunded = amount
        if any(a == "" for a in (commit, paid, nav, dist)):
            checks.append(check_row("mn", report, asof, page, "incomplete OCR row", name))
        if commit != "" and paid != "" and unfunded != "":
            checks.append(check_row("mn", report, asof, page, "paid plus unfunded", name, paid + unfunded, commit, 1))
        if paid not in ("", 0) and nav != "" and dist != "" and multiple != "":
            checks.append(check_row("mn", report, asof, page, "multiple", name, (nav + dist) / paid, multiple, .0051))
    for page, portfolio, label, amount in totals:
        block = [r for r in rows if portfolio == "combined" or r["portfolio"] == portfolio]
        for key, printed in zip(("commitment", "paid_in", "nav", "distributed", "unfunded"), amount):
            observed = sum(row[key] for row in block) if block and all(row[key] != "" for row in block) else ""
            checks.append(check_row("mn", report, asof, page, key, label, observed, printed, 1))
    if not totals:
        checks.append(check_row("mn", report, asof, "", "total", "No printed subtotal extracted"))
    return rows, checks


def sers(path, year):
    report = path.name
    if year == 2000 and (DIR / "ocr/sers_2000.coords").exists():
        return sers_2000(path)
    snapshots, checks, totals = [], [], []
    portfolio, table_date, flow_date, unit = "active", "", "", 1
    if year not in SERS_PAGES:
        return [], [check_row("sers", report, "", "", "table", "Venture schedule not located")], []
    first, end = SERS_PAGES[year]
    pages = range(first, end + 1)
    pending = ""
    stage_x = None
    bounds = None
    amount_start = None
    loose_total = None
    last = None
    with pdfplumber.open(path) as pdf:
        for i in pages:
            page = pdf.pages[i - 1]
            body = normalize("NFKC", page.extract_text() or "")
            if re.search(r"\$millions|\bin millions\b|\(\$mil\)", body, re.I):
                unit = 1_000_000
            for line in body.splitlines():
                if re.match(r"\s*(?:as of )?(?:September|December) \d", line, re.I):
                    table_date = asof_line(line, year) or table_date
                if re.search(r"cash\s*fl\s*ows?\s+(?:are\s+)?as of|actual amount drawn and distributed as of", line, re.I):
                    flow_date = asof_line(line, year) or flow_date
            header = i > first and stage_x is not None
            for words in groups(page):
                words = [dict(w, text=normalize("NFKC", w["text"])) for w in words]
                line = words_text(words)
                if re.match(r"Inactive (?:Venture Capital(?: Funds)?|Funds)", line, re.I):
                    portfolio, last, pending = "inactive", None, ""
                    continue
                if re.match(r"Active Venture Capital Funds|Active Funds Venture Capital", line, re.I):
                    portfolio, last, pending = "active", None, ""
                    continue
                if re.search(r"Limited Partnership.*(?:Focus|Strategy/Stage).*Funding", line, re.I):
                    focus = next(w for w in words if w["text"] in ("Focus", "Strategy/Stage"))
                    stage_x = focus["x0"] - page.width * 0.03
                    fields = [w for w in words if re.search(r"^Commit|^Drawn|^Distribut|^\(\$mil", w["text"], re.I)]
                    if len(fields) == 3:
                        bounds = [w["x1"] + 18 for w in fields]
                        amount_start = fields[0]["x0"] - 8
                    header = True
                    continue
                if not header:
                    continue
                if re.search(r"Not funded|cash fl\s*ows as of|^Commitments as of|^Commonwealth", line, re.I):
                    last, pending = None, ""
                    continue
                if bounds:
                    words = [w for w in words if w["x1"] <= bounds[-1]]
                    line = words_text(words)
                # 2001 p. 75: the footnote defines all three asterisks on
                # Emerald Venture Capital I as not yet funded.
                if year == 2001 and i == 75 and "Emerald Venture Capital" in line:
                    line = re.sub(r"\*\s+\*$", "0 0", line)
                loose = re.fullmatch(rf"({NUM})\s+({NUM})\s+({NUM})", line)
                if loose:
                    loose_total = [round(number(val) * unit, 2) for val in loose.groups()]
                    continue
                if re.fullmatch(r"Total\**", line) and loose_total:
                    totals.append(dict(portfolio=portfolio, page=i, label=line,
                                       **dict(zip(("commitment", "paid_in", "distributed"), loose_total))))
                    loose_total = None
                    last, pending = None, ""
                    continue
                # The 2003 schedule leaves zero distributions blank and one amount's
                # surrounding page decoration shares a baseline with a table row.
                if year == 2003 and bounds:
                    left = [w for w in words if w["x1"] <= amount_start and w["text"] != "$"]
                    prefix = words_text(left)
                    if FUNDED.search(prefix):
                        field_words = [[w for w in words if a < w["x1"] <= b]
                                       for a, b in zip([amount_start, *bounds], bounds)]
                        parsed = [words_text(ws) for ws in field_words]
                        # PDF p. 64: the overlaid footnote marker 17 is outside the distribution cell.
                        if i == 64 and prefix.startswith("Fairview Capital II"):
                            parsed[2] = "511,415"
                            line = " ".join((prefix, *parsed))
                        if all(re.fullmatch(NUM, val) for val in parsed[:2]):
                            line = " ".join((prefix, parsed[0], parsed[1], parsed[2] or "0"))
                        # The image itself prints 8,125,00. The paid-in stock
                        # is unresolved, so bridge this observation in the panel.
                        if i == 64 and prefix.startswith("4. Advanced Technology "):
                            checks.append(check_row("sers", report, "", i, "source digit", line))
                            continue
                values = VALUES.search(line)
                if values:
                    prefix = line[:values.start()].strip()
                    amount = [round(number(values[key]) * unit, 2) for key in ("commit", "paid", "dist")]
                    if re.match(r"(?:Sub)?Total\b", prefix, re.I):
                        totals.append(dict(portfolio="inactive" if "inactive" in prefix.lower() else portfolio, page=i, label=prefix,
                                           commitment=amount[0], paid_in=amount[1], distributed=amount[2]))
                        last, pending = None, ""
                        continue
                    funding = FUNDED.search(prefix)
                    if funding:
                        without_date = prefix[:funding.start()].strip()
                        prefix_words = [w for w in words
                                        if not w["text"].startswith("$")]
                        before = []
                        for w in prefix_words:
                            if w["text"] == funding[0] and words_text(before) == without_date:
                                break
                            before.append(w)
                        if words_text(before) != without_date:
                            before = [w for w in words if w["x0"] < page.width * .55 and w["text"] != funding[0]]
                        left = [w for w in before if stage_x is None or w["x0"] < stage_x]
                        right = before[len(left):]
                        whole = words_text(before)
                        explicit = STAGE.search(whole)
                        if explicit:
                            left = [w for w in before if len(words_text(before[:before.index(w) + 1])) <= explicit.start()]
                            right = before[len(left):]
                        name = re.sub(r"^\d+\s*\.\s*", "", words_text(left)).strip()
                        if pending:
                            name = f"{pending} {name}".strip()
                        pending = ""
                        stage = words_text(right)
                        last = dict(source="sers", report=report, page=i, portfolio=portfolio,
                                    name=name, stage=stage, start=start_date(funding[0]),
                                    commitment=amount[0], paid_in=amount[1], distributed=amount[2])
                        snapshots.append(last)
                        continue
                    if "stock distribution" in prefix.lower():
                        snapshots.append(dict(source="sers", report=report, page=i, portfolio=portfolio,
                                              name=prefix, stage="account", start="",
                                              commitment=amount[0], paid_in=amount[1], distributed=amount[2]))
                        continue
                    if header:
                        checks.append(check_row("sers", report, "", i, "unparsed row", line))
                elif header and line and stage_x and words[-1]["x1"] < stage_x + 9:
                    if re.fullmatch(r"\d+\.", line):
                        continue
                    if re.match(r"(?:\d+\.?$|\d+\.|\*)|^Commonwealth|^Investment Section", line, re.I) or len(line) > 85:
                        last = None
                        continue
                    if last is not None:
                        last["name"] += " " + line
                    else:
                        pending = line
    asof = flow_date or table_date
    for r in snapshots + totals + checks:
        r["asof"] = asof
    if not asof:
        checks.append(check_row("sers", report, asof, pages[0], "as of", "Cash-flow date not located"))
    for total in totals:
        total.update(source="sers", report=report)
    reconcile_sers(snapshots, checks, totals, unit)
    if not totals:
        checks.append(check_row("sers", report, asof, pages[-1], "total", "No printed subtotal extracted"))
    return snapshots, checks, totals


def uc_values():
    scout = DIR.parent / "pe_foia_scout/vc"
    records = []
    for path in sorted(scout.glob("uc_*.pdf")):
        asof = ""
        with pdfplumber.open(path) as pdf:
            for page_num, page in enumerate(pdf.pages, 1):
                for line in (page.extract_text() or "").splitlines():
                    if re.search(r"Investments as of", line):
                        asof = asof_line(line, 0) or asof
                    match = re.search(r"\s+Venture Capital\s+\d{4}\s+"
                                      r"\$[\d,]+\s+\(\$([\d,]+)\)\s+\$([\d,]+)", line)
                    if asof and match:
                        records.append(dict(name=line[:match.start()].strip(), asof=asof,
                                            paid_in=money_cell(match[1]), nav=money_cell(match[2]),
                                            report=path.name, page=page_num))
    dump(DIR / "uc_nav.csv", ("name", "asof", "paid_in", "nav", "report", "page"), records)


def generate_ocr():
    # Preserve coordinates alongside the supplied Swift reader's cell text.
    out = DIR / "ocr"
    out.mkdir(exist_ok=True)
    swift = out / "ocr_coordinates.swift"
    binary = out / "ocr_coordinates"
    template = Path("empirical/public_pe_sources/ocr_pdf.swift").read_text()
    template = template.replace(
        'map { $0.text }.joined(separator: " | ")',
        'map { String(format: "%.4f,%.4f,%.4f", $0.box.minX, $0.box.maxX, $0.box.midY) + ":" + $0.text }.joined(separator: " | ")',
    )
    swift.write_text(template)
    subprocess.run(["swiftc", "-O", str(swift), "-o", str(binary)], check=True)
    schedules = {"sers_2000": (65, 67), **{f"mn_{y}": (min(p), max(p)) for y, p in MN_PAGES.items()}}
    for stem, (start, end) in schedules.items():
        pdf = RAW / f"{stem}.pdf"
        target = out / f"{stem}.coords"
        if pdf.exists() and not target.exists():
            tmp = target.with_suffix(".part")
            with tmp.open("w") as file:
                subprocess.run([str(binary), str(pdf), str(start), str(end)], stdout=file, check=True)
            tmp.replace(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sers-only", action="store_true")
    parser.add_argument("--ocr", action="store_true", help="generate missing local Vision OCR transcripts")
    args = parser.parse_args()
    if args.ocr:
        generate_ocr()
    rows, checks, totals = [], [], []
    for path in sorted(RAW.glob("sers_*.pdf")):
        data, audit, printed = sers(path, int(path.stem.split("_")[1]))
        rows.extend(data)
        checks.extend(audit)
        totals.extend(printed)
        print(path.name, len(data), next((r["asof"] for r in data), ""), flush=True)
    dump(DIR / "sers_snapshots.csv", SNAP, rows)
    dump(DIR / "sers_checks.csv", CHECK, checks)
    dump(DIR / "sers_totals.csv", ("source", "report", "asof", "page", "portfolio", "label",
                                  "commitment", "paid_in", "distributed"), totals)
    if not args.sers_only:
        rows, checks = [], []
        for path in sorted(RAW.glob("mn_*.pdf")):
            data, audit = mn(path, int(path.stem.split("_")[1]))
            rows.extend(data)
            checks.extend(audit)
            print(path.name, len(data), next((r["asof"] for r in data), ""), flush=True)
        dump(DIR / "mn_snapshots.csv", SNAP, rows)
        dump(DIR / "mn_checks.csv", CHECK, checks)
        uc_values()


if __name__ == "__main__":
    main()
