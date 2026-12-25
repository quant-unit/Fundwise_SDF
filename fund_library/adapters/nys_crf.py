"""New York State Common Retirement Fund: yearly partnership lists as of March 31, 1995 to 2026.

Three kinds of documents, one list a year:
- 1995-2002: "Alternative Investments" / "Private Equity Investments" in the
  Supplement to the Annual Report, scans received on 2026-12-24 under FOIL
  Request #2026-1289. The printed 2003 Supplement leaves the list out.
- 2005-2007: Asset Listing, scans from the Internet Archive.
- 2003 (web version of the Supplement), 2004, 2008-2026: Asset Listing with a
  text layer, read by nys_listings.py.

Columns differ by year: 1995 fair value only; 1996-2000 contributions, book
value, market value, total value; from 2001 inception date, contributions,
distributions, remaining value, total value; from 2007 also the commitment.
The footnote defines total value as market value plus the stock and cash
distributions received to date, so distributions of 1996-2000 are total value
minus market value. No year gives an IRR, and only the lists up to 2004 are
grouped by strategy. In 2001 amounts are partly rounded to thousands.

Every scanned page is recognised four times (whole page and three cuts into
bands) and each cell is the most frequent reading. check() compares every
column with the printed totals; nys_listings.check() does so for the text
lists. Cells corrected after checking the page are in FIXES. Lines that are
not partnerships (stock distributions held, accruals, small business loans)
are kept out of the fund rows.

positions() follows a partnership across renames (_RENAMED, _RULES).
The state's own lists hold misprints, mostly rows shifted or swapped between
sister funds. out_of_line() finds rows that contradict the years before and
after; they stay in the table with the flag "out of line" and are left out of
the panels.
"""
import collections
import datetime as dt
import functools
import re
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from .. import documents, ocr
from . import nys_listings
from ..config import RAW
from ..names import match_key
from ..schema import OBSERVATIONS, conform

DIR = RAW / "nys_common"
BOOK = ["paid_in", "book", "nav", "total_value"]
DIST = ["paid_in", "distributed", "nav", "total_value"]
COMMIT = ["commitment", "paid_in", "nav", "distributed", "total_value"]
LISTS = {  # year: file, PDF pages, columns
    1995: ("1995 Supplement.pdf", [97], ["nav"]),
    1996: ("1996 Supplement.pdf", [102], BOOK),
    1997: ("1997 Supplement.pdf", [120, 121], BOOK),
    1998: ("1998 Supplement.pdf", [125, 126], BOOK),
    1999: ("1999 Supplement.pdf", [128, 129], BOOK),
    2000: ("2000 Supplement.pdf", [140, 141], BOOK),
    2001: ("2001 Supplement.pdf", [124, 125, 126, 127], DIST),
    2002: ("2002 Supplement.pdf", [123, 124, 125, 126], DIST),
    2005: ("asset_listings/asset-listing-2005.pdf", [84, 85, 86, 87], DIST),
    2006: ("asset_listings/asset-listing-2006.pdf", [93, 94, 95, 96, 97], DIST),
    2007: ("asset_listings/asset-listing-2007.pdf", [101, 102, 103, 104], COMMIT),
}
SECTIONS = [("venture", r"venture capital"), ("buyout", r"lever.*buyouts|corporate finance"),
            ("special", r"special situation"), ("international", r"international"),
            ("real_estate", r"opportunistic real estate"), ("other", r"nys small|distributed equit|stock distr")]
# (year, start of the printed name) -> values read from the page image, with the reason
_JPM = "2007 prints numerals and values of the J.P. Morgan venture funds in the wrong rows"
FIXES = {
    (1998, "Blackstone Capital Ptnrs II Merchant"): {"paid_in": 37855525.0, "fix": "amount touches the name on the scan"},
    (1998, "Blackstone Capital Ptnrs III Merchant"): {"paid_in": 20725027.0, "fix": "amount touches the name on the scan"},
    (1996, "EQUITABLE CAPITAL PI"): {"total_value": 43605372.0, "fix": "total values of the two Equitable funds are swapped in print (1997: 47.5 and 143.5 million)"},
    (1996, "EQUITABLE DEAL FLOW"): {"total_value": 143273434.0, "fix": "total values of the two Equitable funds are swapped in print (1997: 47.5 and 143.5 million)"},
    (2005, "Equitable Capital Private Income"): {"distributed": 48051750.0, "fix": "cell not recognised"},
    (2007, "Clearwater Capital Partners III"): {"distributed": 0.0, "fix": "stray mark read as an amount"},
    # 2007 prints the numerals of these funds in other rows and their values in the order I, II, III; inception date, commitment,
    # contributions and distributions belong together, and only this order of the values fits 2006 and 2008
    (2007, "JP Morgan Direct Venture Capital Inst Inv II"): {"name": "JP Morgan Direct Venture Capital Inst Inv", "nav": 9481018.0, "total_value": 12101950.0, "fix": _JPM},
    (2007, "JP Morgan Direct Venture Capital Inst Inv"): {"name": "JP Morgan Direct Venture Capital Inst Inv II", "nav": 5189560.0, "total_value": 6899888.0, "fix": _JPM},
    (2007, "JP Morgan Pooled Venture Capital Inst Inv II"): {"name": "JP Morgan Pooled Venture Capital Inst Inv III", "nav": 4498763.0, "total_value": 4498763.0, "fix": _JPM},
    (2007, "JP Morgan Pooled Venture Capital Inst Inv"): {"name": "JP Morgan Pooled Venture Capital Inst Inv II", "nav": 132401620.0, "total_value": 165504650.0, "fix": _JPM},
    (2007, "JP Morgan Pooled Venture Capital Institutional Inv"): {"nav": 69690168.0, "total_value": 111469891.0, "fix": _JPM},
    (2007, "OCM Principal Opportunities Fund I"): {"name": "OCM Principal Opportunities Fund II", "fix": "numeral misread"},
    (2007, "Olympus Growth Fund II"): {"name": "Olympus Growth Fund III", "fix": "numeral misread"},
    (2007, "Vestar Capital Partners II"): {"name": "Vestar Capital Partners III", "fix": "numeral misread"},
    (2006, "AG Capital Recovery Partners III"): {"nav": 316343.0, "fix": "cell not recognised"},
    (2006, "Mohawk River Fund III"): {"total_value": 85961623.0, "fix": "cell misread"},
    (2006, "Permal East River Fund"): {"total_value": 324008424.0, "fix": "cell not recognised"},
}
_NUM = r"\(?[$S]?\s?\d{1,3}(?:\s?[.,]\s?\d{3})+(?:\.\d{2})?\)?|\(?[$S]?\d{1,3}(?:\.\d{2})?\)?"
_MON = "jan feb mar apr may jun jul aug sep oct nov dec".split()


def _money(t: str):
    neg, t = t.strip().startswith("("), t.replace(" ", "").strip("()").lstrip("$S").strip("()")
    m = re.fullmatch(r"(\d{1,3}(?:[.,]\d{3})*?)(\.\d{2})?", t)
    v = float(re.sub(r"[.,]", "", m.group(1)) + (m.group(2) or "")) if m else None
    return -v if neg and v else v


def _amounts(c):
    """(right edge, value) of each amount in a cell; None if the cell holds anything else."""
    t = re.sub(r"(?<=[\d,.$])[OoQ]|[Oo](?=[\d,.])", "0", c.text.strip())
    toks = list(re.finditer(_NUM, t))
    if not toks or re.sub(_NUM, "", t).strip(" .|*•-$"):
        return None
    out = [(c.x0 + (c.x1 - c.x0) * m.end() / len(t), _money(m.group())) for m in toks]
    return None if any(v is None for _, v in out) else out


def _date(t: str):
    t = t.strip()
    m = re.fullmatch(r"([A-Za-z]{3})[a-z]*[-–. ]*([\dOoQ]{2})", t)
    if m and m.group(1).lower() in _MON:
        y = int(re.sub("[OoQ]", "0", m.group(2)))
        return dt.date(1900 + y if y > 50 else 2000 + y, _MON.index(m.group(1).lower()) + 1, 1)
    m = re.fullmatch(r"(\d{1,2})/(\d{1,2})/(\d{2})", t)
    if m and 1 <= int(m.group(1)) <= 12 and 1 <= int(m.group(2)) <= 28 + 3 * (int(m.group(1)) != 2):
        y = int(m.group(3))
        return dt.date(1900 + y if y > 50 else 2000 + y, int(m.group(1)), int(m.group(2)))
    return None


def _rows(c: pd.DataFrame, cols: list[str]) -> list[dict]:
    s = ocr.slope(c)
    c = c.assign(yc=(c.y0 + c.y1) / 2 - s * (c.x0 + c.x1) / 2)
    h = float(np.median(c.y1 - c.y0))
    groups, cur, a = [], [], 0.0
    for r in c.sort_values("yc").itertuples():
        if cur and r.yc - a > 0.55 * h:
            groups.append(cur)
            cur = []
        cur.append(r)
        a = sum(x.yc for x in cur) / len(cur)
    groups += [cur] if cur else []
    # columns: the clusters of right edges of large amounts
    x = np.array(sorted(x for g in groups for r in g for x, v in (_amounts(r) or []) if abs(v) >= 1000))
    if not len(x):
        return []
    cl = np.split(x, np.where(np.diff(x) > 0.05)[0] + 1)
    edges = sorted(float(np.median(z)) for z in sorted(cl, key=len)[-len(cols):])
    out = []
    for g in groups:
        name, vals, start = [], {}, None
        for r in sorted(g, key=lambda r: r.x0):
            d, q = _date(r.text), _amounts(r)
            if d:
                start = d
            elif q and r.x0 > 0.3:
                for right, v in q:
                    k = int(np.argmin([abs(right - e) for e in edges]))
                    if abs(right - edges[k]) < 0.07:
                        vals.setdefault(cols[k], v)
            elif r.x0 < 0.45 and re.search("[A-Za-z]", r.text):
                name.append(r.text.strip())
        out.append({"y": sum(r.yc for r in g) / len(g), "h": h, "name": " ".join(name), "start": start, "vals": vals})
    return out


def _page(pdf, page: int, cols: list[str]) -> list[dict]:
    """Rows of one page: most frequent reading of each name, date and cell over four passes."""
    reads = [_rows(c, cols) for c in [ocr.cells(pdf, page)] + [ocr.band_cells(pdf, page, s, b) for s, b in ((5, 5), (4, 4), (6, 7))]]
    base = max(reads, key=lambda rows: sum(len(r["vals"]) for r in rows if r["name"]))
    out = []
    for b in base:
        near = [r for rows in reads for r in rows if abs(r["y"] - b["y"]) < 0.5 * b["h"]]
        top = lambda xs: collections.Counter(xs).most_common(1)[0][0] if xs else None
        out.append({"page": page, "name": top([r["name"] for r in near if r["name"]]) or "",
                    "start": top([r["start"] for r in near if r["start"]]),
                    **{k: top([r["vals"][k] for r in near if k in r["vals"]]) for k in cols}})
    return out


_SLIPS = [(r"Bia[co]k", "Black"), (r"Car[il]yle|Cartyle", "Carlyle"), (r"\bHe[il]+man", "Hellman"), (r"Mudson", "Hudson"), (r"Dearbo(r|m)\b", "Dearborn"),
          (r"(?<=Partners )(If|#)$", "II"), (r"Clearvaler", "Clearwater"), (r"P\. Mordan", "J.P. Morgan"), (r"^[ıi]?caipa", "Yucaipa"),
          (r"^Hatou?Vest ni.*", "HarbourVest Intnl. Private Equity Partners III"), (r"Globai", "Global"), (r"Capita[il]\b|Capítal", "Capital"),
          (r"Fund I!f", "Fund III"), (r"Deitapoint", "Deltapoint"), (r"\bVIl(?=-)|\bVIi\b", "VII"), (r"VI[lI]i\b", "VIII"), (r"Horsiey", "Horsley"),
          (r"(?<=\s)I1$", "II"), (r"Institutlonal", "Institutional"), (r"\binv\b", "Inv"), (r"Partniers", "Partners"), (r"Stears\b", "Stearns"),
          (r"Opportunties", "Opportunities"), (r"Partners Inl$", "Partners III"), (r"Particioation", "Participation"), (r"Partnershio", "Partnership")]


def clean(name: str) -> str:
    """Printed name with recognition slips in Roman numerals and trailing marks removed."""
    n = re.sub(r"\s+", " ", name).strip(" .•*,:;")
    n = re.sub(r"\s[\d,]{6,}\.\d{2}$", "", n)                    # an amount that touches the name
    n = re.sub(r"(?<=[\s(])[Iil!|/]{1,3}(?=$|[\s,.)\-])", lambda m: "I" * len(m.group()), n)
    for a, b in _SLIPS:
        n = re.sub(a, b, n)
    return re.sub(r"\bV[l!|i]\b", "VI", n).strip()


# Names of one partnership that change between lists; each link was checked on inception date and running amounts.
_SPELL = [(r"Freidman", "Friedman"), (r"Captial", "Capital"), (r"\s*(Ptnrs|Partners) (I+) Merchant Banking Fund", r" Partners \2"),
          (r"Int[' ]?n?'?l\b\.?", "International"), (r"Partness", "Partners"), (r"Millenium", "Millennium"), (r"Loan Advisors", "Loan Advisers"), (r"Opportunites", "Opportunities"), (r"Pharamaceutical", "pharmaceutical"),
          (r"\s*\((Patricof|Bridgepoint|Brait|Fairview|Delaware|G\.? ?E|PCG|NY).*$", ""), (r" (Vyilipus|Nestbrook).*$", "")]
_RENAMED = [  # partnerships that changed their printed name: same inception date, amounts continue
    (r"sixth street opp.* iii \(a\)|tpg opp.* iii \(a\)", "tpgopportunities3a"), (r"(sixth street|tssp) opp.* iv \(a\)", "tsspopportunities4a"),
    (r"(sixth street tao|tssp adjacent).* 2\.0", "tsspadjacent2"), (r"(sixth street tao|tssp adjacent).* 3\.0", "tsspadjacent3"),
    (r"(sixth street tao|tssp adjacent).*\(f\)", "tsspadjacentf"), (r"tssp adjacent opportunities partners$", "tsspadjacent2"),
    (r"acon equity partners (iii|3\.5)$", "aconequity3"), (r"advent viii", "taadvent8"), (r"ascent biomedical.* (i|i ny|ny i)$", "ascentbiomedical1ny"),
    (r"(eqt|bridgepoint credit) empire", "eqtempirecredit"), (r"(eqt credit|bridgepoint credit opp).* ii$", "eqtcredit2"),
    (r"carlyle/riverstone.*powe?r fund iii", "carlyleriverstoneglobalenergypower3"), (r"carlyle/riverstone.*powe?r fund ii", "carlyleriverstoneglobalenergypower2"),
    (r"(csfb/nyscrf|gcm grosvenor ?- ?nyscrf) new york co-investment program", "csfbnyscrfcoinvest"), (r"gilde buyout.* iv", "gildebuyout4"),
    (r"high peaks seed", "highpeaksseed"), (r"lindsay goldberg (& bessemer )?(fund )?iii", "lindsaygoldberg3"), (r"oak ?tree opp.* viii ?b", "oaktreeopportunities8b"),
    (r"ocm opp.* vii ?b", "ocmopportunities7b"), (r"(bear stearns merchant banking|irving place).*", "irvingplace3"), (r"gkm.*ny|new york legacy venture", "gkmnewportny"),
    (r"aldus.*emerging|new york legacy emerging", "aldusnyemerging"), (r"paladin", "paladinhomelandsecurity"),
    (r"(p2 brasil private|patria) infrastructure fund iii", "patriainfrastructure3"), (r"peg direct v.* iii$", "jpmdirectventure3"), (r"peg direct v.* ii$", "jpmdirectventure2"),
    (r"peg direct v", "jpmdirectventure1"), (r"peg pooled v.* iii$", "jpmpooledventure3"), (r"peg pooled v.* ii$", "jpmpooledventure2"), (r"peg pooled v", "jpmpooledventure1"),
    (r"performance direct investments i$", "gmcapital1"), (r"softbank capital technology (new york|ny) fund$", "softbanktechnologyny"),
    (r"summer street capital (nys fund|fund ny)$", "summerstreet2"), (r"summer street capital (ny|nys fund|fund) ?-? ?a$", "summerstreetnya"),
    (r"tcw/latin america", "tcwlatinamerica"), (r"gsav new york|tribeca prime", "gsavnewyork"), (r"tribeca (growth|access) fund$", "tribecagrowth"),
    (r"(pcgi/nyscrf|57 stars) emerging europe", "57starsemergingeurope"), (r"access/ny european( middle market buyout)? fund$", "accessnyeurope"),
    (r"cowen sustainable investments i|anthelion fund i$", "cowensustainable1"), (r"(aksia )?empire credit co-investment", "empirecreditcoinvest"),
    (r"b capital (global )?growth fund iii", "bgrowth3"), (r"b capital growth iii co|b capital co-?invest fund \(n\)", "bgrowth3coinvest"),
    (r"b capital co-?invest fund \(n2\)", "bcoinvestn2"), (r"blackstone tactical opportunities (core|stable income)", "blackstonetacticalopportunitiesstableincomen"),
    (r"(blantyre )?madison square fund iii", "madisonsquare3"), (r"(blantyre )?madison square fund ii", "madisonsquare2"), (r"(blantyre )?madison square fund", "madisonsquare1"),
    (r"(owl rock|blue owl) diversified lending 2020", "owlrockdiversifiedlending2020"), (r"(blue owl )?empire opportunistic secondary", "empireopportunisticsecondary"),
    (r"dyal iii third avenue|blue owl gp stakes third avenue", "dyal3thirdavenue"), (r"dyal capital partners iii|blue owl gp stakes iii", "dyal3"),
    (r"cvc european (equity partners )?tandem", "cvceuropetandem"), (r"cvc european (equity partners iv|fund iv)", "cvceurope4"),
    (r"whitehorse liquidity partners (iii|\(empire\))|dawson partners \(empire\)", "whitehorseliquidityempire"),
    (r"(avenue|esc) sustainable solutions", "avenuesustainablesolutions"), (r"harbou?rvest int.* partners iii", "harbourvestinternational3"),
    (r"kkr (global )?infrastructure investors fund iii", "kkrglobalinfrastructure3"), (r"klim delta (hqc3|excelsior)", "klimdeltaexcelsior"),
    (r"(nyscrf )?m2 ny pioneer fund", "m2nypioneer1"), (r"(neuberger berman )?fixed income opportunities nb", "neubergerbermanfixedincomeopportunities"),
    (r"ny legacy venture", "gkmnewportny"), (r"ny legacy emerging", "aldusnyemerging"), (r"copenhagen infrastructure v co-?inv|nyscrf ci co-?inv", "copenhageninfrastructure5coinvest"),
    (r"supreme \(s\)", "supreme"), (r"thomas h\.? lee equity fund vi( liquidating trust)?$", "thomashleeequity6"), (r"warburg pincus ventures liq", "warburgpincus"),
    (r"bridgepoint europe (fund )?iii", "bridgepointeurope3"), (r"ethos (u\.s\. dollar|private equity) fund v\b", "ethos5"), (r"(insight )?empire co-?invest$", "insightempirecoinvest"),
    (r"frazier life sciences public (cov|ov)erage", "frazierpublicoverage"), (r"bridgepoint europe iv", "bridgepointeurope4"),
    (r"antin infrastructure partners fund v co|aip co-?invest 2023b", "antininfrastructure5coinvest"), (r"hudson river co.* iv$", "hudsonrivercoinvestment4"),
]
_RULES = [(r"fairview ventures( fund)?( i| 1)?$", "fairviewventures1"), (r"fairview ventures.* ii", "fairviewventures2"),
          (r"hudson river co.* iii$", "hudsonrivercoinvestment3"), (r"hudson river co.* ii$", "hudsonrivercoinvestment2"), (r"hudson river co", "hudsonrivercoinvestment"), (r"warburg pincus (ventures|partners)? ?international$", "warburgpincusventuresinternational"),
          (r"warburg pincus international partners", "warburgpincusinternationalpartners"), (r"warburg pincus investors", "warburgpincusinvestors"),
          (r"(ta/? ?)?advent new york", "adventnewyork"), (r"t/?a/? ?(advent )?ix$|taix", "taadvent9"), (r"(the )?beacon.*energy", "beacongroupenergy2"),
          (r"(the )?beacon.*iii", "beacongroup3"), (r"boston.*iv ?-?a", "bostonventures4a"), (r"boston ventures.* v$", "boston5"), (r"kelso.*iv ?- ?td|kia iv", "kia4td"), (r"(the )?european private equity fund$|bridgepoint europe ia$", "bridgepointeurope1a"),
          (r"second european|bridgepoint europe iia", "bridgepointeurope2a"), (r"cvc european equity partners( i)?$", "cvceuropean1"),
          (r"equitable (capital )?(pi|private income)", "equitableprivateincome2"), (r"ethos (capital 1996|private equity fund iii)|firstcorp capital 1996|the firstcorp", "ethos3"),
          (r"ethos (private equity fund )?iv|firstcorp capital fund iv", "ethos4"), (r"goldman sachs capital partners iii|gs capital partners iii", "gscapital3"),
          (r"deltapoint.* iv$", "deltapoint4"), (r"deltapoint", "deltapoint3"), (r"trillium lakefront", "trilliumlakefront3"), (r"summer street capital (fund )?(ii|ny)$", "summerstreet2"),
          (r"gm capital", "gmcapital1"), (r"guggenheim", "guggenheim"), (r"(joseph litt?lejohn.*|jll partners fund) iii$", "jll3"), (r"(joseph litt?lejohn.*|jll partners fund) ii$", "jll2"),
          (r"joseph litt?lejohn", "jll1"), (r"harbou?r?vest int.*(iii-prtnrship fd|ii)$|hatouvest", "harbourvestinternational3"), (r"harbou?r?vest int.* iv", "harbourvestinternationalprivateequity4"),
          (r".*direct (corp.*fin|cf )", "jpmdirectcorporatefinance"), (r".*pooled (corp.*fin|cf )", "jpmpooledcorporatefinance"),
          (r"j.*direct v.* iii$", "jpmdirectventure3"), (r"j.*pooled v.* iii$", "jpmpooledventure3"),
          (r"j.*direct v.*(inv|investors) ii?$", "jpmdirectventure2"), (r"j.*direct v", "jpmdirectventure1"), (r"j.*pooled v.*(inv|investors) ii?$", "jpmpooledventure2"), (r"j.*pooled v", "jpmpooledventure1"),
          (r"l\.?f\.? strategic realty investors ii|lazard freres.* ii$", "lazardstrategicrealty2"), (r"l\.?f\.? strategic|lazard freres", "lazardstrategicrealty1"),
          (r"(the )?mohawk river fund( i)?$", "mohawkriver1"), (r"new york crf|nycrf", "newyorkcrf"), (r"(nys|new york state) co-?inv", "nyscoinvestment"),
          (r"(nys|new york state) retirement", "nysretirementcoinvestment"), (r"olympus real estate fund( i)?( ?, l\.p)?$", "olympusrealestate1"),
          (r"stonington", "stonington1994"), (r".*ucaipa|.*caipa", "yucaipacorporate1"), (r"chase 1999", "chase1999_2000"), (r"blackstone communications", "blackstonecommunications1"),
          (r"apax europe v\b", "apaxeurope5"), (r"apax europe iv", "apaxeurope4"), (r"forstmann little mbo v\b", "forstmannlittlembo5")]


def fund_key(name: str, start=None) -> str:
    """Key of a partnership; the start date separates the two vehicles both printed as Tribeca Venture Fund I NY."""
    for a, b in _SPELL:
        name = re.sub(a, b, name, flags=re.I)
    name = re.sub(r"\s*,?\s*(L\.?P\.?|LLC|Limited Partnership)\s*$", "", name.strip(" .,'*-"), flags=re.I).strip(" ,.")
    low = name.lower()
    if re.match(r"tribeca venture fund i( ny)?$", low):                 # 2013-15: the fund of 2006; from 2016: the fund of 2013
        return "gsavnewyork" if start is None or start.year < 2013 else "tribeca2013"
    if low == "tribeca venture fund ii ny":
        return "tribeca2013"
    for a, b in _RENAMED + _RULES:
        if re.match(a, low):
            return b or match_key(name)
    # match_key drops "co-investment" and letters in brackets; sister vehicles must stay apart
    tail = ("coinvest" if re.search(r"co-?inv", low) else "") + "".join(re.findall(r"\((?:class )?([ab])\)", low))
    return match_key(name) + tail


def read(year: int) -> tuple[list[dict], dict]:
    """Fund rows and printed totals of one list."""
    file, pages, cols = LISTS[year]
    pdf = DIR / file
    sec = None if year < 2005 else "all"
    funds, totals = [], {}
    for r in [r for p in pages for r in _page(pdf, p, cols)]:
        n, vals = clean(r["name"]), {k: r[k] for k in cols if r[k] is not None}
        low, big = n.lower(), any(abs(v) >= 1000 for v in vals.values())
        if re.match(r"total\s*alt|total private equity inv", low):
            totals["everything"] = vals
        elif low.startswith("total partnership") or (year >= 2005 and low.startswith("total") and big):
            totals["partnerships" if year < 2005 else "all"] = vals
        elif low.startswith("total"):
            if vals and "value equals" not in low:
                totals[sec] = vals
        elif not big and (hit := next((s for s, p in SECTIONS if re.match(p, low)), None)) and year < 2005:
            sec = hit
        elif year == 1995 and sec and not n and vals:
            totals.setdefault(sec, vals)
        elif re.match(r"stock distr|accrual|new york business dev|ny business dev|nys business development|nysbdc|franklin res", low):
            totals.setdefault("not partnerships", {})[(sec, n)] = vals
        elif sec and n and not re.search(r"annual report|and local retirement systems|\bpage\b|^investment$|as of march|value equals|^date|remaining|inception"
                                         r"|crf's|^of the|description|^contributions|liquidated|alternative investment assets", low):
            if not vals and year >= 2005:
                continue
            fix = next((f for (y, s), f in FIXES.items() if y == year and n.lower().startswith(s.lower())), {})
            if year == 1996 and n.lower() == "hellman & friedman capital partners ii" and any(f["name"] == n for f in funds):
                fix = {"name": n + "I", "fix": "printed twice as II; the second row is III (1997: II 74.3, III 73.7 million paid in)"}
            blank = [k for k in cols if k not in vals and k not in fix]
            f = {"year": year, "file": file, "page": r["page"], "section": sec, "name": n, "start": r["start"],
                 **{k: vals.get(k, 0.0) for k in cols}, "blank": blank}
            f.update(fix)
            if "distributed" not in cols and len(cols) == 4:
                f["distributed"] = f["total_value"] - f["nav"]
            funds.append(f)
    return funds, totals


@functools.lru_cache(None)
def tables() -> tuple[pd.DataFrame, dict]:
    years = [y for y in LISTS if (DIR / LISTS[y][0]).exists()]
    ocr.binary()
    with ProcessPoolExecutor(8) as ex:           # processes: the PDF renderer is not thread-safe
        res = dict(zip(years, ex.map(read, years)))
    return (pd.DataFrame([f for y in years for f in res[y][0]]), {y: res[y][1] for y in years})


def check() -> pd.DataFrame:
    """Column sums minus printed section totals, one line per year, section and column."""
    t, totals = tables()
    out = []
    for (y, s), g in t.groupby(["year", "section"]):
        for k in LISTS[y][2]:
            total = totals[y].get(s, totals[y].get("everything", {}) if s == "all" else {}).get(k)
            extra = sum(v.get(k, 0) for (sec, n), v in totals[y].get("not partnerships", {}).items() if sec == s and (y >= 2005 or n.lower().startswith("accrual")))
            out.append({"year": y, "section": s, "funds": len(g), "column": k, "sum": g[k].sum() + extra, "printed": total,
                        "gap": None if total is None else round(g[k].sum() + extra - total, 2)})
    return pd.DataFrame(out)


def _day(d):
    """Date as printed in the text listings: 'Mar-96', 3/28/97, 9/15/2023."""
    if not isinstance(d, str):
        return None
    m = re.fullmatch(r"([A-Z][a-z]{2})[a-z]?-(\d\d)", d)
    if m:
        return _date(f"{m[1]} {m[2]}")
    a, b, y = map(int, d.split("/"))
    return dt.date(y if y > 99 else (1900 + y if y > 50 else 2000 + y), a, b)


def _listing(year: int) -> list[dict]:
    return [{**{k: v for k, v in r.items() if k != "date"}, "year": year, "file": f"asset_listings/{nys_listings.path(year).name}",
             "name": clean(r["name"]), "start": _day(r["date"])}
            for r in nys_listings.read(year)[0] if not nys_listings.NOT_FUNDS.search(r["name"])]


def rows() -> pd.DataFrame:
    """Every printed partnership row, 1995-2026: scans of tables() and text listings."""
    years = [y for y in nys_listings.CAPTURES if y not in nys_listings.SCANS and nys_listings.path(y).exists()]
    with ProcessPoolExecutor(8) as ex:
        late = [r for part in ex.map(_listing, years) for r in part]
    t = pd.concat([tables()[0], pd.DataFrame(late)], ignore_index=True)
    t["key"] = [fund_key(n, d) for n, d in zip(t["name"], t["start"])]
    for (old, year), new in RESTARTS.items():
        t.loc[(t["key"] == old) & (t["year"] >= year), "key"] = new
    return t


def positions() -> pd.DataFrame:
    """One row per partnership and list: tranches printed separately (Forstmann MBO V debentures) are added up."""
    t = rows()
    for c in ("fix", "commitment"):
        if c not in t:
            t[c] = None
    first = {"file": "first", "page": "first", "section": "first", "name": "first"}
    g = t.groupby(["key", "year"], as_index=False)
    p = g.agg({**first, "start": lambda x: next((d for d in x if d is not None and d == d), None),
               **{c: (lambda x: x.sum(min_count=1)) for c in ["commitment", "paid_in", "distributed", "nav", "total_value", "book"]},
               "fix": lambda x: "; ".join(sorted({f for f in x if isinstance(f, str)}))})
    p["parts"] = g.size()["size"].values
    return p


# Blocks of the 2025 credit list whose contributions and distributions stand in the wrong rows, while commitments and
# values stand right: two rows too low from Bridgepoint Credit Empire to ESC Sustainable Solutions, rotated among the four
# Blackstone Tactical Opportunities funds, and Silver Rock Empire (A) and (B) added up in the row of (A).
MISPRINTED = {(2025, k): "contributions and distributions of another row (compare 2024 and 2026)" for k in (
    "eqtempirecredit brightwood3 brightwood4 brightwood5 brookfieldspecial bsiinvestcoinvest clearlakeopportunities clearlakeopportunities2 "
    "clearlakeopportunities3 cvicleanenergyb2 cviexcelsioropportunities whitehorseliquidityempire domainexcelsior ellingtonempire "
    "avenuesustainablesolutions blackstonetacticalopportunitiesstableincomen blackstonetacticalopportunitiesn "
    "blackstonetacticalopportunities2n blackstonetacticalopportunities3n silverrockempirea silverrockempireb").split()} | {
    (2020, k): "value of another row (compare 2019 and 2021)" for k in ("nyscrfnbcoinvest", "nyscrfnb2coinvest", "searchlight2", "searchlight3")} | {
    (2022, k): "contributions printed in the row of the sister fund" for k in ("frazierlifesciencespublic", "frazierpublicoverage")}
# From these years on the name belongs to a new vehicle whose cumulative amounts start again.
START = {"palladiumequity3": dt.date(2004, 10, 1)}      # 19.7 million were paid in by March 2008; the lists from 2015 print 2008-02-15
RESTARTS = {("aconequity3", 2021): "aconequity3_5"}


def out_of_line(p: pd.DataFrame) -> dict:
    """(key, year) -> reason, for cumulative amounts that contradict the lists before and after.

    Dip: contributions or distributions fall by more than 5% (and 1 million) and the next list is back at 97% of the old
    level, or the value is below half of both neighbours. Spike: 25% above both neighbours. None: value or distributions but
    no contributions. These are slips of the printed
    lists (often the amounts of another partnership), not of the reading: the rows add up to the printed totals.
    """
    known = {(k, yr) for yr, k in MISPRINTED}
    out = {}

    def scan(test, word):
        skip = known | set(out)                     # a wrong row must not make its neighbours look wrong
        for k, g in p[p["year"] > 1995].sort_values("year").groupby("key"):
            g = g[[(k, yr) not in skip for yr in g["year"]]]
            y = g["year"].tolist()
            for c, label in (("paid_in", "contributions"), ("distributed", "distributions")):
                v = g[c].tolist()
                for a, b, d, yr in zip(v, v[1:], v[2:], y[1:]):
                    if test(a, b, d):
                        out.setdefault((k, yr), []).append(f"{label} {word} the lists before and after")

    scan(lambda a, b, d: a - b > 1e6 and b < 0.95 * a and (d >= 0.97 * a or b < 0.5 * min(a, d)), "below")
    scan(lambda a, b, d: a > 0 and b - max(a, d) > 1e6 and b > 1.25 * max(a, d), "above")
    out = {k: "; ".join(v) for k, v in out.items()}
    none = p[(p["year"] > 1995) & ~(p["paid_in"] > 0) & (p["nav"] + p["distributed"] > 1e6)]
    out |= {(k, yr): "no contributions, but a value" for k, yr in zip(none["key"], none["year"]) if (k, yr) not in out}
    return out | {(k, yr): why for (yr, k), why in MISPRINTED.items()}


def fetch() -> None:
    """The text and scanned Asset Listings from the Internet Archive; the Supplements of 1995-2002 came by records request."""
    nys_listings.fetch()


def _documents() -> tuple[list[dict], dict]:
    docs, doc_of = [], {}
    supplements = {y: f for y, (f, _, _) in LISTS.items() if y < 2003}
    for year in sorted(set(supplements) | set(nys_listings.CAPTURES)):
        file = supplements.get(year) or f"asset_listings/{nys_listings.path(year).name}"
        if not (DIR / file).exists():
            continue
        url, archive = ((FOIL, None) if year in supplements else nys_listings.address(year))
        rec = documents.record("nys_common", DIR / file, as_of=dt.date(year, 3, 31), url=url, archive_url=archive, parser="nys_crf")
        docs.append(rec)
        doc_of[file] = rec["doc_id"]
    return docs, doc_of


CLASS = {"venture": "venture capital", "buyout": "corporate finance", "special": "special situations", "international": "international",
         "real_estate": "opportunistic real estate"}
FOIL = "FOIL request 2026-1289 to the New York State Comptroller (delivery of 2026-12-23)"


def load():
    if not (DIR / LISTS[1996][0]).exists():
        return conform(pd.DataFrame(), OBSERVATIONS), documents.table([])
    p = positions()
    odd = out_of_line(p)
    # inception date: the most frequent day printed since 2005, else the month of the older lists
    day = p[p["year"] >= 2005].dropna(subset=["start"]).groupby("key")["start"].agg(lambda x: x.mode().iloc[0])
    month = p.dropna(subset=["start"]).groupby("key")["start"].last()
    start = month.to_dict() | day.to_dict() | START
    # asset class: the heading of the lists to 2004, carried to all years of the partnership; later lists print "private equity" for all
    cls = p[p["section"].isin(CLASS)].groupby("key")["section"].last().to_dict()
    docs, doc_of = _documents()
    s = [start.get(k) for k in p["key"]]
    flags = [[("value only", y == 1995), ("distributions = total value - market value", 1996 <= y <= 2000), ("printed in thousands", y == 2001),
              (f"{n} printed rows added up", n > 1), (f"corrected: {fx}", bool(fx)), (f"out of line: {odd.get((k, y))}", (k, y) in odd)]
             for k, y, n, fx in zip(p["key"], p["year"], p["parts"], p["fix"])]
    obs = pd.DataFrame({
        "obs_id": [f"nys_common:{y}:{k}" for k, y in zip(p["key"], p["year"])],
        "source_id": "nys_common", "doc_id": p["file"].map(doc_of), "page": p["page"],
        "as_of": [dt.date(y, 3, 31) for y in p["year"]], "position_key": p["key"], "name": p["name"],
        "section": p["section"].replace("all", "private_equity"), "strategy_raw": [CLASS.get(cls.get(k)) for k in p["key"]],
        "start": [d.isoformat() if d else None for d in s], "vintage": [d.year if d else None for d in s],
        **{c: p[c] for c in ["commitment", "paid_in", "distributed", "nav", "total_value"]}, "currency": "USD",
        "flags": ["; ".join(text for text, on in f if on) for f in flags],
    })
    return conform(obs, OBSERVATIONS), documents.table(docs)
