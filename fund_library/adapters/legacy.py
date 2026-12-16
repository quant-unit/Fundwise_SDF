"""Adapters for sources parsed before the library existed.

They read the parser outputs in r_project/empirical/data_in/public_datasets
in place (the parsers stay where they are) and map them to the observation
schema. Amounts are converted to US dollars.
"""
import re

import pandas as pd

from .. import documents
from ..config import LEGACY
from ..names import year_of
from ..schema import OBSERVATIONS, conform

WSIB = LEGACY / "wsib_pe"
VC = LEGACY / "vc_public"
UC_RAW = LEGACY / "pe_foia_scout" / "vc"

SOURCE_OF_VC = {"mn": "mn_sbi", "sers": "pa_sers"}


def _obs_ids(df: pd.DataFrame) -> pd.Series:
    stem = df["doc_id"].str.replace(r"\.[a-z]+$", "", regex=True)
    return stem.str.replace("/", ":", regex=False) + ":" + df.groupby("doc_id").cumcount().add(1).astype(str)


def _original_url(url: str) -> str:
    m = re.match(r"https?://web\.archive\.org/web/\d+(?:[a-z_]+)?/(.*)$", url or "")
    return m.group(1) if m else url


def wsib():
    """Washington State Investment Board quarterly reports, December 2002 on."""
    src = pd.read_csv(WSIB / "sources.csv", dtype=str)
    docs, by_asof = [], {}
    for row in src.itertuples():
        path = WSIB / "raw" / f"ir_{row.asof}.pdf"
        if not path.exists():
            continue
        archived = "web.archive.org" in row.url
        rec = documents.record("wsib", path, as_of=row.asof, url=_original_url(row.url),
                               archive_url=row.url if archived else None, parser="legacy.wsib")
        docs.append(rec)
        by_asof[row.asof] = rec["doc_id"]

    d = pd.read_csv(WSIB / "wsib_snapshots.csv", dtype={"id": str, "start": str})
    obs = pd.DataFrame({
        "source_id": "wsib",
        "doc_id": d["asof"].map(by_asof),
        "as_of": d["asof"],
        "position_key": d["id"],
        "name": d["name"],
        "section": pd.NA,
        "strategy_raw": d["strategy"],
        "start": d["start"],
        "vintage": d["start"].map(year_of),
        "commitment": d["commitment"],
        "paid_in": d["paid_in"],
        "unfunded": d["unfunded"],
        "distributed": d["distributed"],
        "nav": d["nav"],
        "total_value": d["total_value"],
        "irr": d["irr"],
        "currency": "USD",
        "flags": "position key = WSIB id from parse_wsib.py (renames linked there)",
    })
    obs["obs_id"] = _obs_ids(obs)
    return conform(obs, OBSERVATIONS), documents.table(docs)


# Minnesota's venture table of September 1991 (mn_1991.pdf p. 224) and 1992 (mn_1992.pdf p. 247), read from the page
# images; all columns add up to the printed totals within $2. The text recognition had read "$" as "5" (First Century paid in
# 59.0m instead of 9.0m) and lost decimal points in the IRRs. The fund printed as "Matrix" is Matrix Partners II and
# the one printed as "Matrix II" is Matrix Partners III, as the start dates and later reports show.
# position key, name, start, commitment, paid in, value, distributed, IRR | paid in, value, distributed, IRR (1992)
MN_1991_1992 = """
allied,Allied,1985-09-01,5000000,5000000,4435670,1769643,5.9|5000000,3941532,2263456,5.0
dsviv,DSV Partners IV,1985-04-01,10000000,10000000,11486160,0,2.5|10000000,11688623,0,2.3
firstcenturyiii,First Century Partners III,1984-12-01,10000000,8500000,7505266,3298209,8.3|9000000,7603031,3757398,7.0
brinson,Brinson Partners,1988-05-01,5000000,4797481,4121700,1154101,5.4|4988566,4123006,1903532,8.0
brinsonii,Brinson Partners II,1990-07-01,20000000,6000000,6155182,1464818,45.6|10000000,9260805,3713296,27.1
golderthoma,Golder Thoma,1987-10-01,14000000,8400000,10338796,0,10.4|8405000,12402462,1160678,16.6
iaii,IAI Ventures I,1991-03-01,500000,450000,438359,0,-4.4|500038,447652,124474,10.1
coralii,Coral Partners II (then IAI Ventures II),1990-07-01,10000000,2517637,2726931,304,11.0|5624928,5702372,304,1.3
inmanbowman,Inman/Bowman,1985-06-01,7500000,6750000,4926967,0,-8.5|7500000,5719169,0,-6.4
imrijacobs,IMR/Jacobs,1992-07-01,30000000,|450000,450000,0,
kkri,KKR I,1984-03-01,25000000,25000000,31539159,53390459,29.7|25000000,41500000,58318345,30.6
kkrii,KKR II,1985-12-01,18365339,18365339,40811063,14773992,27.0|18365339,20530000,23314630,18.8
kkriii,KKR III,1987-10-01,146634660,131656560,212605710,19014147,24.4|140217377,184260000,20521756,11.7
kkriv,KKR IV,1991-05-01,150000000,0,0,0,|0,0,0,
matrixii,Matrix Partners II,1985-08-01,10000000,10000000,9032992,7236061,12.1|10000000,5849359,10363240,10.9
matrixiii,Matrix Partners III,1990-05-01,10000000,2125000,2050950,1052,-3.7|4250000,4159237,1052,-1.9
norwest,Norwest Venture Capital,1984-01-01,10000000,10000000,6429113,3808066,0.5|10000000,6185897,4646430,1.3
summiti,Summit Ventures I,1984-12-01,10000000,10000000,6356645,9602641,11.2|10000000,5321625,11206083,11.0
summitii,Summit Ventures II,1988-05-01,30000000,19500000,17518186,3987941,6.0|25500000,27941044,8956531,20.5
superior,Superior,1986-06-01,6645000,5149875,6068721,0,5.2|5648250,6536678,0,3.8
troweprice,T. Rowe Price,1987-11-01,,8441360,4740581,5395001,58.3|11451187,4745332,8778888,36.0
zellichilmark,Zell/Chilmark Fund,1990-07-01,30000000,821145,821145,0,|11538168,9278123,1187438,-11.3
"""
MN_TOTALS = {"1991": [293474397, 390109296, 124896434], "1992": [333438854, 377645947, 160217529]}   # paid in, value, distributed
# Single cells of later reports, read from the page images: key, date, column, value, file and page
MN_CELLS = [
    ("coralii", "1998-09-30", "paid_in", 8069315, "mn_1998.pdf p. 161"),
    ("coraliv", "1998-09-30", "paid_in", 10500000, "mn_1998.pdf p. 161"),
    ("inmanbowman", "1998-09-30", "nav", 0, "mn_1998.pdf p. 161"),
    ("coralii", "1999-09-30", "paid_in", 8069315, "mn_1999.pdf p. 267"),
    ("coraliv", "1999-09-30", "distributed", 3119933, "mn_1999.pdf p. 267"),
]


def _minnesota_from_images(d: pd.DataFrame) -> pd.DataFrame:
    """Replace the recognized rows of September 1991 and 1992 and the single cells above."""
    number = lambda x: float(x) if x else None
    rows = []
    for line in MN_1991_1992.strip().splitlines():
        left, right = line.split("|")
        key, name, start, commitment, *first = left.split(",")
        for year, page, cells in (("1991", "224", first), ("1992", "247", right.split(","))):
            paid, nav, dist, irr = (cells + [""] * 4)[:4]
            if paid:
                rows.append({"source": "mn", "key": key, "name": name, "asof": f"{year}-09-30", "start": start,
                             "commitment": commitment or paid, "paid_in": paid, "nav": nav, "distributed": dist, "irr": irr or None,
                             "portfolio": "basic", "report": f"mn_{year}.pdf", "page": page, "complete": "TRUE"})
    new = pd.DataFrame(rows)
    for year, total in MN_TOTALS.items():
        x = new[new["asof"].str.startswith(year)]
        assert all(abs(x[c].map(number).sum() - t) <= 2 for c, t in zip(("paid_in", "nav", "distributed"), total)), year   # rounding
    old = (d["source"] == "mn") & d["asof"].isin(["1991-09-30", "1992-09-30"])
    d = pd.concat([d[~old], new], ignore_index=True)
    for key, date, column, value, _ in MN_CELLS:
        hit = (d["source"] == "mn") & (d["key"] == key) & (d["asof"] == date)
        assert hit.sum() == 1, (key, date)
        d.loc[hit, column] = str(value)
    return d


def mn_sers():
    """Minnesota SBI board books (1986 on) and Pennsylvania SERS annual reports (1999 on).

    Reads linked_snapshots.csv, which prep_vc_public.R writes after its misprint
    fixes; its key column (R fund_key with aliases) is the position key.
    """
    src = pd.read_csv(VC / "sources.csv", dtype=str)
    docs, doc_of = [], {}
    for row in src.itertuples():
        path = VC / "raw" / row.file
        if not path.exists():
            continue
        sid = SOURCE_OF_VC[row.source]
        archived = "web.archive.org" in row.url
        rec = documents.record(sid, path, url=_original_url(row.url),
                               archive_url=row.url if archived else None, parser="legacy.mn_sers")
        docs.append(rec)
        doc_of[row.file] = rec["doc_id"]

    d = pd.read_csv(VC / "linked_snapshots.csv", dtype=str, keep_default_na=False, na_values=[""])
    d = _minnesota_from_images(d)
    classes = pd.read_csv(VC / "funds.csv", dtype=str, keep_default_na=False, na_values=[""])
    classes = classes.drop_duplicates(["source", "key"]).set_index(["source", "key"])["cls"]
    cls = [classes.get((s, k)) for s, k in zip(d["source"], d["key"])]
    flags = ["fund class from prep_vc_public.R: " + c if isinstance(c, str) else "" for c in cls]
    flags = [f + ("; " if f else "") + "complete row" if c == "TRUE" else f for f, c in zip(flags, d["complete"])]
    obs = pd.DataFrame({
        "source_id": d["source"].map(SOURCE_OF_VC),
        "doc_id": d["report"].map(doc_of),
        "page": d["page"],
        "as_of": d["asof"],
        "position_key": d["key"],
        "name": d["name"],
        "section": d["portfolio"],
        "strategy_raw": d["stage"],
        "start": d["start"],
        "vintage": d["start"].map(year_of),
        "commitment": d["commitment"],
        "paid_in": d["paid_in"],
        "unfunded": d["unfunded"],
        "distributed": d["distributed"],
        "nav": d["nav"],
        "irr": d["irr"],
        "multiple": d["multiple"],
        "currency": "USD",
        "flags": flags,
    })
    obs["obs_id"] = _obs_ids(obs)
    return conform(obs, OBSERVATIONS), documents.table(docs)


UC_URLS = {
    "uc_2003-11.pdf": "https://regents.universityofcalifornia.edu/regmeet/nov03/603spreadsheetnov.pdf",
    "uc_2010-12.pdf": "https://www.ucop.edu/investment-office/_files/invinfo/ICC_12-31-10%20Master%20by%20Type.pdf",
    "uc_2015-06.pdf": "https://www.ucop.edu/investment-office/_files/updates/pe_irr_06_30_15.pdf",
}


def uc():
    """University of California venture lists (paid-in and NAV only, in thousands)."""
    d = pd.read_csv(VC / "uc_nav.csv", dtype={"name": str})
    docs, doc_of = [], {}
    for file in sorted(d["report"].unique()):
        path = UC_RAW / file
        if path.exists():
            rec = documents.record("uc_regents", path, as_of=d.loc[d.report == file, "asof"].iloc[0],
                                   url=UC_URLS.get(file), parser="legacy.uc")
            docs.append(rec)
            doc_of[file] = rec["doc_id"]
    obs = pd.DataFrame({
        "source_id": "uc_regents",
        "doc_id": d["report"].map(doc_of),
        "page": d["page"],
        "as_of": d["asof"],
        "position_key": d["name"],
        "name": d["name"],
        "section": "venture",
        "strategy_raw": "venture (list is venture only)",
        "paid_in": d["paid_in"] * 1000.0,
        "nav": d["nav"] * 1000.0,
        "currency": "USD",
        "flags": "printed in thousands; position key = printed name",
    })
    obs["obs_id"] = _obs_ids(obs)
    return conform(obs, OBSERVATIONS), documents.table(docs)


LOADERS = {"wsib": wsib, "mn_sers": mn_sers, "uc": uc}
