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
        rec = documents.record(sid, path, url=row.url, parser="legacy.mn_sers")
        docs.append(rec)
        doc_of[row.file] = rec["doc_id"]

    d = pd.read_csv(VC / "linked_snapshots.csv", dtype=str, keep_default_na=False, na_values=[""])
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
