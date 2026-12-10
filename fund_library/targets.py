"""Registry of candidate investors (registry/targets.csv): who may hold
per-fund cash-flow records, what is online, and how to ask for the rest.

Aim: venture funds of vintages 1985-1996 need one per-fund report from 2000
or earlier (paid-in, distributed, ideally NAV or IRR) plus later reports; see
r_project/empirical/public/sources/README.md, section 4.

Priority
  A  held venture funds before 1997, and per-fund records from 2000 or
     earlier are online or plausibly obtainable by a request we may file;
     or final results (IRR, multiple, lifetime flows) of 1985-1996 funds
     whose early reports another investor supplies (combine by fund)
  B  per-fund records after 2000 only, or early venture with doubtful records
  C  little private equity, no per-fund flows, or we may not file requests
"""
import pandas as pd

from .config import REGISTRY

STATUS = {
    "unchecked": "not looked at yet",
    "partial": "per-fund data seen, but too late, too few fields or too few dates",
    "usable": "per-fund flows seen that meet the aim, not yet in the library",
    "in_library": "loaded into the library",
    "to_request": "checked; nothing per-fund online, but a records request we may file could give it",
    "requested": "records request sent",
    "rejected": "checked; no per-fund flows or not usable",
}
PRIORITY = {"A", "B", "C"}
FIELDS = "S start date, V vintage, C commitment, P paid-in, D distributed, N NAV, I IRR, M multiple"


def load() -> pd.DataFrame:
    return pd.read_csv(REGISTRY / "targets.csv", dtype=str, keep_default_na=False)


def validate(t: pd.DataFrame) -> list[str]:
    problems = []
    dup = t["target_id"][t["target_id"].duplicated()].tolist()
    if dup:
        problems.append(f"duplicate target_id: {dup}")
    for col, allowed in [("status", set(STATUS)), ("priority", PRIORITY)]:
        bad = t.loc[~t[col].isin(allowed), "target_id"].tolist()
        if bad:
            problems.append(f"{col} not in {sorted(allowed)}: {bad}")
    seen = t[t["status"].isin(["partial", "usable", "in_library", "requested"])]
    no_ev = seen.loc[seen["evidence"].str.strip() == "", "target_id"].tolist()
    if no_ev:
        problems.append(f"checked rows without evidence (a file actually opened): {no_ev}")
    no_date = t.loc[(t["status"] != "unchecked") & (t["checked_on"].str.strip() == ""), "target_id"].tolist()
    if no_date:
        problems.append(f"checked rows without checked_on: {no_date}")
    return problems


def report() -> None:
    t = load()
    for p in validate(t):
        print("  PROBLEM:", p)
    print(pd.crosstab(t["status"], t["priority"], margins=True).to_string())
    todo = t[(t["status"] == "unchecked") & (t["priority"] == "A")]
    if len(todo):
        print(f"\nunchecked, priority A ({len(todo)}):")
        for r in todo.itertuples():
            print(f"  {r.target_id:18s} {r.state:3s} {r.investor}")
