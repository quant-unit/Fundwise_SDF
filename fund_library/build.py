"""Per-dollar panels, agreement between investors, and the combined fund panel.

Every investor in a fund should report nearly the same amounts per dollar
committed. The agreement table measures how near, using dates where two
investors report on the same fund. The combined panel takes one primary
position per fund (earliest first report, then most reports) and adds other
investors' reports only before its first or after its last report.
"""
import numpy as np
import pandas as pd


def per_dollar(obs: pd.DataFrame, pos: pd.DataFrame, drop: set = frozenset()) -> pd.DataFrame:
    obs = obs[~obs["obs_id"].isin(drop)]
    p = obs.merge(pos[["source_id", "position_key", "fund_id"]], on=["source_id", "position_key"], how="left")
    commit = p.groupby(["source_id", "position_key"])["commitment"].transform("max")
    p["size"] = commit
    p["pic"] = p["paid_in"] / commit
    p["dic"] = p["distributed"] / commit
    p["nic"] = p["nav"] / commit
    p["dpi"] = p["distributed"] / p["paid_in"].where(p["paid_in"] > 0)   # free of commitment errors
    p["rvpi"] = p["nav"] / p["paid_in"].where(p["paid_in"] > 0)
    return p


def agreement(p: pd.DataFrame) -> pd.DataFrame:
    """Pairs of investors reporting the same fund at the same date."""
    cols = ["fund_id", "as_of", "source_id", "position_key", "pic", "dic", "nic", "dpi", "rvpi", "irr", "size"]
    q = p.loc[p["size"] > 0, cols]
    m = q.merge(q, on=["fund_id", "as_of"], suffixes=("_a", "_b"))
    m = m[m["source_id_a"] < m["source_id_b"]]
    for v in ["pic", "dic", "nic", "dpi", "rvpi", "irr"]:
        m[f"d_{v}"] = m[f"{v}_b"] - m[f"{v}_a"]
    return m.reset_index(drop=True)


def combined(p: pd.DataFrame, pos: pd.DataFrame) -> pd.DataFrame:
    usable = pos[pos["commitment"] > 0].copy()
    usable = usable.sort_values(["fund_id", "first_as_of", "n_obs"], ascending=[True, True, False])
    primary = usable.drop_duplicates("fund_id")[["fund_id", "source_id", "position_key", "first_as_of", "last_as_of"]]
    out = []
    for r in primary.itertuples():
        f = p[(p.fund_id == r.fund_id) & (p["size"] > 0)]
        main = f[(f.source_id == r.source_id) & (f.position_key == r.position_key)]
        extra = f[((f.source_id != r.source_id) | (f.position_key != r.position_key))
                  & ((f.as_of < r.first_as_of) | (f.as_of > r.last_as_of))]
        extra = extra.sort_values(["as_of", "source_id"]).drop_duplicates("as_of")
        g = pd.concat([main.assign(role="primary"), extra.assign(role="added")]).sort_values("as_of")
        out.append(g)
    c = pd.concat(out, ignore_index=True)
    keep = ["fund_id", "as_of", "role", "source_id", "position_key", "doc_id", "page", "name",
            "pic", "dic", "nic", "dpi", "rvpi", "irr", "size"]
    c = c[keep]
    g = c.groupby("fund_id")
    c["pic_drop"] = (c["pic"] < g["pic"].shift() - 0.01)
    c["dic_drop"] = (c["dic"] < g["dic"].shift() - 0.01)
    return c


def summary(agree: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for v in ["pic", "dic", "nic", "dpi", "rvpi", "irr"]:
        d = agree[f"d_{v}"].dropna()
        if len(d) == 0:
            continue
        rows.append({"measure": v, "pairs": len(d), "median_abs": d.abs().median(),
                     "p90_abs": d.abs().quantile(0.9), "share_within_0.02": (d.abs() <= 0.02).mean()
                     if v != "irr" else (d.abs() <= 1.0).mean()})
    return pd.DataFrame(rows)
