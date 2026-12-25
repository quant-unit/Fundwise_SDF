"""Accounting checks on observations. They flag; they never change data.

Fixes go to curation/corrections.csv with the page that justifies them.
"""
import numpy as np
import pandas as pd

CUT = 0.9           # commitment falling below 90% of the last report
SALE_JUMP = 0.15    # ... with cash out rising by 15% of the old commitment or more: a sale
IMPLAUSIBLE = 2e10   # no single public-pension stake is above 20 billion dollars


def unusable(checks: pd.DataFrame, obs: pd.DataFrame | None = None) -> set:
    """Observations left out of the panels (they stay in the tables): error-level
    checks, and every report from a stake sale on, because the investor's
    cumulative cash out then includes the sale price and its stake is smaller."""
    drop = set(checks.loc[checks["severity"] == "error", "obs_id"])
    if obs is not None:
        cuts = checks[checks["check"] == "stake_sale"].groupby(["source_id", "position_key"])["as_of"].min()
        if len(cuts):
            o = obs.merge(cuts.rename("cut_from").reset_index(), on=["source_id", "position_key"])
            drop |= set(o.loc[o["as_of"] >= o["cut_from"], "obs_id"])
    return drop


def _other_basis(o: pd.DataFrame) -> pd.Series:
    return o["flags"].fillna("").str.contains("Post Venture basis")


def _row_checks(o: pd.DataFrame) -> list[pd.DataFrame]:
    out = []

    def add(mask, check, severity, detail):
        hit = o.loc[mask.fillna(False)]
        if len(hit):
            out.append(pd.DataFrame({"obs_id": hit["obs_id"], "source_id": hit["source_id"],
                                     "position_key": hit["position_key"], "as_of": hit["as_of"],
                                     "check": check, "severity": severity,
                                     "detail": detail(hit) if callable(detail) else detail}))

    money = ["commitment", "paid_in", "unfunded", "distributed", "nav", "total_value"]
    add((o[["commitment", "paid_in"]] < 0).any(axis=1), "negative_amount", "error",
        "commitment or paid-in is negative")
    add(o.distributed < 0, "negative_distributed", "warn",
        "distributed below zero as printed (returned distributions or late-closing payments)")
    add((o[["nav", "total_value", "unfunded"]] < 0).any(axis=1), "negative_value", "info",
        "NAV, total value or unfunded below zero as printed (fees, recallable capital)")
    add((o[money].abs() > IMPLAUSIBLE).any(axis=1), "implausible_amount", "error",
        f"an amount above {IMPLAUSIBLE:.0e} dollars (parse error)")
    add(_other_basis(o), "other_basis", "error",
        "distributions on another basis than the investor's other reports (WSIB September 2002); left out of panels")
    add(o["flags"].fillna("").str.contains("out of line: "), "out_of_line", "error",
        lambda h: h["flags"].str.extract("out of line: (.*)", expand=False) + "; left out of panels")
    add(o.paid_in > 1.25 * o.commitment, "paid_in_above_commitment", "warn",
        lambda h: "paid-in / commitment = " + (h.paid_in / h.commitment).round(2).astype(str))
    gap = (o.commitment - o.paid_in - o.unfunded).abs()
    add(gap > 0.02 * o.commitment, "unfunded_mismatch", "info",
        lambda h: "commitment - paid-in - unfunded = " + (h.commitment - h.paid_in - h.unfunded).round(0).astype(str))
    tv_gap = (o.total_value - o.nav - o.distributed).abs()
    add(tv_gap > 0.01 * o.total_value.abs().clip(lower=1), "total_value_mismatch", "warn",
        lambda h: "total value - NAV - distributed = " + (h.total_value - h.nav - h.distributed).round(0).astype(str))
    mult = (o.distributed + o.nav) / o.paid_in
    add((o.multiple - mult).abs() > 0.05, "multiple_mismatch", "warn",
        lambda h: "printed " + h.multiple.astype(str) + " vs computed " + ((h.distributed + h.nav) / h.paid_in).round(2).astype(str))
    return out


def _series_checks(o: pd.DataFrame) -> list[pd.DataFrame]:
    out = []
    o = o.sort_values(["source_id", "position_key", "as_of"])
    g = o.groupby(["source_id", "position_key"], sort=False)
    for col, check in [("paid_in", "paid_in_decrease"), ("distributed", "distributed_decrease")]:
        prev = g[col].shift()
        mask = (o[col] < prev * 0.99) & (prev - o[col] > 1000)
        hit = o.loc[mask.fillna(False)]
        if len(hit):
            out.append(pd.DataFrame({"obs_id": hit["obs_id"], "source_id": hit["source_id"],
                                     "position_key": hit["position_key"], "as_of": hit["as_of"],
                                     "check": check, "severity": "warn",
                                     "detail": "from " + prev[hit.index].round(0).astype(str) + " to " + hit[col].round(0).astype(str)}))
    prev = g["commitment"].shift()
    cut = (o.commitment < CUT * prev).fillna(False)
    ratio = o.commitment / prev
    paid_ratio = o.paid_in / g["paid_in"].shift()
    jump = (o.distributed - g["distributed"].shift()) / prev
    # paid-in falling with the commitment: exchange rate or restatement, flows intact
    restated = paid_ratio < 1 - 0.5 * (1 - ratio)
    # sale: commitment set to zero, or cash out jumps by the sale price
    # (the jump only counts across one or two quarters: over longer gaps, as
    # CalPERS 2011-2014, ordinary distributions and euro moves look the same)
    gap_days = (o.as_of - g["as_of"].shift()).dt.days
    sale = cut & ~restated.fillna(False) & ((o.commitment == 0) | ((jump >= SALE_JUMP) & (gap_days <= 200)).fillna(False))
    for mask, check, sev, text in [
            (sale, "stake_sale", "warn", "stake sold in part or whole: cash out includes the sale price; later reports left out of panels"),
            (cut & ~sale, "commitment_reduced", "info", "commitment reduced (exchange rate, released commitment or restatement); flows kept")]:
        hit = o.loc[mask]
        if len(hit):
            out.append(pd.DataFrame({"obs_id": hit["obs_id"], "source_id": hit["source_id"],
                                     "position_key": hit["position_key"], "as_of": hit["as_of"],
                                     "check": check, "severity": sev,
                                     "detail": "commitment " + prev[hit.index].round(0).astype(str) + " -> "
                                     + hit.commitment.round(0).astype(str) + ", distributed +"
                                     + (jump[hit.index] * 100).round(0).astype(str) + "% of commitment: " + text}))
    mask = ((o.commitment - prev).abs() > np.maximum(1000, 0.001 * prev)) & ~cut
    hit = o.loc[mask.fillna(False)]
    if len(hit):
        out.append(pd.DataFrame({"obs_id": hit["obs_id"], "source_id": hit["source_id"],
                                 "position_key": hit["position_key"], "as_of": hit["as_of"],
                                 "check": "commitment_change", "severity": "info",
                                 "detail": "from " + prev[hit.index].round(0).astype(str) + " to " + hit.commitment.round(0).astype(str)}))
    return out


def run(obs: pd.DataFrame) -> pd.DataFrame:
    parts = _row_checks(obs) + _series_checks(obs[~_other_basis(obs)])
    cols = ["obs_id", "source_id", "position_key", "as_of", "check", "severity", "detail"]
    if not parts:
        return pd.DataFrame(columns=cols)
    return pd.concat(parts, ignore_index=True)[cols].sort_values(["source_id", "position_key", "as_of", "check"])
