"""Link the same fund across investors.

A position is one investor's stake in one fund (source_id + position_key).
Positions are linked when their most common printed names give the same match key
and their start years differ by at most MAX_YEAR_GAP (when both are known).
curation/links.csv overrides the automatic result for any position.
"""
import difflib
from collections import Counter, defaultdict

import pandas as pd

from .config import CURATION
from .names import match_key
from .strategy import from_flags, harmonize

MAX_YEAR_GAP = 2
SOURCE_RANK = {"wsib": 0, "calpers": 1, "pa_psers": 2, "nys_common": 3, "uc_regents": 4, "pa_sers": 5, "mn_sbi": 6}  # name quality (OCR last)


def positions(obs: pd.DataFrame) -> pd.DataFrame:
    o = obs.copy()
    o["key"] = o["name"].map(match_key)
    o["cls"] = o["flags"].map(from_flags).fillna(o["strategy_raw"].map(harmonize))
    rows = []
    for (sid, pk), g in o.sort_values("as_of").groupby(["source_id", "position_key"], sort=False):
        keys = [k for k in g["key"] if k]
        cls = Counter(c for c in g["cls"] if isinstance(c, str))
        years = g["vintage"].dropna()
        rows.append({
            "source_id": sid, "position_key": pk,
            "name": g["name"].iloc[-1],
            "names": " | ".join(dict.fromkeys(g["name"].dropna())),
            "keys": " ".join(dict.fromkeys(keys)),
            "key": Counter(keys).most_common(1)[0][0] if keys else "",
            # most common year: scanned reports misread single years (1952 for 2000)
            "start_year": int(years.astype(int).mode().min()) if len(years) else pd.NA,
            "commitment": g["commitment"].max(),
            "strategy": cls.most_common(1)[0][0] if cls else pd.NA,
            "first_as_of": g["as_of"].min(), "last_as_of": g["as_of"].max(),
            "n_obs": len(g),
        })
    return pd.DataFrame(rows)


class _UF:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, i):
        while self.p[i] != i:
            self.p[i] = self.p[self.p[i]]
            i = self.p[i]
        return i

    def union(self, a, b):
        self.p[self.find(a)] = self.find(b)


def _usable(key: str) -> bool:
    return len(key) >= 4 and not key.replace("_", "").isdigit()


def link(pos: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    pos = pos.reset_index(drop=True).copy()
    uf = _UF(len(pos))
    by_key = defaultdict(list)
    for i, k in enumerate(pos["key"]):           # most common key only: alternate
        if _usable(k):                             # spellings over-link (Silver Lake I/II)
            by_key[k].append(i)
    blocked = []
    for k, idx in by_key.items():
        for a in idx:
            for b in idx:
                if a >= b:
                    continue
                ya, yb = pos.at[a, "start_year"], pos.at[b, "start_year"]
                if pd.notna(ya) and pd.notna(yb) and abs(int(ya) - int(yb)) > MAX_YEAR_GAP:
                    blocked.append((a, b, k, f"start years {ya} and {yb}"))
                    continue
                uf.union(a, b)

    # Same investor, consecutive date ranges, same start year and commitment and
    # nearly the same name: one stake whose printed name changed (truncation,
    # abbreviation, scan errors).
    for idx in _blocks(pos).values():
        for x, a in enumerate(idx):
            for b in idx[x + 1:]:
                if _continuation(pos, a, b):
                    uf.union(a, b)

    groups = defaultdict(list)
    for i in range(len(pos)):
        groups[uf.find(i)].append(i)
    fund_id = [""] * len(pos)
    used = Counter()
    for members in groups.values():
        keys = Counter(pos.at[i, "key"] for i in members if pos.at[i, "key"])
        base = keys.most_common(1)[0][0] if keys else f"{pos.at[members[0], 'source_id']}_{pos.at[members[0], 'position_key']}"
        years = [pos.at[i, "start_year"] for i in members if pd.notna(pos.at[i, "start_year"])]
        used[base] += 1
        fid = base if used[base] == 1 else f"{base}_{min(years) if years else used[base]}"
        for i in members:
            fund_id[i] = fid
    pos["fund_id"] = fund_id
    n_sources = pos.groupby("fund_id")["source_id"].transform("nunique")
    pos["link_method"] = n_sources.map(lambda n: "match key" if n > 1 else "single source")

    curated = CURATION / "links.csv"
    if curated.exists():
        cur = pd.read_csv(curated, dtype=str, comment="#")
        auto_ids = set(pos["fund_id"])
        unknown = sorted(set(cur["fund_id"]) - auto_ids)
        if unknown:
            print(f"  note: curated fund ids not produced automatically: {unknown}")
        cur = cur.set_index(["source_id", "position_key"])["fund_id"]
        for i, (sid, pk) in enumerate(zip(pos["source_id"], pos["position_key"])):
            if (sid, pk) in cur.index:
                pos.at[i, "fund_id"] = cur.loc[(sid, pk)]
                pos.at[i, "link_method"] = "curated"

    cand = [{"source_a": pos.at[a, "source_id"], "key_a": pos.at[a, "position_key"], "name_a": pos.at[a, "name"],
             "source_b": pos.at[b, "source_id"], "key_b": pos.at[b, "position_key"], "name_b": pos.at[b, "name"],
             "reason": f"same match key '{k}' but {why}", "linked": False} for a, b, k, why in blocked
            if pos.at[a, "fund_id"] != pos.at[b, "fund_id"]]
    cand += _near_misses(pos)
    cand = pd.DataFrame(cand)
    reviewed = CURATION / "not_linked.csv"
    if len(cand) and reviewed.exists():
        r = pd.read_csv(reviewed, dtype=str)
        pairs = set(zip(r.source_a, r.key_a, r.source_b, r.key_b)) | set(zip(r.source_b, r.key_b, r.source_a, r.key_a))
        keep = [(a, ka, b, kb) not in pairs for a, ka, b, kb in zip(cand.source_a, cand.key_a, cand.source_b, cand.key_b)]
        cand = cand[keep]
    if len(cand):
        same = pos.set_index(["source_id", "position_key"])["fund_id"]
        cand = cand[[same[(a, ka)] != same[(b, kb)] for a, ka, b, kb in
                     zip(cand.source_a, cand.key_a, cand.source_b, cand.key_b)]]
    return pos, cand.reset_index(drop=True)


def _blocks(pos: pd.DataFrame) -> dict:
    blocks = defaultdict(list)
    for i, k in enumerate(pos["key"]):
        if _usable(k):
            digits = "".join(ch for ch in k if ch.isdigit())
            blocks[(k[:3], digits)].append(i)
    return blocks


def _continuation(pos: pd.DataFrame, a: int, b: int) -> bool:
    if pos.at[a, "source_id"] != pos.at[b, "source_id"]:
        return False
    if not (pos.at[a, "last_as_of"] < pos.at[b, "first_as_of"] or pos.at[b, "last_as_of"] < pos.at[a, "first_as_of"]):
        return False
    ya, yb = pos.at[a, "start_year"], pos.at[b, "start_year"]
    if pd.isna(ya) or pd.isna(yb) or abs(int(ya) - int(yb)) > 1:
        return False
    ca, cb = pos.at[a, "commitment"], pos.at[b, "commitment"]
    if not (ca > 0 and cb > 0) or abs(ca - cb) > 0.02 * max(ca, cb):
        return False
    ka, kb = pos.at[a, "key"], pos.at[b, "key"]
    return ka.startswith(kb) or kb.startswith(ka) or difflib.SequenceMatcher(None, ka, kb).ratio() >= 0.85


def _near_misses(pos: pd.DataFrame) -> list[dict]:
    """Different fund ids whose keys are nearly equal, same fund number, close start years."""
    out = []
    for idx in _blocks(pos).values():
        for x, a in enumerate(idx):
            for b in idx[x + 1:]:
                if pos.at[a, "fund_id"] == pos.at[b, "fund_id"]:
                    continue
                if pos.at[a, "source_id"] == pos.at[b, "source_id"] and not (
                        pos.at[a, "last_as_of"] < pos.at[b, "first_as_of"] or pos.at[b, "last_as_of"] < pos.at[a, "first_as_of"]):
                    continue                       # same investor, same dates: two real stakes
                ya, yb = pos.at[a, "start_year"], pos.at[b, "start_year"]
                if pd.notna(ya) and pd.notna(yb) and abs(int(ya) - int(yb)) > 1:
                    continue
                r = difflib.SequenceMatcher(None, pos.at[a, "key"], pos.at[b, "key"]).ratio()
                if r >= 0.85:
                    out.append({"source_a": pos.at[a, "source_id"], "key_a": pos.at[a, "position_key"], "name_a": pos.at[a, "name"],
                                "source_b": pos.at[b, "source_id"], "key_b": pos.at[b, "position_key"], "name_b": pos.at[b, "name"],
                                "reason": f"similar keys ({r:.2f}): {pos.at[a, 'key']} / {pos.at[b, 'key']}", "linked": False})
    return out


def funds(pos: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for fid, g in pos.groupby("fund_id"):
        g = g.assign(rank=g["source_id"].map(SOURCE_RANK).fillna(9)).sort_values(["rank", "first_as_of"])
        years = g["start_year"].dropna().astype(int)
        cls = Counter(c for c in g["strategy"] if isinstance(c, str))
        rows.append({
            "fund_id": fid,
            "name": g["name"].iloc[0],
            "vintage": int(years.min()) if len(years) else pd.NA,
            "vintage_spread": int(years.max() - years.min()) if len(years) else pd.NA,
            "strategy": cls.most_common(1)[0][0] if cls else pd.NA,
            "strategy_conflict": len(cls) > 1,
            "n_sources": g["source_id"].nunique(),
            "sources": " ".join(sorted(g["source_id"].unique())),
            "n_positions": len(g),
            "first_as_of": g["first_as_of"].min(),
            "last_as_of": g["last_as_of"].max(),
            "n_obs": int(g["n_obs"].sum()),
        })
    return pd.DataFrame(rows).sort_values(["vintage", "fund_id"], na_position="last")
