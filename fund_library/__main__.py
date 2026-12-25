"""Command line: python3 -m fund_library <step> (run from the repo root).

  ingest   run all adapters -> observations, documents
  check    accounting checks -> checks
  link     positions, funds, link_candidates
  build    per-dollar panel, agreement between investors, combined fund panel
  all      the four steps above
  status   counts per source and per table
  fetch    download new documents for one source (calpers, pa_sers, pa_psers, nys_common);
           wsib_early unpacks the zip files in data/requests/wsib/
  targets  check registry/targets.csv and list open priority-A targets
"""
import argparse
import sys

import pandas as pd

from . import build, checks, store
from . import link as linking
from .adapters import legacy


# Adapters with their own documents: name -> module (each has load() and fetch())
FETCHABLE = {"calpers": "calpers", "pa_sers": "pa_sers_early", "pa_psers": "pa_psers",
             "wsib_early": "wsib_early", "nys_common": "nys_crf"}


def _module(name):
    import importlib
    return importlib.import_module(f".adapters.{name}", __package__)


def adapters():
    out = dict(legacy.LOADERS)
    for name, mod in FETCHABLE.items():
        try:
            out[name] = _module(mod).load
        except ImportError:
            pass
    return out


def ingest():
    obs, docs = [], []
    for name, load in adapters().items():
        o, d = load()
        print(f"  {name:13s} {len(o):6d} observations from {len(d):3d} documents")
        obs.append(o)
        docs.append(d)
    obs = pd.concat([o for o in obs if len(o)], ignore_index=True)
    docs = pd.concat([d for d in docs if len(d)], ignore_index=True)
    dup = obs["obs_id"].duplicated().sum()
    if dup:
        raise SystemExit(f"{dup} duplicate obs_id values")
    missing = (~obs["doc_id"].isin(docs["doc_id"])).sum()
    if missing:
        raise SystemExit(f"{missing} observations point to unknown documents")
    store.write(obs, "observations")
    store.write(docs, "documents")


def check():
    c = checks.run(store.read("observations"))
    store.write(c, "checks")
    print(c.groupby(["source_id", "check", "severity"]).size().to_string())


def link():
    pos = linking.positions(store.read("observations"))
    pos, cand = linking.link(pos)
    store.write(pos, "positions")
    store.write(linking.funds(pos), "funds")
    store.write(cand, "link_candidates")
    f = store.read("funds")
    print(f"  {len(pos)} positions -> {len(f)} funds; {int((f.n_sources > 1).sum())} funds held by 2+ investors;"
          f" {len(cand)} candidate links to review")


def build_step():
    obs, pos = store.read("observations"), store.read("positions")
    drop = checks.unusable(store.read("checks"), obs)
    p = build.per_dollar(obs, pos, drop)
    print(f"  {len(drop)} observations left out of the panels (errors, reports after a stake sale)")
    store.write(p, "per_dollar", csv=False)
    a = build.agreement(p)
    store.write(a, "agreement")
    store.write(build.combined(p, pos), "fund_panel")
    print(build.summary(a).round(3).to_string(index=False))


def status():
    obs = store.read("observations")
    print(obs.groupby("source_id").agg(rows=("obs_id", "size"), positions=("position_key", "nunique"),
                                       dates=("as_of", "nunique"), first=("as_of", "min"),
                                       last=("as_of", "max")).to_string())
    if store.exists("funds"):
        f = store.read("funds")
        print(f"\nfunds: {len(f)}, held by 2+ investors: {int((f.n_sources > 1).sum())}")
        print(f.groupby("strategy", dropna=False).size().to_string())


def main(argv=None):
    ap = argparse.ArgumentParser(prog="fund_library", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["ingest", "check", "link", "build", "all", "status", "fetch", "targets"])
    ap.add_argument("source", nargs="?", help="source_id for fetch")
    a = ap.parse_args(argv)
    if a.step == "targets":
        from . import targets
        targets.report()
        return
    if a.step == "fetch":
        if a.source not in FETCHABLE:
            raise SystemExit("fetch is implemented for: " + ", ".join(FETCHABLE))
        _module(FETCHABLE[a.source]).fetch()
        return
    steps = {"ingest": [ingest], "check": [check], "link": [link], "build": [build_step],
             "all": [ingest, check, link, build_step], "status": [status]}[a.step]
    for s in steps:
        print(f"[{s.__name__}]")
        s()


if __name__ == "__main__":
    sys.exit(main())
