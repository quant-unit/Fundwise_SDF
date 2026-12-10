"""Column definitions of the library tables.

One observation is what one investor reports about its stake in one fund at
one date (cumulative amounts since inception, in US dollars).
"""
import pandas as pd

MONEY = ["commitment", "paid_in", "unfunded", "distributed", "nav", "total_value"]

OBSERVATIONS = {
    "obs_id": "string",         # source_id:doc stem:row number
    "source_id": "string",      # investor, see registry/sources.csv
    "doc_id": "string",         # document the row was read from, see documents table
    "page": "Int64",            # PDF page (1-based) if known
    "as_of": "datetime64[ns]",  # reporting date of the figures
    "position_key": "string",   # the investor's own stable key for this stake
    "name": "string",           # fund name as printed
    "section": "string",        # table or portfolio the row sits in (active, inactive, ...)
    "strategy_raw": "string",   # strategy label as printed, if any
    "start": "string",          # first funding or inception date as printed (ISO if parsed)
    "vintage": "Int64",         # vintage year as printed or derived from start
    **{m: "float64" for m in MONEY},
    "irr": "float64",           # percent, as printed
    "multiple": "float64",      # total value / paid-in, as printed
    "currency": "string",
    "flags": "string",          # semicolon-separated notes from the adapter
}

DOCUMENTS = {
    "doc_id": "string",
    "source_id": "string",
    "as_of": "datetime64[ns]",
    "url": "string",            # original address
    "archive_url": "string",    # Wayback or other archive copy actually fetched, if any
    "retrieved_at": "string",   # ISO date of download (file time for legacy files)
    "path": "string",           # relative to repo root
    "bytes": "Int64",
    "sha256": "string",
    "kind": "string",           # pdf, html, xlsx, csv
    "parser": "string",         # adapter that read it
}


def conform(df: pd.DataFrame, spec: dict) -> pd.DataFrame:
    """Add missing columns, order them and set types."""
    out = df.copy()
    for col, dtype in spec.items():
        if col not in out:
            out[col] = pd.NA
    out = out[list(spec)]
    for col, dtype in spec.items():
        if dtype.startswith("datetime"):
            out[col] = pd.to_datetime(out[col], errors="coerce")
        elif dtype == "float64":
            out[col] = pd.to_numeric(out[col], errors="coerce").astype("float64")
        elif dtype == "Int64":
            out[col] = pd.to_numeric(out[col], errors="coerce").round().astype("Int64")
        else:
            out[col] = out[col].astype(dtype)
    return out
