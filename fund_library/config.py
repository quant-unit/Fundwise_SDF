"""Paths used by the library. Everything under data/ is git-ignored."""
from pathlib import Path

PKG = Path(__file__).resolve().parent
REPO = PKG.parent
DATA = PKG / "data"                # git-ignored: raw files and all built tables
RAW = DATA / "raw"                 # new downloads, one folder per source_id
TABLES = DATA / "tables"           # built tables (Parquet + CSV copy)
EXPORT = DATA / "export"           # files for the R estimation code
REGISTRY = PKG / "registry"        # tracked: one row per source
CURATION = PKG / "curation"        # tracked: hand-checked links and corrections

# Raw files and parser outputs made before the library existed. The library
# reads them in place and does not copy them.
LEGACY = REPO / "r_project" / "empirical" / "data_in" / "public_datasets"

# Polite downloading: one request at a time, a pause between requests and a
# generic client name (no personal contact details).
USER_AGENT = "fund-library/0.1 (academic research on public pension records)"
PAUSE_SECONDS = 1.5


def rel(path: Path) -> str:
    """Path relative to the repo root, for the document manifest."""
    return str(Path(path).resolve().relative_to(REPO))
