"""Document manifest and polite downloading.

Every observation points to a document; every document records where it came
from, when it was fetched and its SHA-256, so a later run can tell whether a
file changed.
"""
import datetime as dt
import hashlib
import time
from pathlib import Path

import pandas as pd
import requests

from . import config
from .schema import DOCUMENTS, conform

_last_request = 0.0


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def record(source_id: str, path: Path, as_of=None, url=None, archive_url=None,
           retrieved_at=None, parser=None) -> dict:
    """Manifest row for a file that is already on disk."""
    path = Path(path)
    if retrieved_at is None:
        retrieved_at = dt.date.fromtimestamp(path.stat().st_mtime).isoformat()
    return {
        "doc_id": f"{source_id}/{path.name}",
        "source_id": source_id,
        "as_of": as_of,
        "url": url,
        "archive_url": archive_url,
        "retrieved_at": retrieved_at,
        "path": config.rel(path),
        "bytes": path.stat().st_size,
        "sha256": sha256(path),
        "kind": path.suffix.lstrip(".").lower(),
        "parser": parser,
    }


def fetch(url: str, dest: Path, timeout: int = 90, retries: int = 3, pause: float | None = None) -> Path:
    """Download url to dest unless dest exists. One request at a time, with a pause.

    The Internet Archive refuses connections for a few minutes after many
    requests; on errors wait 1, 2, then 4 minutes before giving up. A .pdf
    destination must receive a PDF, not an HTML page served with status 200.
    """
    global _last_request
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(retries + 1):
        wait = (pause or config.PAUSE_SECONDS) - (time.time() - _last_request)
        if wait > 0:
            time.sleep(wait)
        _last_request = time.time()
        try:
            r = requests.get(url, headers={"User-Agent": config.USER_AGENT}, timeout=timeout)
            if r.status_code in (429, 502, 503, 504):
                raise requests.HTTPError(f"status {r.status_code}", response=r)
            r.raise_for_status()
            if dest.suffix.lower() == ".pdf" and not r.content.startswith(b"%PDF"):
                # some sites answer scripts with an HTML page and status 200
                raise ValueError(f"{url} did not return a PDF ({r.headers.get('content-type')})")
            break
        except (requests.ConnectionError, requests.Timeout, requests.HTTPError) as e:
            status = getattr(getattr(e, "response", None), "status_code", None)
            if attempt == retries or status in (403, 404):
                raise
            time.sleep(60 * 2 ** attempt)
    tmp = dest.with_suffix(dest.suffix + ".part")
    tmp.write_bytes(r.content)
    tmp.rename(dest)
    return dest


def table(rows: list[dict]) -> pd.DataFrame:
    return conform(pd.DataFrame(rows), DOCUMENTS)
