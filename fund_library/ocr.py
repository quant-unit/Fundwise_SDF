"""Text recognition for scanned report pages, with rows rebuilt on tilted scans.

Uses the Vision-based tool r_project/empirical/public/sources/ocr_pdf.swift
(macOS only). It is compiled once into data/bin/ and its cell boxes are cached
in data/ocr/, so a page is recognised only once.

band_cells() renders the page to an image, cuts it into horizontal bands and
recognises each band on its own. On pages with small print this finds far more
cells than one pass over the whole page, and passes with different cuts give
independent readings to compare (adapters/wsib_early.py).

rows() straightens the page before it groups cells into rows: it tries small
slopes and keeps the one that makes the cells' vertical positions bunch most
tightly (a projection profile), as old scans are often tilted by a degree or so.
"""
import csv
import io
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from .config import DATA, REPO

TOOL = REPO / "r_project/empirical/public/sources/ocr_pdf.swift"
BIN = DATA / "bin" / "ocr_pdf"
CACHE = DATA / "ocr"
COLS = ["page", "x0", "y0", "x1", "y1", "text"]


def binary() -> Path:
    if not BIN.exists() or BIN.stat().st_mtime < TOOL.stat().st_mtime:
        BIN.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["swiftc", "-O", str(TOOL), "-o", str(BIN)], check=True)
    return BIN


def _table(tsv: str) -> pd.DataFrame:
    rows = list(csv.reader(io.StringIO(tsv), delimiter="\t", quoting=csv.QUOTE_NONE))
    c = pd.DataFrame([r[:5] + ["\t".join(r[5:])] for r in rows if len(r) >= 6], columns=COLS)
    for k in COLS[:5]:
        c[k] = pd.to_numeric(c[k])
    return c


def cells(pdf: Path, page: int) -> pd.DataFrame:
    """Recognised text boxes of one page (fractions of the page, y from the top)."""
    pdf = Path(pdf)
    out = CACHE / f"{pdf.stem}_p{page}.tsv"
    if not out.exists() or out.stat().st_mtime < pdf.stat().st_mtime:
        r = subprocess.run([str(binary()), str(pdf), str(page), str(page), "--tsv"],
                           check=True, capture_output=True, text=True)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(r.stdout)
    return _table(out.read_text())


def band_cells(pdf: Path, page: int, scale: int = 5, bands: int = 5, overlap: float = 0.015) -> pd.DataFrame:
    """As cells(), but recognised band by band from an image rendered at 72 * scale dpi.

    Bands overlap, so a row at a cut can appear twice.
    """
    pdf = Path(pdf)
    out = CACHE / f"{pdf.stem}_p{page}_s{scale}b{bands}.tsv"
    if not out.exists() or out.stat().st_mtime < pdf.stat().st_mtime:
        import pypdfium2
        from PIL import Image, JpegImagePlugin  # noqa: F401  (needed to save PDF pages)
        Image.init()
        im = pypdfium2.PdfDocument(pdf)[page - 1].render(scale=scale).to_pil().convert("L")
        cuts = [(max(0.0, i / bands - overlap), min(1.0, (i + 1) / bands + overlap)) for i in range(bands)]
        crops = [im.crop((0, int(a * im.height), im.width, int(b * im.height))) for a, b in cuts]
        out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "bands.pdf"          # 216 dpi: the tool renders 3 pixels per point
            crops[0].save(f, save_all=True, append_images=crops[1:], resolution=216, quality=95)
            r = subprocess.run([str(binary()), str(f), "1", str(bands), "--tsv"],
                               check=True, capture_output=True, text=True)
        c = _table(r.stdout)
        a = c["page"].map(lambda n: cuts[int(n) - 1][0])
        b = c["page"].map(lambda n: cuts[int(n) - 1][1])
        c["y0"], c["y1"] = a + c.y0 * (b - a), a + c.y1 * (b - a)
        c["page"] = page
        out.write_text("".join(f"{r.page}\t{r.x0:.5f}\t{r.y0:.5f}\t{r.x1:.5f}\t{r.y1:.5f}\t{r.text}\n"
                               for r in c.itertuples()))
    return _table(out.read_text())


def slope(c: pd.DataFrame) -> float:
    """Tilt of the text lines (dy per dx) that makes rows sharpest."""
    xc, yc = (c.x0 + c.x1).values / 2, (c.y0 + c.y1).values / 2
    h = float(np.median(c.y1 - c.y0)) if len(c) else 0.01
    best, best_s = -1.0, 0.0
    for s in np.arange(-0.04, 0.04001, 0.0005):
        counts = np.bincount(np.floor((yc - s * xc) / (h / 2)).astype(int) - int(np.floor((yc - s * xc).min() / (h / 2))))
        score = float((counts.astype(float) ** 2).sum())
        if score > best + 1e-9 or (abs(score - best) <= 1e-9 and abs(s) < abs(best_s)):
            best, best_s = score, float(s)
    return best_s


def rows(pdf: Path, page: int) -> list[list[str]]:
    """Cells of one page grouped into rows (top to bottom), each row left to right."""
    c = cells(pdf, page)
    if c.empty:
        return []
    s = slope(c)
    c = c.assign(xc=(c.x0 + c.x1) / 2, yc=(c.y0 + c.y1) / 2)
    c["ys"] = c.yc - s * c.xc
    h = float(np.median(c.y1 - c.y0))
    out, cur, anchor = [], [], None
    for r in c.sort_values("ys").itertuples():
        if cur and r.ys - anchor > 0.55 * h:
            out.append(cur)
            cur = []
        if not cur:
            anchor = r.ys
        cur.append(r)
        anchor = sum(x.ys for x in cur) / len(cur)
    if cur:
        out.append(cur)
    return [[x.text for x in sorted(row, key=lambda x: x.x0)] for row in out]
