"""Fund names to match keys.

The key drops legal forms and generic words and writes fund numbers as
Arabic numerals, so "Austin Ventures IV, L.P." and "Austin Ventures 4" both
become "austin4". Equal keys are only candidates: linking also checks the
start year, and curation/links.csv overrides everything.
"""
import re
import unicodedata

_ROMAN = re.compile(r"^(x{0,3})(ix|iv|v?i{0,3})$")
_VALUES = {"i": 1, "v": 5, "x": 10}
_LEGAL = re.compile(r"\b(l\s*\.?\s*p\s*\.?|limited partnership|l\s*\.?\s*l\s*\.?\s*c\s*\.?|ltd|inc|plc|s\.?c\.?a\.?)(?=\W|$)\.?")
_GENERIC = {
    "fund", "funds", "partnership", "partners", "venture", "ventures", "capital",
    "investment", "investments", "the", "and", "co", "company", "of",
}
_ABBREV = {  # abbreviations in truncated table cells (CalPERS: "Ptrs Fd", "Glob Engy")
    "ptrs": "partners", "ptnrs": "partners", "prtnrs": "partners", "pts": "partners", "fd": "fund",
    "glob": "global", "engy": "energy", "intl": "international", "fincl": "financial",
    "mgmt": "management", "invts": "investments", "invt": "investment", "opps": "opportunities",
    "opp": "opportunities", "assoc": "associates", "eur": "europe", "european": "europe",
}
_ORDINALS = {"first": "1", "second": "2", "third": "3", "fourth": "4", "fifth": "5",
             "sixth": "6", "seventh": "7", "eighth": "8", "ninth": "9", "tenth": "10"}


def _roman(token: str) -> int:
    total = 0
    for i, ch in enumerate(token):
        v = _VALUES[ch]
        if i + 1 < len(token) and _VALUES[token[i + 1]] > v:
            total -= v
        else:
            total += v
    return total


def ascii_lower(name: str) -> str:
    s = unicodedata.normalize("NFKD", str(name)).encode("ascii", "ignore").decode()
    return s.lower()


def match_key(name) -> str:
    if name is None or (isinstance(name, float) and name != name):
        return ""
    s = ascii_lower(name).replace("&", " and ")
    s = re.sub(r"\([^)]*\)", " ", s)          # parenthetical remarks
    s = _LEGAL.sub(" ", s)
    s = re.sub(r"[^a-z0-9]+", " ", s)
    out = []
    for tok in s.split():
        tok = _ABBREV.get(tok, tok)
        if tok in _GENERIC:
            continue
        if tok in _ORDINALS:
            tok = _ORDINALS[tok]
        elif _ROMAN.match(tok):
            tok = str(_roman(tok))
        if out and tok.isdigit() and out[-1][-1].isdigit():
            tok = "_" + tok                     # keep "1818 Fund II" apart from "18182"
        out.append(tok)
    return "".join(out)


def year_of(value) -> int | None:
    """Year from a printed start date such as '1994-11-01', 'Nov-94' or '1994'."""
    if value is None or (isinstance(value, float) and value != value):
        return None
    s = str(value).strip()
    m = re.search(r"(19[5-9]\d|20[0-4]\d)", s)
    if m:
        return int(m.group(1))
    m = re.search(r"[A-Za-z]{3}[- ]?(\d{2})$", s)       # Nov-94
    if m:
        yy = int(m.group(1))
        return 1900 + yy if yy >= 50 else 2000 + yy
    return None
