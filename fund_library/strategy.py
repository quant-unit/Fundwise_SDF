"""Map printed strategy labels to a short list of classes."""
import re

CLASSES = ["venture", "growth", "buyout", "mezzanine", "distressed", "special situations",
           "secondaries", "fund of funds", "co-investment", "real estate debt", "other"]

_RULES = [  # first match wins; patterns run on the lower-cased label
    (r"fund.?of.?fund|^fund-of-?$|^funds$", "fund of funds"),
    (r"secondar", "secondaries"),
    (r"co-?invest", "co-investment"),
    (r"growth", "growth"),
    (r"venture|^vc$|seed|early|late|balanced|diversifi|multi-stage|middle/later", "venture"),
    (r"buyout|corporate ?finance|^lcf$|^smcf$|small/medium", "buyout"),
    (r"mezz|^mz$", "mezzanine"),
    (r"distress|^dst?$", "distressed"),
    (r"special sit", "special situations"),
    (r"real estate", "real estate debt"),
    (r"^int'?l$|international", "other"),   # WSIB 'International': mixed mandates
    (r"^other$|^ot$|minority|stock|hhie", "other"),
]

# Classes written by prep_vc_public.R for Minnesota and SERS funds
_R_CLASSES = {"venture": "venture", "growth/later": "growth", "buyout": "buyout", "debt": "mezzanine",
              "fund of funds": "fund of funds", "secondaries": "secondaries", "account": "other"}


def harmonize(label) -> str | None:
    if label is None or (isinstance(label, float) and label != label):
        return None
    s = str(label).strip().lower()
    for pattern, cls in _RULES:
        if re.search(pattern, s):
            return cls
    return None


def from_flags(flags) -> str | None:
    """Class assigned by prep_vc_public.R, carried in the adapter flags."""
    if not isinstance(flags, str):
        return None
    m = re.search(r"fund class from prep_vc_public\.R: ([^;]+)", flags)
    return _R_CLASSES.get(m.group(1).strip()) if m else None
