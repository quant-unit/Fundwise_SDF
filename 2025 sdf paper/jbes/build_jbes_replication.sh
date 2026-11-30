#!/usr/bin/env bash
# Rebuild the anonymized JBES replication archive (jbes_replication/ and jbes_replication.zip).
# Run from anywhere:  bash "2025 sdf paper/jbes/build_jbes_replication.sh"
#
# 1. Every file in jbes_replication/ that also exists under r_project/ (same relative path)
#    is refreshed from r_project/, so the archive cannot drift from the code that produced
#    the paper. Package-only files (README.md, run_synthetic_verification.R, output/) are kept;
#    archive_exhibits.pdf is copied from ../tex/ (compiled from archive_exhibits.tex).
#    To add a file to the archive, copy it into jbes_replication/ once; later builds refresh it.
# 2. The archive is scanned for identifying strings; the build stops on a hit.
# 3. jbes_replication.zip is rebuilt (no macOS metadata).
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
pkg="$here/jbes_replication"
src="$(cd "$here/../../r_project" && pwd)"

refreshed=0
while IFS= read -r -d '' f; do
  rel="${f#"$pkg"/}"
  case "$rel" in README.md|run_synthetic_verification.R|output/*|.here) continue ;; esac
  if [ -f "$src/$rel" ] && ! cmp -s "$src/$rel" "$f"; then
    cp -p "$src/$rel" "$f"; echo "refreshed: $rel"; refreshed=$((refreshed + 1))
  fi
done < <(find "$pkg" -type f ! -name '.DS_Store' -print0)
echo "files refreshed from r_project/: $refreshed"

# Auxiliary exhibits (cited in the Online Supplement as R.x): copy the compiled ../tex/archive_exhibits.pdf
# with its metadata scrubbed, and scan its text for identifying strings. Compile the manuscript first.
python3 -I - "$here/../tex/archive_exhibits.pdf" "$pkg/archive_exhibits.pdf" <<'PY'
import sys, re, PyPDF2
src, dst = sys.argv[1], sys.argv[2]
w = PyPDF2.PdfWriter(); w.append(PyPDF2.PdfReader(src))
w.add_metadata({"/Producer": "", "/Creator": "", "/Author": "", "/Title": ""})
with open(dst, "wb") as fh: w.write(fh)
pat = re.compile(r"tausch|bohnert|assetmetrix|quant-unit|hm\.edu|web\.de|gmail|/Users/|icloud|fundwise|jfec|referee|original submission|revision plan|R2-[0-9]|step 4|step 5|r_project", re.I)
hits = sorted({m.group(0) for p in PyPDF2.PdfReader(dst).pages for m in pat.finditer((p.extract_text() or "").replace("\n", " "))})
print("archive_exhibits.pdf:", len(PyPDF2.PdfReader(dst).pages), "pages; identifying hits:", hits or "none")
sys.exit(1 if hits else 0)
PY

# Identifying strings: author names, affiliations, e-mail domains, local paths, prior review,
# and pointers to the internal revision plan or review-round labels (R2-x)
pattern='tausch|bohnert|assetmetrix|quant-unit|hm\.edu|web\.de|gmail|christausch|/Users/|icloud|fundwise|jfec|jfinecon|referee|opus55|original submission|revision_plan|revision plan|R2-[0-9]|outside review'
if grep -rIniE "$pattern" "$pkg"; then
  echo "ERROR: identifying strings found in $pkg (see above)" >&2; exit 1
fi
echo "leak scan: clean"

cd "$here"
rm -f jbes_replication.zip
zip -qrX jbes_replication.zip jbes_replication -x '*.DS_Store'
unzip -l jbes_replication.zip | tail -1
