"""Automated scan of the Online Supplement for the appendix audit (appendix_audit.md).

Prints: (1) the section inventory with line ranges and counts of formal results and exhibits,
(2) the main-text <-> supplement cross-reference map and unreferenced supplement labels,
(3) sweeps for stale terms and leftovers, (4) counts of numbers in supplement prose,
(5) main-text sentences that cite the supplement and state numbers.
Needs compiled sdf_paper.aux and sdf_paper_appendix.aux (compile both documents first); reads sdf_paper_supplementary_results.aux when present.
Usage (from anywhere):  python3 "2025 sdf paper/jbes/appendix_audit_scan.py"
"""
import collections, os, re, sys

TEX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tex")
os.chdir(TEX)


def read(p):
    # sdf_paper_appendix_sdf.tex was removed on 2026-11-30 (its derivation moved to the Supplementary Results)
    return open(p, encoding="utf-8").read() if os.path.exists(p) else ""


def supplement_lines():
    """Supplement source as (file, line, text), with sdf_paper_appendix_sdf.tex inlined where it is input."""
    out = []
    sdf = read("sdf_paper_appendix_sdf.tex").split("\n")
    for i, l in enumerate(read("sdf_paper_online_appendices.tex").split("\n"), 1):
        if "\\input{sdf_paper_appendix_sdf.tex}" in l:
            out += [("sdf", j, x) for j, x in enumerate(sdf, 1)]
        else:
            out.append(("onl", i, l))
    return out


def aux_labels(aux):
    return {m.group(1): (m.group(2), m.group(3)) for m in
            re.finditer(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}\{([^}]*)\}", read(aux))}


def section_numbers():
    toc = re.findall(r"\\contentsline \{(section|subsection)\}\{\\numberline \{([^}]*)\}", read("sdf_paper_appendix.aux"))
    return [n for _, n in toc]


def tag_sections(lines):
    nums, k, sec, out = section_numbers(), 0, "front", []
    for src, ln, l in lines:
        if re.match(r"\\(sub)?section\{", l):
            sec = nums[k] if k < len(nums) else f"?{k}"; k += 1
        out.append((sec, src, ln, l))
    return out


def included_labels(tex):
    labs = set()
    for inc in re.findall(r"\\input\{([^}]+)\}", read(tex)):
        p = inc if inc.endswith(".tex") else inc + ".tex"
        if os.path.exists(p):
            labs |= set(re.findall(r"\\label\{([^}]+)\}", read(p)))
    return labs


def main():
    lines = tag_sections(supplement_lines())
    supp_src = read("sdf_paper_online_appendices.tex") + read("sdf_paper_appendix_sdf.tex")
    main_src = read("sdf_paper.tex")
    sl = aux_labels("sdf_paper_appendix.aux")

    print("== 1. Section inventory (source lines; thm/lem/prop/cor/rem/ass/proof environments; displays; exhibits)")
    envs = ["theorem", "lemma", "proposition", "corollary", "remark", "assume", "proof"]
    stats, order = collections.OrderedDict(), []
    for sec, src, ln, l in lines:
        s = stats.setdefault(sec, collections.Counter(start=f"{src}:{ln}"))
        s["lines"] += 1
        for e in envs:
            s[e] += len(re.findall(r"\\begin\{%s\}" % e, l))
        s["disp"] += len(re.findall(r"\\begin\{(equation|align|multline|gather)\*?\}|\\\[", l))
        s["exh"] += len(re.findall(r"\\input\{|\\includegraphics", l))
    for sec, s in stats.items():
        print(f"  {sec:6s} {s['start']:>10s} lines {s['lines']:4d} | " + " ".join(f"{e[:4]} {s[e]}" for e in envs) + f" | disp {s['disp']} exh {s['exh']}")

    print("\n== 2. Cross-references")
    supp_def = set(re.findall(r"\\label\{([^}]+)\}", supp_src)) | included_labels("sdf_paper_online_appendices.tex")
    main_def = set(re.findall(r"\\label\{([^}]+)\}", main_src)) | included_labels("sdf_paper.tex")
    ref = r"\\(?:ref|eqref|cref|Cref)\{([^}]+)\}"
    rm, rs = collections.Counter(re.findall(ref, main_src)), collections.Counter(re.findall(ref, supp_src))
    to_supp = {k: v for k, v in rm.items() if k in supp_def and k not in main_def}
    to_main = {k: v for k, v in rs.items() if k in main_def and k not in supp_def}
    print(f"  main -> supplement: {len(to_supp)} labels, {sum(to_supp.values())} citations")
    for k in sorted(to_supp, key=lambda k: sl.get(k, ("?",))[0]):
        print(f"    {sl.get(k, ('?', '?'))[0]:6s} p.{sl.get(k, ('?', '?'))[1]:>3s}  {k} x{to_supp[k]}")
    print(f"  supplement -> main: {len(to_main)} labels, {sum(to_main.values())} citations: " +
          ", ".join(f"{k}({v})" for k, v in sorted(to_main.items(), key=lambda x: -x[1])))
    unref = sorted(l for l in supp_def if l not in rs and l not in rm and not l.startswith("sec:"))
    print("  supplement labels never referenced: " + ", ".join(f"{l} [{sl.get(l, ('?',))[0]}]" for l in unref))
    # S.x labels: the companion Supplementary Results (sdf_paper_supplementary_results.tex, xr without prefix)
    arch = aux_labels("sdf_paper_supplementary_results.aux") if os.path.exists(os.path.join(TEX, "sdf_paper_supplementary_results.aux")) else {}
    to_arch = {k: v for k, v in rs.items() if k in arch and k not in supp_def}
    print(f"  supplement -> Supplementary Results: {len(to_arch)} labels, {sum(to_arch.values())} citations: " +
          ", ".join(f"{k}({v})" for k, v in sorted(to_arch.items())))
    main_to_s = {k: v for k, v in rm.items() if k in arch and k not in supp_def and k not in main_def}
    print(f"  main -> Supplementary Results: {len(main_to_s)} labels, {sum(main_to_s.values())} citations")
    undefined = sorted(set(rs) - supp_def - main_def - set(arch))
    print("  supplement refs with no definition: " + (", ".join(undefined) or "none"))

    print("\n== 3. Sweeps (non-comment lines)")
    checks = {
        "15-year horizon / U_{v,15}": r"U\}?_\{v,15\}|H\s*=\s*15\b|15-year|15 years",
        "fixed reference (0,1) / norm notation": r"fixed reference|\\mathrm\{norm\}",
        "process words": r"\br5\b|pipeline|revision|referee|original submission|earlier version|repaired|JFEC",
        "literal exhibit numbers": r"(Table|Figure|Appendix|Remark|Lemma)s?~?\s?[A-G]\.\d+",
        "old main numbering": r"Table~?\s?[4-9]\b|Figure~?\s?[3-9]\b",
        "leftovers": r"TODO|XXX|\?\?|FIXME|\\textcolor|\\todo|\bTBD\b",
        "Proposition A naming": r"Proposition A\b",
    }
    for name, pat in checks.items():
        hits = [(s, src, ln, l) for s, src, ln, l in lines if re.search(pat, l) and not l.lstrip().startswith("%")]
        print(f"  {name}: {len(hits)}" + "".join(f"\n    {s:5s} {src}:{ln}  …{l[max(0, re.search(pat, l).start() - 50):re.search(pat, l).end() + 50]}…" for s, src, ln, l in hits[:8]))

    print("\n== 4. Numbers in supplement prose (decimals and percentages), by section")
    cnt = collections.Counter()
    for sec, src, ln, l in lines:
        if l.lstrip().startswith("%") or "\\input{" in l:
            continue
        t = re.sub(r"\\(ref|eqref|label|cite[pt]?|citealp|input|includegraphics)\{[^}]*\}", "", l)
        cnt[sec] += len(re.findall(r"(?<![A-Za-z_\\{])[-−]?\d+\.\d+|\d+(?:\.\d+)?\\?%", t))
    print(f"  total {sum(cnt.values())}: " + ", ".join(f"{s} {n}" for s, n in cnt.items() if n))

    print("\n== 5. Main-text sentences citing the supplement with numbers")
    for i, l in enumerate(main_src.split("\n"), 1):
        if l.lstrip().startswith("%"):
            continue
        for s in re.split(r"(?<=[.!?])\s+(?=[A-Z\\])", l):
            if "Online Supplement" in s and re.search(r"\d\.\d|\d\\%", s):
                r_ = ",".join(re.findall(r"\\ref\{((?:tab|fig|rem|lem|sec|prop|eq)[^}]*)\}", s))
                print(f"  sdf_paper.tex:{i}  [{r_}]")


if __name__ == "__main__":
    sys.exit(main())
