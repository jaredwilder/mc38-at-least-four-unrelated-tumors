"""Conjecture 290: which published MC38 stock does each MC38-labelled study look like?

The Yadav 2014 panel sites are split with Schrors et al. 2023 Supplementary Table S1: sites reported in BOTH of its
stocks (MC38-K from a commercial vendor, MC38-L from Leiden) and sites reported in MC38-L ONLY. For each study the mutant-allele
fraction of assessable sites is computed on each subset (same depth and mutant rules as the main test).
  L-like    : carries the shared sites and the L-only sites           (shared >= 0.5 and L-only >= 0.5)
  K-like    : carries the shared sites, lacks the L-only sites        (shared >= 0.5 and L-only <  0.1)
  neither   : lacks both                                              (shared <  0.1 and L-only <  0.1)
  unclear   : anything else, or fewer than 5 assessable sites in a subset
Usage: three_way.py <panels dir> <counts dir[,counts dir2]> <studies.tsv> <first> <last> <out.csv>
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from score_runs import load_panel, rc, MIN_DEPTH, MIN_MUT, MIN_SITES

panels, dirs, studies, first, last, out = Path(sys.argv[1]), [Path(x) for x in sys.argv[2].split(",")], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
bad = set(l.strip() for l in open(panels / "mut_in_ref.txt") if l.strip())
panel = load_panel(panels / "mc38_kmers.tsv", bad)
subset = {}
for r in csv.DictReader(open(panels / "mc38_sites_schrors.tsv"), delimiter="\t"):
    k, l = r["in_sheet1"] == "1", r["in_sheet2"] == "1"
    subset[r["site"]] = "shared" if (k and l) else ("l_only" if l else ("k_only" if k else "none"))
rows = [r for r in csv.DictReader(open(studies, encoding="utf-8"), delimiter="\t") if r["run"]][first - 1:last]
tally = {}
with open(out, "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["study", "run", "shared_assessable", "shared_mutant", "l_only_assessable", "l_only_mutant", "class"])
    for r in rows:
        p = next((d / (r["run"] + ".tsv") for d in dirs if (d / (r["run"] + ".tsv")).exists()), None)
        if p is None:
            continue
        c = {}
        for line in open(p):
            n, k = line.rstrip("\n").split("\t")
            c[k] = c.get(k, 0) + int(n)
        cnt = {"shared": [0, 0], "l_only": [0, 0]}
        for site, v in panel.items():
            s = subset.get(site)
            if s not in cnt:
                continue
            ref = max(c.get(k, 0) + c.get(rc(k), 0) for k in v["ref"])
            mut = sum(c.get(k, 0) + c.get(rc(k), 0) for k in v["mut"])
            if ref + mut >= MIN_DEPTH:
                cnt[s][0] += 1
                cnt[s][1] += mut >= MIN_MUT
        (sa, sm), (la, lm) = cnt["shared"], cnt["l_only"]
        if sa < MIN_SITES or la < MIN_SITES:
            cls = "unclear"
        else:
            fs, fl = sm / sa, lm / la
            cls = "L-like" if fs >= 0.5 and fl >= 0.5 else "K-like" if fs >= 0.5 and fl < 0.1 else "neither" if fs < 0.1 and fl < 0.1 else "unclear"
        tally[cls] = tally.get(cls, 0) + 1
        w.writerow([r["bioproject"], r["run"], sa, sm, la, lm, cls])
print(tally)
