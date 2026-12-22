"""Conjecture 290: papers per tumor across both study tables. Usage: papers_summary.py <papers240.tsv> <papers_rest.tsv>"""
import collections
import csv
import re
import sys


def summ(p):
    t = collections.defaultdict(lambda: [set(), set(), {}])
    for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
        t[r["tumor"]][0].add(r["study"])
        if r["title"]:
            t[r["tumor"]][1].add(r["study"])
            t[r["tumor"]][2][r["pmid"] or r["title"]] = r
    return t


a, b = summ(sys.argv[1]), summ(sys.argv[2])
for name in ("published MC38", "KRAS G12C tumor", "KRAS G13R tumor", "APC Q186* tumor"):
    st, wp, pp = a[name][0] | b[name][0], a[name][1] | b[name][1], {**a[name][2], **b[name][2]}
    print("%-18s studies %3d  with paper %3d  papers %3d  titles naming KRAS %d" % (name, len(st), len(wp), len(pp), sum(1 for r in pp.values() if re.search("kras", r["title"], re.I))))
    if name == "KRAS G12C tumor":
        print("   journals", collections.Counter(r["journal"] for r in pp.values()).most_common(8))
        print("   years", sorted(collections.Counter(r["year"] for r in pp.values()).items()))
print("further studies:", sum(len(v[0]) for v in b.values()), "with paper", sum(len(v[1]) for v in b.values()))
print("240 studies: with paper", sum(len(v[1]) for v in a.values()))
