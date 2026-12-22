"""Conjecture 290: rewrite the tumor column of the study-to-paper table from the current tumor_calls_240.csv
(the paper links do not change). Usage: refresh_paper_calls.py <tumor_calls_240.csv> <papers.tsv> <out.tsv>"""
import collections
import csv
import sys

call = {r["study"]: r["tumor"] for r in csv.DictReader(open(sys.argv[1]))}
rows = list(csv.DictReader(open(sys.argv[2], encoding="utf-8"), delimiter="\t"))
changed = 0
for r in rows:
    new = call.get(r["study"], r["tumor"])
    changed += new != r["tumor"]
    r["tumor"] = new
with open(sys.argv[3], "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
t = collections.defaultdict(lambda: [set(), set(), set()])
for r in rows:
    t[r["tumor"]][0].add(r["study"])
    if r["title"]:
        t[r["tumor"]][1].add(r["study"])
        t[r["tumor"]][2].add(r["pmid"] or r["title"])
print("rows", len(rows), "tumor label changed on", changed)
for k, v in sorted(t.items()):
    print("  %-26s studies %3d  with paper %3d  papers %3d" % (k, len(v[0]), len(v[1]), len(v[2])))
