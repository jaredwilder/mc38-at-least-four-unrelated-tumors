"""Conjecture 290: which Yadav 2014 MC38 panel sites does Schrors et al. 2023 (doi:10.3389/fimmu.2023.1102282) report in
its two MC38 stocks (Supplementary Table S1A and S1B)? Matches on chromosome, position and alternate base (both mm9).
Writes <out.tsv>: site, in_sheet1, in_sheet2. Usage: schrors_overlap.py <Table_1.xlsx> <mc38_sites.tsv> <out.tsv>"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from peek_xlsx import read

sheets = read(sys.argv[1])
sets, titles = [], []
for name in sorted(sheets):
    rows = sheets[name]
    titles.append(rows[0][0][:150])
    head = rows[1]
    ix = {h: i for i, h in enumerate(head)}
    s = set()
    for r in rows[2:]:
        if len(r) <= ix["alt1"]:
            continue
        pos = r[ix["position"]]
        chrom, _, p = pos.rpartition("_")
        s.add((chrom.replace("chr", ""), str(int(p) + 1) if p.isdigit() else p, r[ix["alt1"]].upper()))  # the table is 0-based
    sets.append(s)
    print(name, titles[-1].encode("ascii", "replace").decode(), "variants", len(s))
print("shared between the two sheets", len(sets[0] & sets[1]))
n = [0, 0, 0, 0]
with open(sys.argv[3], "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["site", "in_sheet1", "in_sheet2"])
    for r in csv.DictReader(open(sys.argv[2]), delimiter="\t"):
        if r["status"] != "ok":
            continue
        _, chrom, pos, alt = r["site"].split("_")
        a, b = (chrom, pos, alt) in sets[0], (chrom, pos, alt) in sets[1]
        n[(1 if a else 0) + (2 if b else 0)] += 1
        w.writerow([r["site"], int(a), int(b)])
print("Yadav usable sites: in neither", n[0], "sheet1 only", n[1], "sheet2 only", n[2], "both", n[3])
