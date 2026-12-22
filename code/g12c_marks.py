"""Conjecture 290: do the studies called "KRAS G12C tumor" carry that tumor's other changes?

Reads driver_sites.py tables (one per kept-read folder) at Kras G12C (34 G>T), Trp53 R245L (734 G>T), the silent Nras
change A11A (33 A>T), Pten E201V (602 A>T) and Apc V1489L (4465 G>T), keeps the deepest reading of each run, and
writes one row per KRAS G12C study with mutant reads / reads at each. A change is PRESENT at 2 or more mutant reads
among 8 or more reads; this counts reads, it does not apply the 10% call line.
Then prints the same changes for every run of one study given as a separate table (PRJNA1005920, whose first run
showed Kras G12C alone).
Usage: g12c_marks.py <out.tsv> <one-study table.tsv> <sites.tsv> [<sites.tsv> ...]      (run from the vault root)
"""
import collections
import csv
import sys

MARKS = [("Kras G12C", "Kras:34"), ("Trp53 R245L", "Trp53:734"), ("Nras A11A", "Nras:33"), ("Pten E201V", "Pten:602"), ("Apc V1489L", "Apc:4465")]


def sites(path):
    d = collections.defaultdict(dict)
    for r in csv.DictReader(open(path), delimiter="\t"):
        d[r["run"]]["%s:%s" % (r["gene"], r["cds_pos"])] = (int(r["mut"]), int(r["mut"]) + int(r["ref"]))
    return d


best = {}
for path in sys.argv[3:]:
    for run, s in sites(path).items():
        depth = sum(n for _, n in s.values())
        if depth > best.get(run, (0, None))[0]:
            best[run] = (depth, s)
calls = []
for name in ("frozen/case-counts/tumor_calls_240.csv", "frozen/case-counts/tumor_calls_rest.csv"):
    calls += [r for r in csv.DictReader(open(name)) if r["tumor"] == "KRAS G12C tumor"]
tally = {m: [0, 0, 0] for m, _ in MARKS}          # covered, present, zero mutant reads
none = collections.defaultdict(list)
with open(sys.argv[1], "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["study", "run"] + [m + " mutant/reads" for m, _ in MARKS])
    for r in sorted(calls, key=lambda r: r["study"]):
        s = best.get(r["run"], (0, {}))[1]
        row = [r["study"], r["run"]]
        for m, k in MARKS:
            mut, n = s.get(k, (0, 0))
            row.append("%d/%d" % (mut, n))
            if n >= 8:
                tally[m][0] += 1
                tally[m][1] += mut >= 2
                tally[m][2] += mut == 0
                if mut == 0:
                    none[m].append(r["study"])
        w.writerow(row)
print("Studies called KRAS G12C tumor: %d" % len(calls))
print("change\tstudies with 8+ reads\twith 2+ mutant reads\twith no mutant read\tstudies with no mutant read")
for m, _ in MARKS:
    c = tally[m]
    print("%s\t%d\t%d\t%d\t%s" % (m, c[0], c[1], c[2], ", ".join(sorted(none[m])) if len(none[m]) <= 6 else "%d studies" % len(none[m])))
one = sites(sys.argv[2])
extra = [("Trp53 G242V (published MC38)", "Trp53:725"), ("Nras Q61H (Lewis lung)", "Nras:183"), ("Trp53 R334P (Lewis lung)", "Trp53:1001")]
print()
print("PRJNA1005920, all four runs (cells sorted out of tumors, SMART-seq), first 6,000,000 spots each; mutant reads / reads")
print("run\t" + "\t".join(m for m, _ in MARKS + extra))
for run in sorted(one):
    print(run + "\t" + "\t".join("%d/%d" % one[run].get(k, (0, 0)) for _, k in MARKS + extra))
