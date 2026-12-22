"""Conjecture 290: read named driver-gene changes in each run from its kept reads.

For each run and each named change (gene, coding position, alternate base) prints the mutant and reference 31-mer
counts at that position (every overlapping 31-mer of every kept read, both strands).
Usage: driver_sites.py <driver_kmers.tsv> <counts dir> <runs.txt> <out.tsv> GENE:POS:ALT [GENE:POS:ALT ...]
"""
import csv
import sys
from pathlib import Path

COMP = str.maketrans("ACGT", "TGCA")
K = 31
kmers, counts, runs, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
want = [(g, int(p), a) for g, p, a in (x.split(":") for x in sys.argv[5:])]
positions = {(g, p) for g, p, _ in want}
ref_k, mut_k = {}, {}
for r in csv.DictReader(open(kmers), delimiter="\t"):
    key = (r["gene"], int(r["cds_pos"]))
    if key not in positions:
        continue
    if r["allele"] == "ref":
        ref_k[r["kmer"]] = key
    elif (r["gene"], int(r["cds_pos"]), r["alt"]) in want:
        mut_k[r["kmer"]] = (r["gene"], int(r["cds_pos"]), r["alt"])
with open(out, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "gene", "cds_pos", "alt", "mut", "ref"])
    for run in [l.strip() for l in open(runs) if l.strip()]:
        p = counts / (run + ".drvreads")
        if not p.exists():
            continue
        rc_, mc_ = {}, {}
        for line in open(p):
            s = line.strip()
            for strand in (s, s.translate(COMP)[::-1]):
                for i in range(len(strand) - K + 1):
                    k = strand[i:i + K]
                    if k in ref_k:
                        rc_[ref_k[k]] = rc_.get(ref_k[k], 0) + 1
                    elif k in mut_k:
                        mc_[mut_k[k]] = mc_.get(mut_k[k], 0) + 1
        for g, pos, alt in want:
            w.writerow([run, g, pos, alt, mc_.get((g, pos, alt), 0), rc_.get((g, pos), 0)])
