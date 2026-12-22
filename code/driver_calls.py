"""Conjecture 290, second test: call single-base changes in eight cancer genes from the reads kept for each run.

Input per run: <counts dir>/<run>.drvreads (whole reads that contain any driver-gene 31-mer, either strand).
Every overlapping 31-mer of every kept read is counted against panels/driver_kmers.tsv.
A change is CALLED in a run when its mutant 31-mer count is at least 5 and at least 20% of (mutant + reference) at
that position. A position is COVERED when mutant + reference is at least 8.
Usage: driver_calls.py <driver_kmers.tsv> <counts dir> <runs.txt> <out.tsv>
Output: run, gene, cds_pos, ref, alt, aa_change, mut, ref_count  (called changes), plus <out>.covered.tsv with
run, gene, positions covered.
"""
import csv
import sys
from pathlib import Path

COMP = str.maketrans("ACGT", "TGCA")
K = 31


def main(kmers: Path, counts: Path, runs: Path, out: Path) -> None:
    ref_of, mut_of = {}, {}
    for r in csv.DictReader(open(kmers), delimiter="\t"):
        key = (r["gene"], int(r["cds_pos"]))
        if r["allele"] == "ref":
            ref_of[r["kmer"]] = key
        else:
            mut_of[r["kmer"]] = key + (r["ref"], r["alt"], r["aa_change"])
    wanted = set(ref_of) | set(mut_of)
    with open(out, "w", newline="") as f, open(str(out) + ".covered.tsv", "w", newline="") as g:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        wc = csv.writer(g, delimiter="\t", lineterminator="\n")
        w.writerow(["run", "gene", "cds_pos", "ref", "alt", "aa_change", "mut", "ref_count"])
        wc.writerow(["run", "gene", "positions_covered"])
        for run in [l.strip() for l in open(runs) if l.strip()]:
            p = counts / (run + ".drvreads")
            if not p.exists():
                continue
            c: dict[str, int] = {}
            for line in open(p):
                s = line.strip()
                for strand in (s, s.translate(COMP)[::-1]):
                    for i in range(len(strand) - K + 1):
                        k = strand[i:i + K]
                        if k in wanted:
                            c[k] = c.get(k, 0) + 1
            refc: dict = {}
            for k, n in c.items():
                if k in ref_of:
                    refc[ref_of[k]] = refc.get(ref_of[k], 0) + n
            mutc: dict = {}
            for k, n in c.items():
                if k in mut_of:
                    mutc[mut_of[k]] = mutc.get(mut_of[k], 0) + n
            covered: dict[str, set] = {}
            for (gene, pos), n in refc.items():
                if n >= 8:
                    covered.setdefault(gene, set()).add(pos)
            for (gene, pos, ref, alt, aa), n in sorted(mutc.items()):
                rn = refc.get((gene, pos), 0)
                if n + rn >= 8:
                    covered.setdefault(gene, set()).add(pos)
                if n >= 5 and n >= 0.2 * (n + rn):
                    w.writerow([run, gene, pos, ref, alt, aa, n, rn])
            for gene in sorted(covered):
                wc.writerow([run, gene, len(covered[gene])])
            print(run, "reads", sum(1 for _ in open(p)), flush=True)


if __name__ == "__main__":
    a = sys.argv
    main(Path(a[1]), Path(a[2]), Path(a[3]), Path(a[4]))
