"""Conjecture 290: turn per-run 31-mer counts into one row per study.

Rules (registered before any read was counted, hyp_c4b12a1c5d11):
  - a panel site is assessable in a run when reference + mutant 31-mer count is at least 8;
  - the mutant allele is seen at a site when its 31-mer count is at least 2;
  - a study needs at least 5 assessable sites on its own line's panel, or it is dropped and counted;
  - a study LACKS its panel when the mutant allele is seen at fewer than 10% of its assessable sites.
Each run is also read against the other line's panel (a cross-check: those mutations should be absent).
Usage: score_runs.py <panels dir> <counts dir> <studies_mc38.tsv> <studies_b16f10.tsv> <n per line> <out.csv>
Standard library only.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

COMP = str.maketrans("ACGT", "TGCA")
MIN_DEPTH, MIN_MUT, MIN_SITES, LACK_BELOW = 8, 2, 5, 0.10
HEADER = ["study", "line", "run", "reads", "assessable_sites", "mutant_sites", "cross_assessable_sites", "cross_mutant_sites", "published", "status"]


def rc(k: str) -> str:
    return k.translate(COMP)[::-1]


def load_panel(path: Path, bad: set) -> dict:
    sites: dict[str, dict] = {}
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["allele"] == "mut" and (r["kmer"] in bad or rc(r["kmer"]) in bad):
                continue
            sites.setdefault(r["site"], {"ref": set(), "mut": set()})[r["allele"]].add(r["kmer"])
    return {s: v for s, v in sites.items() if v["mut"] and v["ref"]}


def genotype(panel: dict, counts: dict) -> tuple[int, int]:
    assessable = mutant = 0
    for v in panel.values():
        ref = max(counts.get(k, 0) + counts.get(rc(k), 0) for k in v["ref"])
        mut = sum(counts.get(k, 0) + counts.get(rc(k), 0) for k in v["mut"])
        if ref + mut >= MIN_DEPTH:
            assessable += 1
            if mut >= MIN_MUT:
                mutant += 1
    return assessable, mutant


def main(panels: Path, counts_dir: Path, mc38_studies: Path, b16_studies: Path, n: int, out: Path) -> None:
    bad = set(l.strip() for l in open(panels / "mut_in_ref.txt") if l.strip())
    panel = {"mc38": load_panel(panels / "mc38_kmers.tsv", bad), "b16f10": load_panel(panels / "b16f10_kmers.tsv", bad)}
    print("panel sites", {k: len(v) for k, v in panel.items()})
    rows = []
    for line, path in (("mc38", mc38_studies), ("b16f10", b16_studies)):
        other = "b16f10" if line == "mc38" else "mc38"
        with open(path, encoding="utf-8") as f:
            chosen = [r for r in csv.DictReader(f, delimiter="\t") if r["run"]][:n]
        for r in chosen:
            meta = counts_dir / (r["run"] + ".meta")
            if not meta.exists():
                rows.append([r["bioproject"], line, r["run"], 0, 0, 0, 0, 0, r["published"], "run_not_read"])
                continue
            reads = int(meta.read_text().split("reads=")[1].split()[0])
            counts = {}
            with open(counts_dir / (r["run"] + ".tsv")) as f:
                for l in f:
                    c, k = l.rstrip("\n").split("\t")
                    counts[k] = counts.get(k, 0) + int(c)
            a, m = genotype(panel[line], counts)
            xa, xm = genotype(panel[other], counts)
            rows.append([r["bioproject"], line, r["run"], reads, a, m, xa, xm, r["published"], "ok" if a >= MIN_SITES else "too_few_assessable_sites"])
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEADER)
        w.writerows(rows)
    for line in ("mc38", "b16f10"):
        ok = [r for r in rows if r[1] == line and r[9] == "ok"]
        lack = [r for r in ok if r[5] / r[4] < LACK_BELOW]
        print(line, "studies listed", sum(1 for r in rows if r[1] == line), "assessable", len(ok), "lack panel", len(lack))


if __name__ == "__main__":
    a = sys.argv
    main(Path(a[1]), Path(a[2]), Path(a[3]), Path(a[4]), int(a[5]), Path(a[6]))
