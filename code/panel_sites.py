"""Conjecture 290: per-site counts on a mutation panel for a list of runs, and two checks built on them.

A run's counts file (count_run.sh) holds `count <tab> 31-mer as seen in the read`. This maps each 31-mer, on either
strand, to its panel site and allele and writes one row per run and covered site.

  panel_sites.py table  <kmers.tsv> <counts dir> <runs.txt> <out.tsv>
      run, site, ref_reads, mut_reads for every site with any read
  panel_sites.py downsample <table.tsv> <n sites> <draws> <seed> <out.txt>
      the MC38 panel has 155 sites and the B16-F10 panel 49. Draw <n sites> of the MC38 sites at random, <draws>
      times, and each time recount how many runs lack the panel under the registered rule (covered = 8+ reads,
      mutant seen = 2+ reads, a run needs 5+ covered sites, lacks = mutant at under 10% of covered sites).
  panel_sites.py calls <table.tsv> <out.tsv>
      covered sites, mutant sites and the lack / carry call per run (the registered rule on all sites)
"""
import collections
import csv
import random
import sys

COMP = str.maketrans("ACGT", "TGCA")


def table(kmers, counts, runs, out):
    where = {}
    for r in csv.DictReader(open(kmers), delimiter="\t"):
        where[r["kmer"]] = (r["site"], r["allele"])
        where[r["kmer"].translate(COMP)[::-1]] = (r["site"], r["allele"])
    with open(out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["run", "site", "ref_reads", "mut_reads"])
        for run in [x.strip() for x in open(runs) if x.strip()]:
            c = collections.defaultdict(lambda: [0, 0])
            try:
                for line in open("%s/%s.tsv" % (counts, run)):
                    n, k = line.split()
                    if k in where:
                        site, allele = where[k]
                        c[site][allele == "mut"] += int(n)
            except FileNotFoundError:
                continue
            for site in sorted(c):
                w.writerow([run, site, c[site][0], c[site][1]])


def load(path):
    d = collections.defaultdict(dict)
    for r in csv.DictReader(open(path), delimiter="\t"):
        d[r["run"]][r["site"]] = (int(r["ref_reads"]), int(r["mut_reads"]))
    return d


def call(sites, keep=None):
    cov = mut = 0
    for s, (ref, m) in sites.items():
        if keep is not None and s not in keep:
            continue
        if ref + m >= 8:
            cov += 1
            mut += m >= 2
    if cov < 5:
        return cov, mut, "too few covered sites"
    return cov, mut, "lacks" if mut * 10 < cov else "carries"


def downsample(path, n, draws, seed, out):
    d = load(path)
    all_sites = sorted({s for v in d.values() for s in v})
    rng = random.Random(seed)
    full = collections.Counter(call(v)[2] for v in d.values())
    shares, readable = [], []
    for _ in range(draws):
        keep = set(rng.sample(all_sites, n))
        c = collections.Counter(call(v, keep)[2] for v in d.values())
        ok = c["lacks"] + c["carries"]
        readable.append(ok)
        shares.append(c["lacks"] / ok if ok else 0.0)
    shares.sort()
    with open(out, "w") as f:
        f.write("runs %d, panel sites seen %d\n" % (len(d), len(all_sites)))
        f.write("all sites: lacks %d, carries %d, too few covered sites %d, share lacking %.3f\n" % (
            full["lacks"], full["carries"], full["too few covered sites"], full["lacks"] / (full["lacks"] + full["carries"])))
        f.write("%d random sites, %d draws (seed %d): share lacking median %.3f, lowest %.3f, highest %.3f, 2.5%% to 97.5%% %.3f to %.3f; readable runs median %d, lowest %d\n" % (
            n, draws, seed, shares[len(shares) // 2], shares[0], shares[-1], shares[int(0.025 * draws)], shares[int(0.975 * draws) - 1],
            sorted(readable)[len(readable) // 2], min(readable)))


def calls(path, out):
    d = load(path)
    with open(out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["run", "covered_sites", "mutant_sites", "call"])
        for run in sorted(d):
            w.writerow([run] + list(call(d[run])))


if __name__ == "__main__":
    if sys.argv[1] == "table":
        table(*sys.argv[2:6])
    elif sys.argv[1] == "downsample":
        downsample(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6])
    elif sys.argv[1] == "calls":
        calls(sys.argv[2], sys.argv[3])
