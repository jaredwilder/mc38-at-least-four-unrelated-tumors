"""Conjecture 290: knock-down checks on a frozen per-study table. Deterministic, standard library only.
Usage: robustness.py <studies csv> <panels dir> <counts dir> <normal_runs.txt> <out.json>
"""
import csv
import json
import math
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from score_runs import load_panel, genotype

rows = list(csv.DictReader(open(sys.argv[1])))
panels, counts_dir = Path(sys.argv[2]), Path(sys.argv[3])
ok = [r for r in rows if r["status"] == "ok"]
for r in ok:
    r["a"], r["m"] = int(r["assessable_sites"]), int(r["mutant_sites"])
    r["frac"] = r["m"] / r["a"]
    r["lack"] = r["m"] * 10 < r["a"]
out = {}
arm = {l: [r for r in ok if r["line"] == l] for l in ("mc38", "b16f10")}
n1, n2 = len(arm["mc38"]), len(arm["b16f10"])
k1, k2 = sum(r["lack"] for r in arm["mc38"]), sum(r["lack"] for r in arm["b16f10"])
out["counts"] = {"mc38": [k1, n1], "b16f10": [k2, n2], "difference": k1 / n1 - k2 / n2}


def hyper_tail(k1, n1, k2, n2):
    # one-sided Fisher exact: P(X >= k1) with margins fixed
    K, N = k1 + k2, n1 + n2
    def lc(n, k):
        return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    return sum(math.exp(lc(K, x) + lc(N - K, n1 - x) - lc(N, n1)) for x in range(k1, min(K, n1) + 1))


out["fisher_exact_one_sided_p"] = hyper_tail(k1, n1, k2, n2)
# label shuffle: how often does a random relabelling of the 2 lines reach the observed difference
rng = random.Random(290)
lab = [r["lack"] for r in ok]
obs = k1 / n1 - k2 / n2
best, hits = 0.0, 0
for _ in range(10000):
    rng.shuffle(lab)
    d = sum(lab[:n1]) / n1 - sum(lab[n1:]) / n2
    best = max(best, d)
    hits += d >= obs
out["label_shuffle"] = {"draws": 10000, "seed": 290, "reached_observed": hits, "largest_shuffled_difference": best}
# the split is two clean groups, not a smear: mutant fraction per tenth
for l in ("mc38", "b16f10"):
    b = [0] * 10
    for r in arm[l]:
        b[min(9, int(r["frac"] * 10))] += 1
    out["studies_per_tenth_of_mutant_fraction_" + l] = b
# lacking studies are not shallow: covered sites in lacking vs carrying MC38 studies
med = lambda v: sorted(v)[len(v) // 2] if v else None
out["mc38_median_assessable_sites"] = {"lacking": med([r["a"] for r in arm["mc38"] if r["lack"]]), "carrying": med([r["a"] for r in arm["mc38"] if not r["lack"]])}
deep = [r for r in arm["mc38"] if r["a"] >= 50]
out["mc38_deep_studies_50plus_sites"] = {"n": len(deep), "lacking": sum(r["lack"] for r in deep), "lacking_total_mutant_sites": sum(r["m"] for r in deep if r["lack"]), "lacking_total_assessable_sites": sum(r["a"] for r in deep if r["lack"])}
deepb = [r for r in arm["b16f10"] if r["a"] >= 25]
out["b16f10_deep_studies_25plus_sites"] = {"n": len(deepb), "lacking": sum(r["lack"] for r in deepb)}
# stricter and looser cut-offs for 'lacks'
out["difference_at_other_cutoffs"] = {}
for cut in (0.05, 0.10, 0.20, 0.30):
    a = sum(r["frac"] < cut for r in arm["mc38"]) / n1
    b = sum(r["frac"] < cut for r in arm["b16f10"]) / n2
    out["difference_at_other_cutoffs"][str(cut)] = round(a - b, 4)
# by deposit year: old and new studies
for name, test in (("published_before_2024", lambda y: y < "2024"), ("published_2024_or_later", lambda y: y >= "2024")):
    a = [r for r in arm["mc38"] if test(r["published"])]
    out[name] = {"mc38_lacking": sum(r["lack"] for r in a), "mc38_studies": len(a)}
# the other line's panel in each run (should be near zero)
out["cross_panel_mutant_sites"] = {l: [sum(int(r["cross_mutant_sites"]) for r in arm[l]), sum(int(r["cross_assessable_sites"]) for r in arm[l])] for l in arm}
# normal mouse tissue: both panels should be absent
bad = set(l.strip() for l in open(panels / "mut_in_ref.txt") if l.strip())
P = {"mc38": load_panel(panels / "mc38_kmers.tsv", bad), "b16f10": load_panel(panels / "b16f10_kmers.tsv", bad)}
out["normal_tissue"] = {}
for run in [l.strip() for l in open(sys.argv[4]) if l.strip()]:
    p = counts_dir / (run + ".tsv")
    if not p.exists():
        continue
    c = {}
    for line in open(p):
        n, k = line.rstrip("\n").split("\t")
        c[k] = c.get(k, 0) + int(n)
    out["normal_tissue"][run] = {l: dict(zip(("assessable", "mutant"), genotype(P[l], c))) for l in P}
json.dump(out, open(sys.argv[5], "w"), indent=1)
print(json.dumps(out, indent=1))
