"""Conjecture 290: three checks from the frozen tables, added before submission.

  1. Newcombe (Wilson score) 95% intervals for each difference of proportions, which do not rely on resampling and
     behave correctly when one arm has zero events; and the pooled risk ratio.
  2. The country result counted by depositing institution instead of by study: an institution counts once however
     many studies it deposited. Archive names (NCBI, EBI, NGDC, GEO, DDBJ) are not institutions and are left out.
  3. When each claim was registered and when its result was signed, from the signed receipts.
Usage (from the vault root): review_checks.py > frozen/review_checks.txt
"""
import collections
import csv
import glob
import json
from math import comb, sqrt


def wilson(k, n, z=1.959964):
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return mid - half, mid + half


def newcombe(k1, n1, k2, n2):
    p1, p2 = k1 / n1, k2 / n2
    l1, u1 = wilson(k1, n1)
    l2, u2 = wilson(k2, n2)
    d = p1 - p2
    return d, d - sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), d + sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)


def fisher(a, b, c, d):
    n = a + b + c + d
    return sum(comb(a + b, i) * comb(c + d, a + c - i) for i in range(a, min(a + b, a + c) + 1)) / comb(n, a + c)


print("1. Differences of proportions with Newcombe (Wilson score) 95% intervals")
print("comparison\tfirst arm\tsecond arm\tdifference\t95% interval\tregistered minimum")
for name, k1, n1, k2, n2, bar in (
        ("lacking own published mutations, MC38 vs B16-F10, studies 1 to 80", 35, 75, 5, 75, "0.20"),
        ("same, studies 81 to 160", 29, 76, 1, 77, "0.20"),
        ("same, all readable studies", 100, 225, 6, 152, "not registered"),
        ("Kras G12C, lacking vs carrying MC38 studies, 81 to 160", 19, 22, 0, 28, "0.30"),
        ("same, studies 161 to 240", 20, 31, 0, 24, "0.30")):
    d, lo, hi = newcombe(k1, n1, k2, n2)
    print("%s\t%d/%d\t%d/%d\t%.3f\t%.3f to %.3f\t%s" % (name, k1, n1, k2, n2, d, lo, hi, bar))
print("pooled share lacking: MC38 %.3f, B16-F10 %.3f, ratio %.2f" % (100 / 225, 6 / 152, (100 / 225) / (6 / 152)))

print()
print("2. Country result by depositing institution")
ARCHIVE = {"NCBI", "EBI", "NGDC", "GEO", "DDBJ", ""}
G, P = "KRAS G12C tumor", "published MC38"
inst = collections.defaultdict(set)
where = {}
for r in csv.DictReader(open("frozen/study_country.tsv", encoding="utf-8"), delimiter="\t"):
    org = " ".join(r["organisation"].lower().replace(",", " ").split())
    if r["organisation"].strip() in ARCHIVE or r["country"] == "not in the record" or r["tumor"] not in (G, P):
        continue
    inst[org].add(r["tumor"])
    where[org] = r["country"]
t = collections.defaultdict(collections.Counter)
for org, tumors in inst.items():
    side = "China" if where[org] == "China" else "elsewhere"
    t[side]["institutions"] += 1
    t[side]["hold the KRAS G12C tumor"] += G in tumors
    t[side]["hold the published MC38"] += P in tumors
    t[side]["hold both"] += len(tumors) == 2
for side in ("China", "elsewhere"):
    c = t[side]
    print("%s: %d institutions; %d deposited the KRAS G12C tumor, %d the published MC38, %d both" % (
        side, c["institutions"], c["hold the KRAS G12C tumor"], c["hold the published MC38"], c["hold both"]))
a, n1 = t["China"]["hold the KRAS G12C tumor"], t["China"]["institutions"]
c2, n2 = t["elsewhere"]["hold the KRAS G12C tumor"], t["elsewhere"]["institutions"]
print("institutions that deposited the KRAS G12C tumor: China %d of %d, elsewhere %d of %d; Fisher one-sided p = %.1e" % (a, n1, c2, n2, fisher(a, n1 - a, c2, n2 - c2)))

print()
print("3. Registration and signing times (UTC), from the signed receipts")
print("hypothesis\tregistered\tresult signed\tverdict\tregistration sha256")
rows = []
for f in sorted(glob.glob("frozen/signed/loop_*.json")):
    d = json.load(open(f, encoding="utf-8"))
    reg = d.get("registration", {})
    rows.append((reg.get("registered_utc", ""), reg.get("hypothesis_id", d["request"]["hypothesis_id"]), d.get("finished_utc", ""),
                 d.get("served") or d.get("state"), ((d.get("signed_result") or {}).get("prereg_sha256") or reg.get("prereg_sha256", ""))[:16], reg.get("note", "")))
for reg_t, hyp, fin, verdict, sha, note in sorted(rows):
    print("%s\t%s\t%s\t%s\t%s\t%s" % (hyp, reg_t or "see note", fin, verdict, sha, note))
