"""Conjecture 290: is the KRAS G12C tumor concentrated in one country's laboratories, and is that more than a side
effect of when those laboratories started depositing data?

Reads frozen/study_country.tsv (study_country.py) and prints
  1. tumor by country;
  2. China against every other stated country, with Fisher's exact test;
  3. the same split inside each deposit year;
  4. country labels shuffled WITHIN deposit year, 10,000 draws (seed 290): how often chance reaches the observed count;
  5. the split under each source of the country taken alone;
  6. the earliest KRAS G12C deposit per country.
Usage (from the vault root): country_certify.py > frozen/study_country_summary.txt
"""
import collections
import csv
import random
from math import comb

ALL = list(csv.DictReader(open("frozen/study_country.tsv", encoding="utf-8"), delimiter="\t"))
G, P = "KRAS G12C tumor", "published MC38"
tab = collections.defaultdict(collections.Counter)
for r in ALL:
    tab[r["country"]][r["tumor"]] += 1
known = sum(sum(k.values()) for c, k in tab.items() if c != "not in the record")
print("MC38 studies with a tumor call: %d; with a country in the record: %d" % (len(ALL), known))
print()
print("1. tumor by country of the depositing laboratory")
print("country\tpublished MC38\tKRAS G12C tumor\tKRAS G13R tumor\tAPC Q186* tumor")
small = collections.Counter()
n_small = 0
for c, k in sorted(tab.items(), key=lambda kv: (-sum(kv[1].values()), kv[0])):
    if c in ("China", "USA", "Japan", "Canada", "Korea", "not in the record"):
        print("%s\t%d\t%d\t%d\t%d" % (c, k[P], k[G], k["KRAS G13R tumor"], k["APC Q186* tumor"]))
    else:
        small.update(k)
        n_small += 1
print("%d other countries\t%d\t%d\t%d\t%d" % (n_small, small[P], small[G], small["KRAS G13R tumor"], small["APC Q186* tumor"]))
R = [r for r in ALL if r["tumor"] in (G, P) and r["country"] != "not in the record"]
a = sum(1 for r in R if r["country"] == "China" and r["tumor"] == G)
b = sum(1 for r in R if r["country"] == "China" and r["tumor"] == P)
c2 = sum(1 for r in R if r["country"] != "China" and r["tumor"] == G)
d = sum(1 for r in R if r["country"] != "China" and r["tumor"] == P)
n = a + b + c2 + d
p = sum(comb(a + b, i) * comb(c2 + d, a + c2 - i) for i in range(a, min(a + b, a + c2) + 1)) / comb(n, a + c2)
print()
print("2. China: %d KRAS G12C tumor, %d published MC38. Every other stated country: %d KRAS G12C tumor, %d published MC38. Fisher one-sided p = %.1e" % (a, b, c2, d, p))
print("   KRAS G12C studies with a country: %d; of them in China: %d" % (a + c2, a))
print()
print("3. inside each deposit year (KRAS G12C tumor / KRAS G12C tumor + published MC38)")
print("year\tChina\tevery other country")
years = sorted({r["deposited"][:4] for r in R})
for y in years:
    ch = [r for r in R if r["deposited"][:4] == y and r["country"] == "China"]
    ot = [r for r in R if r["deposited"][:4] == y and r["country"] != "China"]
    print("%s\t%d/%d\t%d/%d" % (y, sum(r["tumor"] == G for r in ch), len(ch), sum(r["tumor"] == G for r in ot), len(ot)))
rng = random.Random(290)
by_year = collections.defaultdict(list)
for r in R:
    by_year[r["deposited"][:4]].append(r)
hits = top = 0
for _ in range(10000):
    k = 0
    for rows in by_year.values():
        labels = [r["country"] for r in rows]
        rng.shuffle(labels)
        k += sum(1 for lab, r in zip(labels, rows) if lab == "China" and r["tumor"] == G)
    hits += k >= a
    top = max(top, k)
print()
print("4. country labels shuffled within deposit year, 10,000 draws: reached the observed %d in %d draws; largest shuffled value %d" % (a, hits, top))
print()
print("5. each source of the country alone (KRAS G12C tumor / both tumors)")
for name, test in (("SRA submitter address or organisation", lambda s: s.startswith("SRA")), ("GEO sample contact", lambda s: s.startswith("GEO"))):
    sub = [r for r in R if test(r["country_source"])]
    ch = [r for r in sub if r["country"] == "China"]
    ot = [r for r in sub if r["country"] != "China"]
    print("%s\tChina %d/%d\tevery other country %d/%d" % (name, sum(r["tumor"] == G for r in ch), len(ch), sum(r["tumor"] == G for r in ot), len(ot)))
print()
print("6. earliest KRAS G12C tumor deposit per country")
first = {}
for r in sorted(R, key=lambda r: r["deposited"]):
    if r["tumor"] == G:
        first.setdefault(r["country"], r)
for c, r in first.items():
    print("%s\t%s\t%s\t%s" % (c, r["deposited"], r["study"], r["organisation"]))
