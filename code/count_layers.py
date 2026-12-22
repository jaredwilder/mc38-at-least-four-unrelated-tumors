"""Conjecture 290: the 88 and the 87, counted side by side from the frozen tables.

88 studies carry Kras G12C (the registered call). One of them, PRJNA862743, is Lewis lung carcinoma, so the KRAS G12C
tumor itself is 87 studies (the final assignment). Every total that involves these studies is printed for both
counts, so no number depends on which of the two a sentence means.
Usage (from the vault root): count_layers.py > frozen/count_layers.txt
"""
import collections
import csv
from math import comb

G, P = "KRAS G12C tumor", "published MC38"
ARCHIVE = {"NCBI", "EBI", "NGDC", "GEO", "DDBJ", ""}


def fisher(a, b, c, d):
    n = a + b + c + d
    return sum(comb(a + b, i) * comb(c + d, a + c - i) for i in range(a, min(a + b, a + c) + 1)) / comb(n, a + c)


def rows(path):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


final = {r["study"]: r for r in rows("frozen/final_assignments.tsv")}
carriers = [s for s, r in final.items() if r["registered_call"] == G]
tumor = [s for s in carriers if final[s]["final_assignment"] == G]
moved = [s for s in carriers if final[s]["final_assignment"] != G]
country = {r["study"]: r for r in rows("frozen/study_country.tsv")}
papers = collections.defaultdict(set)
for f in ("frozen/study_tumor_calls_240_papers.tsv", "frozen/study_tumor_calls_rest_papers.tsv"):
    for r in rows(f):
        if r["pmid"].strip():
            papers[r["study"]].add(r["pmid"].strip())

print("studies carrying Kras G12C (registered call): %d" % len(carriers))
for s in moved:
    print("  of these, %s is %s (%s)" % (s, final[s]["final_assignment"], final[s]["evidence"]))
print("studies of the KRAS G12C tumor (final assignment): %d" % len(tumor))
print()
print("count\tall %d carrying Kras G12C\tthe %d of the KRAS G12C tumor" % (len(carriers), len(tumor)))


def line(name, fn):
    print("%s\t%s\t%s" % (name, fn(carriers), fn(tumor)))


mc38 = [s for s, r in country.items() if r["tumor"] == P]


def known(ss):
    return [s for s in ss if s in country and country[s]["country"] != "not in the record"]


def china(ss):
    return [s for s in known(ss) if country[s]["country"] == "China"]


def country_line(ss):
    k, c = known(ss), china(ss)
    pk, pc = known(mc38), china(mc38)
    p = fisher(len(c), len(pc), len(k) - len(c), len(pk) - len(pc))
    return "%d of %d in China; elsewhere %d against %d published MC38; p = %.1e" % (len(c), len(k), len(k) - len(c), len(pk) - len(pc), p)


def inst_line(ss):
    keep = set(ss) | set(mc38)
    inst, where = collections.defaultdict(set), {}
    for s in keep:
        r = country.get(s)
        if not r or r["organisation"].strip() in ARCHIVE or r["country"] == "not in the record":
            continue
        org = " ".join(r["organisation"].lower().replace(",", " ").split())
        inst[org].add(G if s in ss else P)
        where[org] = r["country"]
    t = collections.defaultdict(collections.Counter)
    for org, tumors in inst.items():
        side = "China" if where[org] == "China" else "elsewhere"
        t[side]["n"] += 1
        t[side]["g"] += G in tumors
    a, n1, c2, n2 = t["China"]["g"], t["China"]["n"], t["elsewhere"]["g"], t["elsewhere"]["n"]
    return "China %d of %d institutions, elsewhere %d of %d; p = %.1e" % (a, n1, c2, n2, fisher(a, n1 - a, c2, n2 - c2))


def paper_line(ss):
    linked = [s for s in ss if papers.get(s)]
    return "%d studies linked to a paper, %d papers" % (len(linked), len(set().union(*[papers[s] for s in linked])))


line("studies", lambda ss: "%d" % len(ss))
line("country of the depositing laboratory", country_line)
line("by depositing institution", inst_line)
line("papers", paper_line)
line("first deposit", lambda ss: min(final[s]["deposited"] for s in ss))
