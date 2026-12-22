"""Conjecture 290: one row per MC38-labelled study with BOTH layers of its assignment.

  registered_call     the call made by the registered rule on the run read first (never changed here)
  final_assignment    what the study is after every later reading in this vault
  evidence            what the later reading was
  assigned_after_registration   yes when the final assignment rests on a reading added after the registered tests

The registered call is copied from the signed tables. Later readings come from frozen/lacking_sixteen.tsv (the
sixteen studies lacking the published mutations with normal Kras), the Kras codon 8 to 13 window reading (five CT26
studies) and frozen/g12c_tumor_marks.tsv (the Lewis lung study).
Usage (from the vault root): final_assignments.py <out.tsv>
"""
import collections
import csv
import sys

CT26 = {"PRJNA1176460", "PRJNA627790", "PRJNA801871", "PRJNA1226636", "PRJNA1129022"}
LEWIS = {"PRJNA862743"}
sixteen = {r["study"]: r["what_it_is"] for r in csv.DictReader(open("frozen/lacking_sixteen.tsv", encoding="utf-8"), delimiter="\t")}
rows, seen = [], set()
for name, group in (("tumor_calls_240.csv", "eligible run"), ("tumor_calls_rest.csv", "sorted cells or other tissue")):
    for r in csv.DictReader(open("frozen/case-counts/" + name)):
        if r["study"] in seen:
            continue
        seen.add(r["study"])
        s, reg = r["study"], r["tumor"]
        final, ev, late = reg, "registered rule", "no"
        if s in CT26:
            final, late = "CT26 (BALB/c colon tumor)", "yes"
            ev = "Kras V8M and G12D together on every read spanning codons 8 to 13; three BALB/c Apc differences on every read"
        elif s in LEWIS:
            final, late = "Lewis lung carcinoma", "yes"
            ev = "Kras G12C without Trp53 R245L or the Nras c.33A>T change; carries the Lewis lung changes"
        elif s in sixteen:
            final, late = sixteen[s], "yes"
            ev = "Kras c.96 host letter, sample description, and the mutation panels of other lines (frozen/lacking_sixteen.tsv)"
        elif reg == "lacks, Kras not covered":
            final = "lacks the published MC38 mutations; Kras not read"
        elif reg in ("not readable", "no call"):
            final = "not assigned (too few covered sites)"
        rows.append([s, r["run"], r["deposited"], group, reg, final, ev, late, r["published_panel_sites"]])
with open(sys.argv[1], "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["study", "run", "deposited", "set", "registered_call", "final_assignment", "evidence", "assigned_after_registration", "published_MC38_sites_mutant/covered"])
    w.writerows(rows)
c = collections.Counter(r[5] for r in rows)
mut, cov = collections.Counter(), collections.Counter()
for r in rows:
    if "/" in r[8]:
        a, b = r[8].split("/")
        mut[r[5]] += int(a)
        cov[r[5]] += int(b)
print("studies", len(rows))
print("studies  final assignment  |  published MC38 mutation sites: mutant / covered, summed over the studies")
for k, v in sorted(c.items(), key=lambda kv: -kv[1]):
    print("%4d  %s  |  %d / %d%s" % (v, k, mut[k], cov[k], "  (%.1f%%)" % (100.0 * mut[k] / cov[k]) if cov[k] else ""))
