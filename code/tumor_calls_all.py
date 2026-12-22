"""Conjecture 290: one tumor call per MC38-labelled study, all batches, from the frozen tables.

Rules (the first two are the registered ones; the third was added after the open scan of batch three showed a
recurrent Kras G13R set, and is applied to every batch the same way):
  published MC38     carries the published MC38 mutations (mutant allele at 10%+ of assessable Yadav 2014 sites)
  KRAS G12C tumor    lacks them and carries Kras G12C (coding 34 G>T)
  KRAS G13R tumor    lacks them and carries Kras G13R (coding 37 G>C)
  APC Q186* tumor    lacks them and carries Trp53 G263V (coding 788 G>T) or Apc Q186* (coding 556 C>T); added after
                     the two studies the conjecture names as its fourth tumor were found to share both changes
  lacks, Kras normal lacks them, 8+ reads at both Kras positions, neither change
  lacks, Kras not covered
  not readable       fewer than 5 assessable panel sites
A change is carried at 2+ mutant reads and 10%+ of 8+ reads at the position.
Usage: tumor_calls_all.py <out.csv> <studies csv>:<driver_sites tsv> [...]
"""
import collections
import csv
import sys


def carried(mut, ref):
    return mut + ref >= 8 and mut >= 2 and mut * 10 >= mut + ref


rows, tally, by_year = [], collections.Counter(), collections.defaultdict(collections.Counter)
marks = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0]))
for pair in sys.argv[2:]:
    studies, sites = pair.split(":")
    d = collections.defaultdict(dict)
    for r in csv.DictReader(open(sites), delimiter="\t"):
        d[r["run"]]["%s:%s:%s" % (r["gene"], r["cds_pos"], r["alt"])] = (int(r["mut"]), int(r["ref"]))
    for r in csv.DictReader(open(studies)):
        if r["line"] != "mc38":
            continue
        a, m = int(r["assessable_sites"]), int(r["mutant_sites"])
        s = d.get(r["run"], {})
        g12c, g13r = s.get("Kras:34:T", (0, 0)), s.get("Kras:37:C", (0, 0))
        g263v, q186 = s.get("Trp53:788:T", (0, 0)), s.get("Apc:556:T", (0, 0))
        if a < 5:
            call = "not readable"
        elif m * 10 >= a:
            call = "published MC38"
        elif carried(*g12c):
            call = "KRAS G12C tumor"
        elif carried(*g13r):
            call = "KRAS G13R tumor"
        elif carried(*g263v) or carried(*q186):
            call = "APC Q186* tumor"
        elif sum(g12c) >= 8 and sum(g13r) >= 8:
            call = "lacks, Kras normal"
        else:
            call = "lacks, Kras not covered"
        tally[call] += 1
        by_year[r["published"][:4]][call] += 1
        for k, (mu, re_) in s.items():
            if mu + re_ >= 8:
                marks[call][k][1] += 1
                marks[call][k][0] += carried(mu, re_)
        rows.append([r["study"], r["run"], r["published"], call, "%d/%d" % (m, a)] + ["%d/%d" % (s.get(k, (0, 0))[0], sum(s.get(k, (0, 0)))) for k in sorted({k for v in d.values() for k in v})])
keys = sorted({k for v in marks.values() for k in v})
with open(sys.argv[1], "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["study", "run", "deposited", "tumor", "published_panel_sites"] + [k + " mutant/reads" for k in keys])
    w.writerows(rows)
print("studies", len(rows))
for k, v in tally.most_common():
    print("  %-26s %d" % (k, v))
print("change carried / studies covered, by tumor call")
for call in ("published MC38", "KRAS G12C tumor", "KRAS G13R tumor", "APC Q186* tumor", "lacks, Kras normal"):
    print("  %-20s" % call, "  ".join("%s %d/%d" % (k, *marks[call][k]) for k in keys))
print("by deposit year (published MC38 / KRAS G12C / KRAS G13R / APC Q186* / other lacking)")
for y in sorted(by_year):
    c = by_year[y]
    print("  %s  %d / %d / %d / %d / %d" % (y, c["published MC38"], c["KRAS G12C tumor"], c["KRAS G13R tumor"], c["APC Q186* tumor"], c["lacks, Kras normal"] + c["lacks, Kras not covered"]))
