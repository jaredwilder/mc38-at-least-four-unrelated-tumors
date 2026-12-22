"""Conjecture 290 check: is the KRAS G12C tumor Lewis lung carcinoma under the wrong name?
Lewis lung carcinoma carries Kras G12C, Nras Q61H and Trp53 R334P (He, Sun, Pan 2024, Sci Rep 14:100, Table 3).
For every counted run this reads Nras c.183A>T (Q61H) and Trp53 c.1001G>C (R334P) from the table made by
driver_sites.py and groups the runs by their tumor call. Same call rule as everywhere else:
covered = 8 or more reads at the position; carried = 2 or more mutant reads and at least 10% of the reads.
Usage: lewis_check.py <sites_lewis_all.tsv> <out.txt> <tumor_calls.csv> [<tumor_calls2.csv> ...]"""
import csv
import sys
from collections import defaultdict

sites = defaultdict(dict)
for r in csv.DictReader(open(sys.argv[1], encoding="utf-8"), delimiter="\t"):
    key, new = (r["gene"], r["cds_pos"]), (int(r["mut"]), int(r["ref"]))
    old = sites[r["run"]].get(key, (0, 0))
    if sum(new) >= sum(old):  # a run read more than once: keep its deepest reading
        sites[r["run"]][key] = new

call = {}
study = {}
for path in sys.argv[3:]:
    for r in csv.DictReader(open(path, encoding="utf-8")):
        call[r["run"]] = r["tumor"]
        study[r["run"]] = r["study"]


def state(run, key):
    m, f = sites[run].get(key, (0, 0))
    if m + f < 8:
        return "thin", m, f
    return ("carried" if m >= 2 and m >= 0.1 * (m + f) else "normal"), m, f


Q61H, R334P, G12C, R245L = ("Nras", "183"), ("Trp53", "1001"), ("Kras", "34"), ("Trp53", "734")
tab = defaultdict(lambda: defaultdict(int))
hits = []
for run in sorted(sites):
    grp = call.get(run, "not an MC38 study in the call tables (control line or set-aside run)")
    q, r3 = state(run, Q61H), state(run, R334P)
    tab[grp]["runs"] += 1
    for name, s in (("Q61H", q), ("R334P", r3)):
        if s[0] != "thin":
            tab[grp][name + " covered"] += 1
        if s[0] == "carried":
            tab[grp][name + " carried"] += 1
    if q[0] == "carried" or r3[0] == "carried":
        g, t = state(run, G12C), state(run, R245L)
        hits.append((grp, study.get(run, ""), run, "%d/%d" % (q[1], q[1] + q[2]), "%d/%d" % (r3[1], r3[1] + r3[2]),
                     "%d/%d" % (g[1], g[1] + g[2]), "%d/%d" % (t[1], t[1] + t[2])))

out = open(sys.argv[2], "w", encoding="utf-8", newline="\n")
out.write("Lewis lung carcinoma markers (Nras Q61H, Trp53 R334P) by tumor call; mutant reads / reads\n\n")
out.write("tumor call\truns\tNras Q61H carried / covered\tTrp53 R334P carried / covered\n")
for grp in sorted(tab):
    t = tab[grp]
    out.write("%s\t%d\t%d/%d\t%d/%d\n" % (grp, t["runs"], t["Q61H carried"], t["Q61H covered"], t["R334P carried"],
                                         t["R334P covered"]))
out.write("\nRuns carrying either marker\n")
out.write("tumor call\tstudy\trun\tNras Q61H\tTrp53 R334P\tKras G12C\tTrp53 R245L\n")
for h in sorted(hits):
    out.write("\t".join(h) + "\n")
out.close()
print(open(sys.argv[2], encoding="utf-8").read())
