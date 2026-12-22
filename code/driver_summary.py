"""Conjecture 290: named driver changes by group, from driver_sites.py output.
A study counts at a position when it has at least 8 reads there; it carries the change with at least 2 mutant reads
and at least 10% of the reads. Group: lacking / carrying the published MC38 panel (main-test rule).
Usage: driver_summary.py <studies csv> <driver_sites.tsv> [<driver_sites2.tsv> ...]"""
import csv
import sys

group = {}
for r in csv.DictReader(open(sys.argv[1])):
    if r["line"] == "mc38" and r["status"] == "ok":
        group[r["run"]] = "lacking" if int(r["mutant_sites"]) * 10 < int(r["assessable_sites"]) else "carrying"
tab, per_run = {}, {}
for path in sys.argv[2:]:
    for r in csv.DictReader(open(path), delimiter="\t"):
        g = group.get(r["run"])
        if not g:
            continue
        mut, ref = int(r["mut"]), int(r["ref"])
        if mut + ref < 8:
            continue
        key = "%s c.%s>%s" % (r["gene"], r["cds_pos"], r["alt"])
        t = tab.setdefault(key, {"lacking": [0, 0], "carrying": [0, 0]})
        has = mut >= 2 and mut * 10 >= mut + ref
        t[g][1] += 1
        t[g][0] += has
        per_run.setdefault(r["run"], {})[key] = has
for key in sorted(tab):
    print("%-18s lacking %d/%d   carrying %d/%d" % (key, *tab[key]["lacking"], *tab[key]["carrying"]))
# lacking studies covered at both Kras c.34 and Trp53 c.734: how many carry both, one, neither
both = [(v.get("Kras c.34>T"), v.get("Trp53 c.734>T")) for run, v in per_run.items() if group[run] == "lacking" and "Kras c.34>T" in v and "Trp53 c.734>T" in v]
print("lacking studies covered at both Kras G12C and Trp53 R245L:", len(both), "carry both", sum(1 for a, b in both if a and b), "one", sum(1 for a, b in both if a != b), "neither", sum(1 for a, b in both if not a and not b))
