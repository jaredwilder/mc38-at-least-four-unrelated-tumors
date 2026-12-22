"""Conjecture 290: driver-gene changes by group. Group of a study comes from the main test table:
lacking = mutant allele at fewer than 10% of assessable published MC38 sites; carrying = the rest (5+ assessable).
Prints every change called in 3 or more studies, with how many lacking and carrying studies carry it.
Usage: driver_table.py <studies csv> <driver_calls.tsv> [min studies]"""
import csv
import sys

group = {}
for r in csv.DictReader(open(sys.argv[1])):
    if r["line"] == "mc38" and r["status"] == "ok":
        group[r["run"]] = "lacking" if int(r["mutant_sites"]) * 10 < int(r["assessable_sites"]) else "carrying"
minn = int(sys.argv[3]) if len(sys.argv) > 3 else 3
runs_with_reads = set(l.split("\t")[0] for l in open(sys.argv[2] + ".covered.tsv").read().splitlines()[1:])
n = {g: sum(1 for r in runs_with_reads if group.get(r) == g) for g in ("lacking", "carrying")}
print("studies with driver reads:", n, "ungrouped", sum(1 for r in runs_with_reads if r not in group))
calls = {}
for r in csv.DictReader(open(sys.argv[2]), delimiter="\t"):
    g = group.get(r["run"])
    if g:
        calls.setdefault((r["gene"], int(r["cds_pos"]), r["ref"], r["alt"], r["aa_change"]), {"lacking": 0, "carrying": 0})[g] += 1
print("gene\tcds_pos\tchange\taa\tlacking\tcarrying")
for k, v in sorted(calls.items(), key=lambda kv: -(kv[1]["lacking"] + kv[1]["carrying"])):
    if v["lacking"] + v["carrying"] >= minn:
        print("%s\t%d\t%s>%s\t%s\t%d/%d\t%d/%d" % (k[0], k[1], k[2], k[3], k[4], v["lacking"], n["lacking"], v["carrying"], n["carrying"]))
