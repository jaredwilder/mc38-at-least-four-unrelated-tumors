"""Conjecture 290, second test: one row per MC38-labelled study with its published-panel counts and its read counts at
Kras coding position 34 (reference and G to T = G12C). Input for arena/mc38_kras_g12c_adapter.py.
Usage: build_kras_table.py <studies csv from score_runs.py> <driver_sites.tsv> <out.csv>"""
import csv
import sys

kras = {}
for r in csv.DictReader(open(sys.argv[2]), delimiter="\t"):
    if r["gene"] == "Kras" and r["cds_pos"] == "34" and r["alt"] == "T":
        kras[r["run"]] = (int(r["mut"]) + int(r["ref"]), int(r["mut"]))
n = 0
with open(sys.argv[3], "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["study", "run", "panel_assessable_sites", "panel_mutant_sites", "kras_reads", "kras_mutant_reads"])
    for r in csv.DictReader(open(sys.argv[1])):
        if r["line"] != "mc38" or r["status"] == "run_not_read" or r["run"] not in kras:
            continue
        w.writerow([r["study"], r["run"], r["assessable_sites"], r["mutant_sites"], kras[r["run"]][0], kras[r["run"]][1]])
        n += 1
print("rows", n)
