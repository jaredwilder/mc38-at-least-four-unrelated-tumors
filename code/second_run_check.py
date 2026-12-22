"""Conjecture 290: does a second run from the same study give the same tumor?

Inputs: frozen/second_runs.tsv (study, the call on its first run, the second run chosen by select_second_runs.py),
the second runs' panel calls (panel_sites.py calls) and their Kras window reading (kras_haplotypes.py).
The second run is called by the same rules as the first:
  published MC38    mutant allele at 10% or more of covered published sites (5 or more covered)
  KRAS G12C tumor   under 10%, and Kras G12C at 2 or more reads and 10% or more of 8 or more window reads
  otherwise         no call, with the reason
Usage (from the vault root): second_run_check.py <panel calls.tsv> <kras window.tsv> <out.tsv> > summary.txt
"""
import collections
import csv
import sys

panel = {r["run"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
kras = {r["run"]: r for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
out_rows, tally = [], collections.Counter()
for r in csv.DictReader(open("frozen/second_runs.tsv", encoding="utf-8"), delimiter="\t"):
    run, first = r["second_run"], r["tumor_call_first_run"]
    p, k = panel.get(run), kras.get(run)
    cov, mut, pc = (p["covered_sites"], p["mutant_sites"], p["call"]) if p else ("0", "0", "not read")
    win, g12c = (int(k["window_reads"]), int(k["G12C"])) if k else (0, 0)
    has_g12c = win >= 8 and g12c >= 2 and g12c * 10 >= win
    if pc == "carries":
        second = "published MC38"
    elif pc == "lacks" and has_g12c:
        second = "KRAS G12C tumor"
    elif pc == "lacks":
        second = "no call: lacks the published mutations, Kras G12C not seen (%d of %d window reads)" % (g12c, win)
    else:
        second = "no call: " + pc
    verdict = "same tumor" if second == first else ("different tumor" if not second.startswith("no call") else "second run gives no call")
    tally[(first, verdict)] += 1
    out_rows.append([r["study"], first, r["first_run"], run, r["sample_name"], "%s/%s" % (mut, cov), "%d/%d" % (g12c, win), second, verdict])
with open(sys.argv[3], "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["study", "first_run_call", "first_run", "second_run", "second_run_sample", "second_run_published_MC38_sites_mutant/covered",
                "second_run_Kras_G12C_reads/window_reads", "second_run_call", "verdict"])
    w.writerows(out_rows)
print("studies with a second run read: %d" % len(out_rows))
for first in ("KRAS G12C tumor", "published MC38"):
    n = sum(v for (f, _), v in tally.items() if f == first)
    print("%s on the first run: %d studies; second run same tumor %d, different tumor %d, no call %d" % (
        first, n, tally[(first, "same tumor")], tally[(first, "different tumor")], tally[(first, "second run gives no call")]))
same = sum(v for (_, x), v in tally.items() if x == "same tumor")
diff = sum(v for (_, x), v in tally.items() if x == "different tumor")
print("second runs with a call: %d; same tumor as the first run: %d; different: %d" % (same + diff, same, diff))
for row in out_rows:
    if row[-1] != "same tumor":
        print("  %s  first %s | second run %s: sites %s, Kras G12C %s -> %s" % (row[0], row[1], row[3], row[5], row[6], row[7]))
