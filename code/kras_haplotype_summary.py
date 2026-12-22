"""Conjecture 290: join the Kras codon 8 to 13 window counts (kras_haplotypes.py) with the frozen tumor calls.

Writes two tables (MC38-labelled runs, B16-F10 control runs) and prints the summary: how the second reading of Kras
agrees with each tumor call, and which runs carry the CT26 form (Kras V8M + G12D on one read).
Usage: kras_haplotype_summary.py <kras_haplotypes.tsv> <out mc38.tsv> <out b16f10.tsv> [<controls.tsv> <control sites.tsv>]
Run from the vault root; reads frozen/case-counts/.
"""
import collections
import csv
import sys
from pathlib import Path

CC = Path("frozen/case-counts")
FORMS = ["reference", "G12C", "G13R", "V8M+G12D", "V8M alone", "G12D alone"]


def rows(p, d=","):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter=d))


hap = {r["run"]: r for r in rows(sys.argv[1], "\t")}
label = {}
for name, pre in (("tumor_calls_240.csv", ""), ("tumor_calls_rest.csv", ""), ("tumor_calls_dna.csv", "DNA study: ")):
    for r in rows(CC / name):
        label[r["run"]] = (r["study"], pre + r["tumor"])
b16 = {}
for name in ("studies_first80_fulldepth.csv", "studies_81_160.csv"):
    for r in rows(CC / name):
        if r["line"] == "b16f10" and r["run"]:
            b16[r["run"]] = (r["study"], "B16-F10 control")


def write(path, table):
    tally = collections.defaultdict(collections.Counter)
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["study", "run", "tumor_call", "window_reads"] + FORMS + ["other_single_changes", "carried"])
        for run, (study, call) in sorted(table.items(), key=lambda kv: (kv[1][1], kv[1][0])):
            h = hap.get(run)
            if h is None:
                tally[call]["no kept reads"] += 1
                continue
            w.writerow([study, run, call, h["window_reads"]] + [h[k] for k in FORMS] + [h["other_single_changes"], h["carried"]])
            t = tally[call]
            t["runs"] += 1
            if int(h["window_reads"]) >= 8:
                t["covered"] += 1
                t[h["carried"] or "reference only"] += 1
    return tally


t1, t2 = write(sys.argv[2], label), write(sys.argv[3], b16)
print("Kras coding 20 to 50 read as one 31-letter window (code/kras_haplotypes.py)")
print("covered = 8 or more window reads; carried = 2 or more reads and 10% or more of the window reads")
print()
print("tumor call\truns\tcovered\treference only\tG12C\tG13R\tV8M+G12D (the CT26 form)")
for tally in (t1, t2):
    for call in sorted(tally):
        t = tally[call]
        print("%s\t%d\t%d\t%d\t%d\t%d\t%d" % (call, t["runs"], t["covered"], t["reference only"], t["G12C"], t["G13R"], t["V8M+G12D"]))
print()
print("Runs carrying the CT26 form")
print("study\trun\ttumor call in the frozen table\twindow reads\treference\tV8M+G12D")
for run, (study, call) in sorted({**label, **b16}.items(), key=lambda kv: kv[1]):
    h = hap.get(run)
    if h and "V8M+G12D" in h["carried"].split(";"):
        print("%s\t%s\t%s\t%s\t%s\t%s" % (study, run, call, h["window_reads"], h["reference"], h["V8M+G12D"]))
print()
print("Runs with CT26-form reads below the rule (fewer than 8 window reads, or under 10%)")
for run, (study, call) in sorted({**label, **b16}.items(), key=lambda kv: kv[1]):
    h = hap.get(run)
    if h and int(h["V8M+G12D"]) > 0 and "V8M+G12D" not in h["carried"].split(";"):
        print("%s\t%s\t%s\t%s\t%s\t%s" % (study, run, call, h["window_reads"], h["reference"], h["V8M+G12D"]))
if len(sys.argv) > 5:
    sites = collections.defaultdict(dict)
    for r in rows(sys.argv[5], "\t"):
        sites[r["run"]]["%s:%s:%s" % (r["gene"], r["cds_pos"], r["alt"])] = "%s/%d" % (r["mut"], int(r["mut"]) + int(r["ref"]))
    keys = sorted({k for v in sites.values() for k in v})
    print()
    print("Positive controls: public runs whose own text names CT26 or 4T1 (both BALB/c), read the same way")
    named = {"SRR41108495": "CT26", "SRR41149054": "CT26", "SRR42206495": "CT26", "SRR41352596": "4T1", "SRR41957868": "4T1"}
    print("run\tline named in its text\twindow reads\treference\tV8M+G12D\t" + "\t".join(k + " mutant/reads" for k in keys))
    for r in rows(sys.argv[4], "\t"):
        print("%s\t%s\t%s\t%s\t%s\t%s" % (r["run"], named.get(r["run"], ""), r["window_reads"], r["reference"], r["V8M+G12D"], "\t".join(sites[r["run"]].get(k, "0/0") for k in keys)))
