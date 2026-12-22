"""Conjecture 290: how much of each sample's Kras comes from tumor-line cells, from one letter.

The C57BL/6J reference genome has T at Kras coding position 96 (codon 32, silent). Every cultured sample of every
tumor line read in this test carries C there, on every read. Normal C57BL/6 tissue carries T. So in a sample taken
from a mouse, Kras reads with C come from the tumor line and reads with T come from the host animal.
This tool takes driver_sites.py counts at Kras:96:C from every kept-read folder, keeps the deepest reading of each
run, and reports per tumor call how many studies show the tumor letter at all.
  covered            8 or more Kras reads at the position
  tumor-line letter  2 or more reads with C
  host only          covered, and fewer than 2 reads with C
Usage: tumor_share.py <sites_c96_all.tsv> <out mc38.tsv> <out other.tsv>     (run from the vault root)
"""
import collections
import csv
import sys


def rows(p, d=","):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter=d))


best = {}
with open(sys.argv[1]) as f:
    for line in f:
        folder, run, gene, pos, alt, mut, ref = line.rstrip("\n").split("\t")
        if (gene, pos, alt) != ("Kras", "96", "C"):
            continue
        c, t = int(mut), int(ref)
        if c + t > sum(best.get(run, (0, 0, ""))[:2]) or run not in best:
            best[run] = (c, t, folder)
label, text = {}, {}
for name, pre in (("tumor_calls_240.csv", ""), ("tumor_calls_rest.csv", "sorted cells or other tissue: "), ("tumor_calls_dna.csv", "DNA study: ")):
    for r in rows("frozen/case-counts/" + name):
        label[r["run"]] = (r["study"], pre + r["tumor"])
for name in ("study_tumor_calls_240_papers.tsv", "study_tumor_calls_rest_papers.tsv"):
    for r in rows("frozen/" + name, "\t"):
        text.setdefault(r["run"], r["sample_text"])
other = {}
for name in ("studies_first80_fulldepth.csv", "studies_81_160.csv"):
    for r in rows("frozen/case-counts/" + name):
        if r["line"] == "b16f10" and r["run"]:
            other[r["run"]] = (r["study"], "B16-F10 control")
for run, what in (("SRR40228064", "normal C57BL/6 tissue"), ("SRR40081357", "normal C57BL/6 tissue"), ("SRR41108495", "CT26 control"),
                  ("SRR41149054", "CT26 control"), ("SRR42206495", "CT26 control"), ("SRR41352596", "4T1 control"), ("SRR41957868", "4T1 control")):
    other[run] = ("", what)


def write(path, table, with_text):
    tally = collections.defaultdict(collections.Counter)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["study", "run", "call", "kras_c96_C_reads", "kras_c96_T_reads", "tumor_line_share"] + (["sample_text"] if with_text else []))
        for run, (study, call) in sorted(table.items(), key=lambda kv: (kv[1][1], kv[1][0], kv[0])):
            if run not in best:
                tally[call]["no kept reads"] += 1
                continue
            c, t, _ = best[run]
            share = "%.2f" % (c / (c + t)) if c + t >= 8 else ""
            w.writerow([study, run, call, c, t, share] + ([text.get(run, "")[:160]] if with_text else []))
            k = tally[call]
            k["runs"] += 1
            if c + t >= 8:
                k["covered"] += 1
                k["tumor letter"] += c >= 2
                k["host only"] += c < 2
                k["tumor letter only"] += c >= 2 and t == 0
    return tally


t1, t2 = write(sys.argv[2], label, True), write(sys.argv[3], other, False)
print("Kras coding 96: C is the letter of every tumor line read here, T is the C57BL/6J reference letter (code/tumor_share.py)")
print("covered = 8 or more reads; tumor-line letter = 2 or more reads with C; host only = covered with fewer than 2")
print()
print("call\truns\tcovered\twith the tumor-line letter\ttumor-line letter on every read\thost only")
for tally in (t2, t1):
    for call in sorted(tally):
        k = tally[call]
        print("%s\t%d\t%d\t%d\t%d\t%d" % (call, k["runs"], k["covered"], k["tumor letter"], k["tumor letter only"], k["host only"]))
