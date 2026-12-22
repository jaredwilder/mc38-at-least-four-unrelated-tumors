"""Conjecture 290: the same reader on a second line. 40 public RNA-seq studies whose own sample text names CT26,
one run each by the MC38 selection rules (code/remote_queue_ct26.sh), read at Kras codons 8 to 13 as one window.
Pass line written before reading: a study is CT26 when the window carries V8M + G12D at 2 or more reads and 10% or
more of 8 or more window reads.
Usage (from the vault root): ct26_pilot.py > frozen/ct26_pilot_summary.txt   (also writes frozen/ct26_pilot.tsv)
"""
import collections
import csv

H = {r["run"]: r for r in csv.DictReader(open("frozen/kras_haplotypes_ct26.tsv"), delimiter="\t")}
S = collections.defaultdict(dict)
for r in csv.DictReader(open("frozen/ct26_pilot_sites.tsv"), delimiter="\t"):
    S[r["run"]][r["gene"] + ":" + r["cds_pos"]] = (int(r["mut"]), int(r["ref"]))
L = {r["run"]: r for r in csv.DictReader(open("frozen/study-lists/studies_ct26.tsv", encoding="utf-8"), delimiter="\t") if r.get("run")}
tally = collections.Counter()
with open("frozen/ct26_pilot.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["study", "run", "kras_window_reads", "reference", "V8M+G12D", "balbc_apc_sites_of_3", "call", "sample_text"])
    for run in sorted(H):
        h = H[run]
        n, pair = int(h["window_reads"]), int(h["V8M+G12D"])
        apc = [S[run].get(k, (0, 0)) for k in ("Apc:5738", "Apc:6420", "Apc:6879")]
        balb = sum(1 for m, rf in apc if m + rf >= 4 and m * 10 >= 9 * (m + rf))
        if n < 8:
            call = "Kras window under 8 reads"
        elif pair >= 2 and pair * 10 >= n:
            call = "CT26"
        else:
            call = "not CT26"
        tally[call] += 1
        w.writerow([L[run]["bioproject"], run, n, h["reference"], pair, balb, call, L[run]["text"][:160]])
print("CT26-labelled studies read: %d" % len(H))
for k in ("CT26", "not CT26", "Kras window under 8 reads"):
    print("  %-28s %d" % (k, tally[k]))
print("covered studies that are CT26: %d of %d" % (tally["CT26"], tally["CT26"] + tally["not CT26"]))
for r in csv.DictReader(open("frozen/ct26_pilot.tsv", encoding="utf-8"), delimiter="\t"):
    if r["call"] == "not CT26":
        print("not CT26: %s %s window %s reference %s; sample text: %s" % (r["study"], r["run"], r["kras_window_reads"], r["reference"], r["sample_text"][:90]))
