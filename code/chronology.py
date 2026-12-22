"""Conjecture 290: one dated list of what was registered and what had been read, in time order.

Sources: the registration time of each claim and the time its result was signed (frozen/signed/loop_*.json, the
server's records), the sha256 of the registered text carried INSIDE each signed result (prereg_sha256), and the
file times on the analysis server (frozen/server_file_times.tsv, written by code/remote_file_times.sh).
Then the orderings the manuscript relies on are tested one by one and printed PASS or FAIL.
Usage (from the vault root): chronology.py <out.tsv> > summary.txt
"""
import csv
import glob
import json
import sys

KIND = {"hyp_c4b12a1c5d11": ("REGISTERED BEFORE THE DATA", "main claim: MC38 studies lack their published mutations more often than B16-F10 studies, minimum difference 0.20"),
        "hyp_78a95e912f49": ("registered after its table was scored", "same rule and minimum as hyp_c4b12a1c5d11, applied to studies 1 to 80 re-read at full depth"),
        "hyp_4d38b1386f9b": ("REGISTERED BEFORE THE DATA", "Kras G12C is more frequent in studies lacking the published mutations, minimum difference 0.30; tested on studies 81 to 160"),
        "hyp_7960f2723e8a": ("REGISTERED BEFORE THE DATA", "the same Kras G12C claim in DNA studies; not testable, no DNA study is the KRAS G12C tumor"),
        "hyp_9eaa4ecd19e9": ("registered after its table was scored", "same rule and minimum as hyp_c4b12a1c5d11, applied to studies 81 to 160"),
        "hyp_23abb6237754": ("registered after its table was scored", "same rule and minimum as hyp_4d38b1386f9b, applied to studies 161 to 240, whose runs were first downloaded after hyp_4d38b1386f9b was registered")}
events, reg, signed = [], {}, {}
for f in sorted(glob.glob("frozen/signed/loop_*.json")):
    d = json.load(open(f, encoding="utf-8"))
    r = d["registration"]
    h = r["hypothesis_id"]
    sr = d.get("signed_result") or {}
    sha = sr.get("prereg_sha256") or r.get("prereg_sha256", "")
    est = sr.get("estimate")
    reg[h], signed[h] = r["registered_utc"], d["finished_utc"]
    events.append((r["registered_utc"], "claim registered: %s" % h, "%s. %s. sha256 of the registered text %s" % (KIND[h][0], KIND[h][1], sha)))
    events.append((d["finished_utc"], "result signed: %s" % h, ("estimate %.3f, %s" % (float(est), d.get("served") or d.get("state"))) if est is not None else str(d.get("state"))))
ft = {}
for r in csv.DictReader(open("frozen/server_file_times.tsv", encoding="utf-8"), delimiter="\t"):
    ft[r["event"]] = r["utc"]
    events.append((r["utc"], r["event"], r["detail"]))
events.sort()
with open(sys.argv[1], "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["utc", "event", "detail"])
    w.writerows(events)

TESTS = [
    ("the main claim was registered before the mutation panels were built", reg["hyp_c4b12a1c5d11"], ft["mutation panels built"]),
    ("the main claim was registered before the study lists were written", reg["hyp_c4b12a1c5d11"], ft["study lists written"]),
    ("the main claim was registered before any MC38 run was counted", reg["hyp_c4b12a1c5d11"], ft["MC38 studies 1 to 80: first run counted"]),
    ("Kras G12C was seen in studies 1 to 80 before the Kras claim was registered (it is the discovery set)", ft["driver scan written: studies 1 to 80 (where Kras G12C was first seen)"], reg["hyp_4d38b1386f9b"]),
    ("the Kras claim was registered before the last run of studies 81 to 160 was counted", reg["hyp_4d38b1386f9b"], ft["MC38 studies 81 to 160: last run counted"]),
    ("the Kras claim was registered before any table of studies 81 to 160 existed", reg["hyp_4d38b1386f9b"], ft["table scored: studies 81 to 160"]),
    ("the Kras claim was registered before the Kras table of studies 81 to 160 existed", reg["hyp_4d38b1386f9b"], ft["Kras table written: studies 81 to 160"]),
    ("the Kras claim was registered before any run of studies 161 to 240 was counted", reg["hyp_4d38b1386f9b"], ft["MC38 studies 161 to 240: first run counted"]),
    ("the main claim was registered before any run of studies 81 to 160 was counted", reg["hyp_c4b12a1c5d11"], ft["MC38 studies 81 to 160: first run counted"]),
    ("the DNA claim was registered before any DNA run was counted", reg["hyp_7960f2723e8a"], ft["MC38 DNA studies: first run counted"]),
]
fails = 0
print("Orderings the manuscript relies on (earlier time, later time)")
for what, a, b in TESTS:
    ok = a < b
    fails += not ok
    print("%s  %s  (%s, %s)" % ("PASS" if ok else "FAIL", what, a, b))
head = sum(1 for r in csv.DictReader(open("frozen/server_file_times.tsv", encoding="utf-8"), delimiter="\t") if r["event"] == "MC38 studies 81 to 160: first run counted" and r["utc"] < reg["hyp_4d38b1386f9b"])
print("NOTE  downloading of studies 81 to 160 began at %s, before the Kras claim was registered at %s; the first table of those studies was written at %s" % (
    ft["MC38 studies 81 to 160: first run counted"], reg["hyp_4d38b1386f9b"], ft["table scored: studies 81 to 160"]))
print("%d orderings, %d PASS, %d FAIL" % (len(TESTS), len(TESTS) - fails, fails))
sys.exit(1 if fails else 0)
