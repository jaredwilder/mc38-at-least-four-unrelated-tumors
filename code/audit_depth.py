"""Conjecture 290: check every counted run delivered the reads it should have.

Expected spots = min(spots asked, the run's total spots in the SRA listing). A run read from the European mirror must
have delivered that many reads from EACH of its files; a run read with fastq-dump must report that many spots.
Prints the short runs (one per line) to <out>, and a summary.
Usage: audit_depth.py <counts dir> <final_studies_mc38.tsv> <final_studies_b16f10.tsv> <first> <last> <out.txt>
"""
import csv
import sys
from pathlib import Path

counts, first, last, out = Path(sys.argv[1]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
short, ok, missing = [], 0, []
for path in sys.argv[2:4]:
    rows = [r for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t") if r["run"]][first - 1:last]
    for r in rows:
        m = counts / (r["run"] + ".meta")
        if not m.exists():
            missing.append(r["run"])
            continue
        kv = dict(x.split("=", 1) for x in m.read_text().split() if "=" in x)
        asked = int(kv.get("spots_asked", 6000000))
        want = min(asked, int(r["spots"]))
        if kv.get("source") == "ena":
            got = int(kv["read_lines"]) / int(kv["files"])
        else:
            got = int(kv["reads"])
        if got < want * 0.999:
            short.append((r["run"], kv.get("source", "sra"), int(got), want))
        else:
            ok += 1
open(out, "w").write("".join(s[0] + "\n" for s in short))
print("full depth", ok, "short", len(short), "not counted", len(missing))
for s in short:
    print("  short", *s)
print("  missing", " ".join(missing))
