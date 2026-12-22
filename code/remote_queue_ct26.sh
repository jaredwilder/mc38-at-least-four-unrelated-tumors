#!/bin/bash
# Pilot audit of a second line with the same instrument: public RNA-seq studies whose own sample text names CT26.
# One run per study (the selector's rules), first 40 studies in sha256 order, Kras codons 8 to 13 read as one window.
cd /srv/c290
python3 -u -c '
import sys, re
sys.path.insert(0, "code")
import select_studies as s
from pathlib import Path
s.LINES["ct26"] = {"query": "(\"CT26\"[All Fields] OR \"CT-26\"[All Fields])", "name": re.compile(r"\bct[\s\-_]?26", re.I)}
s.main("ct26", Path("sel_ct26"))
' > log/ct26_select.log 2>&1
python3 -u -c '
import csv
rows=[r for r in csv.DictReader(open("sel_ct26/studies_ct26.tsv",encoding="utf-8"),delimiter="\t") if r.get("run")]
open("sel_ct26/ct26_runs.txt","w").write("\n".join(r["run"] for r in rows[:40])+"\n")
print("studies with an eligible run",len(rows))
' >> log/ct26_select.log 2>&1
export DRV=/srv/c290/panels/driver_seeds.txt OUT=counts_ct26
cat sel_ct26/ct26_runs.txt | xargs -P 10 -I{} code/count_run.sh {} 6000000 > log/xargs_ct26.log 2>&1
python3 -u code/kras_haplotypes.py panels/driver_kmers.tsv out/kras_haplotypes_ct26.tsv counts_ct26 > log/ct26_score.log 2>&1
python3 -u code/driver_sites.py panels/driver_kmers.tsv counts_ct26 sel_ct26/ct26_runs.txt out/sites_ct26_pilot.tsv Apc:5738:T Apc:6420:A Apc:6879:A Kras:96:C Kras:34:T >> log/ct26_score.log 2>&1
echo done > log/ct26.done
