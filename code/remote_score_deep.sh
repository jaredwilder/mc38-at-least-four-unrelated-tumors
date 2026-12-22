#!/bin/bash
# fold the deeper driver reads of the 17 "Kras not covered" studies into the 240-study tumor calls.
# Panel calls stay the frozen 6,000,000-spot ones; only the nine driver positions of those runs use the deeper reads.
cd /srv/c290
for r in $(cat sel/deep_runs.txt); do cat counts_deep/$r.meta 2>/dev/null | cut -c1-70 || echo "$r NOT READ"; done
ls counts_deep/*.meta | sed 's#counts_deep/##;s#.meta##' > sel/deep_done.txt
SITES="Kras:34:T Kras:37:C Trp53:725:T Trp53:734:T Trp53:508:T Trp53:533:C Trp53:788:T Apc:556:T Ptpn11:1520:T"
python3 -u code/driver_sites.py panels/driver_kmers.tsv counts_deep sel/deep_done.txt out/sites9_deep.tsv $SITES
python3 -u -c '
import csv
deep={}
for r in csv.DictReader(open("/srv/c290/out/sites9_deep.tsv"),delimiter="\t"): deep.setdefault(r["run"],[]).append(r)
for b in ("b1","b2","b3"):
    rows=list(csv.DictReader(open("/srv/c290/out/sites9_%s.tsv"%b),delimiter="\t"))
    runs=[]
    for r in rows:
        if r["run"] not in runs: runs.append(r["run"])
    w=csv.writer(open("/srv/c290/out/sites9_%s_deep.tsv"%b,"w",newline=""),delimiter="\t",lineterminator="\n")
    w.writerow(["run","gene","cds_pos","alt","mut","ref"]); n=0
    for run in runs:
        src=deep.get(run) or [r for r in rows if r["run"]==run]; n+= run in deep
        for r in src: w.writerow([r["run"],r["gene"],r["cds_pos"],r["alt"],r["mut"],r["ref"]])
    print(b,"runs",len(runs),"replaced by deeper reads",n)
'
python3 -u code/tumor_calls_all.py out/tumor_calls_240.csv out/studies_first80_fulldepth.csv:out/sites9_b1_deep.tsv out/studies_81_160.csv:out/sites9_b2_deep.tsv out/studies_161_240.csv:out/sites9_b3_deep.tsv
sha256sum out/tumor_calls_240.csv
echo DEEP_SCORED
