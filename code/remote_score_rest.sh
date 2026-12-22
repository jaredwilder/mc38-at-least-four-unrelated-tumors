#!/bin/bash
# the MC38 studies without an eligible run: positive-evidence tumor calls only (rule in select_rest.py)
cd /srv/c290
python3 -u -c '
import csv
head=["order","bioproject","sha256","runs","eligible_runs","run","spots","layout","published","center","text"]
w=csv.writer(open("/srv/c290/sel/empty_b16.tsv","w",newline="",encoding="utf-8"),delimiter="\t",lineterminator="\n"); w.writerow(head)
'
python3 -u code/audit_depth.py counts sel/final_studies_mc38_rest.tsv sel/empty_b16.tsv 1 200 sel/short_rest.txt | cut -c1-90
python3 -u code/score_runs.py panels counts sel/final_studies_mc38_rest.tsv sel/empty_b16.tsv 200 out/studies_rest.csv
SITES="Kras:34:T Kras:37:C Trp53:725:T Trp53:734:T Trp53:508:T Trp53:533:C Trp53:788:T Apc:556:T Ptpn11:1520:T"
python3 -u code/driver_sites.py panels/driver_kmers.tsv counts sel/mc38_rest.txt out/sites9_rest.tsv $SITES
python3 -u code/tumor_calls_all.py out/tumor_calls_rest_raw.csv out/studies_rest.csv:out/sites9_rest.tsv > log/rest_raw.log 2>&1
python3 -u -c '
import csv, collections
rows=list(csv.DictReader(open("/srv/c290/out/tumor_calls_rest_raw.csv")))
POS=("published MC38","KRAS G12C tumor","KRAS G13R tumor","APC Q186* tumor")
t=collections.Counter(); y=collections.defaultdict(collections.Counter)
for r in rows:
    r["tumor"]=r["tumor"] if r["tumor"] in POS else "no call"
    t[r["tumor"]]+=1; y[r["deposited"][:4]][r["tumor"]]+=1
w=csv.DictWriter(open("/srv/c290/out/tumor_calls_rest.csv","w",newline=""),fieldnames=list(rows[0].keys()),lineterminator="\n"); w.writeheader(); w.writerows(rows)
print("studies read",len(rows))
for k,v in t.most_common(): print("  %-18s %d"%(k,v))
print("by deposit year (published MC38 / KRAS G12C / KRAS G13R / APC Q186*)")
for k in sorted(y): print("  ",k,y[k]["published MC38"],"/",y[k]["KRAS G12C tumor"],"/",y[k]["KRAS G13R tumor"],"/",y[k]["APC Q186* tumor"])
'
sha256sum out/tumor_calls_rest.csv
echo REST_SCORED
