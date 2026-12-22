#!/bin/bash
# score MC38 studies 161-240 (forensic pass, MC38 only) and print the driver summary
cd /srv/c290
python3 -u -c '
import csv
rows=[r for r in csv.reader(open("/srv/c290/sel/final_studies_mc38.tsv",encoding="utf-8"),delimiter="\t")]
head,body=rows[0],[r for r in rows[1:] if r[5]]
w=csv.writer(open("/srv/c290/sel/final_studies_mc38_161_240.tsv","w",newline="",encoding="utf-8"),delimiter="\t",lineterminator="\n")
w.writerow(head); w.writerows(body[160:]); print("mc38 rows",len(body[160:]))
w=csv.writer(open("/srv/c290/sel/empty_b16.tsv","w",newline="",encoding="utf-8"),delimiter="\t",lineterminator="\n")
w.writerow(head)
'
python3 -u code/audit_depth.py counts sel/final_studies_mc38_161_240.tsv sel/empty_b16.tsv 1 80 sel/short3.txt | cut -c1-90
python3 -u code/score_runs.py panels counts sel/final_studies_mc38_161_240.tsv sel/empty_b16.tsv 80 out/studies_161_240.csv
sha256sum out/studies_161_240.csv
SITES="Kras:34:T Trp53:734:T Trp53:725:T Ptpn11:1520:T"
python3 -u code/driver_sites.py panels/driver_kmers.tsv counts sel/mc38_b3.txt out/driver_sites_b3.tsv $SITES
python3 -u code/driver_summary.py out/studies_161_240.csv out/driver_sites_b3.tsv
python3 -u code/driver_calls.py panels/driver_kmers.tsv counts sel/mc38_b3.txt out/driver_calls_b3.tsv > log/drvcalls_b3.log 2>&1
python3 -u code/driver_table.py out/studies_161_240.csv out/driver_calls_b3.tsv 4
echo SCORE3_DONE
