#!/bin/bash
# score studies 81-160: depth audit, per-study table, three-way classes, Kras G12C table
cd /srv/c290
python3 -u code/audit_depth.py counts sel/final_studies_mc38.tsv sel/final_studies_b16f10.tsv 81 160 sel/short2.txt | cut -c1-80
for l in mc38 b16f10; do
  python3 -u -c '
import csv,sys
l=sys.argv[1]
rows=[r for r in csv.reader(open("/srv/c290/sel/final_studies_%s.tsv"%l,encoding="utf-8"),delimiter="\t")]
head,body=rows[0],[r for r in rows[1:] if r[5]]
w=csv.writer(open("/srv/c290/sel/final_studies_%s_81_160.tsv"%l,"w",newline="",encoding="utf-8"),delimiter="\t",lineterminator="\n")
w.writerow(head); w.writerows(body[80:160]); print(l,"rows",len(body[80:160]))
' $l
done
python3 -u code/score_runs.py panels counts sel/final_studies_mc38_81_160.tsv sel/final_studies_b16f10_81_160.tsv 80 out/studies_81_160.csv
sha256sum out/studies_81_160.csv
python3 -u code/three_way.py panels counts sel/final_studies_mc38_81_160.tsv 1 80 out/three_way_81_160.csv
awk -F"\t" 'NR>1{print $6}' sel/final_studies_mc38_81_160.tsv > sel/mc38_b2.txt
python3 -u code/driver_sites.py panels/driver_kmers.tsv counts sel/mc38_b2.txt out/driver_sites_b2.tsv Kras:34:T Trp53:734:T Trp53:725:T Ptpn11:1520:T
python3 -u code/build_kras_table.py out/studies_81_160.csv out/driver_sites_b2.tsv out/kras_81_160.csv
sha256sum out/kras_81_160.csv
python3 -u code/robustness.py out/studies_81_160.csv panels counts sel/normal_runs.txt out/robustness_81_160.json > log/robust2.log 2>&1
python3 -u -c '
import json
d=json.load(open("/srv/c290/out/robustness_81_160.json"))
for k in ("counts","fisher_exact_one_sided_p","label_shuffle","studies_per_tenth_of_mutant_fraction_mc38","studies_per_tenth_of_mutant_fraction_b16f10","mc38_median_assessable_sites","mc38_deep_studies_50plus_sites","difference_at_other_cutoffs","published_before_2024","published_2024_or_later"): print(k, d[k])
'
echo SCORE2_DONE
