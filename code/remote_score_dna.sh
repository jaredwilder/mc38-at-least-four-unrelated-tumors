#!/bin/bash
# DNA confirmation: score the MC38 exome and genome studies with the same rules as the RNA batches
cd /srv/c290
python3 -u -c '
import csv
head=["order","bioproject","sha256","runs","eligible_runs","run","spots","layout","published","center","text"]
w=csv.writer(open("/srv/c290/sel/empty_b16.tsv","w",newline="",encoding="utf-8"),delimiter="\t",lineterminator="\n"); w.writerow(head)
'
python3 -u code/audit_depth.py counts_dna sel/final_studies_mc38_dna.tsv sel/empty_b16.tsv 1 100 sel/short_dna.txt | cut -c1-90
python3 -u code/score_runs.py panels counts_dna sel/final_studies_mc38_dna.tsv sel/empty_b16.tsv 100 out/studies_dna.csv
sha256sum out/studies_dna.csv
SITES="Kras:34:T Kras:37:C Trp53:725:T Trp53:734:T Trp53:508:T Trp53:533:C Ptpn11:1520:T"
python3 -u code/driver_sites.py panels/driver_kmers.tsv counts_dna sel/mc38_dna.txt out/sites7_dna.tsv $SITES
python3 -u code/build_kras_table.py out/studies_dna.csv out/sites7_dna.tsv out/kras_dna.csv
sha256sum out/kras_dna.csv
python3 -u code/tumor_calls_all.py out/tumor_calls_dna.csv out/studies_dna.csv:out/sites7_dna.tsv
echo "study run strategy panel(mut/assessable) G12C G13R G242V R245L V170L R178P Ptpn11"
python3 -u -c '
import csv
strat={r["run"]:r["strategy"] for r in csv.DictReader(open("/srv/c290/sel/final_studies_mc38_dna.tsv",encoding="utf-8"),delimiter="\t") if r["run"]}
rna={r["bioproject"] for r in csv.DictReader(open("/srv/c290/sel/final_studies_mc38.tsv",encoding="utf-8"),delimiter="\t") if r["run"]}
for r in csv.reader(open("/srv/c290/out/tumor_calls_dna.csv")):
    if r[0]=="study": continue
    print(r[0], r[1], strat.get(r[1]), "also-RNA" if r[0] in rna else "DNA-only", "|", r[3], "|", r[4], *r[5:])
'
echo DNA_SCORED
