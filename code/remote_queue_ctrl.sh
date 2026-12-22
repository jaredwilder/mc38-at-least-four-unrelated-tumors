#!/bin/bash
# Positive controls for the CT26 finding: public runs whose own text says CT26 (BALB/c colon carcinoma) or 4T1
# (BALB/c breast carcinoma, Kras normal), read exactly as the MC38 runs were (first 6,000,000 spots).
cd /srv/c290
mkdir -p counts_ctrl
printf "SRR41108495\nSRR41149054\nSRR42206495\nSRR41352596\nSRR41957868\n" > sel/ctrl_runs.txt
export DRV=/srv/c290/panels/driver_seeds.txt OUT=counts_ctrl
cat sel/ctrl_runs.txt | xargs -P 5 -I{} code/count_run.sh {} 6000000 > log/xargs_ctrl.log 2>&1
python3 -u code/kras_haplotypes.py panels/driver_kmers.tsv out/kras_haplotypes_ctrl.tsv counts_ctrl > log/ctrl_score.log 2>&1
python3 -u code/driver_sites.py panels/driver_kmers.tsv counts_ctrl sel/ctrl_runs.txt out/sites_ctrl.tsv Apc:5738:T Apc:6420:A Apc:6879:A Trp53:725:T Trp53:734:T Ptpn11:1520:T >> log/ctrl_score.log 2>&1
cat counts_ctrl/*.meta >> log/ctrl_score.log
echo CTRL_DONE > log/ctrl.done
