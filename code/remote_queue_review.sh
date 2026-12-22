#!/bin/bash
# Three checks added before submission (22 December 2026), all on runs and rules already fixed:
#  1. the MC38 panel cut down to the size of the B16-F10 panel (49 of 155 sites, 1,000 random draws);
#  2. ordinary read alignment (bwa mem) against the 31-mer calls at five driver positions, 20 runs;
#  3. a second run from 30 studies (15 of each main tumor), read exactly as the first.
cd /srv/c290
cat sel/mc38_b1.txt sel/mc38_b2.txt sel/mc38_b3.txt > tmp/mc38_240_runs.txt
python3 -u code/panel_sites.py table panels/mc38_kmers.tsv counts tmp/mc38_240_runs.txt out/panel_sites_mc38_240.tsv > log/review.log 2>&1
python3 -u code/panel_sites.py downsample out/panel_sites_mc38_240.tsv 49 1000 290 out/panel_downsample_49.txt >> log/review.log 2>&1
which bwa >/dev/null 2>&1 || DEBIAN_FRONTEND=noninteractive apt-get install -y bwa >> log/review.log 2>&1
ITEMS=""
for r in $(awk -F"\t" 'NR>1{print $3}' sel/second_runs.tsv | awk 'NR<=10 || (NR>15 && NR<=25)'); do
  for d in counts_deep counts_drv drv_b1 counts; do [ -s $d/$r.drvreads ] && { ITEMS="$ITEMS $d:$r"; break; }; done
done
python3 -u code/align_check.py panels/driver_kmers.tsv ref/cds.fna.gz tmp/align out/align_check.tsv $ITEMS >> log/review.log 2>&1
mkdir -p counts_second
awk -F"\t" 'NR>1{print $4}' sel/second_runs.tsv > tmp/second_runs.txt
export DRV=/srv/c290/panels/driver_seeds.txt OUT=counts_second
cat tmp/second_runs.txt | xargs -P 10 -I{} code/count_run.sh {} 6000000 > log/xargs_second.log 2>&1
python3 -u code/panel_sites.py table panels/mc38_kmers.tsv counts_second tmp/second_runs.txt out/panel_sites_second.tsv >> log/review.log 2>&1
python3 -u code/panel_sites.py calls out/panel_sites_second.tsv out/second_run_panel_calls.tsv >> log/review.log 2>&1
python3 -u code/kras_haplotypes.py panels/driver_kmers.tsv out/kras_haplotypes_second.tsv counts_second >> log/review.log 2>&1
echo done > log/review.done
