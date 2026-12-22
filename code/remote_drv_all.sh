#!/bin/bash
# complete driver-gene tables for both batches of MC38 studies
cd /srv/c290
# first batch: runs recounted at full depth kept reads in counts/, the rest were re-read into counts_drv/
mkdir -p drv_b1
for r in $(cat sel/mc38_b1.txt); do
  if [ -e counts/$r.drvreads ]; then ln -sf /srv/c290/counts/$r.drvreads drv_b1/$r.drvreads
  elif [ -e counts_drv/$r.drvreads ]; then ln -sf /srv/c290/counts_drv/$r.drvreads drv_b1/$r.drvreads; fi
done
ls drv_b1 | wc -l
SITES="Kras:34:T Trp53:734:T Trp53:725:T Ptpn11:1520:T"
python3 -u code/driver_sites.py panels/driver_kmers.tsv drv_b1 sel/mc38_b1.txt out/driver_sites_b1_all.tsv $SITES
echo "== batch 1, all 80 studies"
python3 -u code/driver_summary.py out/studies_first80_fulldepth.csv out/driver_sites_b1_all.tsv
echo "== batch 2"
python3 -u code/driver_summary.py out/studies_81_160.csv out/driver_sites_b2.tsv
# unbiased scan of every single-base change in the eight genes, both batches
python3 -u code/driver_calls.py panels/driver_kmers.tsv drv_b1 sel/mc38_b1.txt out/driver_calls_b1_all.tsv > log/drvcalls_b1.log 2>&1
python3 -u code/driver_calls.py panels/driver_kmers.tsv counts sel/mc38_b2.txt out/driver_calls_b2.tsv > log/drvcalls_b2.log 2>&1
echo "== every change called in 5+ studies, batch 1"
python3 -u code/driver_table.py out/studies_first80_fulldepth.csv out/driver_calls_b1_all.tsv 5
echo "== every change called in 5+ studies, batch 2"
python3 -u code/driver_table.py out/studies_81_160.csv out/driver_calls_b2.tsv 5
echo DRV_ALL_DONE
