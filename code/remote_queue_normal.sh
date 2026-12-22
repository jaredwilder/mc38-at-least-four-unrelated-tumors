#!/bin/bash
# Two normal C57BL/6 tissue runs re-read keeping the driver-gene reads, then Kras coding 96 in every kept run.
cd /srv/c290
printf 'SRR40228064\nSRR40081357\n' > sel/normal_two.txt
export DRV=/srv/c290/panels/driver_seeds.txt OUT=counts_normal
cat sel/normal_two.txt | xargs -P 2 -I{} code/count_run.sh {} 6000000 > log/xargs_normal.log 2>&1
for d in counts drv_b1 counts_drv counts_deep counts_dna counts_ctrl counts_normal counts_p1005920; do
  ls $d/*.drvreads | sed 's#.*/##;s#.drvreads##' > tmp/runs_c96_$d.txt
  python3 -u code/driver_sites.py panels/driver_kmers.tsv $d tmp/runs_c96_$d.txt out/sites_c96_$d.tsv Kras:96:C Kras:34:T Kras:37:C > log/c96_$d.log 2>&1
done
echo done > log/c96.done
