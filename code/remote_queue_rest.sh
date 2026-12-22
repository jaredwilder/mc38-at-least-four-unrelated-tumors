#!/bin/bash
# forensic pass on the MC38 studies without an eligible run (positive-evidence calls only, see select_rest.py).
# Waits for the deeper Kras reads and the ATAC reads to finish first.
cd /srv/c290
while systemctl is-active -q c290-deep2 || systemctl is-active -q c290-atac; do sleep 30; done
awk -F"\t" 'NR>1 && $6!=""{print $6}' sel/final_studies_mc38_rest.tsv > sel/mc38_rest.txt
export DRV=/srv/c290/panels/driver_seeds.txt
cat sel/mc38_rest.txt | xargs -P 10 -I{} code/count_run.sh {} 6000000 > log/xargs_rest.log 2>&1
ls log/*.fail 2>/dev/null | sed "s#log/##;s#.fail##" > sel/retry_rest.txt; rm -f log/*.fail
cat sel/retry_rest.txt | xargs -P 4 -I{} code/count_run.sh {} 6000000 >> log/xargs_rest.log 2>&1
echo REST_DONE > log/rest.done
