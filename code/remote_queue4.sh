#!/bin/bash
# forensic pass: every remaining eligible MC38-labelled study (161 onward in the fixed order), NCBI only, full depth,
# with the driver-gene read stream. Same instrument as batches one and two.
cd /srv/c290
awk -F"\t" 'NR>1 && $6!=""{print $6}' sel/final_studies_mc38.tsv | sed -n '161,$p' > sel/mc38_b3.txt
export DRV=/srv/c290/panels/driver_seeds.txt
cat sel/mc38_b3.txt | xargs -P 10 -I{} code/count_run.sh {} 6000000 > log/xargs_b3.log 2>&1
ls log/*.fail 2>/dev/null | sed "s#log/##;s#.fail##" > sel/retry_b3.txt; rm -f log/*.fail
cat sel/retry_b3.txt | xargs -P 4 -I{} code/count_run.sh {} 6000000 >> log/xargs_b3.log 2>&1
echo BATCH3_DONE > log/batch3.done
