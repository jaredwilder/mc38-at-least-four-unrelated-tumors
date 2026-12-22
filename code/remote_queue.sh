#!/bin/bash
# full-depth recount of the 61 short first-batch runs, then the second batch, NCBI only, with the driver seed stream
cd /srv/c290
export DRV=/srv/c290/panels/driver_seeds.txt
W=code/count_run.sh
cat sel/short1.txt | xargs -P 10 -I{} $W {} 6000000 > log/xargs_recount.log 2>&1
ls log/*.fail 2>/dev/null | sed "s#log/##;s#.fail##" > sel/retry_recount.txt; rm -f log/*.fail
cat sel/retry_recount.txt | xargs -P 4 -I{} $W {} 6000000 >> log/xargs_recount.log 2>&1
echo RECOUNT_DONE > log/recount.done
cat sel/final160.txt | xargs -P 10 -I{} $W {} 6000000 > log/xargs_b2.log 2>&1
ls log/*.fail 2>/dev/null | sed "s#log/##;s#.fail##" > sel/retry_b2.txt; rm -f log/*.fail
cat sel/retry_b2.txt | xargs -P 4 -I{} $W {} 6000000 >> log/xargs_b2.log 2>&1
echo BATCH2_DONE > log/batch2.done
