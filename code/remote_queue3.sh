#!/bin/bash
# after batch two: re-read the first-batch MC38 runs that have no kept driver reads (panel counts are already frozen;
# these land in counts_drv and are used only for driver-gene calls)
cd /srv/c290
while systemctl is-active -q c290-q; do sleep 30; done
export DRV=/srv/c290/panels/driver_seeds.txt OUT=counts_drv
mkdir -p counts_drv
: > sel/b1_drv_queue.txt
for r in $(cat sel/mc38_b1.txt); do [ -e counts/$r.drvreads ] || echo $r >> sel/b1_drv_queue.txt; done
cat sel/b1_drv_queue.txt | xargs -P 10 -I{} code/count_run.sh {} 6000000 > log/xargs_b1drv.log 2>&1
echo B1DRV_DONE > log/b1drv.done
