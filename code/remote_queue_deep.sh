#!/bin/bash
# the 17 MC38 studies that lack the published mutations but had too few reads at Kras for a call: read the same run
# deeper (up to 30,000,000 spots) for the driver positions only. Their panel call stays the frozen 6,000,000-spot one.
cd /srv/c290
mkdir -p counts_deep
python3 -u -c 'import csv; print("\n".join(r["run"] for r in csv.DictReader(open("/srv/c290/out/tumor_calls_240.csv")) if r["tumor"]=="lacks, Kras not covered"))' > sel/deep_runs.txt
wc -l < sel/deep_runs.txt
export DRV=/srv/c290/panels/driver_seeds.txt OUT=counts_deep TMO=9000
cat sel/deep_runs.txt | xargs -P 5 -I{} code/count_run.sh {} 30000000 > log/xargs_deep.log 2>&1
echo DEEP_DONE > log/deep.done
