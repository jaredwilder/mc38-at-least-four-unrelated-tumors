#!/bin/bash
# DNA route two: the six ATAC-seq runs of project PRJDB41032, whose RNA run shows the KRAS G12C tumor. ATAC reads are
# genomic DNA. Every run is read in full (up to 70,000,000 spots) with the same patterns; output in counts_atac/.
cd /srv/c290
mkdir -p counts_atac
printf "DRR991597\nDRR991598\nDRR991599\nDRR991600\nDRR991601\nDRR991602\n" > sel/atac_runs.txt
export DRV=/srv/c290/panels/driver_seeds.txt OUT=counts_atac
cat sel/atac_runs.txt | xargs -P 6 -I{} code/count_run.sh {} 70000000 > log/xargs_atac.log 2>&1
echo ATAC_DONE > log/atac.done
