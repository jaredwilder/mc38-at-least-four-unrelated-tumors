#!/bin/bash
# DNA confirmation: one exome or genome run per MC38-labelled DNA study, first 20,000,000 spots, NCBI only,
# same panel patterns and the same driver-gene read stream as the RNA batches. Output in counts_dna/.
cd /srv/c290
mkdir -p counts_dna
awk -F"\t" 'NR>1 && $6!=""{print $6}' sel/final_studies_mc38_dna.tsv > sel/mc38_dna.txt
export DRV=/srv/c290/panels/driver_seeds.txt OUT=counts_dna
cat sel/mc38_dna.txt | xargs -P 6 -I{} code/count_run.sh {} 20000000 > log/xargs_dna.log 2>&1
ls log/*.fail 2>/dev/null | sed "s#log/##;s#.fail##" > sel/retry_dna.txt
cat sel/retry_dna.txt | xargs -P 3 -I{} code/count_run.sh {} 20000000 >> log/xargs_dna.log 2>&1
echo DNA_DONE > log/dna.done
