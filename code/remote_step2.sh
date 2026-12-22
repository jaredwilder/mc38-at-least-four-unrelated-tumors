#!/bin/bash
# stop batch 2, extend patterns, parameterise the counting scripts
cd /srv/c290
systemctl stop c290-count2 2>/dev/null; sleep 2
pkill -f count_run 2>/dev/null; pkill fastq-dump 2>/dev/null; sleep 1; rm -rf tmp/*
gunzip -kf panels/driver_kmers.tsv.gz
python3 -c '
import csv
C=str.maketrans("ACGT","TGCA")
p=set(l.strip() for l in open("/srv/c290/panels/patterns.txt"))
for r in csv.DictReader(open("/srv/c290/panels/driver_kmers.tsv"),delimiter="\t"):
    p.add(r["kmer"]); p.add(r["kmer"].translate(C)[::-1])
open("/srv/c290/panels/patterns2.txt","w").write("\n".join(sorted(p))+"\n"); print("patterns2",len(p))
'
for f in code/count_run.sh code/count_run_ena.sh; do
  sed -i 's|D=/srv/c290$|D=/srv/c290; PAT=${PAT:-$D/panels/patterns.txt}; OUT=${OUT:-counts}|; s|\$D/panels/patterns.txt \| LC_ALL|$PAT \| LC_ALL|; s|\$D/counts/|$D/$OUT/|g' $f
done
grep -n 'PAT\|OUT' code/count_run.sh code/count_run_ena.sh | cut -c1-200
mkdir -p counts_drv
sha256sum panels/patterns2.txt
