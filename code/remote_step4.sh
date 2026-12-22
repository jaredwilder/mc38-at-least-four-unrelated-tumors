#!/bin/bash
# replace the heavy driver filter with light seeds: reference 16-mers every 8 bases of each driver gene, both strands.
# A read of 50+ bases overlapping a gene by 40+ bases holds at least three seed positions, so one changed base
# cannot hide it. The reads kept are then counted exactly by driver_calls.py.
cd /srv/c290
systemctl stop c290-recount 2>/dev/null; sleep 2
pkill -f count_run 2>/dev/null; pkill fastq-dump 2>/dev/null; sleep 2
# drop the read files of runs that did not finish
for f in counts/*.drvreads; do r=$(basename $f .drvreads); [ -s counts/$r.meta ] || rm -f $f; done
rm -rf tmp/*; rm -f log/*.fail
python3 -u -c '
import csv
C=str.maketrans("ACGT","TGCA")
seq={}
for r in csv.DictReader(open("/srv/c290/panels/driver_kmers.tsv"),delimiter="\t"):
    if r["allele"]=="ref": seq.setdefault(r["gene"],{})[int(r["cds_pos"])]=r["kmer"]
p=set()
for g,d in seq.items():
    for pos in sorted(d)[::8]:
        s=d[pos][:16]; p.add(s); p.add(s.translate(C)[::-1])
open("/srv/c290/panels/driver_seeds.txt","w").write("\n".join(sorted(p))+"\n"); print("seeds",len(p))
'
sha256sum panels/driver_seeds.txt
echo STEP4_DONE
