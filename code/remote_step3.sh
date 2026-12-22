#!/bin/bash
# add an optional second stream: keep whole reads that touch a driver-gene 31-mer (DRV=pattern file)
cd /srv/c290
python3 -u -c '
import csv
C=str.maketrans("ACGT","TGCA")
p=set()
for r in csv.DictReader(open("/srv/c290/panels/driver_kmers.tsv"),delimiter="\t"):
    p.add(r["kmer"]); p.add(r["kmer"].translate(C)[::-1])
open("/srv/c290/panels/driver_patterns.txt","w").write("\n".join(sorted(p))+"\n"); print("driver patterns",len(p))
'
for f in code/count_run.sh code/count_run_ena.sh; do
  grep -q drvreads $f || sed -i 's#| tee >(wc -l > \$D/tmp/\$RUN.nreads)#| tee >(wc -l > $D/tmp/$RUN.nreads) | if [ -n "${DRV:-}" ]; then tee >(LC_ALL=C grep -Ff $DRV > $D/$OUT/$RUN.drvreads); else cat; fi#' $f
  bash -n $f && echo syntax ok $f
done
grep -n 'drvreads' code/count_run.sh code/count_run_ena.sh | cut -c1-220
# end-to-end test on a run already counted: panel counts must match the frozen ones
rm -rf test_out; mkdir -p test_out
OUT=test_out DRV=/srv/c290/panels/driver_patterns.txt code/count_run_ena.sh SRR14301771 6000000
cat test_out/SRR14301771.meta
cmp <(sort test_out/SRR14301771.tsv) <(sort counts/SRR14301771.tsv) && echo PANEL_COUNTS_IDENTICAL
cat counts/SRR14301771.meta
wc -l test_out/SRR14301771.drvreads
echo STEP3_DONE
