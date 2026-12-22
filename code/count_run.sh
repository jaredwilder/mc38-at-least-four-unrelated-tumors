#!/bin/bash
# Conjecture 290: count panel 31-mers in the first N spots of one public SRA run. Usage: count_run.sh RUN [SPOTS]
# Output: /srv/c290/counts/RUN.tsv (count <tab> kmer as seen in the read), /srv/c290/counts/RUN.meta
set -u
RUN=$1; N=${2:-10000000}; D=/srv/c290; PAT=${PAT:-$D/panels/patterns.txt}; OUT=${OUT:-counts}
[ -s $D/$OUT/$RUN.meta ] && exit 0
mkdir $D/tmp/$RUN.lock 2>/dev/null || exit 0
T=$D/tmp/$RUN.part
timeout ${TMO:-3600} fastq-dump -X $N -Z --skip-technical $RUN 2>$D/log/$RUN.err \
  | awk 'NR%4==2' | tee >(wc -l > $D/tmp/$RUN.nreads) | if [ -n "${DRV:-}" ]; then tee >(LC_ALL=C grep -Ff $DRV > $D/$OUT/$RUN.drvreads); else cat; fi \
  | LC_ALL=C grep -oFf $PAT | LC_ALL=C sort | uniq -c | awk '{print $1"\t"$2}' > $T
RC=${PIPESTATUS[0]}
for i in $(seq 1 60); do [ -s $D/tmp/$RUN.nreads ] && break; sleep 1; done
NR=$(cat $D/tmp/$RUN.nreads 2>/dev/null || echo 0)
if [ "$RC" = "0" ] && [ "$NR" -gt 0 ]; then mv $T $D/$OUT/$RUN.tsv; echo "run=$RUN reads=$NR spots_asked=$N rc=$RC" > $D/$OUT/$RUN.meta; else echo "run=$RUN reads=$NR rc=$RC FAILED" > $D/log/$RUN.fail; rm -f $T; fi
rm -f $D/tmp/$RUN.nreads; rmdir $D/tmp/$RUN.lock 2>/dev/null
