#!/bin/bash
# Conjecture 290: same counts as count_run.sh, reading the run's public FASTQ files from the European Nucleotide
# Archive (the first N reads of each file = the first N spots). Usage: count_run_ena.sh RUN [SPOTS]
set -u
RUN=$1; N=${2:-6000000}; D=/srv/c290; PAT=${PAT:-$D/panels/patterns.txt}; OUT=${OUT:-counts}
[ -s $D/$OUT/$RUN.meta ] && exit 0
mkdir $D/tmp/$RUN.lock 2>/dev/null || exit 0
FILES=$(curl -s --max-time 60 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$RUN&result=read_run&fields=fastq_ftp&format=tsv" | tail -n 1 | cut -f2 | tr ';' ' ')
case "$FILES" in *fastq.gz*) ;; *) echo "run=$RUN no ENA fastq" > $D/log/$RUN.noena; rmdir $D/tmp/$RUN.lock; exit 0;; esac
# paired runs: keep _1 and _2 only (a third file holds orphan reads)
SEL=""; for f in $FILES; do case "$f" in *_1.fastq.gz|*_2.fastq.gz) SEL="$SEL $f";; esac; done; [ -z "$SEL" ] && SEL=$FILES
T=$D/tmp/$RUN.part
( for f in $SEL; do curl -s --max-time 3000 "https://$f" | zcat 2>/dev/null | awk 'NR%4==2' | head -n $N; done ) \
  | tee >(wc -l > $D/tmp/$RUN.nreads) | if [ -n "${DRV:-}" ]; then tee >(LC_ALL=C grep -Ff $DRV > $D/$OUT/$RUN.drvreads); else cat; fi | LC_ALL=C grep -oFf $PAT | LC_ALL=C sort | uniq -c | awk '{print $1"\t"$2}' > $T
for i in $(seq 1 60); do [ -s $D/tmp/$RUN.nreads ] && break; sleep 1; done
NR=$(cat $D/tmp/$RUN.nreads 2>/dev/null || echo 0); NF=$(echo $SEL | wc -w)
if [ "$NR" -gt 0 ] && [ ! -s $D/$OUT/$RUN.meta ]; then mv $T $D/$OUT/$RUN.tsv; echo "run=$RUN reads=$((NR / NF)) spots_asked=$N rc=0 source=ena files=$NF read_lines=$NR" > $D/$OUT/$RUN.meta; else rm -f $T; [ "$NR" -gt 0 ] || echo "run=$RUN reads=0 ena FAILED" > $D/log/$RUN.enafail; fi
rm -f $D/tmp/$RUN.nreads; rmdir $D/tmp/$RUN.lock 2>/dev/null
