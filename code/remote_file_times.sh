#!/bin/bash
# Conjecture 290: when each file was written on the analysis server (UTC modification times, as they stand).
# One row per event: what, time. Used with the registration times in the signed receipts to show what existed when.
# Batch-1 count files carry the time of their full-depth re-read where a run was read twice.
cd /srv/c290; export TZ=UTC
t() { date -u -d @"$1" +%Y-%m-%dT%H:%M:%SZ; }
span() {  # label, list file, count folders...
  local label=$1 list=$2; shift 2; local n=0 first= last=
  for r in $(cat sel/$list); do for d in "$@"; do if [ -f $d/$r.meta ]; then x=$(stat -c %Y $d/$r.meta); n=$((n+1))
    { [ -z "$first" ] || [ $x -lt $first ]; } && first=$x; { [ -z "$last" ] || [ $x -gt $last ]; } && last=$x; break; fi; done; done
  printf "%s: first run counted\t%s\t%d runs\n%s: last run counted\t%s\t%d runs\n" "$label" "$(t $first)" $n "$label" "$(t $last)" $n
}
one() { [ -f "$2" ] && printf "%s\t%s\t%s\n" "$1" "$(t $(stat -c %Y "$2"))" "$2"; }
printf "event\tutc\tdetail\n"
one "mutation panels built" panels/mc38_kmers.tsv
one "study lists written" sel/studies_mc38.tsv
span "MC38 studies 1 to 80" mc38_b1.txt counts
span "MC38 studies 81 to 160" mc38_b2.txt counts
span "MC38 studies 161 to 240" mc38_b3.txt counts
span "MC38 DNA studies" mc38_dna.txt counts_dna counts
one "table scored: studies 1 to 80, first pass" out/studies_first80.csv
one "table scored: studies 1 to 80, full depth" out/studies_first80_fulldepth.csv
one "driver scan written: studies 1 to 80 (where Kras G12C was first seen)" out/driver_calls_b1.tsv
one "table scored: studies 81 to 160" out/studies_81_160.csv
one "Kras table written: studies 81 to 160" out/kras_81_160.csv
one "table scored: studies 161 to 240" out/studies_161_240.csv
one "Kras table written: studies 161 to 240" out/kras_161_240.csv
one "table scored: DNA studies" out/studies_dna.csv
