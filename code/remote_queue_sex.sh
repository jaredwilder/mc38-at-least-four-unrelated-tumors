#!/bin/bash
# Which sex is each tumor line? Count reads of Xist (female, X-inactivation) and of two Y-chromosome genes
# (Ddx3y, Eif2s3y) in the first 2,000,000 spots of cultured-cell runs of each tumor, with known-sex controls:
# B16-F10 (male mouse), CT26 and 4T1 (female mice), normal tissue. Y-gene 31-mers shared with the X homologs
# (Ddx3x, Eif2s3x) are removed first. Pass line written before reading: a line is MALE when Y-gene reads >= 10 and
# FEMALE-or-Y-lost when Y-gene reads = 0 with Actb reads >= 100.
cd /srv/c290; mkdir -p sex
U="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="
for acc in NR_001463 NM_012008 NM_012011 NM_010028 NM_012010 NM_007393; do [ -s sex/$acc.fa ] || { curl -s --max-time 60 "$U$acc" > sex/$acc.fa; sleep 1; }; done
python3 -u - <<'PY'
import re
def seq(a): return "".join(l.strip() for l in open("sex/%s.fa" % a) if not l.startswith(">")).upper()
def kmers(s): return {s[i:i+31] for i in range(len(s)-30)}
rc = lambda k: k.translate(str.maketrans("ACGT","TGCA"))[::-1]
G = {"Xist": seq("NR_001463"), "Ddx3y": seq("NM_012008"), "Eif2s3y": seq("NM_012011"), "Actb": seq("NM_007393")}
xhom = kmers(seq("NM_010028")) | kmers(seq("NM_012010"))
with open("sex/patterns.tsv","w") as f:
    for g, s in G.items():
        ks = sorted(k for k in kmers(s) if k not in xhom and "N" not in k)[::5]
        for k in ks:
            f.write("%s\t%s\n%s\t%s\n" % (k, g, rc(k), g))
        print(g, len(s), "bases,", len(ks), "patterns")
PY
cut -f1 sex/patterns.tsv > sex/patterns.txt
one() { r=$1; [ -s sex/$r.counts ] && return; timeout 1500 fastq-dump -X 2000000 -Z --skip-technical $r 2>/dev/null | awk 'NR%4==2' | LC_ALL=C grep -oFf sex/patterns.txt | LC_ALL=C sort | uniq -c > sex/$r.part && mv sex/$r.part sex/$r.counts; }
export -f one
cut -f1 sel/sex_runs.tsv | xargs -P 10 -I{} bash -c 'one {}' > log/sex.log 2>&1
python3 -u - <<'PY' > out/tumor_sex.tsv
import collections
gene = dict(l.rstrip("\n").split("\t") for l in open("sex/patterns.tsv"))
print("run\tline\tXist\tDdx3y\tEif2s3y\tActb")
for l in open("sel/sex_runs.tsv"):
    run, call = l.rstrip("\n").split("\t")
    c = collections.Counter()
    try:
        for x in open("sex/%s.counts" % run):
            n, k = x.split(); c[gene[k]] += int(n)
        print("%s\t%s\t%d\t%d\t%d\t%d" % (run, call, c["Xist"], c["Ddx3y"], c["Eif2s3y"], c["Actb"]))
    except FileNotFoundError:
        print("%s\t%s\tnot read" % (run, call))
PY
echo done > log/sex.done
