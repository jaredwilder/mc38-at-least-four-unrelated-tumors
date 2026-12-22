"""Conjecture 290: check the 31-mer calls with ordinary read alignment.

For each run, the kept driver-gene reads (<counts dir>/<run>.drvreads, one read per line) are aligned with bwa mem
to the coding sequences of the eight genes, and the bases at five positions are counted from the pile-up:
Kras 34 (G12C is G>T), Kras 37 (G13R is G>C), Trp53 725 (G242V, G>T), Trp53 734 (R245L, G>T), Ptpn11 1520 (G503V,
G>T). Alignment tolerates mismatches, which exact 31-mer matching does not, so the two methods fail differently.
Needs bwa and samtools.
Usage: align_check.py <driver_kmers.tsv> <cds.fna.gz> <work dir> <out.tsv> <counts dir>:<run> [...]
"""
import collections
import csv
import gzip
import os
import re
import subprocess
import sys

kmers, cds, work, out = sys.argv[1:5]
os.makedirs(work, exist_ok=True)
prot = {}
for r in csv.DictReader(open(kmers), delimiter="\t"):
    prot.setdefault(r["gene"], r["protein"])
want = {v: k for k, v in prot.items()}
ref = os.path.join(work, "genes.fa")
if not os.path.exists(ref + ".bwt"):
    with gzip.open(cds, "rt") as f, open(ref, "w") as g:
        keep = None
        for line in f:
            if line.startswith(">"):
                m = re.search(r"protein_id=([A-Z_0-9.]+)", line)
                keep = want.get(m.group(1)) if m else None
                if keep:
                    g.write(">%s\n" % keep)
            elif keep:
                g.write(line)
    subprocess.run(["bwa", "index", ref], check=True, capture_output=True)
SITES = [("Kras", 34, "G", "T", "Kras G12C"), ("Kras", 37, "G", "C", "Kras G13R"), ("Trp53", 725, "G", "T", "Trp53 G242V"),
         ("Trp53", 734, "G", "T", "Trp53 R245L"), ("Ptpn11", 1520, "G", "T", "Ptpn11 G503V")]
with open(out, "w", newline="") as fo:
    w = csv.writer(fo, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "change", "aligned_alt_reads", "aligned_reads", "aligned_ref_base_seen"])
    for item in sys.argv[5:]:
        d, run = item.split(":")
        src = os.path.join(d, run + ".drvreads")
        if not os.path.exists(src):
            continue
        fa = os.path.join(work, run + ".fa")
        with open(src) as f, open(fa, "w") as g:
            for i, line in enumerate(f):
                s = line.strip()
                if s:
                    g.write(">r%d\n%s\n" % (i, s))
        bam = os.path.join(work, run + ".bam")
        p1 = subprocess.Popen(["bwa", "mem", "-t", "4", ref, fa], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        subprocess.run(["samtools", "sort", "-o", bam, "-"], stdin=p1.stdout, check=True, capture_output=True)
        p1.wait()
        subprocess.run(["samtools", "index", bam], check=True)
        for gene, pos, refb, alt, name in SITES:
            pile = subprocess.run(["samtools", "mpileup", "-aa", "-B", "-Q", "0", "-d", "1000000", "-r", "%s:%d-%d" % (gene, pos, pos), "-f", ref, bam],
                                  capture_output=True, text=True).stdout.strip().split("\t")
            bases = pile[4] if len(pile) > 4 else ""
            bases = re.sub(r"\^.", "", bases).replace("$", "")
            bases = re.sub(r"[+-](\d+)", lambda m: "\x00" * 0 + m.group(0), bases)
            c = collections.Counter()
            i = 0
            while i < len(bases):
                ch = bases[i]
                if ch in "+-":
                    m = re.match(r"[+-](\d+)", bases[i:])
                    i += len(m.group(0)) + int(m.group(1))
                    continue
                if ch in ".,":
                    c["ref"] += 1
                elif ch.upper() in "ACGT":
                    c[ch.upper()] += 1
                i += 1
            total = c["ref"] + sum(c[b] for b in "ACGT")
            w.writerow([run, name, c[alt], total, pile[2] if len(pile) > 2 else ""])
        os.remove(fa)
        os.remove(bam)
        os.remove(bam + ".bai")
print("done")
