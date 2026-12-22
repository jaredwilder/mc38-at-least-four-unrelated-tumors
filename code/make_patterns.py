"""All panel 31-mers and their reverse complements, one per line, for grep -F. Drops any mutant 31-mer found in the
reference coding sequences (file of hits given as argv[3], may be empty)."""
import csv, sys
COMP = str.maketrans("ACGT", "TGCA")
bad = set(l.strip() for l in open(sys.argv[3])) if len(sys.argv) > 3 else set()
pats, kept, dropped = set(), 0, 0
for p in sys.argv[1].split(","):
    for r in csv.DictReader(open(p), delimiter="\t"):
        k = r["kmer"]; rcv = k.translate(COMP)[::-1]
        if r["allele"] == "mut" and (k in bad or rcv in bad):
            dropped += 1; continue
        kept += 1; pats.add(k); pats.add(rcv)
open(sys.argv[2], "w").write("\n".join(sorted(pats)) + "\n")
print("kmers kept", kept, "mutant kmers dropped as reference", dropped, "patterns", len(pats))
