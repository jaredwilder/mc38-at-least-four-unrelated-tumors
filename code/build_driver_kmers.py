"""Conjecture 290, second test: every single-base substitution in the coding sequence of eight cancer genes, as
31-mers centred on the changed base (reference and three alternates per position), from NCBI RefSeq GRCm39.
One isoform per gene: the longest NP_ coding sequence (ties: smallest accession).
Usage: build_driver_kmers.py <cds.fna.gz> <out.tsv>"""
import csv, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from build_panel import load_cds, CODON, HALF, BASES
GENES = ["Trp53", "Kras", "Nras", "Ptpn11", "Apc", "Braf", "Pten", "Smad4"]
genes = load_cds(Path(sys.argv[1]))
n = 0
with open(sys.argv[2], "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["gene", "protein", "cds_pos", "ref", "alt", "aa_change", "allele", "kmer"])
    for g in GENES:
        np_ = [(p, s) for p, s in genes[g] if p.startswith("NP_")]
        prot, cds = sorted(np_, key=lambda x: (-len(x[1]), x[0]))[0]
        for c in range(HALF, len(cds) - HALF):
            ref = cds[c - HALF:c + HALF + 1]
            if not set(ref) <= set(BASES):
                continue
            i = (c // 3) * 3
            codon = cds[i:i + 3]
            w.writerow([g, prot, c + 1, cds[c], cds[c], "", "ref", ref]); n += 1
            for b in BASES:
                if b == cds[c]:
                    continue
                new = codon[:c - i] + b + codon[c - i + 1:]
                aa = "%s%d%s" % (CODON.get(codon, "?"), c // 3 + 1, CODON.get(new, "?"))
                w.writerow([g, prot, c + 1, cds[c], b, aa, "mut", ref[:HALF] + b + ref[HALF + 1:]]); n += 1
        print(g, prot, len(cds))
print("kmers", n)
