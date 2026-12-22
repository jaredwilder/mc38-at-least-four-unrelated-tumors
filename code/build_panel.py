"""Conjecture 290: turn two published mutation lists into exact 31-mers to count in RNA-seq reads.

MC38 panel   : Yadav et al. 2014 (doi:10.1038/nature14001) Supplementary Table 1, missense rows (gene, protein position,
               amino-acid change, reference and alternate base).
B16-F10 panel: the 50 validated mutations of Castle et al. 2012 (doi:10.1158/0008-5472.CAN-11-3722), gene and amino-acid
               change as reproduced in patent US10155031B2 Table 6.

Both panels are built the same way, in transcript space, from NCBI RefSeq GRCm39 coding sequences:
  - the gene's coding sequences are read (old symbols are mapped through NCBI gene_info synonyms);
  - an isoform is used only when its protein has the published wild-type amino acid at the published position;
  - every single-base change in that codon that gives the published mutant amino acid is a candidate (for MC38 the
    published base change must also match, on either strand);
  - reference and mutant 31-mers are centred on the changed base; a site needs 15 coding bases on both sides;
  - a mutant 31-mer that occurs anywhere in the reference coding sequences (either strand) is removed (done by the
    caller with grep, see filter step in the README).
Standard library only (xlrd is used for the .xls input if present). Writes <out>/<panel>_sites.tsv and
<out>/<panel>_kmers.tsv.
"""
from __future__ import annotations

import csv
import gzip
import re
import sys
from pathlib import Path

K = 31
HALF = 15
BASES = "ACGT"
COMP = str.maketrans("ACGT", "TGCA")
CODON = {}
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for a in "TCAG":
    for b in "TCAG":
        for c in "TCAG":
            CODON[a + b + c] = _aa[_i]
            _i += 1


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def load_cds(path: Path) -> dict:
    genes: dict[str, list] = {}
    name, prot, seq = None, None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    genes.setdefault(name, []).append((prot, "".join(seq).upper()))
                m = re.search(r"\[gene=([^\]]+)\]", line)
                p = re.search(r"\[protein_id=([^\]]+)\]", line)
                name, prot, seq = (m.group(1) if m else None), (p.group(1) if p else ""), []
            else:
                seq.append(line.strip())
    if name:
        genes.setdefault(name, []).append((prot, "".join(seq).upper()))
    return genes


def load_synonyms(path: Path) -> dict:
    syn = {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if c[0] != "10090":
                continue
            for s in c[4].split("|"):
                if s != "-":
                    syn.setdefault(s, set()).add(c[2])
    return syn


def site_kmers(genes, syn, symbol, positions, ref_aa, alt_aa, base_change=None):
    names = [symbol] if symbol in genes else sorted(syn.get(symbol, []))
    names = [n for n in names if n in genes]
    if not names:
        return None, "gene not in RefSeq GRCm39"
    pairs, matched = set(), False
    for n in names:
        for prot, cds in genes[n]:
            for pos in positions:
                i = (pos - 1) * 3
                codon = cds[i:i + 3]
                if len(codon) < 3 or CODON.get(codon) != ref_aa:
                    continue
                matched = True
                for j in range(3):
                    for b in BASES:
                        if b == codon[j]:
                            continue
                        new = codon[:j] + b + codon[j + 1:]
                        if CODON.get(new) != alt_aa:
                            continue
                        if base_change:
                            r, a = base_change
                            if (codon[j], b) not in ((r, a), (r.translate(COMP), a.translate(COMP))):
                                continue
                        c = i + j
                        if c - HALF < 0 or c + HALF >= len(cds):
                            continue
                        ref = cds[c - HALF:c + HALF + 1]
                        mut = ref[:HALF] + b + ref[HALF + 1:]
                        if set(ref) <= set(BASES):
                            pairs.add((ref, mut))
    if not matched:
        return None, "wild-type amino acid not at the published position in any isoform"
    if not pairs:
        return None, "no single-base change gives the published amino acid with 15 coding bases each side"
    return sorted(pairs), ""


def read_mc38(xls: Path):
    import xlrd  # .xls reader

    sh = xlrd.open_workbook(str(xls)).sheet_by_index(0)
    head = [str(v).strip() for v in sh.row_values(1)]
    ix = {h: i for i, h in enumerate(head)}
    seen, out = set(), []
    for r in range(2, sh.nrows):
        v = sh.row_values(r)
        if "missense" not in str(v[ix["Consequence"]]):
            continue
        aas = str(v[ix["Amino_acids"]]).strip()
        ref, alt = str(v[ix["ref"]]).strip().upper(), str(v[ix["alt"]]).strip().upper()
        if not re.fullmatch(r"[A-Z]/[A-Z]", aas) or len(ref) != 1 or len(alt) != 1:
            continue
        chrom = str(v[ix["seqnames"]]).replace(".0", "")
        key = (chrom, int(float(v[ix["start"]])), alt)
        sym = str(v[ix["SYMBOL"]]).strip()
        try:
            pos = int(float(v[ix["Protein_position"]]))
        except ValueError:
            continue
        out.append({"id": "mc38_%s_%d_%s" % key, "key": key, "symbol": sym, "positions": [pos], "ref_aa": aas[0], "alt_aa": aas[2], "base": (ref, alt)})
    return out


def read_b16(tsv: Path):
    out = []
    with open(tsv, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", r["change"])
            pos = [int(m.group(2))] + [int(x) for x in r["alt_positions"].split(",") if x]
            out.append({"id": "b16_" + r["mut"], "key": r["mut"], "symbol": r["symbol"], "positions": pos, "ref_aa": m.group(1), "alt_aa": m.group(3), "base": None})
    return out


def main(panel: str, src: Path, cds: Path, gene_info: Path, out: Path) -> None:
    genes, syn = load_cds(cds), load_synonyms(gene_info)
    rows = read_mc38(src) if panel == "mc38" else read_b16(src)
    out.mkdir(parents=True, exist_ok=True)
    sites: dict = {}
    drops: dict[str, int] = {}
    with open(out / ("%s_sites.tsv" % panel), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["site", "symbol", "change", "status", "kmer_pairs"])
        for r in rows:
            if r["id"] in sites:
                # the same genomic change listed for another isoform: merge its 31-mers
                pairs, why = site_kmers(genes, syn, r["symbol"], r["positions"], r["ref_aa"], r["alt_aa"], r["base"])
                if pairs:
                    sites[r["id"]] = sorted(set(sites[r["id"]]) | set(pairs))
                continue
            pairs, why = site_kmers(genes, syn, r["symbol"], r["positions"], r["ref_aa"], r["alt_aa"], r["base"])
            change = "%s%d%s" % (r["ref_aa"], r["positions"][0], r["alt_aa"])
            if pairs:
                sites[r["id"]] = pairs
                w.writerow([r["id"], r["symbol"], change, "ok", len(pairs)])
            else:
                drops[why] = drops.get(why, 0) + 1
                w.writerow([r["id"], r["symbol"], change, why, 0])
    with open(out / ("%s_kmers.tsv" % panel), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["site", "allele", "kmer"])
        for s in sorted(sites):
            for ref, mut in sites[s]:
                w.writerow([s, "ref", ref])
                w.writerow([s, "mut", mut])
    print(panel, "listed", len({r["id"] for r in rows}), "usable sites", len(sites), "dropped", drops)


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), Path(sys.argv[5]))
