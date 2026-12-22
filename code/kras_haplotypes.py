"""Conjecture 290: read Kras codons 8, 12 and 13 together, on one 31-letter window, in the reads kept for each run.

The driver scan (driver_calls.py) counts 31-letter sequences that differ from the reference by ONE letter. A run that
carries two changes inside one window shows neither the reference nor any single change there, and reads as "Kras not
covered". CT26, the BALB/c colon carcinoma, carries Kras V8M (coding 22 G>A) and G12D (coding 35 G>A) on every copy
(Castle et al. 2014, BMC Genomics 15:190), 13 letters apart. This tool counts, per run, the exact 31-letter window
over Kras coding positions 20 to 50 in each of these forms:
  reference | G12C (34 G>T) | G13R (37 G>C) | V8M + G12D (22 G>A and 35 G>A) | V8M alone | G12D alone |
  any other single change at coding 34, 35, 37 or 38
Nras and Hras differ from Kras inside this window, so their reads never match.
A form is CARRIED at 2+ reads and 10%+ of 8+ window reads, the rule used everywhere else in this test.
For a run kept in more than one folder, the folder with the most kept reads is used.

Usage: kras_haplotypes.py <driver_kmers.tsv[.gz]> <out.tsv> <counts dir> [<counts dir> ...]
"""
import csv
import gzip
import sys
from pathlib import Path

LO, HI = 20, 50
COMP = str.maketrans("ACGT", "TGCA")


def window(kmers):
    op = gzip.open if str(kmers).endswith(".gz") else open
    base = {}
    with op(kmers, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["gene"] == "Kras" and r["allele"] == "ref" and LO <= int(r["cds_pos"]) <= HI:
                base[int(r["cds_pos"])] = r["kmer"][15]
    return "".join(base[p] for p in range(LO, HI + 1))


def change(seq, *subs):
    s = list(seq)
    for pos, ref, alt in subs:
        if s[pos - LO] != ref:
            raise ValueError("reference letter at coding %d is %s, not %s" % (pos, s[pos - LO], ref))
        s[pos - LO] = alt
    return "".join(s)


def main(kmers, out, dirs):
    ref = window(kmers)
    forms = {ref: "reference", change(ref, (34, "G", "T")): "G12C", change(ref, (37, "G", "C")): "G13R",
             change(ref, (22, "G", "A"), (35, "G", "A")): "V8M+G12D", change(ref, (22, "G", "A")): "V8M alone",
             change(ref, (35, "G", "A")): "G12D alone"}
    for pos in (34, 35, 37, 38):
        for alt in "ACGT":
            if alt != ref[pos - LO]:
                forms.setdefault(change(ref, (pos, ref[pos - LO], alt)), "other:c.%d%s>%s" % (pos, ref[pos - LO], alt))
    core = ref[23 - LO:34 - LO]                      # coding 23 to 33, the same in every form
    core_rc = core.translate(COMP)[::-1]
    best = {}
    for d in dirs:
        for p in Path(d).glob("*.drvreads"):
            size = p.stat().st_size
            if size > best.get(p.stem, (0, None))[0]:
                best[p.stem] = (size, p)
    cols = ["reference", "G12C", "G13R", "V8M+G12D", "V8M alone", "G12D alone"]
    with open(out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["run", "folder", "window_reads"] + cols + ["other_single_changes", "carried"])
        for run in sorted(best):
            p = best[run][1]
            c = {}
            with open(p) as g:
                for line in g:
                    s = line.strip()
                    if core in s:
                        strand = s
                    elif core_rc in s:
                        strand = s.translate(COMP)[::-1]
                    else:
                        continue
                    i = strand.find(core) - (23 - LO)
                    if i >= 0 and i + len(ref) <= len(strand):
                        name = forms.get(strand[i:i + len(ref)])
                        if name:
                            c[name] = c.get(name, 0) + 1
            total = sum(c.values())
            other = sorted((k[6:], v) for k, v in c.items() if k.startswith("other:"))
            carried = [k for k, v in sorted(c.items()) if k != "reference" and total >= 8 and v >= 2 and v * 10 >= total]
            w.writerow([run, p.parent.name, total] + [c.get(k, 0) for k in cols] +
                       [";".join("%s=%d" % kv for kv in other), ";".join(x[6:] if x.startswith("other:") else x for x in carried)])
    print("runs", len(best), "window", ref)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
