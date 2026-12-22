"""Conjecture 290: one row of evidence for each of the 16 MC38-labelled studies that lack the published MC38
mutations, have normal Kras and carry none of the tumor driver sets.

Numbers come from the frozen tables: the study's counts on the MC38 panel and on the B16-F10 panel, its Kras
coding 96 letters (C = tumor-line letter, T = C57BL/6J reference letter; tumor_share.py), and its driver-gene calls.
The last two columns say what the study is and where that statement comes from (the reads, the sample's own text,
or the linked paper).
Usage: lacking_sixteen.py <out.tsv>     (run from the vault root)
"""
import collections
import csv
import glob
import sys

WHAT = {
    "PRJNA1055481": ("B16-F10 melanoma", "reads: the published B16-F10 mutations at 40 of 45 covered sites, with Trp53 N128D"),
    "PRJNA1226250": ("a separate tumor with Trp53 R270C", "reads: the parental cells and both derivatives of this study lack the MC38 mutations (1/111, 1/112, 0/112, 1/112) and carry Trp53 R270C (frozen/prjna1226250_four_runs.tsv)"),
    "PRJNA1534888": ("BALB/c background, normal Kras", "reads: the three BALB/c Apc differences on every read, reference Kras (frozen/ct26_five_sites.tsv)"),
    "PRJNA1303573": ("non-tumor sample: muscle", "sample text: source_name=GC Muscle"),
    "PRJNA1495836": ("non-tumor sample: Schwann cells", "sample text: source_name=Schwann cells"),
    "PRJNA898282": ("non-tumor sample: stromal vascular fraction", "sample text: cell type=Stromal vascular"),
    "PRJNA1311353": ("non-tumor sample: sorted intratumoral MHCII+ CD19- cells", "sample text"),
    "PRJNA942622": ("non-tumor tissue: omentum of tumor-bearing mice", "linked paper (PubMed 37918917), Methods: RNA was extracted from the omentum"),
    "PRJNA718568": ("tumor library with the layout of single-cell sequencing, mostly host cells", "run record: 226,579,082 spots of average length 127; reads: host letter on 30 of 34 Kras reads"),
}
HOST = ("host animal's Kras only", "reads: Kras coding 96 shows the C57BL/6J reference letter on every read")

share = {r["study"]: r for r in csv.DictReader(open("frozen/tumor_share_mc38.tsv", encoding="utf-8"), delimiter="\t") if r["call"] == "lacks, Kras normal"}
panel = {}
for name in ("studies_first80_fulldepth.csv", "studies_81_160.csv", "studies_161_240.csv"):
    for r in csv.DictReader(open("frozen/case-counts/" + name)):
        if r["line"] == "mc38" and r["study"] in share:
            panel[r["study"]] = r
calls = collections.defaultdict(list)
for f in sorted(glob.glob("frozen/driver_calls_*.tsv")):
    for r in csv.DictReader(open(f), delimiter="\t"):
        s = "%s %s %s/%d" % (r["gene"], r["aa_change"], r["mut"], int(r["mut"]) + int(r["ref_count"]))
        if r["aa_change"] != "Y32Y" and s not in calls[r["run"]]:
            calls[r["run"]].append(s)
tally = collections.Counter()
with open(sys.argv[1], "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["study", "run", "mc38_panel_mutant/covered", "b16f10_panel_mutant/covered", "kras_c96_C_reads", "kras_c96_T_reads",
                "driver_gene_calls", "what_it_is", "source_of_that_statement", "sample_text"])
    for study in sorted(share):
        s, p = share[study], panel[study]
        c, t = int(s["kras_c96_C_reads"]), int(s["kras_c96_T_reads"])
        if study in WHAT:
            what = WHAT[study]
        elif c < 2 and c + t >= 8:
            what = HOST
        else:
            what = ("not explained", "")
        tally[what[0].split(":")[0]] += 1
        w.writerow([study, s["run"], "%s/%s" % (p["mutant_sites"], p["assessable_sites"]), "%s/%s" % (p["cross_mutant_sites"], p["cross_assessable_sites"]),
                    c, t, "; ".join(calls.get(s["run"], [])), what[0], what[1], s["sample_text"]])
print("studies", len(share))
for k, v in tally.most_common():
    print("  %-52s %d" % (k, v))
