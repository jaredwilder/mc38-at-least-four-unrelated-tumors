"""Conjecture 290, DNA confirmation, second route: do the projects whose RNA shows the KRAS G12C or KRAS G13R tumor
also hold DNA-derived runs (genomic source: exome, genome, ChIP, ATAC, bisulfite ...)? Lists every such run.
Usage: dna_in_projects.py <tumor_calls_240.csv> <out.tsv>"""
import csv
import sys
import time
import urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from select_studies import EUTILS, get

want = [(r["study"], r["tumor"]) for r in csv.DictReader(open(sys.argv[1])) if r["tumor"] in ("KRAS G12C tumor", "KRAS G13R tumor")]
out = []
for n, (bp, tumor) in enumerate(want, 1):
    term = '%s[BioProject] AND "genomic"[Source]' % bp
    es = ET.fromstring(get(EUTILS + "esearch.fcgi?db=sra&retmax=200&term=" + urllib.parse.quote(term)))
    ids = [e.text for e in es.findall("IdList/Id")]
    time.sleep(0.35)
    if ids:
        root = ET.fromstring(get(EUTILS + "efetch.fcgi?db=sra&retmode=xml&id=" + ",".join(ids)))
        for pkg in root.findall("EXPERIMENT_PACKAGE"):
            strat = pkg.findtext("EXPERIMENT/DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_STRATEGY") or ""
            title = (pkg.findtext("EXPERIMENT/TITLE") or "").replace("\t", " ")[:120]
            for run in pkg.findall("RUN_SET/RUN"):
                out.append([bp, tumor, run.get("accession"), strat, run.get("total_spots"), title])
        time.sleep(0.35)
    if n % 20 == 0:
        print("checked", n, "of", len(want), "runs found", len(out), flush=True)
with open(sys.argv[2], "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["study", "tumor", "run", "strategy", "spots", "title"])
    w.writerows(out)
import collections
print("projects checked", len(want), "with genomic-source runs", len({r[0] for r in out}))
print(collections.Counter(r[3] for r in out))
print(sorted({(r[0], r[1], r[3]) for r in out})[:40])
