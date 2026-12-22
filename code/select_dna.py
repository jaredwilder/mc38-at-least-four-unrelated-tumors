"""Conjecture 290, DNA confirmation: public SRA exome and genome studies labelled MC38, one run per study.

Same rules as the RNA lists (select_studies.py, reselect.py), on DNA libraries:
  - NCBI SRA search, Mus musculus, strategy WXS or WGS, source GENOMIC;
  - one study = one BioProject; a study already read as RNA keeps its BioProject id, so the overlap is visible;
  - an eligible run's own sample text names MC38, names no B16-F10, carries no EXCLUDE term, and adds one DNA rule:
    no word marking a matched normal sample (normal, germline, tail, control tissue), fixed before any read;
  - the study's run = the eligible run with the smallest accession, exome before genome;
  - studies in the order of sha256(BioProject accession).
Usage: select_dna.py <out dir>
"""
import csv
import hashlib
import re
import sys
import time
import urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from select_studies import EUTILS, EXCLUDE, LINES, get, sample_text

NORMAL = re.compile(r"\bnormal\b|germline|\btail\b|control tissue|matched control|wild[\s-]?type mouse", re.I)
QUERY = LINES["mc38"]["query"] + ' AND "Mus musculus"[Organism] AND ("wxs"[Strategy] OR "wgs"[Strategy]) AND "genomic"[Source]'


def acc_key(a):
    return (a[:3], int(re.sub(r"\D", "", a) or 0))


def main(out: Path) -> None:
    es = ET.fromstring(get(EUTILS + "esearch.fcgi?db=sra&usehistory=y&retmax=0&term=" + urllib.parse.quote(QUERY)))
    count, webenv, qk = int(es.findtext("Count")), es.findtext("WebEnv"), es.findtext("QueryKey")
    print("sra records", count, flush=True)
    studies = {}
    nruns = 0
    for start in range(0, count, 200):
        root = ET.fromstring(get(EUTILS + "efetch.fcgi?db=sra&retmode=xml&WebEnv=%s&query_key=%s&retstart=%d&retmax=200" % (webenv, qk, start)))
        for pkg in root.findall("EXPERIMENT_PACKAGE"):
            bp = next((x.text for x in pkg.findall("STUDY/IDENTIFIERS/EXTERNAL_ID") if x.get("namespace") == "BioProject"), "") or ""
            text = sample_text(pkg)
            strategy = pkg.findtext("EXPERIMENT/DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_STRATEGY") or ""
            st = studies.setdefault(bp, {"runs": 0, "eligible": []})
            for run in pkg.findall("RUN_SET/RUN"):
                st["runs"] += 1
                nruns += 1
                ok = (LINES["mc38"]["name"].search(text) and not LINES["b16f10"]["name"].search(text)
                      and not EXCLUDE.search(text) and not NORMAL.search(text) and int(run.get("total_spots") or 0) >= 2000000)
                if ok:
                    st["eligible"].append({"run": run.get("accession"), "strategy": strategy, "spots": run.get("total_spots"),
                                           "published": (run.get("published") or "")[:10], "text": text[:300]})
        print("  fetched", min(start + 200, count), "of", count, flush=True)
        time.sleep(0.4)
    out.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(out / "final_studies_mc38_dna.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["order", "bioproject", "sha256", "runs", "eligible_runs", "run", "spots", "strategy", "published", "text"])
        for i, bp in enumerate(sorted(studies, key=lambda b: hashlib.sha256(b.encode()).hexdigest()), 1):
            st = studies[bp]
            if not st["eligible"]:
                w.writerow([i, bp, hashlib.sha256(bp.encode()).hexdigest()[:16], st["runs"], 0, "", "", "", "", ""])
                continue
            n += 1
            r = min(st["eligible"], key=lambda r: (0 if r["strategy"] == "WXS" else 1, acc_key(r["run"])))
            w.writerow([i, bp, hashlib.sha256(bp.encode()).hexdigest()[:16], st["runs"], len(st["eligible"]), r["run"], r["spots"], r["strategy"], r["published"], r["text"]])
    print("runs", nruns, "studies", len(studies), "studies with an eligible run", n, flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
