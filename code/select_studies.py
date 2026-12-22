"""Conjecture 290: enumerate public SRA RNA-seq studies labelled MC38 or B16-F10 and pick one run per study.

Rules fixed before any read is counted (registered on hyp_c4b12a1c5d11, question ask_2b1e4b684b8a):
  - NCBI SRA search, Mus musculus, strategy RNA-Seq, source TRANSCRIPTOMIC (bulk; single-cell sources are not searched);
  - one study = one BioProject;
  - an eligible run's own sample text (experiment title, sample title, sample attributes) names the line and
    carries none of the EXCLUDE terms (sorted immune or stromal cells, other tissues, single-cell libraries);
  - the study's run = the eligible run with the smallest accession;
  - studies are taken in the order of sha256(BioProject accession).
Standard library only. Writes runs_<line>.tsv and studies_<line>.tsv in the output folder.
"""
from __future__ import annotations

import csv
import hashlib
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
LINES = {
    "mc38": {"query": '("MC38"[All Fields] OR "MC-38"[All Fields])', "name": re.compile(r"\bmc[\s\-_]?38", re.I)},
    "b16f10": {"query": '("B16F10"[All Fields] OR "B16-F10"[All Fields])', "name": re.compile(r"\bb16[\s\-_]?f10", re.I)},
}
COMMON = ' AND "Mus musculus"[Organism] AND "rna seq"[Strategy] AND "transcriptomic"[Source]'
EXCLUDE = re.compile(
    r"cd8|cd4|cd45|cd3|cd11|t[\s\-]?cell|tcell|\btil|treg|lymphocyte|macrophage|\btam\b|myeloid|mdsc|neutrophil|"
    r"\bnk\b|nk[\s\-]cell|dendritic|\bdcs?\b|monocyte|b[\s\-]cell|fibroblast|\bcaf|endotheli|spleen|splenocyte|"
    r"lymph[\s\-]?node|\btdln|sorted|facs|single[\s\-]?cell|scrna|blood|pbmc|bone[\s\-]?marrow|bmdm|liver|lung|"
    r"brain|microglia|thymus|co[\s\-]?cultur|exosome|vesicle|ot[\s\-]?[i1]\b|pmel|car[\s\-]?t",
    re.I,
)


def get(url: str, tries: int = 6) -> bytes:
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "sra-study-list/1.0"}), timeout=120) as r:
                return r.read()
        except Exception as e:  # network: retry with backoff
            if i == tries - 1:
                raise
            time.sleep(3 + 4 * i)
    return b""


def sample_text(pkg: ET.Element) -> str:
    parts = []
    for path in ("EXPERIMENT/TITLE", "SAMPLE/TITLE", "SAMPLE/DESCRIPTION", "EXPERIMENT/DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_NAME"):
        for e in pkg.findall(path):
            if e.text:
                parts.append(e.text)
    for a in pkg.findall("SAMPLE/SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE"):
        t, v = a.findtext("TAG") or "", a.findtext("VALUE") or ""
        parts.append("%s=%s" % (t, v))
    return " | ".join(p.replace("\t", " ").replace("\n", " ") for p in parts)


def main(line: str, out: Path) -> None:
    cfg = LINES[line]
    term = urllib.parse.quote(cfg["query"] + COMMON)
    es = ET.fromstring(get(EUTILS + "esearch.fcgi?db=sra&usehistory=y&retmax=0&term=" + term))
    count, webenv, qk = int(es.findtext("Count")), es.findtext("WebEnv"), es.findtext("QueryKey")
    print(line, "sra records", count, flush=True)
    rows = []
    step = 200
    for start in range(0, count, step):
        xml = get(EUTILS + "efetch.fcgi?db=sra&retmode=xml&WebEnv=%s&query_key=%s&retstart=%d&retmax=%d" % (webenv, qk, start, step))
        root = ET.fromstring(xml)
        for pkg in root.findall("EXPERIMENT_PACKAGE"):
            bp = ""
            for x in pkg.findall("STUDY/IDENTIFIERS/EXTERNAL_ID"):
                if x.get("namespace") == "BioProject":
                    bp = x.text or ""
            if not bp:
                bp = (pkg.find("STUDY").get("accession") if pkg.find("STUDY") is not None else "") or ""
            lib = pkg.find("EXPERIMENT/DESIGN/LIBRARY_DESCRIPTOR")
            layout = "PAIRED" if lib is not None and lib.find("LIBRARY_LAYOUT/PAIRED") is not None else "SINGLE"
            text = sample_text(pkg)
            center = (pkg.find("SUBMISSION").get("center_name") if pkg.find("SUBMISSION") is not None else "") or ""
            for run in pkg.findall("RUN_SET/RUN"):
                rows.append({
                    "run": run.get("accession"), "bioproject": bp, "spots": run.get("total_spots") or "0",
                    "bases": run.get("total_bases") or "0", "published": (run.get("published") or "")[:10],
                    "layout": layout, "center": center.replace("\t", " "), "text": text,
                })
        print("  fetched", min(start + step, count), "of", count, flush=True)
        time.sleep(0.4)
    out.mkdir(parents=True, exist_ok=True)
    cols = ["run", "bioproject", "spots", "bases", "published", "layout", "center", "named", "excluded", "text"]
    studies = {}
    with open(out / ("runs_%s.tsv" % line), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in sorted(rows, key=lambda r: (r["bioproject"], r["run"])):
            r["named"] = "1" if cfg["name"].search(r["text"]) else "0"
            m = EXCLUDE.search(r["text"])
            r["excluded"] = m.group(0).lower() if m else ""
            w.writerow([r[c] for c in cols])
            st = studies.setdefault(r["bioproject"], {"runs": 0, "eligible": []})
            st["runs"] += 1
            if r["named"] == "1" and not r["excluded"] and int(r["spots"] or 0) >= 2000000:
                st["eligible"].append(r)

    def acc_key(a: str):
        return (a[:3], int(re.sub(r"\D", "", a) or 0))

    ordered = sorted(studies, key=lambda b: hashlib.sha256(b.encode()).hexdigest())
    with open(out / ("studies_%s.tsv" % line), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["order", "bioproject", "sha256", "runs", "eligible_runs", "run", "spots", "layout", "published", "center", "text"])
        n = 0
        for i, bp in enumerate(ordered, 1):
            st = studies[bp]
            if st["eligible"]:
                n += 1
                r = min(st["eligible"], key=lambda r: acc_key(r["run"]))
                w.writerow([i, bp, hashlib.sha256(bp.encode()).hexdigest()[:16], st["runs"], len(st["eligible"]), r["run"], r["spots"], r["layout"], r["published"], r["center"], r["text"][:300]])
            else:
                w.writerow([i, bp, hashlib.sha256(bp.encode()).hexdigest()[:16], st["runs"], 0, "", "", "", "", "", ""])
    print(line, "runs", len(rows), "studies", len(studies), "studies with an eligible run", n, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]))
