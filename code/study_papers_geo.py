"""Conjecture 290: second route from a study to its paper, through GEO. For every study in the tumor-call table with
no PubMed link, look up its GEO series by BioProject accession (NCBI gds) and take the series' own PubMed ids.
Rewrites the table with the added papers (column link_route says bioproject or geo). Nothing is guessed from titles.
Usage: study_papers_geo.py <in.tsv> <out.tsv>"""
import csv
import json
import sys
import time
import urllib.parse
import urllib.request

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(url):
    for i in range(6):
        try:
            return json.loads(urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "sra-study-list/1.0"}), timeout=90).read())
        except Exception:
            time.sleep(3 + 4 * i)
    return {}


rows = list(csv.DictReader(open(sys.argv[1], encoding="utf-8"), delimiter="\t"))
need = sorted({r["study"] for r in rows if not r["pmid"]})
found = {}
for n, bp in enumerate(need, 1):
    ids = get(E + "esearch.fcgi?db=gds&retmode=json&retmax=20&term=" + urllib.parse.quote('%s[All Fields] AND "gse"[Entry Type]' % bp)).get("esearchresult", {}).get("idlist", [])
    time.sleep(0.35)
    if ids:
        res = get(E + "esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids)).get("result", {})
        time.sleep(0.35)
        pm = sorted({str(p) for u in ids for p in (res.get(u, {}).get("pubmedids") or []) if res.get(u, {}).get("bioproject") == bp})
        if pm:
            found[bp] = pm
    if n % 20 == 0:
        print("looked up", n, "of", len(need), "found", len(found), flush=True)
pm = sorted({p for v in found.values() for p in v})
info = {}
for i in range(0, len(pm), 150):
    res = get(E + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(pm[i:i + 150])).get("result", {})
    info.update({p: res[p] for p in pm[i:i + 150] if p in res})
    time.sleep(0.4)
cols = list(rows[0].keys()) + ["link_route"]
with open(sys.argv[2], "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        if r["pmid"]:
            w.writerow({**r, "link_route": "bioproject"})
        elif r["study"] in found:
            for p in found[r["study"]]:
                d = info.get(p, {})
                w.writerow({**r, "pmid": p, "journal": d.get("source", ""), "year": (d.get("pubdate") or "")[:4],
                            "title": (d.get("title") or "").replace("\t", " "), "link_route": "geo"})
        else:
            w.writerow({**r, "link_route": ""})
print("studies without a paper before", len(need), "found through GEO", len(found))
