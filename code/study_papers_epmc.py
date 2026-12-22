"""Conjecture 290: third route from a study to its paper. For every study still without a paper, search Europe PMC
full text for the study's own accessions (the BioProject id and its GEO series id): a paper that deposits data names
them in its data-availability statement. Only research articles are kept; a hit is recorded with the accession that
matched. Nothing is guessed from titles.
Usage: study_papers_epmc.py <in.tsv> <out.tsv>"""
import csv
import json
import sys
import time
import urllib.parse
import urllib.request

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&pageSize=10&resultType=lite&query="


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
    accs = [bp]
    ids = get(E + "esearch.fcgi?db=gds&retmode=json&retmax=20&term=" + urllib.parse.quote('%s[All Fields] AND "gse"[Entry Type]' % bp)).get("esearchresult", {}).get("idlist", [])
    time.sleep(0.35)
    if ids:
        res = get(E + "esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids)).get("result", {})
        accs += [res[u]["accession"] for u in ids if res.get(u, {}).get("bioproject") == bp and res[u].get("accession")]
        time.sleep(0.35)
    hits = {}
    for a in accs:
        q = '"%s" AND (SRC:MED OR SRC:PMC) NOT PUB_TYPE:"Review"' % a
        for h in (get(EPMC + urllib.parse.quote(q)).get("resultList", {}).get("result") or []):
            key = h.get("pmid") or h.get("pmcid") or h.get("id")
            hits.setdefault(key, {"pmid": h.get("pmid") or "", "journal": h.get("journalTitle") or "", "year": h.get("pubYear") or "",
                                  "title": (h.get("title") or "").replace("\t", " "), "matched": a})
        time.sleep(0.25)
    if hits and len(hits) <= 3:        # an accession cited by many papers is a reused dataset, not this study's paper
        found[bp] = list(hits.values())
    if n % 20 == 0:
        print("searched", n, "of", len(need), "found", len(found), flush=True)
cols = list(rows[0].keys()) + (["matched_accession"] if "matched_accession" not in rows[0] else [])
with open(sys.argv[2], "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for r in rows:
        if r["pmid"] or r["study"] not in found:
            w.writerow({**r, "matched_accession": ""})
        else:
            for h in found[r["study"]]:
                w.writerow({**r, "pmid": h["pmid"], "journal": h["journal"], "year": h["year"], "title": h["title"],
                            "link_route": "europepmc-fulltext", "matched_accession": h["matched"]})
print("studies without a paper before", len(need), "found through Europe PMC full text", len(found))
