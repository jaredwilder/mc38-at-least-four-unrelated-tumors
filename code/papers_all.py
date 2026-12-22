"""Conjecture 290: the paper behind each of the 240 called MC38 studies. Reads tumor_calls_240.csv, writes the
starting table that study_papers_geo.py and study_papers_epmc.py extend. First route: NCBI BioProject -> PubMed.
Usage: papers_all.py <tumor_calls_240.csv> <final_studies_mc38.tsv> <out.tsv>"""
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


text = {r["bioproject"]: r["text"] for r in csv.DictReader(open(sys.argv[2], encoding="utf-8"), delimiter="\t")}
rows = list(csv.DictReader(open(sys.argv[1])))
for i in range(0, len(rows), 40):
    chunk = rows[i:i + 40]
    term = " OR ".join("%s[Project Accession]" % r["study"] for r in chunk)
    uids = get(E + "esearch.fcgi?db=bioproject&retmode=json&retmax=200&term=" + urllib.parse.quote(term)).get("esearchresult", {}).get("idlist", [])
    time.sleep(0.4)
    if not uids:
        continue
    summ = get(E + "esummary.fcgi?db=bioproject&retmode=json&id=" + ",".join(uids)).get("result", {})
    acc2uid = {summ[u].get("project_acc"): u for u in uids if u in summ}
    time.sleep(0.4)
    link = get(E + "elink.fcgi?dbfrom=bioproject&db=pubmed&retmode=json&" + "&".join("id=" + u for u in uids))
    uid2pm = {str(ls.get("ids", [""])[0]): [str(x) for db in ls.get("linksetdbs", []) for x in db.get("links", [])] for ls in link.get("linksets", [])}
    for r in chunk:
        r["pmids"] = uid2pm.get(acc2uid.get(r["study"], ""), [])
    time.sleep(0.4)
    print("linked", min(i + 40, len(rows)), "of", len(rows), flush=True)
pm = sorted({p for r in rows for p in r.get("pmids", [])})
info = {}
for i in range(0, len(pm), 150):
    res = get(E + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(pm[i:i + 150])).get("result", {})
    info.update({p: res[p] for p in pm[i:i + 150] if p in res})
    time.sleep(0.4)
with open(sys.argv[3], "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["study", "run", "deposited", "tumor", "published_panel_sites", "pmid", "journal", "year", "title", "sample_text"])
    for r in rows:
        for p in (r.get("pmids") or [""]):
            d = info.get(p, {})
            w.writerow([r["study"], r["run"], r["deposited"], r["tumor"], r["published_panel_sites"], p, d.get("source", ""),
                        (d.get("pubdate") or "")[:4], (d.get("title") or "").replace("\t", " "), (text.get(r["study"]) or "")[:160].replace("\t", " ")])
print("studies", len(rows), "with a linked paper", sum(1 for r in rows if r.get("pmids")))
