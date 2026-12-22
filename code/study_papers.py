"""Conjecture 290, downstream step: which tumor each MC38-labelled study used, and the paper it belongs to.

Tumor call per study (from the frozen per-study tables and the driver-gene read counts):
  published MC38   carries the published MC38 mutations (mutant allele at 10% or more of assessable Yadav 2014 sites)
  KRAS G12C tumor  lacks them AND carries Kras G12C (2+ mutant reads and 10%+ of 8+ reads at coding position 34)
  lacks published mutations, Kras not covered     lacks them, fewer than 8 reads at the Kras position
  lacks published mutations, Kras normal          lacks them, 8+ reads at the position, no G12C
  not readable     fewer than 5 assessable panel sites
Papers: NCBI E-utilities, BioProject -> PubMed links (elink), then PubMed summaries. A study with no linked paper is
listed with none; nothing is guessed from titles.
Usage: study_papers.py <out.tsv> <studies csv>:<driver_sites tsv>:<study list tsv> [more triples ...]
"""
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
            return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "sra-study-list/1.0"}), timeout=90).read()
        except Exception:
            time.sleep(3 + 4 * i)
    return b"{}"


rows = []
for triple in sys.argv[2:]:
    studies, sites, listing = triple.split(":", 2) if not triple[1:3] == ":/" else triple.rsplit(":", 2)
    kras = {}
    for r in csv.DictReader(open(sites), delimiter="\t"):
        if r["gene"] == "Kras" and r["cds_pos"] == "34" and r["alt"] == "T":
            kras[r["run"]] = (int(r["mut"]), int(r["ref"]))
    text = {r["bioproject"]: r for r in csv.DictReader(open(listing, encoding="utf-8"), delimiter="\t")}
    for r in csv.DictReader(open(studies)):
        if r["line"] != "mc38":
            continue
        a, m = int(r["assessable_sites"]), int(r["mutant_sites"])
        km, kr = kras.get(r["run"], (0, 0))
        if a < 5:
            call = "not readable"
        elif m * 10 >= a:
            call = "published MC38"
        elif km + kr < 8:
            call = "lacks published mutations, Kras not covered"
        elif km >= 2 and km * 10 >= km + kr:
            call = "KRAS G12C tumor"
        else:
            call = "lacks published mutations, Kras normal"
        rows.append({"study": r["study"], "run": r["run"], "published": r["published"], "tumor": call,
                     "panel": "%d/%d" % (m, a), "kras_g12c_reads": "%d/%d" % (km, km + kr),
                     "sample_text": (text.get(r["study"], {}).get("text") or "")[:160].replace("\t", " ")})
# BioProject accession -> uid -> pubmed ids
for i in range(0, len(rows), 40):
    chunk = rows[i:i + 40]
    term = " OR ".join("%s[Project Accession]" % r["study"] for r in chunk)
    es = json.loads(get(E + "esearch.fcgi?db=bioproject&retmode=json&retmax=200&term=" + urllib.parse.quote(term)) or b"{}")
    uids = es.get("esearchresult", {}).get("idlist", [])
    if not uids:
        continue
    summ = json.loads(get(E + "esummary.fcgi?db=bioproject&retmode=json&id=" + ",".join(uids)) or b"{}").get("result", {})
    acc2uid = {summ[u].get("project_acc"): u for u in uids if u in summ}
    for r in chunk:
        r["uid"] = acc2uid.get(r["study"], "")
    time.sleep(0.4)
    link = json.loads(get(E + "elink.fcgi?dbfrom=bioproject&db=pubmed&retmode=json&" + "&".join("id=" + u for u in uids)) or b"{}")
    uid2pm = {}
    for ls in link.get("linksets", []):
        ids = [x for db in ls.get("linksetdbs", []) for x in db.get("links", [])]
        uid2pm[str(ls.get("ids", [""])[0])] = [str(x) for x in ids]
    for r in chunk:
        r["pmids"] = uid2pm.get(r.get("uid", ""), [])
    time.sleep(0.4)
    print("linked", min(i + 40, len(rows)), "of", len(rows), flush=True)
pm = sorted({p for r in rows for p in r.get("pmids", [])})
info = {}
for i in range(0, len(pm), 150):
    res = json.loads(get(E + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(pm[i:i + 150])) or b"{}").get("result", {})
    for p in pm[i:i + 150]:
        if p in res:
            info[p] = res[p]
    time.sleep(0.4)
with open(sys.argv[1], "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["study", "run", "deposited", "tumor", "published_panel_sites", "kras_g12c_reads", "pmid", "journal", "year", "title", "sample_text"])
    for r in rows:
        ps = r.get("pmids") or [""]
        for p in ps:
            d = info.get(p, {})
            w.writerow([r["study"], r["run"], r["published"], r["tumor"], r["panel"], r["kras_g12c_reads"], p,
                        d.get("source", ""), (d.get("pubdate") or "")[:4], (d.get("title") or "").replace("\t", " "), r["sample_text"]])
tally = {}
for r in rows:
    k = (r["tumor"], bool(r.get("pmids")))
    tally[k] = tally.get(k, 0) + 1
for k in sorted(tally):
    print("%-48s paper linked=%s  %d" % (k[0], k[1], tally[k]))
print("studies", len(rows), "with a linked paper", sum(1 for r in rows if r.get("pmids")), "distinct papers", len(pm))
