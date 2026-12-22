"""Confirm candidate references against PubMed (NCBI E-utilities) before they enter the manuscript.
Each candidate is a title query; the script writes what PubMed returns: PMID, authors, title, journal, volume,
pages, year and DOI. Nothing is taken from memory: a reference enters the manuscript only from this table.
Usage: verify_refs.py <candidates.tsv> <out.tsv>   (candidates: key <tab> PubMed query)"""
import json
import sys
import time
import urllib.parse
import urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(url):
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=40) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as exc:  # network retry
            err = exc
            time.sleep(2 + 2 * attempt)
    raise SystemExit("PubMed did not answer: %s (%s)" % (url, err))


rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1], encoding="utf-8") if l.strip() and not l.startswith("#")]
out = open(sys.argv[2], "w", encoding="utf-8", newline="\n")
out.write("key\tn_hits\tpmid\tfirst_author\tn_authors\ttitle\tjournal\tvolume\tissue\tpages\tpubdate\tdoi\tquery\n")
for key, query in rows:
    s = get(BASE + "esearch.fcgi?db=pubmed&retmode=json&retmax=5&term=" + urllib.parse.quote(query))
    ids = s["esearchresult"]["idlist"]
    time.sleep(0.4)
    if not ids:
        out.write("%s\t0\t\t\t\t\t\t\t\t\t\t\t%s\n" % (key, query))
        print(key, "NO HIT", flush=True)
        continue
    d = get(BASE + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(ids))
    time.sleep(0.4)
    for pmid in ids:
        r = d["result"][pmid]
        doi = ""
        for a in r.get("articleids", []):
            if a.get("idtype") == "doi":
                doi = a.get("value", "")
        au = r.get("authors", [])
        out.write("\t".join([key, str(len(ids)), pmid, au[0]["name"] if au else "", str(len(au)), r.get("title", ""),
                             r.get("fulljournalname", ""), r.get("volume", ""), r.get("issue", ""), r.get("pages", ""),
                             r.get("pubdate", ""), doi, query]) + "\n")
        print(key, pmid, (au[0]["name"] if au else ""), r.get("title", "")[:90], r.get("source", ""),
              r.get("volume", ""), r.get("pages", ""), r.get("pubdate", ""), doi, flush=True)
out.close()
