"""Calibration runs: normal C57BL/6 mouse tissue RNA-seq (no tumor line). The first 6 studies, in sha256 order of
BioProject, whose sample text says wild type colon or skin and names no cell line or tumor; smallest run each."""
import hashlib, re, sys, urllib.parse, urllib.request, xml.etree.ElementTree as ET
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
q = '("C57BL/6J"[All Fields]) AND ("wild type"[All Fields]) AND (colon[All Fields] OR skin[All Fields]) AND "Mus musculus"[Organism] AND "rna seq"[Strategy] AND "transcriptomic"[Source]'
def get(u):
    return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "sra-study-list/1.0"}), timeout=120).read()
es = ET.fromstring(get(E + "esearch.fcgi?db=sra&usehistory=y&retmax=0&term=" + urllib.parse.quote(q)))
n, we, qk = int(es.findtext("Count")), es.findtext("WebEnv"), es.findtext("QueryKey")
root = ET.fromstring(get(E + "efetch.fcgi?db=sra&retmode=xml&WebEnv=%s&query_key=%s&retstart=0&retmax=400" % (we, qk)))
bad = re.compile(r"tumou?r|cancer|carcinoma|melanoma|cell line|mc-?38|b16|organoid|single|sorted|knock|\bko\b|-/-|mutant|treated|infect|dss|colitis", re.I)
st = {}
for p in root.findall("EXPERIMENT_PACKAGE"):
    bp = next((x.text for x in p.findall("STUDY/IDENTIFIERS/EXTERNAL_ID") if x.get("namespace") == "BioProject"), "")
    text = " | ".join([e.text or "" for e in p.findall("EXPERIMENT/TITLE") + p.findall("SAMPLE/TITLE")] + ["%s=%s" % (a.findtext("TAG"), a.findtext("VALUE")) for a in p.findall("SAMPLE/SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE")])
    if not bp or bad.search(text) or not re.search(r"wild[\s-]?type|\bwt\b", text, re.I):
        continue
    for r in p.findall("RUN_SET/RUN"):
        if int(r.get("total_spots") or 0) >= 6000000:
            st.setdefault(bp, []).append((r.get("accession"), text[:140]))
print("records", n, "studies", len(st), file=sys.stderr)
for bp in sorted(st, key=lambda b: hashlib.sha256(b.encode()).hexdigest())[:6]:
    run, text = min(st[bp])
    print(run, bp, text.encode("ascii", "replace").decode(), sep="\t")
