"""Round 2: every sentence in which a linked paper says where its MC38 came from, for reading by hand.
For each paper linked to a called MC38 study: all sentences of its open full text that name MC38 together with a
purchase, gift or source verb and a cell word, ranked so the true cell-source sentence comes first.
Usage (from the MC38 vault source folder): source_sentences.py <pmc cache dir> <out.tsv>"""
import csv, json, os, re, sys
cache = sys.argv[1]
pmc = json.load(open(os.path.join(cache, "pmcmap.json")))
country = {r["study"]: r["country"] for r in csv.DictReader(open("frozen/study_country.tsv", encoding="utf-8"), delimiter="\t")}
pap = {}
for f in ("frozen/study_tumor_calls_240_papers.tsv", "frozen/study_tumor_calls_rest_papers.tsv"):
    for r in csv.DictReader(open(f, encoding="utf-8"), delimiter="\t"):
        if r["pmid"].strip() and r["tumor"] in ("published MC38", "KRAS G12C tumor", "KRAS G13R tumor", "APC Q186* tumor"):
            pap.setdefault(r["pmid"].strip(), {"tumor": set(), "study": set(), "journal": r["journal"], "year": r["year"]})
            pap[r["pmid"].strip()]["tumor"].add(r["tumor"]); pap[r["pmid"].strip()]["study"].add(r["study"])
VERB = re.compile(r"purchas|obtained from|were obtained|was obtained|provided by|kindly provided|gift|generous|acquired|bought|sourced|courtesy|supplied by|were from|was from|originally from|received from|came from|derived from the laboratory|from the laboratory|from the lab of|from dr|from prof", re.I)
CELL = re.compile(r"cell line|cells|cell\b", re.I)
out = csv.writer(open(sys.argv[2], "w", newline="", encoding="utf-8"), delimiter="\t", lineterminator="\n")
out.writerow(["pmid", "tumor", "country", "journal", "year", "full_text", "sentence_1", "sentence_2"])
n = 0
for p in sorted(pap, key=lambda p: (sorted(pap[p]["tumor"])[0], p)):
    d = pap[p]
    c = pmc.get(p, "")
    fn = os.path.join(cache, "PMC%s.xml" % c)
    cty = "/".join(sorted({country.get(s, "?") for s in d["study"]}))
    if not c or not os.path.exists(fn) or os.path.getsize(fn) < 20000:
        out.writerow([p, "/".join(sorted(d["tumor"])), cty, d["journal"], d["year"], "no", "", ""]); continue
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", open(fn, encoding="utf-8").read()))
    cands = []
    for s in re.split(r"(?<=[.;])\s+(?=[A-Z(])", t):
        if len(s) > 900 or not re.search(r"MC-?38|MCA-?38", s) or not VERB.search(s) or not CELL.search(s):
            continue
        score = 3 * bool(re.search(r"purchas|obtained from|gift|kindly provided|provided by|acquired|bought|sourced|supplied by", s, re.I)) \
            + 2 * bool(re.search(r"cell lines?\b", s, re.I)) - 2 * bool(re.search(r"mice were|tumou?r-bearing|antibod|fig(ure)?\.? ?\d", s, re.I)) - len(s) / 900.0
        cands.append((score, s))
    cands.sort(reverse=True)
    out.writerow([p, "/".join(sorted(d["tumor"])), cty, d["journal"], d["year"], "yes"] + [x[1][:520] for x in cands[:2]] + [""] * (2 - len(cands[:2])))
    n += bool(cands)
print("papers", len(pap), "with a candidate sentence", n)
