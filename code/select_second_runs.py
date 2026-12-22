"""Conjecture 290: pick a SECOND run from the same study, to test whether one run per study speaks for the study.
Takes the first N studies of each of the two main tumors (in the frozen table's own order, which is sha256 order),
asks NCBI for every run of the study's BioProject, keeps RNA-Seq / transcriptomic runs other than the one already
read, and takes the one with the largest accession number (the run farthest from the first).
Usage (from the vault root): select_second_runs.py <n per tumor> <out.tsv>
"""
import csv, io, json, re, sys, time, urllib.request
U = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
n, out = int(sys.argv[1]), sys.argv[2]


def get(url):
    for k in range(5):
        try:
            return urllib.request.urlopen(url, timeout=60).read().decode("utf-8", "replace")
        except Exception:
            time.sleep(2 + 2 * k)
    return ""


rows = list(csv.DictReader(open("frozen/case-counts/tumor_calls_240.csv")))
picked = []
for tumor in ("KRAS G12C tumor", "published MC38"):
    k = 0
    for r in rows:
        if r["tumor"] != tumor or k >= n:
            continue
        ids = json.loads(get(U + "esearch.fcgi?db=sra&retmax=200&retmode=json&term=" + r["study"]) or "{}").get("esearchresult", {}).get("idlist", [])
        time.sleep(0.4)
        if len(ids) < 2:
            continue
        info = get(U + "efetch.fcgi?db=sra&rettype=runinfo&retmode=text&id=" + ",".join(ids))
        time.sleep(0.4)
        cand = [x for x in csv.DictReader(io.StringIO(info)) if x.get("Run") and x["Run"] != r["run"] and x.get("BioProject") == r["study"]
                and x.get("LibraryStrategy") == "RNA-Seq" and x.get("LibrarySource") == "TRANSCRIPTOMIC" and int(x.get("spots") or 0) >= 4000000]
        if not cand:
            continue
        c = max(cand, key=lambda x: int(re.sub(r"\D", "", x["Run"])))
        picked.append([r["study"], tumor, r["run"], c["Run"], c["spots"], c.get("SampleName", "")])
        k += 1
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["study", "tumor_call_first_run", "first_run", "second_run", "spots", "sample_name"])
    w.writerows(picked)
print("picked", len(picked))
