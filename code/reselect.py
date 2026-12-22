"""Conjecture 290: final study lists, rebuilt from the saved SRA listings (runs_<line>.tsv) with one added rule.

Added 2026-12-21 22:25 UTC, before any genotype was read: a run whose own sample text names BOTH lines cannot be
assigned to one line and is not eligible (found because one run was picked for both lists). Everything else is as in
select_studies.py: line named, no EXCLUDE term, at least 2,000,000 spots, smallest accession per BioProject, studies in
sha256 order of the BioProject accession.
Usage: reselect.py <sel dir>
"""
import csv, hashlib, re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from select_studies import LINES

def acc_key(a):
    return (a[:3], int(re.sub(r"\D", "", a) or 0))

d = Path(sys.argv[1])
csv.field_size_limit(10 ** 8)
for line in ("mc38", "b16f10"):
    other = LINES["b16f10" if line == "mc38" else "mc38"]["name"]
    studies, both = {}, 0
    with open(d / ("runs_%s.tsv" % line), encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            st = studies.setdefault(r["bioproject"], {"runs": 0, "eligible": []})
            st["runs"] += 1
            if r["named"] == "1" and not r["excluded"] and int(r["spots"] or 0) >= 2000000:
                if other.search(r["text"]):
                    both += 1
                    continue
                st["eligible"].append(r)
    ordered = sorted(studies, key=lambda b: hashlib.sha256(b.encode()).hexdigest())
    n = 0
    with open(d / ("final_studies_%s.tsv" % line), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["order", "bioproject", "sha256", "runs", "eligible_runs", "run", "spots", "layout", "published", "center", "text"])
        for i, bp in enumerate(ordered, 1):
            st = studies[bp]
            if st["eligible"]:
                n += 1
                r = min(st["eligible"], key=lambda r: acc_key(r["run"]))
                w.writerow([i, bp, hashlib.sha256(bp.encode()).hexdigest()[:16], st["runs"], len(st["eligible"]), r["run"], r["spots"], r["layout"], r["published"], r["center"], r["text"][:300]])
            else:
                w.writerow([i, bp, hashlib.sha256(bp.encode()).hexdigest()[:16], st["runs"], 0, "", "", "", "", "", ""])
    print(line, "studies", len(studies), "with an eligible run", n, "runs set aside for naming both lines", both)
