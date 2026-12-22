"""Conjecture 290, forensic pass on the MC38 studies that had no eligible run (144 of 384).

Rule, written 2026-12-22 before any of these runs is read:
  - these studies sequenced sorted cells, other tissues, or samples whose text does not name the line, so a sample
    may hold little or no tumor. They are therefore called on POSITIVE evidence only: a study gets a tumor call when
    its run carries the published MC38 mutations (10%+ of 5+ covered panel sites) or one of the driver sets
    (Kras G12C, Kras G13R, Trp53 G263V / Apc Q186*). A study that shows none of these gets NO CALL, and is never
    counted as lacking anything;
  - one run per study: among runs with 2,000,000+ spots, a run whose text names MC38 and not B16-F10 is preferred,
    then the smallest accession;
  - same reads, patterns and thresholds as the main batches (first 6,000,000 spots).
These studies are reported separately and are not added to the registered comparisons.
Usage: select_rest.py <sel dir>
"""
import csv
import hashlib
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from select_studies import LINES

d = Path(sys.argv[1])
csv.field_size_limit(10 ** 8)
done = {r["bioproject"] for r in csv.DictReader(open(d / "final_studies_mc38.tsv", encoding="utf-8"), delimiter="\t") if r["run"]}
studies = {}
for r in csv.DictReader(open(d / "runs_mc38.tsv", encoding="utf-8"), delimiter="\t"):
    if r["bioproject"] in done or int(r["spots"] or 0) < 2000000:
        continue
    named = bool(LINES["mc38"]["name"].search(r["text"])) and not LINES["b16f10"]["name"].search(r["text"])
    studies.setdefault(r["bioproject"], []).append((0 if named else 1, r["run"][:3], int(re.sub(r"\D", "", r["run"]) or 0), r))
n = 0
with open(d / "final_studies_mc38_rest.tsv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["order", "bioproject", "sha256", "runs", "eligible_runs", "run", "spots", "layout", "published", "center", "text"])
    for i, bp in enumerate(sorted(studies, key=lambda b: hashlib.sha256(b.encode()).hexdigest()), 1):
        r = min(studies[bp])[3]
        n += 1
        w.writerow([i, bp, hashlib.sha256(bp.encode()).hexdigest()[:16], len(studies[bp]), 0, r["run"], r["spots"], r["layout"], r["published"], r["center"], r["text"][:300]])
print("studies without an eligible run that have a readable run:", n)
