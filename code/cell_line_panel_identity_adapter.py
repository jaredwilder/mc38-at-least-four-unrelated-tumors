"""Genome Gazing conjecture 290 adapter: does a study labelled as a cell line carry that line's published mutations?

Reads one per-study CSV built from public SRA RNA-seq reads (exact 31-mer counts of the reference and mutant allele at
each site of a published mutation panel; the reads are streamed outside the loop door and the per-study table arrives
by the upload door). One row = one study (one BioProject, one run, one lab's culture of the line).

Input header (exact):
  study, line, run, reads, assessable_sites, mutant_sites, cross_assessable_sites, cross_mutant_sites, published, status
    line              mc38 | b16f10 (the label the study's own samples carry)
    assessable_sites  panel sites of the study's own line with reference + mutant 31-mer count >= 8
    mutant_sites      of those, sites where the mutant 31-mer count is >= 2
    cross_*           the same two counts on the OTHER line's panel (not used for the outcome)

Frozen here, exactly as registered on question ask_2b1e4b684b8a (hyp_c4b12a1c5d11, 2026-12-21 21:56 UTC):
  - a study with fewer than 5 assessable sites on its own panel is dropped before the outcome is read, and counted;
  - event = 1 when the study LACKS its own line's panel: mutant allele at fewer than 10% of assessable sites;
  - group = exposure (labelled MC38, MC38 panel) or comparator (labelled B16-F10, B16-F10 panel).
Refuses rather than guesses. Standard library only.
"""
from __future__ import annotations

import csv
import hashlib
import io
from pathlib import Path

UNIT = "fraction"
LEVEL = "cell"
HEADER = ["study", "line", "run", "reads", "assessable_sites", "mutant_sites", "cross_assessable_sites",
          "cross_mutant_sites", "published", "status"]
GROUP = {"mc38": "exposure", "b16f10": "comparator"}
MIN_SITES = 5
LACK_NUM, LACK_DEN = 1, 10          # lacks the panel when mutant_sites / assessable_sites < 1/10
MIN_PER_ARM = 10
# A cohort's layout and mapping pins carry the cohort's own name, so two cohorts of different studies never share
# them (the replication door reads a shared pin as the same data). The two first-batch cohorts keep the pins their
# signed results were bound with (loop_dd1482f4c78f4478, loop_659fdd3831a59741).
FIRST_BOUND = ("sra-mc38-b16f10-first80", "sra-mc38-b16f10-first80-fulldepth")


def build_table(studies_path: Path, cohort: str = "sra-mc38-b16f10-first80") -> dict:
    studies_path = Path(studies_path)
    if not cohort or any(ch not in "abcdefghijklmnopqrstuvwxyz0123456789-" for ch in cohort):
        raise ValueError("cohort is a short lower-case name (letters, digits, hyphen)")
    raw = studies_path.read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8")))
    if (reader.fieldnames or []) != HEADER:
        raise ValueError("unreviewed header: expected %s" % HEADER)
    seen_study, seen_run, rows = set(), set(), []
    counts = {"rows": 0, "run_not_read": 0, "too_few_assessable_sites": 0}
    for r in reader:
        counts["rows"] += 1
        line = r["line"]
        if line not in GROUP:
            raise ValueError("unreviewed line %r in row %d" % (line, counts["rows"]))
        key = (line, r["study"])
        if not r["study"] or key in seen_study:
            raise ValueError("missing or duplicate study %s" % (key,))
        seen_study.add(key)
        try:
            a, m = int(r["assessable_sites"]), int(r["mutant_sites"])
        except ValueError:
            raise ValueError("non-integer site count in row %d" % counts["rows"])
        if a < 0 or m < 0 or m > a:
            raise ValueError("impossible site counts in row %d" % counts["rows"])
        if not r["run"] or r["status"] == "run_not_read":
            if a or m:
                raise ValueError("a run that was not read carries counts (row %d)" % counts["rows"])
            counts["run_not_read"] += 1
            continue
        if r["run"] in seen_run:
            raise ValueError("run %s appears twice" % r["run"])
        seen_run.add(r["run"])
        if a < MIN_SITES:
            counts["too_few_assessable_sites"] += 1
            continue
        lacks = 1 if m * LACK_DEN < a * LACK_NUM else 0
        rows.append((GROUP[line], r["study"], lacks))
    arms = {g: sum(1 for grp, _, _ in rows if grp == g) for g in ("exposure", "comparator")}
    if min(arms.values()) < MIN_PER_ARM:
        raise ValueError("an arm has fewer than %d studies: %s" % (MIN_PER_ARM, arms))
    rows.sort()
    out = io.StringIO(newline="")
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["case_id", "group", "event"])
    for i, (grp, _, lacks) in enumerate(rows, 1):
        w.writerow(["study-%04d" % i, grp, lacks])
    data = out.getvalue().encode("utf-8")
    spec = "c290;own-panel;min-sites=%d;lacks<%d/%d;one-row-per-study" % (MIN_SITES, LACK_NUM, LACK_DEN)
    layout = ",".join(HEADER)
    if cohort not in FIRST_BOUND:
        spec += ";cohort=" + cohort
        layout += ";cohort=" + cohort
    return {
        "status": "ADAPTER_TABLE_BUILT_NOT_A_VERDICT",
        "release": "%s:studies:%s" % (cohort, hashlib.sha256(raw).hexdigest()[:16]),
        "level": LEVEL,
        "unit": UNIT,
        "eligibility": {"studies": len(rows), "arms": arms,
                        "lack_panel": {g: sum(e for grp, _, e in rows if grp == g) for g in arms}, **counts},
        "groups": {"exposure": "study labelled MC38, read against the published MC38 mutations",
                   "comparator": "study labelled B16-F10, read against the published B16-F10 mutations"},
        "rows": len(rows),
        "shape": "arms",
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "layout_sha256": hashlib.sha256(layout.encode()).hexdigest(),
        "mapping_sha256": hashlib.sha256(spec.encode()).hexdigest(),
        "split_sha256": hashlib.sha256(("arms;" + spec).encode()).hexdigest(),
        "data_sha256": hashlib.sha256(data).hexdigest(),
        "table_csv": data.decode("utf-8"),
    }
