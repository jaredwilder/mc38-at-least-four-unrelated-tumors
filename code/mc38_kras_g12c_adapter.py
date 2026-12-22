"""Genome Gazing conjecture 290, second test: is Kras G12C carried by the MC38-labelled studies that lack the published
MC38 mutations, and not by the ones that carry them?

Reads one per-study CSV built from public SRA RNA-seq reads. One row = one study (one BioProject, one run).

Input header (exact):
  study, run, panel_assessable_sites, panel_mutant_sites, kras_reads, kras_mutant_reads
    panel_*            the study's counts on the published MC38 mutation panel (Yadav et al. 2014), as in
                       cell_line_panel_identity_adapter
    kras_reads         mutant + reference 31-mer count centred on Kras coding position 34
    kras_mutant_reads  the G to T (G12C) 31-mer count at that position

Frozen here, exactly as registered on question ask_19c7e6e551c4 (hyp_4d38b1386f9b, 2026-12-22 00:13 UTC):
  - a study needs at least 5 assessable panel sites and at least 8 reads at the Kras position, or it is dropped and
    counted;
  - group = exposure when the study LACKS the published panel (mutant allele at fewer than 10% of assessable sites),
    comparator when it carries it;
  - event = 1 when the run carries Kras G12C: mutant count at least 2 and at least 10% of the reads at the position.
Refuses rather than guesses. Standard library only.
"""
from __future__ import annotations

import csv
import hashlib
import io
from pathlib import Path

UNIT = "fraction"
LEVEL = "cell"
HEADER = ["study", "run", "panel_assessable_sites", "panel_mutant_sites", "kras_reads", "kras_mutant_reads"]
MIN_SITES = 5
MIN_KRAS_READS = 8
MIN_MUT_READS = 2
MIN_PER_ARM = 10


def build_table(studies_path: Path, cohort: str = "sra-mc38-studies-81-160") -> dict:
    studies_path = Path(studies_path)
    if not cohort or any(ch not in "abcdefghijklmnopqrstuvwxyz0123456789-" for ch in cohort):
        raise ValueError("cohort is a short lower-case name (letters, digits, hyphen)")
    raw = studies_path.read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8")))
    if (reader.fieldnames or []) != HEADER:
        raise ValueError("unreviewed header: expected %s" % HEADER)
    seen_study, seen_run, rows = set(), set(), []
    counts = {"rows": 0, "too_few_panel_sites": 0, "too_few_kras_reads": 0}
    for r in reader:
        counts["rows"] += 1
        if not r["study"] or r["study"] in seen_study or not r["run"] or r["run"] in seen_run:
            raise ValueError("missing or duplicate study or run in row %d" % counts["rows"])
        seen_study.add(r["study"])
        seen_run.add(r["run"])
        try:
            a, m = int(r["panel_assessable_sites"]), int(r["panel_mutant_sites"])
            k, km = int(r["kras_reads"]), int(r["kras_mutant_reads"])
        except ValueError:
            raise ValueError("non-integer count in row %d" % counts["rows"])
        if min(a, m, k, km) < 0 or m > a or km > k:
            raise ValueError("impossible counts in row %d" % counts["rows"])
        if a < MIN_SITES:
            counts["too_few_panel_sites"] += 1
            continue
        if k < MIN_KRAS_READS:
            counts["too_few_kras_reads"] += 1
            continue
        group = "exposure" if m * 10 < a else "comparator"
        event = 1 if (km >= MIN_MUT_READS and km * 10 >= k) else 0
        rows.append((group, r["study"], event))
    arms = {g: sum(1 for grp, _, _ in rows if grp == g) for g in ("exposure", "comparator")}
    if min(arms.values()) < MIN_PER_ARM:
        raise ValueError("an arm has fewer than %d studies: %s" % (MIN_PER_ARM, arms))
    rows.sort()
    out = io.StringIO(newline="")
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["case_id", "group", "event"])
    for i, (grp, _, event) in enumerate(rows, 1):
        w.writerow(["study-%04d" % i, grp, event])
    data = out.getvalue().encode("utf-8")
    spec = "c290-kras-g12c;min-sites=%d;min-kras-reads=%d;mut>=%d-and-10pct;lacks<1/10" % (MIN_SITES, MIN_KRAS_READS, MIN_MUT_READS)
    return {
        "status": "ADAPTER_TABLE_BUILT_NOT_A_VERDICT",
        "release": "%s:studies:%s" % (cohort, hashlib.sha256(raw).hexdigest()[:16]),
        "level": LEVEL,
        "unit": UNIT,
        "eligibility": {"studies": len(rows), "arms": arms,
                        "kras_g12c": {g: sum(e for grp, _, e in rows if grp == g) for g in arms}, **counts},
        "groups": {"exposure": "MC38-labelled study that lacks the published MC38 mutations",
                   "comparator": "MC38-labelled study that carries the published MC38 mutations"},
        "rows": len(rows),
        "shape": "arms",
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "layout_sha256": hashlib.sha256(",".join(HEADER).encode()).hexdigest(),
        "mapping_sha256": hashlib.sha256(spec.encode()).hexdigest(),
        "split_sha256": hashlib.sha256(("arms;" + spec).encode()).hexdigest(),
        "data_sha256": hashlib.sha256(data).hexdigest(),
        "table_csv": data.decode("utf-8"),
    }
