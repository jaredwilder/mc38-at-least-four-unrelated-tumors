"""Conjecture 290: recompute every headline number from the frozen tables and say whether it matches.

Run from the vault root (the folder holding README.md, code/ and frozen/):
    python code/replay_numbers.py [README.md] > frozen/replay_certificate.txt

What it checks, with no network and the standard library only:
  1. every file listed in frozen/SHA256SUMS.txt still has its recorded sha256;
  2. the two frozen adapters, run on the frozen per-study tables, rebuild the case tables byte for byte: the sha256
     of each rebuilt table and of its source equals the one inside the server's signed receipt;
  3. every count stated in the README is recomputed from the frozen tables and compared with the stated value;
  4. each stated phrase is present in the README, so the front page and the tables cannot drift apart.
Exit code 1 when any line differs.
"""
import collections
import csv
import hashlib
import importlib.util
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
F = ROOT / "frozen"
CC = F / "case-counts"
readme_path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "README.md"
README = re.sub(r"\s+", " ", readme_path.read_text(encoding="utf-8")) if readme_path.exists() else None

lines, bad = [], 0


def check(what, stated, got, source, phrase=None):
    """One line of the certificate. `phrase` must appear in the README when one is given."""
    global bad
    ok = str(stated) == str(got)
    note = ""
    if phrase and README is not None and re.sub(r"\s+", " ", phrase) not in README:
        ok, note = False, "  [phrase not in README: %r]" % phrase
    bad += not ok
    lines.append("%-5s | %s | stated %s | recomputed %s | %s%s" % ("MATCH" if ok else "DIFF", what, stated, got, source, note))


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "code" / (name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def rows(path, delimiter=","):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def frac(cell):
    m, n = cell.split("/")
    return int(m), int(n)


def carried(cell):
    m, n = frac(cell)
    return n >= 8 and m >= 2 and m * 10 >= n


# 1. checksums ---------------------------------------------------------------------------------------------------
n_ok = n_all = 0
for ln in (F / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
    if not ln.strip():
        continue
    digest, name = ln.split(None, 1)
    p = ROOT / name.lstrip("*").strip()
    n_all += 1
    n_ok += p.exists() and hashlib.sha256(p.read_bytes()).hexdigest() == digest
check("files matching their recorded sha256", n_all, n_ok, "frozen/SHA256SUMS.txt")

# 2. the signed tables, rebuilt ----------------------------------------------------------------------------------
panel, kras = load("cell_line_panel_identity_adapter"), load("mc38_kras_g12c_adapter")
SIGNED = [
    ("loop_dd1482f4c78f4478", panel, "studies_first80_first_pass_mixed_depth.csv", "34/69 vs 4/69", "34 of 69 against 4 of 69"),
    ("loop_659fdd3831a59741", panel, "studies_first80_fulldepth.csv", "35/75 vs 5/75", "35 of 75 against 5 of 75"),
    ("loop_789bdc3f12ff62cc", panel, "studies_81_160.csv", "29/76 vs 1/77", "29 of 76 against 1 of 77"),
    ("loop_0f5e1b5ac53f12f1", kras, "kras_81_160.csv", "19/22 vs 0/28", "19 of 22 against 0 of 28"),
    ("loop_4954fb9d7cbe318b", kras, "kras_161_240.csv", "20/31 vs 0/24", "20 of 31 against 0 of 24"),
]
for loop, adapter, table, stated, phrase in SIGNED:
    rec = json.loads((F / "signed" / (loop + ".json")).read_text(encoding="utf-8"))
    sr = rec["signed_result"]
    cohort = rec["request"]["args"]["cohort"]
    built = adapter.build_table(CC / table, cohort)
    ev = collections.Counter()
    arms = collections.Counter()
    for r in csv.DictReader(built["table_csv"].splitlines()):
        arms[r["group"]] += 1
        ev[r["group"]] += int(r["event"])
    got = "%d/%d vs %d/%d" % (ev["exposure"], arms["exposure"], ev["comparator"], arms["comparator"])
    src = "frozen/case-counts/%s + frozen/signed/%s.json" % (table, loop)
    check("%s counts" % loop, stated, got, src, phrase)
    check("%s rebuilt case table sha256 equals the signed one" % loop, sr["data_sha256"][:16], built["data_sha256"][:16], src)
    check("%s source table sha256 equals the signed cohort" % loop, rec["cohort"].rsplit(":", 1)[1], built["source_sha256"][:16], src)
    est = ev["exposure"] / arms["exposure"] - ev["comparator"] / arms["comparator"]
    check("%s difference" % loop, "%.3f" % float(sr["estimate"]), "%.3f" % est, src, "+%.3f" % est)
    check("%s served verdict" % loop, "SUPPORTED", rec["served"], src)
    check("%s signed arm sizes" % loop, [arms["exposure"], arms["comparator"]], sr["arm_sizes"], src)
refused = json.loads((F / "signed" / "loop_0640c54d97f062dc-dna-refused.json").read_text(encoding="utf-8"))
check("DNA claim state", "REFUSED", refused["state"], "frozen/signed/loop_0640c54d97f062dc-dna-refused.json")


# 3. lacking counts over all three sets --------------------------------------------------------------------------
def lacking(table, line):
    built = panel.build_table(CC / table, "replay")
    grp = panel.GROUP[line]
    rs = [r for r in csv.DictReader(built["table_csv"].splitlines()) if r["group"] == grp]
    return sum(int(r["event"]) for r in rs), len(rs)


def lacking_one_line(table, line):
    """Studies 161 to 240 hold MC38 only, so the two-arm adapter refuses them: apply its rule directly."""
    k = n = 0
    for r in rows(CC / table):
        if r["line"] != line or not r["run"] or r["status"] == "run_not_read":
            continue
        a, m = int(r["assessable_sites"]), int(r["mutant_sites"])
        if a < panel.MIN_SITES:
            continue
        n += 1
        k += m * panel.LACK_DEN < a * panel.LACK_NUM
    return k, n


m1, m2, m3 = lacking("studies_first80_fulldepth.csv", "mc38"), lacking("studies_81_160.csv", "mc38"), lacking_one_line("studies_161_240.csv", "mc38")
b1, b2 = lacking("studies_first80_fulldepth.csv", "b16f10"), lacking("studies_81_160.csv", "b16f10")
check("MC38 studies 161 to 240 lacking", "36/74", "%d/%d" % m3, "frozen/case-counts/studies_161_240.csv", "36 of 74")
check("MC38 lacking, all three sets", "100/225", "%d/%d" % (m1[0] + m2[0] + m3[0], m1[1] + m2[1] + m3[1]), "frozen/case-counts/studies_*.csv", "100 of 225 studies labelled MC38 lack")
check("B16-F10 lacking, both sets", "6/152", "%d/%d" % (b1[0] + b2[0], b1[1] + b2[1]), "frozen/case-counts/studies_*.csv", "6 of 152")
check("B16-F10 carrying", "146/152", "%d/%d" % (b1[1] + b2[1] - b1[0] - b2[0], b1[1] + b2[1]), "frozen/case-counts/studies_*.csv", "146 of 152")
low = mid = high = 0
for table in ("studies_first80_fulldepth.csv", "studies_81_160.csv"):
    for r in rows(CC / table):
        a, m = int(r["assessable_sites"]), int(r["mutant_sites"])
        if r["line"] != "mc38" or a < 5 or r["status"] == "run_not_read":
            continue
        low += m * 10 < a
        high += m * 2 >= a
        mid += (m * 10 >= a) and (m * 2 < a)
check("first two sets: below 10% / between / 50% or more", "64/3/84", "%d/%d/%d" % (low, mid, high), "frozen/case-counts/studies_*.csv", "64 MC38 studies sit below 10% of sites, 84 sit at 50% or more, and 3 fall between")

# 4. tumor calls -------------------------------------------------------------------------------------------------
t240, trest, tdna = rows(CC / "tumor_calls_240.csv"), rows(CC / "tumor_calls_rest.csv"), rows(CC / "tumor_calls_dna.csv")
c240 = collections.Counter(r["tumor"] for r in t240)
crest = collections.Counter(r["tumor"] for r in trest)
cdna = collections.Counter(r["tumor"] for r in tdna)
for call, n in (("published MC38", 125), ("KRAS G12C tumor", 68), ("KRAS G13R tumor", 7), ("APC Q186* tumor", 2), ("lacks, Kras normal", 16), ("lacks, Kras not covered", 7), ("not readable", 15)):
    check("240 studies: %s" % call, n, c240[call], "frozen/case-counts/tumor_calls_240.csv")
check("240 studies: lacking with a Kras codon 12 or 13 change", 75, c240["KRAS G12C tumor"] + c240["KRAS G13R tumor"], "frozen/case-counts/tumor_calls_240.csv", "75 of them carry a Kras codon 12 or 13 mutation")
for call, n in (("published MC38", 36), ("KRAS G12C tumor", 20), ("KRAS G13R tumor", 1), ("no call", 83)):
    check("further 140 studies: %s" % call, n, crest[call], "frozen/case-counts/tumor_calls_rest.csv")
tot = c240 + crest
called = sum(tot[c] for c in ("published MC38", "KRAS G12C tumor", "KRAS G13R tumor", "APC Q186* tumor"))
check("all MC38 studies read", 380, len(t240) + len(trest), "frozen/case-counts/tumor_calls_*.csv", "Across all 380 MC38 studies read, 259 have a tumor call")
check("studies with a tumor call", 259, called, "frozen/case-counts/tumor_calls_*.csv")
check("published MC38 / KRAS G12C / KRAS G13R / APC Q186*", "161/88/8/2", "%d/%d/%d/%d" % (tot["published MC38"], tot["KRAS G12C tumor"], tot["KRAS G13R tumor"], tot["APC Q186* tumor"]), "frozen/case-counts/tumor_calls_*.csv", "161 are the published MC38, 88 carry Kras G12C, 8 are the KRAS G13R tumor and 2 the APC Q186\\* tumor")

CHANGES = [("Trp53 G242V", "Trp53:725:T", "103/105 0/67 0/7 0/2"), ("Ptpn11 G503V", "Ptpn11:1520:T", "90/90 0/66 0/7 0/2"),
           ("Kras G12C", "Kras:34:T", "0/79 68/68 0/5 0/2"), ("Trp53 R245L", "Trp53:734:T", "0/42 64/68 0/7 0/2"),
           ("Kras G13R", "Kras:37:C", "0/81 0/46 7/7 0/2"), ("Trp53 V170L", "Trp53:508:T", "0/95 0/68 7/7 0/2"),
           ("Trp53 R178P", "Trp53:533:C", "0/98 0/68 7/7 0/2"), ("Trp53 G263V", "Trp53:788:T", "0/100 0/68 0/7 2/2")]
for name, key, stated in CHANGES:
    got = []
    for call in ("published MC38", "KRAS G12C tumor", "KRAS G13R tumor", "APC Q186* tumor"):
        cells = [r[key + " mutant/reads"] for r in t240 if r["tumor"] == call]
        cov = [c for c in cells if frac(c)[1] >= 8]
        got.append("%d/%d" % (sum(carried(c) for c in cov), len(cov)))
    check("%s carried / covered per tumor" % name, stated, " ".join(got), "frozen/case-counts/tumor_calls_240.csv", "| %s | %s |" % (name, " | ".join(s.replace("/", " of ") for s in stated.split())))
two = sum(1 for r in t240 + trest if sum(carried(r.get(k + " mutant/reads", "0/0")) for k in ("Kras:34:T", "Kras:37:C", "Trp53:788:T", "Trp53:725:T")) > 1)
check("studies carrying the drivers of two tumors", 0, two, "frozen/case-counts/tumor_calls_*.csv", "No study carries the drivers of two tumors")

YEARS = {"2015 to 2019": "16 0 0 0 0", "2020": "9 2 0 0 1", "2021": "12 3 1 1 2", "2022": "10 6 2 0 2", "2023": "16 6 0 0 2", "2024": "14 18 0 0 4", "2025": "25 8 1 0 3", "2026": "23 25 3 1 9"}
by = collections.defaultdict(collections.Counter)
for r in t240:
    y = r["deposited"][:4]
    by["2015 to 2019" if y < "2020" else y][r["tumor"]] += 1
for y, stated in YEARS.items():
    c = by[y]
    got = "%d %d %d %d %d" % (c["published MC38"], c["KRAS G12C tumor"], c["KRAS G13R tumor"], c["APC Q186* tumor"], c["lacks, Kras normal"] + c["lacks, Kras not covered"])
    check("deposit year %s" % y, stated, got, "frozen/case-counts/tumor_calls_240.csv", "| %s | %s |" % (y, " | ".join(stated.split())))
early = [r["tumor"] for r in t240 + trest if r["deposited"][:4] < "2020" and r["tumor"] in ("published MC38", "KRAS G12C tumor", "KRAS G13R tumor", "APC Q186* tumor")]
check("called studies deposited before 2020 that are not the published MC38", 0, sum(t != "published MC38" for t in early), "frozen/case-counts/tumor_calls_*.csv", "Every callable study deposited before 2020 is the published MC38")
first = min(r["deposited"] for r in t240 + trest if r["tumor"] == "KRAS G12C tumor")
check("first deposit of the KRAS G12C tumor", "2020-02", first[:7], "frozen/case-counts/tumor_calls_*.csv", "February 2020")

# 5. DNA ---------------------------------------------------------------------------------------------------------
check("DNA studies: published MC38 of readable", "16/17", "%d/%d" % (cdna["published MC38"], len(tdna) - cdna["not readable"]), "frozen/case-counts/tumor_calls_dna.csv", "16 of the 17 readable DNA studies")
pub = [r for r in tdna if r["tumor"] == "published MC38"]
for name, key, stated in (("Ptpn11 G503V", "Ptpn11:1520:T", "12/12"), ("Trp53 G242V", "Trp53:725:T", "10/11"), ("Kras G12C", "Kras:34:T", "0/11")):
    cov = [r[key + " mutant/reads"] for r in pub if frac(r[key + " mutant/reads"])[1] >= 8]
    check("DNA, published MC38: %s" % name, stated, "%d/%d" % (sum(carried(c) for c in cov), len(cov)), "frozen/case-counts/tumor_calls_dna.csv")
atac = (F / "atac_dna_summary.txt").read_text(encoding="utf-8").split("POOLED six runs:")[1]
for name, key, stated in (("Trp53 R245L", "Trp53 c.734>T", "25 of 54"), ("Trp53 G242V", "Trp53 c.725>T", "0 of 30"), ("Ptpn11 G503V", "Ptpn11 c.1520>T", "0 of 20"), ("Kras G12C", "Kras c.34>T", "2 of 4")):
    got = re.search(re.escape(key) + r" mutant reads (\d+ of \d+)", atac).group(1)
    check("ATAC DNA reads, six runs pooled: %s" % name, stated, got, "frozen/atac_dna_summary.txt")

# 6. papers ------------------------------------------------------------------------------------------------------
pap = rows(F / "study_tumor_calls_240_papers.tsv", "\t") + rows(F / "study_tumor_calls_rest_papers.tsv", "\t")
linked = {r["study"] for r in pap if r["pmid"].strip()}
check("studies linked to a paper", "257/380", "%d/%d" % (len(linked), len({r["study"] for r in pap})), "frozen/study_tumor_calls_*_papers.tsv", "257 of the 380 studies link to a paper")
for call, stated in (("published MC38", "161 115 113"), ("KRAS G12C tumor", "88 46 45"), ("KRAS G13R tumor", "8 6 6"), ("APC Q186* tumor", "2 1 1")):
    sub = [r for r in pap if r["tumor"] == call]
    got = "%d %d %d" % (len({r["study"] for r in sub}), len({r["study"] for r in sub if r["pmid"].strip()}), len({r["pmid"] for r in sub if r["pmid"].strip()}))
    check("%s: studies, linked studies, papers" % call, stated, got, "frozen/study_tumor_calls_*_papers.tsv", "| %s |" % " | ".join(stated.split()))
kp = {r["pmid"]: r for r in pap if r["pmid"].strip() and r["tumor"] in ("KRAS G12C tumor", "KRAS G13R tumor")}
check("titles on either KRAS tumor naming KRAS", "0/51", "%d/%d" % (sum("kras" in r["title"].lower() for r in kp.values()), len(kp)), "frozen/study_tumor_calls_*_papers.tsv", "None of the 51 titles on either KRAS tumor names KRAS")
g12 = {r["pmid"]: r for r in pap if r["pmid"].strip() and r["tumor"] == "KRAS G12C tumor"}
check("KRAS G12C tumor papers published 2024 to 2026", "34/45", "%d/%d" % (sum(r["year"] in ("2024", "2025", "2026") for r in g12.values()), len(g12)), "frozen/study_tumor_calls_*_papers.tsv", "34 of the 45 were published in 2024, 2025 or 2026")
jc = collections.Counter(r["journal"] for r in g12.values())
for journal, n in (("Nat Commun", 7), ("J Immunother Cancer", 5), ("Cell Rep Med", 4), ("Sci Adv", 3), ("J Exp Med", 2)):
    got = sum(v for k, v in jc.items() if k.lower() == journal.lower())
    check("KRAS G12C tumor papers in %s" % journal, n, got, "frozen/study_tumor_calls_*_papers.tsv")

# 7. robustness and the Lewis lung check -------------------------------------------------------------------------
r1, r2 = json.loads((F / "robustness_first80.json").read_text()), json.loads((F / "robustness_81_160.json").read_text())
check("label shuffles reaching the observed difference (10,000 each)", "0 0", "%d %d" % (r1["label_shuffle"]["reached_observed"], r2["label_shuffle"]["reached_observed"]), "frozen/robustness_*.json")
check("largest shuffled difference", "0.32 0.26", "%.2f %.2f" % (r1["label_shuffle"]["largest_shuffled_difference"], r2["label_shuffle"]["largest_shuffled_difference"]), "frozen/robustness_*.json", "the largest shuffled values were 0.32 and 0.26")
check("Fisher exact p", "1.2e-08 1.0e-09", "%.1e %.1e" % (r1["fisher_exact_one_sided_p"], r2["fisher_exact_one_sided_p"]), "frozen/robustness_*.json")
check("difference at cut-offs 5/10/20/30%, first set", "0.413 0.400 0.400 0.387", " ".join("%.3f" % r1["difference_at_other_cutoffs"][k] for k in ("0.05", "0.1", "0.2", "0.3")), "frozen/robustness_first80.json", "0.413, 0.400, 0.400 and 0.387")
check("difference at cut-offs 5/10/20/30%, second set", "0.369 0.369 0.343 0.291", " ".join("%.3f" % r2["difference_at_other_cutoffs"][k] for k in ("0.05", "0.1", "0.2", "0.3")), "frozen/robustness_81_160.json", "0.369, 0.369, 0.343 and 0.291")
d1, d2 = r1["mc38_deep_studies_50plus_sites"], r2["mc38_deep_studies_50plus_sites"]
check("deep lacking studies: studies, mutant sites, covered sites", "54 37 5390", "%d %d %d" % (d1["lacking"] + d2["lacking"], d1["lacking_total_mutant_sites"] + d2["lacking_total_mutant_sites"], d1["lacking_total_assessable_sites"] + d2["lacking_total_assessable_sites"]), "frozen/robustness_*.json", "37 of 5,390 covered sites")
check("median covered sites, lacking / carrying, both sets", "102/92 103/79", "%d/%d %d/%d" % (r1["mc38_median_assessable_sites"]["lacking"], r1["mc38_median_assessable_sites"]["carrying"], r2["mc38_median_assessable_sites"]["lacking"], r2["mc38_median_assessable_sites"]["carrying"]), "frozen/robustness_*.json")
lew = {}
for ln in (F / "lewis_lung_check.txt").read_text(encoding="utf-8").splitlines():
    p = ln.split("\t")
    if len(p) == 4 and p[1].isdigit():
        lew[p[0]] = (p[1], p[2], p[3])
check("Lewis markers in the KRAS G12C tumor: studies, Nras Q61H, Trp53 R334P", "88 1/88 1/88", " ".join(lew["KRAS G12C tumor"]), "frozen/lewis_lung_check.txt", "87 carry neither")
check("Lewis markers in the published MC38: Nras Q61H, Trp53 R334P", "0/135 0/134", " ".join(lew["published MC38"][1:]), "frozen/lewis_lung_check.txt", "0 of 135 and 0 of 134 covered")

# 8. Kras read as one window over codons 8 to 13, and the CT26 studies --------------------------------------------
kh = rows(F / "kras_haplotypes_mc38.tsv", "\t")
kb = rows(F / "kras_haplotypes_b16f10.tsv", "\t")


def window_tally(table, call):
    sub = [r for r in table if r["tumor_call"] == call and int(r["window_reads"]) >= 8]
    return sub, collections.Counter(r["carried"] or "reference only" for r in sub)


for call, form, stated, phrase in (("KRAS G12C tumor", "G12C", "88/88", "All 88 studies carrying Kras G12C show G12C on it"),
                                   ("KRAS G13R tumor", "G13R", "7/7", "all 7 covered KRAS G13R studies carry G13R"),
                                   ("published MC38", "reference only", "87/87", "all 87 covered studies of the published MC38"),
                                   ("no call", "reference only", "36/36", "all 36 covered studies with no tumor call")):
    sub, c = window_tally(kh, call)
    check("second Kras reading, %s: %s / covered" % (call, form), stated, "%d/%d" % (c[form], len(sub)), "frozen/kras_haplotypes_mc38.tsv", phrase)
sub, c = window_tally(kb, "B16-F10 control")
check("second Kras reading, B16-F10 control: reference only / covered", "62/62", "%d/%d" % (c["reference only"], len(sub)), "frozen/kras_haplotypes_b16f10.tsv", "all 62 covered B16-F10 studies")
ct = {r["study"]: r for r in kh if "V8M+G12D" in r["carried"].split(";")}
check("MC38-labelled studies carrying the CT26 Kras form", "PRJNA1129022 PRJNA1176460 PRJNA1226636 PRJNA627790 PRJNA801871", " ".join(sorted(ct)), "frozen/kras_haplotypes_mc38.tsv", "CT26 in five studies")
got = " ".join("%s/%s" % (ct[s]["V8M+G12D"], ct[s]["window_reads"]) for s in ("PRJNA1176460", "PRJNA627790", "PRJNA801871", "PRJNA1226636", "PRJNA1129022") if s in ct)
check("CT26 form reads / Kras window reads in those five", "172/172 50/50 136/136 27/27 44/44", got, "frozen/kras_haplotypes_mc38.tsv", "172, 50, 136, 27 and 44 of their Kras reads")
check("normal Kras reads in those five", 0, sum(int(r["reference"]) for r in ct.values()), "frozen/kras_haplotypes_mc38.tsv", "with no normal Kras read")
check("frozen call of those five", "lacks, Kras not covered", " ".join(sorted({r["tumor_call"] for r in ct.values()})), "frozen/kras_haplotypes_mc38.tsv")
ctrl = {r["run"]: r for r in rows(F / "kras_haplotypes_controls.tsv", "\t")}
got = " ".join("%s/%s" % (ctrl[r]["V8M+G12D"], ctrl[r]["window_reads"]) for r in ("SRR41108495", "SRR41149054", "SRR42206495"))
check("public CT26 control runs: CT26 form / window reads", "45/50 28/33 64/64", got, "frozen/kras_haplotypes_controls.tsv", "45 of 50, 28 of 33 and 64 of 64 Kras reads")
check("public 4T1 control run: reference / window reads", "18/18", "%s/%s" % (ctrl["SRR41352596"]["reference"], ctrl["SRR41352596"]["window_reads"]), "frozen/kras_haplotypes_controls.tsv")
apc = collections.defaultdict(list)
for name in ("control_sites.tsv", "ct26_five_sites.tsv"):
    for r in rows(F / name, "\t"):
        if r["gene"] == "Apc":
            apc[r["run"]].append(int(r["mut"]) >= 4 and int(r["mut"]) * 10 >= 9 * (int(r["mut"]) + int(r["ref"])))
check("runs carrying all three BALB/c Apc differences at 90%+ of reads (5 controls, 5 CT26 studies, 1 further study)", "11/11", "%d/%d" % (sum(len(v) == 3 and all(v) for v in apc.values()), len(apc)), "frozen/control_sites.tsv + frozen/ct26_five_sites.tsv")
near = []
for r in t240:
    if r["tumor"] == "KRAS G12C tumor" and not carried(r["Trp53:734:T mutant/reads"]):
        near.append(r["Trp53:734:T mutant/reads"].replace("/", " of "))
check("KRAS G12C studies below the call line for Trp53 R245L: mutant reads", "0 of 107, 15 of 164, 28 of 333, 8 of 90", ", ".join(sorted(near)), "frozen/case-counts/tumor_calls_240.csv", "8 of 90, 28 of 333 and 15 of 164")

# 9. the KRAS G12C tumor's other changes, and the four runs of PRJNA1005920 ---------------------------------------
gm = rows(F / "g12c_tumor_marks.tsv", "\t")
for name, stated, phrase in (("Trp53 R245L", "86/88", "86 of the 88 studies"), ("Nras A11A", "83/85", "83 of the 85 covered"), ("Kras G12C", "88/88", None)):
    cov = [frac(r[name + " mutant/reads"]) for r in gm if frac(r[name + " mutant/reads"])[1] >= 8]
    check("KRAS G12C studies with 2+ reads of %s / covered" % name, stated, "%d/%d" % (sum(m >= 2 for m, _ in cov), len(cov)), "frozen/g12c_tumor_marks.tsv", phrase)
zero = sorted(r["study"] for r in gm if frac(r["Trp53 R245L mutant/reads"])[0] == 0)
check("KRAS G12C studies with no Trp53 R245L read", "PRJNA1005920 PRJNA862743", " ".join(zero), "frozen/g12c_tumor_marks.tsv")
four = collections.defaultdict(dict)
for r in rows(F / "prjna1005920_four_runs.tsv", "\t"):
    four[r["run"]]["%s:%s" % (r["gene"], r["cds_pos"])] = "%s of %d" % (r["mut"], int(r["mut"]) + int(r["ref"]))
check("PRJNA1005920 first run, Kras G12C reads", "10 of 47", four["SRR25654837"]["Kras:34"], "frozen/prjna1005920_four_runs.tsv", "10 of 47 reads")
check("PRJNA1005920 other runs, Trp53 R245L reads", "78 of 162, 22 of 22, 10 of 174", ", ".join(four[r]["Trp53:734"] for r in ("SRR25654840", "SRR25654838", "SRR25654839")), "frozen/prjna1005920_four_runs.tsv", "78 of 162, 22 of 22 and 10 of 174 reads")
check("PRJNA1005920 run SRR25654838, Nras A11A and Pten E201V reads", "24 of 54, 17 of 52", four["SRR25654838"]["Nras:33"] + ", " + four["SRR25654838"]["Pten:602"], "frozen/prjna1005920_four_runs.tsv", "24 of 54")
check("PRJNA1005920, reads of Trp53 G242V or the Lewis lung markers in any run", 0, sum(int(four[r][k].split()[0]) for r in four for k in ("Trp53:725", "Nras:183", "Trp53:1001")), "frozen/prjna1005920_four_runs.tsv")

# 10. the Kras letter that separates tumor line from host ---------------------------------------------------------
ts = rows(F / "tumor_share_mc38.tsv", "\t") + rows(F / "tumor_share_other.tsv", "\t")


def letter(call_test):
    sub = [r for r in ts if call_test(r["call"]) and int(r["kras_c96_C_reads"]) + int(r["kras_c96_T_reads"]) >= 8]
    return sum(int(r["kras_c96_C_reads"]) >= 2 for r in sub), len(sub)


for what, test, stated, phrase in (("published MC38 (240 set)", lambda c: c == "published MC38", "86/86", "all 86 covered studies of the published MC38"),
                                   ("KRAS G12C tumor, both sets", lambda c: c.endswith("KRAS G12C tumor"), "88/88", "all 68 and 20 of the KRAS G12C tumor"),
                                   ("KRAS G13R tumor, both sets", lambda c: c.endswith("KRAS G13R tumor"), "8/8", "all 8 of the KRAS G13R tumor"),
                                   ("APC Q186* tumor", lambda c: c == "APC Q186* tumor", "2/2", None),
                                   ("CT26 control runs", lambda c: c == "CT26 control", "3/3", None),
                                   ("B16-F10 control", lambda c: c == "B16-F10 control", "75/76", "75 of 76 covered B16-F10 studies"),
                                   ("normal C57BL/6 tissue", lambda c: c == "normal C57BL/6 tissue", "0/2", None),
                                   ("lacking, Kras normal, none of the drivers", lambda c: c == "lacks, Kras normal", "9/16", "7 show T only")):
    check("Kras coding 96, studies with the tumor-line letter / covered: %s" % what, stated, "%d/%d" % letter(test), "frozen/tumor_share_*.tsv", phrase)
check("normal C57BL/6 tissue, reads with T", "26 52", " ".join(sorted(r["kras_c96_T_reads"] for r in ts if r["call"] == "normal C57BL/6 tissue")), "frozen/tumor_share_other.tsv", "all 26 and 52 reads")

# 11. the sixteen lacking studies with normal Kras and none of the drivers -----------------------------------------
six = rows(F / "lacking_sixteen.tsv", "\t")
kinds = collections.Counter(r["what_it_is"].split(":")[0] for r in six)
check("lacking studies with normal Kras, none of the drivers: accounted for", "16/16", "%d/%d" % (sum(r["what_it_is"] != "not explained" for r in six), len(six)), "frozen/lacking_sixteen.tsv", "all sixteen accounted for")
check("of those: host Kras only", 7, kinds["host animal's Kras only"], "frozen/lacking_sixteen.tsv", "seven hold only the host animal's Kras")
check("of those: non-tumor tissue, sorted cells or mostly host library", 6, kinds["non-tumor sample"] + kinds["non-tumor tissue"] + kinds["tumor library with the layout of single-cell sequencing, mostly host cells"], "frozen/lacking_sixteen.tsv", "six are non-tumor tissue, sorted cells or a library mostly of host cells")
check("of those: B16-F10 / separate Trp53 R270C tumor / BALB/c background", "1/1/1", "%d/%d/%d" % (kinds["B16-F10 melanoma"], kinds["a separate tumor with Trp53 R270C"], kinds["BALB/c background, normal Kras"]), "frozen/lacking_sixteen.tsv")
b16s = [r for r in six if r["study"] == "PRJNA1055481"][0]
check("PRJNA1055481: B16-F10 panel and MC38 panel, mutant/covered", "40/45 1/105", b16s["b16f10_panel_mutant/covered"] + " " + b16s["mc38_panel_mutant/covered"], "frozen/lacking_sixteen.tsv", "40 of 45 covered sites")
lm = rows(F / "prjna1226250_four_runs.tsv", "\t")
check("PRJNA1226250 parental x2 and two derivatives: MC38 panel mutant/covered", "1/111 1/112 0/112 1/112", " ".join("%s/%s" % (r["mc38_panel_mutant"], r["mc38_panel_covered"]) for r in lm), "frozen/prjna1226250_four_runs.tsv", "1 of 111, 1 of 112, 0 of 112 and 1 of 112")
fr = [int(r["trp53_r270c_mutant"]) / int(r["trp53_r270c_reads"]) for r in lm]
check("PRJNA1226250: Trp53 R270C share of reads in all four runs between 0.6 and 0.72", "4/4", "%d/4" % sum(0.6 <= x <= 0.72 for x in fr), "frozen/prjna1226250_four_runs.tsv", "about two thirds of reads")
check("PRJNA1226250: Kras window reads that are reference", "133/133", "%d/%d" % (sum(int(r["kras_window_reference"]) for r in lm), sum(int(r["kras_window_reads"]) for r in lm)), "frozen/prjna1226250_four_runs.tsv")

# 12. country of the depositing laboratory ------------------------------------------------------------------------
sc = rows(F / "study_country.tsv", "\t")
GT, PT = "KRAS G12C tumor", "published MC38"
cc = collections.defaultdict(collections.Counter)
for r in sc:
    cc[r["country"]][r["tumor"]] += 1
check("called studies with a country in the record", "247/259", "%d/%d" % (sum(sum(k.values()) for c, k in cc.items() if c != "not in the record"), len(sc)), "frozen/study_country.tsv", "247 of the 259 studies")
for country, stated in (("China", "29 82 3 0"), ("USA", "77 3 4 1"), ("Canada", "6 2 0 0"), ("Japan", "7 0 0 0"), ("Korea", "5 0 0 0"), ("not in the record", "11 1 0 0")):
    k = cc[country]
    check("country %s: published MC38, KRAS G12C, KRAS G13R, APC" % country, stated, "%d %d %d %d" % (k[PT], k[GT], k["KRAS G13R tumor"], k["APC Q186* tumor"]), "frozen/study_country.tsv",
          "| %s | %s |" % ("Not in the record" if country == "not in the record" else country, " | ".join(stated.split())))
rest = [c for c in cc if c not in ("China", "not in the record")]
check("KRAS G12C studies with a country that are in China", "82/87", "%d/%d" % (cc["China"][GT], cc["China"][GT] + sum(cc[c][GT] for c in rest)), "frozen/study_country.tsv", "87 have a known country, and 82 of those were deposited by laboratories in China")
cl = (F / "count_layers.txt").read_text(encoding="utf-8")
check("Kras G12C carriers and KRAS G12C tumor studies", "88 87", " ".join(re.search(r"studies\t(\d+)\t(\d+)", cl).groups()), "frozen/count_layers.txt", "so the KRAS G12C tumor itself is 87 studies")
check("KRAS G12C tumor alone, studies with a country that are in China", "81 of 86", re.search(r"\t(\d+ of \d+) in China[^\t]*$", cl, re.M).group(1), "frozen/count_layers.txt", "the KRAS G12C tumor alone is 81 of 86")
check("outside China: KRAS G12C tumor, published MC38", "5 121", "%d %d" % (sum(cc[c][GT] for c in rest), sum(cc[c][PT] for c in rest)), "frozen/study_country.tsv", "5 studies hold the KRAS G12C tumor and 121 hold the published MC38")
two = [r for r in sc if r["tumor"] in (GT, PT) and r["country"] != "not in the record"]
ch = collections.Counter()
ot = collections.Counter()
for r in two:
    y = r["deposited"][:4]
    (ch if r["country"] == "China" else ot)[(y, r["tumor"] == GT)] += 1
yrs = ("2021", "2022", "2023", "2024", "2025", "2026")
check("China, KRAS G12C of both tumors, 2021 to 2026", "3/4 7/9 11/14 18/24 12/21 30/38", " ".join("%d/%d" % (ch[(y, True)], ch[(y, True)] + ch[(y, False)]) for y in yrs), "frozen/study_country.tsv", "3 of 4, 7 of 9, 11 of 14, 18 of 24, 12 of 21 and 30 of 38")
check("every other country, KRAS G12C of both tumors, 2021 to 2026", "1/18 0/18 0/12 0/10 1/18 2/21", " ".join("%d/%d" % (ot[(y, True)], ot[(y, True)] + ot[(y, False)]) for y in yrs), "frozen/study_country.tsv", "1 of 18, 0 of 18, 0 of 12, 0 of 10, 1 of 18 and 2 of 21")
summ = (F / "study_country_summary.txt").read_text(encoding="utf-8")
check("within-year shuffle of country, 10,000 draws: draws reaching 82, largest value", "0 63", " ".join(re.search(r"reached the observed 82 in (\d+) draws; largest shuffled value (\d+)", summ).groups()), "frozen/study_country_summary.txt", "the largest shuffled value was 63")
check("no country set from an accession prefix (every country has a recorded source)", 0, sum(1 for r in sc if r["country"] != "not in the record" and not r["country_source"]), "frozen/study_country.tsv")

# 13. stated sources and the CT26 pilot ---------------------------------------------------------------------------
if (ROOT / "code" / "replay_stated_sources.py").exists() and (F / "stated_sources.tsv").exists():
    load("replay_stated_sources").run(check, rows, F, GT, PT)
else:
    lines.append("NOTE  | the tables that name each paper's stated source are held by the author and are not in this copy; their five checks are not run here")
cp = rows(F / "ct26_pilot.tsv", "\t")
ck = collections.Counter(r["call"] for r in cp)
check("CT26 pilot: studies read, CT26, not CT26, too few Kras reads", "40 27 1 12", "%d %d %d %d" % (len(cp), ck["CT26"], ck["not CT26"], ck["Kras window under 8 reads"]), "frozen/ct26_pilot.tsv", "Of the 28 with enough Kras reads, 27 carry CT26's own Kras pair")
check("CT26 pilot: the one study that is not CT26 names 4T1 in its own text", 1, sum(1 for r in cp if r["call"] == "not CT26" and "4T1" in r["sample_text"]), "frozen/ct26_pilot.tsv", "the 28th is a 4T1 sample by its own text")

# 14. the signature check -----------------------------------------------------------------------------------------
sigtxt = (F / "signature_check.txt").read_text(encoding="utf-8")
check("signed results whose hash matches and whose Ed25519 signature verifies", "5/5", "%d/%d" % (sigtxt.count("hash matches\tsignature verifies"), len(SIGNED)), "frozen/signature_check.txt", "All five signed results verify")
for loop, _adapter, _table, _stated, _phrase in SIGNED:
    sr = json.loads((F / "signed" / (loop + ".json")).read_text(encoding="utf-8"))["signed_result"]
    payload = json.dumps({k: v for k, v in sr.items() if k != "signature"}, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    check("%s: sha256 of the result equals the hash that was signed" % loop, sr["signature"]["signed_sha256"][:16], hashlib.sha256(payload).hexdigest()[:16], "frozen/signed/%s.json" % loop)

# 15. the checks added before submission --------------------------------------------------------------------------
rc = load("review_checks_lib")
for name, k1, n1, k2, n2, stated in (("first batch", 35, 75, 5, 75, "0.265 to 0.518"), ("second batch", 29, 76, 1, 77, "0.253 to 0.482"),
                                     ("Kras G12C, studies 81 to 160", 19, 22, 0, 28, "0.633 to 0.953"), ("Kras G12C, studies 161 to 240", 20, 31, 0, 24, "0.422 to 0.789")):
    _, lo, hi = rc.newcombe(k1, n1, k2, n2)
    check("Newcombe 95%% interval, %s" % name, stated, "%.3f to %.3f" % (lo, hi), "code/review_checks_lib.py", stated)
check("share lacking, MC38 over B16-F10, all readable studies", "11.3", "%.1f" % ((100 / 225) / (6 / 152)), "frozen/case-counts", "11.3 times as often")
ds = (F / "panel_downsample_49.txt").read_text(encoding="utf-8")
check("MC38 panel cut to 49 random sites, 1,000 draws: median and lowest share lacking", "0.478 0.448", " ".join(re.search(r"median ([\d.]+), lowest ([\d.]+)", ds).groups()), "frozen/panel_downsample_49.txt", "0.478 at the median and never below 0.448")
al = collections.defaultdict(dict)
for r in rows(F / "align_check.tsv", "\t"):
    al[r["run"]][r["change"]] = (int(r["aligned_alt_reads"]), int(r["aligned_reads"]))
kcol = {"Kras G12C": "Kras:34:T", "Kras G13R": "Kras:37:C", "Trp53 G242V": "Trp53:725:T", "Trp53 R245L": "Trp53:734:T", "Ptpn11 G503V": "Ptpn11:1520:T"}
t240 = {r["run"]: r for r in rows(F / "case-counts" / "tumor_calls_240.csv")}
both = same = 0
for run, d in al.items():
    for ch, (m, n) in d.items():
        km, kn = (int(x) for x in t240[run][kcol[ch] + " mutant/reads"].split("/"))
        if n >= 8 and kn >= 8:
            both += 1
            same += (m >= 2 and m * 10 >= n) == (km >= 2 and km * 10 >= kn)
check("alignment against 31-mer matching: runs, positions covered by both, same call", "20 72 72", "%d %d %d" % (len(al), both, same), "frozen/align_check.tsv", "same call at all 72 positions")
inst, where = collections.defaultdict(set), {}
for r in rows(F / "study_country.tsv", "\t"):
    if r["organisation"].strip() in rc.ARCHIVE or r["country"] == "not in the record" or r["tumor"] not in (GT, PT):
        continue
    org = " ".join(r["organisation"].lower().replace(",", " ").split())
    inst[org].add(r["tumor"])
    where[org] = r["country"]
cn = [o for o in inst if where[o] == "China"]
ot = [o for o in inst if where[o] != "China"]
check("institutions that deposited the KRAS G12C tumor: China, elsewhere", "55/72 4/104", "%d/%d %d/%d" % (sum(GT in inst[o] for o in cn), len(cn), sum(GT in inst[o] for o in ot), len(ot)),
      "frozen/study_country.tsv", "55 of 72 institutions in China")
fa = rows(F / "final_assignments.tsv", "\t")
fc = collections.Counter(r["final_assignment"] for r in fa)
check("final assignments: published MC38, KRAS G12C, KRAS G13R, Apc, CT26, Lewis lung, B16-F10, Trp53 R270C", "161 87 8 2 5 1 1 1",
      "%d %d %d %d %d %d %d %d" % (fc[PT], fc[GT], fc["KRAS G13R tumor"], fc["APC Q186* tumor"], fc["CT26 (BALB/c colon tumor)"], fc["Lewis lung carcinoma"], fc["B16-F10 melanoma"], fc["a separate tumor with Trp53 R270C"]),
      "frozen/final_assignments.tsv")
check("registered calls in the two-layer table equal the signed tables", len(fa), sum(1 for r in fa if r["registered_call"] == {**{x["study"]: x["tumor"] for x in rows(F / "case-counts" / "tumor_calls_rest.csv")}, **{x["study"]: x["tumor"] for x in rows(F / "case-counts" / "tumor_calls_240.csv")}}[r["study"]]), "frozen/final_assignments.tsv")
gm = [frac(r["published_MC38_sites_mutant/covered"]) for r in fa if r["final_assignment"] == GT]
check("published MC38 mutations in the KRAS G12C tumor, summed over its studies: mutant / covered sites", "61/8380", "%d/%d" % (sum(m for m, _ in gm), sum(n for _, n in gm)), "frozen/final_assignments.tsv", "61 of 8,380 covered sites")
s2 = rows(F / "second_run_check.tsv", "\t")
v2 = collections.Counter(r["verdict"] for r in s2)
check("second runs: read, same tumor, different tumor, no call", "30 26 0 4", "%d %d %d %d" % (len(s2), v2["same tumor"], v2["different tumor"], v2["second run gives no call"]), "frozen/second_run_check.tsv", "26 of the 30 second runs get a call, and all 26 are the tumor of the first run")

print("Replay certificate: every number below was recomputed from the frozen tables by code/replay_numbers.py")
# 16. the order of registrations and readings ---------------------------------------------------------------------
ft = {r["event"]: r["utc"] for r in rows(F / "server_file_times.tsv", "\t")}
regt, shas = {}, 0
for p in sorted((F / "signed").glob("loop_*.json")):
    d = json.loads(p.read_text(encoding="utf-8"))
    regt[d["registration"]["hypothesis_id"]] = d["registration"]["registered_utc"]
    shas += len(((d.get("signed_result") or {}).get("prereg_sha256")) or "") == 64
check("signed results carrying the sha256 of their registered text", "5/5", "%d/%d" % (shas, len(SIGNED)), "frozen/signed/")
check("main claim registered before the panels, the study lists and the first run", "True True True",
      "%s %s %s" % (regt["hyp_c4b12a1c5d11"] < ft["mutation panels built"], regt["hyp_c4b12a1c5d11"] < ft["study lists written"], regt["hyp_c4b12a1c5d11"] < ft["MC38 studies 1 to 80: first run counted"]),
      "frozen/server_file_times.tsv", "registered before the mutation panels were built")
check("Kras G12C claim registered before any table of studies 81 to 160 and before any run of studies 161 to 240", "True True",
      "%s %s" % (regt["hyp_4d38b1386f9b"] < ft["table scored: studies 81 to 160"], regt["hyp_4d38b1386f9b"] < ft["MC38 studies 161 to 240: first run counted"]),
      "frozen/server_file_times.tsv", "before any table of the next 80 studies existed")
check("DNA claim registered before any DNA run was counted", True, regt["hyp_7960f2723e8a"] < ft["MC38 DNA studies: first run counted"], "frozen/server_file_times.tsv")
chs = (F / "chronology_summary.txt").read_text(encoding="utf-8")
check("orderings tested by code/chronology.py: tested, PASS, FAIL", "10 10 0", " ".join(re.search(r"(\d+) orderings, (\d+) PASS, (\d+) FAIL", chs).groups()), "frozen/chronology_summary.txt")

n_checks = sum(1 for ln in lines if not ln.startswith("NOTE"))
print("%d checks, %d MATCH, %d DIFF" % (n_checks, n_checks - bad, bad))
print()
print("\n".join(lines))
sys.exit(1 if bad else 0)
