"""Conjecture 290: build the preprint submission files from docs/MANUSCRIPT-DRAFT.md.

Writes into <out dir>:
  MANUSCRIPT.md     the draft without its working-copy line
  MANUSCRIPT.html   the same, as one self-contained page (figures embedded)
  MANUSCRIPT.docx   Word version (headings, paragraphs, tables, figures)
  figure1.png, figure2.png
  Table_S1_study_assignments.csv   every MC38 study read: run, deposit date, tumor call, linked paper
  Table_S2_country.csv             tumor call and country of the depositing laboratory
  Table_S3_kras_g12c_marks.csv     the KRAS G12C tumor's other changes per study
The PDF is printed from MANUSCRIPT.html by a browser (see the usage line printed at the end).
Needs the `markdown` and `python-docx` packages. Usage (from the vault root): make_preprint.py <out dir>
"""
import base64
import csv
import re
import shutil
import sys
from pathlib import Path

import markdown
from docx import Document
from docx.shared import Inches, Pt

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
src = Path("docs/MANUSCRIPT-DRAFT.md").read_text(encoding="utf-8")
src = re.sub(r"\nDraft \d+, [^\n]*\n[^\n]*repository\.\n", "\n", src, count=1)
if re.search(r"^Draft \d+", src, re.M):
    sys.exit("the working-copy line is still in the text")
(out / "MANUSCRIPT.md").write_text(src, encoding="utf-8", newline="\n")
figs = {"figures/figure1_what_mc38_studies_contain.png": "figure1.png", "figures/figure2_mutant_fraction_per_study.png": "figure2.png",
        "figures/figure4_tumor_by_deposit_year.png": "figure4.png",
        "figures/figure3_defining_changes_per_study.png": "figure3.png"}
for rel, name in figs.items():
    shutil.copyfile(Path("docs") / rel, out / name)
shutil.copyfile("docs/figures/figureS1_all_readable_studies.png", out / "Figure_S1_all_readable_studies.png")

# ---- HTML -------------------------------------------------------------------------------------------------------
html_src = src
for rel, name in figs.items():
    data = base64.b64encode((out / name).read_bytes()).decode("ascii")
    html_src = html_src.replace("(%s)" % rel, "(data:image/png;base64,%s)" % data)
body = markdown.markdown(html_src, extensions=["tables"])
css = ("body{font-family:Georgia,'Times New Roman',serif;font-size:11pt;line-height:1.45;max-width:7in;margin:0.6in auto;color:#111}"
       "h1{font-size:18pt;line-height:1.25}h2{font-size:14pt;margin-top:1.4em}h3{font-size:12pt;margin-top:1.2em}"
       "table{border-collapse:collapse;font-size:9.5pt;margin:0.8em 0}th,td{border:1px solid #999;padding:3px 7px;text-align:left;vertical-align:top}"
       "img{max-width:100%}img[alt='Figure 1']{width:80%;display:block;margin:0 auto}h2,h3{break-after:avoid}p:has(+table){break-after:avoid}p:has(img){break-after:avoid;break-inside:avoid}tr{break-inside:avoid}code{font-family:Consolas,monospace;font-size:9pt}@page{size:Letter;margin:0.8in}")
(out / "MANUSCRIPT.html").write_text("<!doctype html><html><head><meta charset='utf-8'><title>MC38 manuscript</title><style>%s</style></head><body>%s</body></html>" % (css, body), encoding="utf-8", newline="\n")

# ---- DOCX -------------------------------------------------------------------------------------------------------
doc = Document()
doc.styles["Normal"].font.name = "Times New Roman"
doc.styles["Normal"].font.size = Pt(11)


def runs(par, text):
    """**bold**, *italic* and `code` only; everything else is plain text."""
    for piece in re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)", text):
        if piece.startswith("**") and piece.endswith("**"):
            par.add_run(piece[2:-2]).bold = True
        elif piece.startswith("`") and piece.endswith("`"):
            par.add_run(piece[1:-1]).font.name = "Consolas"
        elif piece.startswith("*") and piece.endswith("*") and len(piece) > 2:
            par.add_run(piece[1:-1]).italic = True
        elif piece:
            par.add_run(piece)


lines = src.split("\n")
i = 0
while i < len(lines):
    ln = lines[i]
    if not ln.strip():
        i += 1
        continue
    m = re.match(r"(#+) (.*)", ln)
    if m:
        doc.add_heading(m.group(2), level=min(len(m.group(1)), 3))
        i += 1
        continue
    m = re.match(r"!\[[^\]]*\]\(([^)]+)\)", ln)
    if m:
        doc.add_picture(str(out / figs[m.group(1)]), width=Inches(6))
        i += 1
        continue
    if ln.startswith("|"):
        block = []
        while i < len(lines) and lines[i].startswith("|"):
            block.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
            i += 1
        block = [r for r in block if not all(re.fullmatch(r":?-+:?", c) for c in r)]
        t = doc.add_table(rows=len(block), cols=max(len(r) for r in block))
        t.style = "Table Grid"
        for a, row in enumerate(block):
            for b, cell in enumerate(row):
                par = t.cell(a, b).paragraphs[0]
                runs(par, cell.replace("\\*", "*"))
                if a == 0:
                    for r in par.runs:
                        r.bold = True
        continue
    block = []
    while i < len(lines) and lines[i].strip() and not lines[i].startswith(("#", "|", "![")):
        block.append(lines[i].strip())
        i += 1
    runs(doc.add_paragraph(), " ".join(block))
doc.save(str(out / "MANUSCRIPT.docx"))

# ---- supplementary tables ---------------------------------------------------------------------------------------
final = {r["study"]: r for r in csv.DictReader(open("frozen/final_assignments.tsv", encoding="utf-8", newline=""), delimiter="\t")}
rows = []
for name in ("study_tumor_calls_240_papers.tsv", "study_tumor_calls_rest_papers.tsv"):
    with open(Path("frozen") / name, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            fa = final[r["study"]]
            if fa["registered_call"] != r["tumor"]:
                sys.exit("registered call differs between tables for " + r["study"])
            rows.append([r["study"], r["run"], r["deposited"], fa["set"], r["tumor"], fa["final_assignment"], fa["evidence"],
                         fa["assigned_after_registration"], r["published_panel_sites"], r["pmid"], r["journal"], r["year"], r["title"]])
with open(out / "Table_S1_study_assignments.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["study", "run", "deposited", "set", "registered_call", "final_assignment", "assignment_evidence", "assigned_after_registration",
                "published_MC38_sites_mutant/covered", "pmid", "journal", "year", "title"])
    w.writerows(rows)
with open("frozen/study_country.tsv", encoding="utf-8", newline="") as f, open(out / "Table_S2_country.csv", "w", newline="", encoding="utf-8") as g:
    w = csv.writer(g)
    w.writerow(["study", "run", "deposited", "tumor_call", "country", "country_source"])
    for r in csv.DictReader(f, delimiter="\t"):
        w.writerow([r["study"], r["run"], r["deposited"], r["tumor"], r["country"], r["country_source"]])
def status(cell):
    """The counting rule of the text: present = 2+ mutant reads among 8+ reads; under 8 reads the study is not counted."""
    m, n = (int(x) for x in cell.split("/"))
    if n < 8:
        return "not counted (fewer than 8 reads)"
    return "present" if m >= 2 else ("no mutant read" if m == 0 else "1 mutant read")


with open("frozen/g12c_tumor_marks.tsv", encoding="utf-8", newline="") as f, open(out / "Table_S3_kras_g12c_marks.csv", "w", newline="", encoding="utf-8") as g:
    rd = csv.reader(f, delimiter="\t")
    head = next(rd)
    w = csv.writer(g)
    w.writerow(head + [h.replace(" mutant/reads", " status") for h in head[2:]])
    tally = {h: [0, 0] for h in head[2:]}
    for r in rd:
        st = [status(c) for c in r[2:]]
        for h, s in zip(head[2:], st):
            tally[h][0] += s == "present"
            tally[h][1] += not s.startswith("not counted")
        w.writerow(r + st)
print("Table S3 present / counted:", "; ".join("%s %d/%d" % (h.replace(" mutant/reads", ""), a, b) for h, (a, b) in tally.items()))
for src, name in (("frozen/second_run_check.tsv", "Table_S4_second_run_per_study.csv"), ("frozen/align_check.tsv", "Table_S5_alignment_check.csv"),
                  ("frozen/review_checks.txt", "Table_S6_intervals_institutions_registration_times.txt"),
                  ("frozen/chronology.tsv", "Table_S7_chronology.csv"), ("frozen/chronology_summary.txt", "Table_S7_chronology_orderings_tested.txt")):
    if not Path(src).exists():
        print("MISSING", src)
    elif src.endswith(".txt"):
        shutil.copyfile(src, out / name)
    else:
        with open(src, encoding="utf-8", newline="") as f, open(out / name, "w", newline="", encoding="utf-8") as g:
            csv.writer(g).writerows(csv.reader(f, delimiter="\t"))
print("wrote", ", ".join(sorted(p.name for p in out.iterdir())))
print("Table S1 rows", len(rows))
print('PDF: "<browser>" --headless --no-pdf-header-footer --print-to-pdf="%s" "%s"' % (out / "MANUSCRIPT.pdf", (out / "MANUSCRIPT.html").resolve().as_uri()))
