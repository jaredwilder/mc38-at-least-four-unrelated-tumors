"""Conjecture 290: what the archive says about each second run that received no call.
Reads frozen/second_run_check.tsv, fetches the SRA record of every second run whose verdict is not "same tumor",
and prints its title and sample attributes exactly as recorded. Usage (from the vault root): second_run_notes.py
"""
import csv, re, time, urllib.request
for r in csv.DictReader(open("frozen/second_run_check.tsv", encoding="utf-8"), delimiter="\t"):
    if r["verdict"] == "same tumor":
        continue
    t = ""
    for k in range(5):
        try:
            t = urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=" + r["second_run"], timeout=60).read().decode("utf-8", "replace")
            break
        except Exception:
            time.sleep(3)
    title = (re.findall(r"<TITLE>(.*?)</TITLE>", t) or [""])[0]
    attrs = "; ".join("%s=%s" % a for a in re.findall(r"<TAG>(.*?)</TAG><VALUE>(.*?)</VALUE>", t) if a[0] in ("source_name", "tissue", "model", "strain", "cell line", "cell type"))
    print("%s\t%s\tfirst run: %s\tsites %s, Kras G12C %s\t%s\t%s" % (r["study"], r["second_run"], r["first_run_call"], r["second_run_published_MC38_sites_mutant/covered"], r["second_run_Kras_G12C_reads/window_reads"], title, attrs))
    time.sleep(0.4)
