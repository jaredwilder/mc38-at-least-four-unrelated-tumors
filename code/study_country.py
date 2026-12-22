"""Conjecture 290: where was each MC38 study done? The country of the depositing laboratory, from the archive's own
record of each run, for every MC38 study with a tumor call.

Sources, in order:
  1. the run's SRA record: Organization / Address / Country of the submitter;
  2. when the submitter is the archive itself (a run deposited through GEO carries "NCBI"), the GEO sample record of
     that run: !Sample_contact_country and !Sample_contact_institute;
  3. submitter organisation NGDC = the National Genomics Data Center of China, whose deposits reach the international
     archives through the Japanese mirror and carry PRJDB accessions: country China.
An accession prefix alone never sets a country. A study with none of the three is "not in the record".

Usage (from the vault root; needs the network on first run, then reads its cache):
    study_country.py <cache dir> frozen/study_country.tsv
"""
import csv
import os
import re
import sys
import time
import urllib.request

SRA = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&retmode=xml&id="
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?targ=self&form=text&view=brief&acc="
ARCHIVE = {"NCBI", "EBI", "GEO", "DDBJ", ""}
NAMES = {"United States of America": "USA", "United Kingdom": "UK", "South Korea": "Korea"}
CALLED = ("published MC38", "KRAS G12C tumor", "KRAS G13R tumor", "APC Q186* tumor")


def fetch(url, path, floor):
    if not os.path.exists(path) or os.path.getsize(path) < floor:
        text = ""
        for k in range(4):
            try:
                text = urllib.request.urlopen(url, timeout=60).read().decode("utf-8", "replace")
                break
            except Exception:
                time.sleep(2 + 2 * k)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        time.sleep(0.35)
    return open(path, encoding="utf-8").read()


def main(cache, out):
    os.makedirs(cache, exist_ok=True)
    studies, text = [], {}
    for name in ("tumor_calls_240.csv", "tumor_calls_rest.csv"):
        studies += [r for r in csv.DictReader(open("frozen/case-counts/" + name)) if r["tumor"] in CALLED]
    for name in ("study_tumor_calls_240_papers.tsv", "study_tumor_calls_rest_papers.tsv"):
        for r in csv.DictReader(open("frozen/" + name, encoding="utf-8"), delimiter="\t"):
            text.setdefault(r["run"], r["sample_text"])
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["study", "run", "deposited", "tumor", "country", "organisation", "country_source"])
        for r in studies:
            x = fetch(SRA + r["run"], os.path.join(cache, r["run"] + ".xml"), 500)
            org = country = src = ""
            m = re.search(r"<Organization[^>]*>(.*?)</Organization>", x, re.S)
            if m:
                n = re.search(r"<Name[^>]*>(.*?)</Name>", m.group(1), re.S)
                c = re.search(r"<Country>(.*?)</Country>", m.group(1), re.S)
                org = re.sub(r"\s+", " ", n.group(1)).strip() if n else ""
                country = c.group(1).strip() if c else ""
                src = "SRA submitter address" if country else ""
            if org == "NGDC":
                country, src = "China", "SRA submitter organisation NGDC (National Genomics Data Center, China)"
            elif org in ARCHIVE:
                country, src = "", ""
                g = re.search(r"GSM\d+", text.get(r["run"], ""))
                if g:
                    y = fetch(GEO + g.group(0), os.path.join(cache, g.group(0) + ".txt"), 200)
                    c = re.search(r"!Sample_contact_country = (.+)", y)
                    i = re.search(r"!Sample_contact_institute = (.+)", y)
                    if c:
                        country, org, src = c.group(1).strip(), (i.group(1).strip() if i else org), "GEO sample contact"
            country = NAMES.get(country, country) or "not in the record"
            w.writerow([r["study"], r["run"], r["deposited"], r["tumor"], country, org, src])
    print("studies", len(studies))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
