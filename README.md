# MC38 is at least four unrelated tumors under one name, and the second most used is a KRAS G12C cancer

An independent, preregistered test of the conjecture
[*Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors*](https://conjectures.claude.com/genome-gazing/290)
(Genome Gazing, conjecture 290).

Jared Wilder, 21 to 22 December 2026. Every number below was computed by a deterministic tool on public data, and
the verdicts were signed (Ed25519) by the OracleHope server. None was produced by a language model.

The preprint is published with its supplementary tables at
[doi.org/10.5281/zenodo.25548103](https://doi.org/10.5281/zenodo.25548103) (Zenodo, 22 December 2026, CC BY 4.0).
Its source is in [docs/MANUSCRIPT-DRAFT.md](docs/MANUSCRIPT-DRAFT.md).

![What 266 public studies labelled MC38 contain](docs/figures/figure1_what_mc38_studies_contain.png)

*Each bar counts public studies labelled MC38 whose reads carry that tumor. Blue is the MC38 published in 2014. Orange is a different
tumor under the same name: 105 of the 266 studies that could be assigned.*

![Share of published-mutation sites carrying the mutant allele, per study](docs/figures/figure2_mutant_fraction_per_study.png)

*Each count is one study. MC38-labelled studies split in two: 64 carry the published MC38 mutations at under 10% of
covered sites. B16-F10 studies, the control, carry theirs.*

## What this means for people

MC38 is one of the mouse tumors most used to decide which cancer immunotherapies and drug combinations move toward
patients. Labs compare their MC38 results with each other as one cancer. They are four. Of 225 public studies that
say "MC38" and could be read, 100 sequenced a tumor that does not carry the published MC38 mutations. Most of those
carry **Kras G12C**, the mutation that sotorasib and adagrasib target in people. That tumor is used almost entirely
in one country's laboratories.

A treatment that works in one MC38 and fails in another is telling us about different cancers. For people with KRAS
G12C cancers, this sorts years of mouse evidence into the part that was run on their kind of tumor and the part that
was not: 45 published papers so far sit on the KRAS G12C tumor, and none of their titles names KRAS. Every lab
holding MC38 can find out in one sequencing run which tumor it has.

## The result

**100 of 225 studies labelled MC38 lack the mutations published for MC38. For the control line B16-F10, 6 of 152
studies lack theirs.**

**Every readable MC38 study now has a tumor call:**

| Tumor | Studies | Its mutations |
|---|---|---|
| **Published MC38** | **125** | Trp53 G242V (103 of 105), Ptpn11 G503V (90 of 90), Kras normal at codons 12 and 13 |
| **KRAS G12C tumor** | **68** | Kras G12C (68 of 68), Trp53 R245L (64 of 68), none of the published MC38 mutations |
| **KRAS G13R tumor** | **7** | Kras G13R (7 of 7), Trp53 V170L and R178P (7 of 7), none of the published MC38 mutations |
| **APC Q186\* tumor** | **2** | Apc Q186\* (a stop mutation) and Trp53 G263V (2 of 2), none of the published MC38 mutations |
| Lacks the published mutations, none of these drivers | 16 | all sixteen accounted for: seven hold only the host animal's Kras; six are non-tumor tissue, sorted cells or a library mostly of host cells; one is B16-F10 melanoma; one is a separate tumor with Trp53 R270C; one is on a BALB/c background (`frozen/lacking_sixteen.tsv`) |
| **CT26, a different mouse colon tumor** | 5 | Kras V8M and G12D together on every Kras read (27 to 172 reads, no normal read), which is the published CT26 genotype; none of the published MC38 mutations |
| Lacks the published mutations, Kras not read | 2 | too few Kras reads after reading these runs five times deeper |

Fifteen further studies had too few covered sites to read. No study carries the drivers of two tumors. Three
known mouse lines also turn up under the MC38 name: CT26 in five studies, Lewis lung carcinoma in one and B16-F10
melanoma in one. The
conjecture said at least four unrelated tumors; this test finds four, and its fourth is in the same two studies the
conjecture names.

One public RNA-seq run was taken from each MC38-labelled study and each B16-F10-labelled study in a fixed order, and
read at the mutations published for its own line: 155 MC38 sites from Yadav et al. 2014 and 49 B16-F10 sites from
Castle et al. 2012. A study lacks its line's mutations when the mutant allele shows at fewer than 10% of the covered
sites. The claims were written down before their data was read, and the server signed every run SUPPORTED.

| Claim | Studies | Result | Difference | 95% interval | Signed verdict |
|---|---|---|---|---|---|
| **MC38 studies lack the published MC38 mutations far more often than B16-F10 studies lack theirs** (studies 1 to 80 per line) | 75 + 75 | 35 of 75 against 5 of 75 | **+0.400** | 0.267 to 0.520 | **SUPPORTED**, bar 0.20 |
| Same claim, first pass of the same studies | 69 + 69 | 34 of 69 against 4 of 69 | +0.435 | 0.304 to 0.565 | SUPPORTED, bar 0.20 |
| **Same claim, a second set of studies** (81 to 160 per line) | 76 + 77 | 29 of 76 against 1 of 77 | **+0.369** | 0.263 to 0.474 | **SUPPORTED**, bar 0.20 |
| **The studies that lack the published mutations carry Kras G12C; the others do not** (studies 81 to 160, unread when predicted) | 22 + 28 | 19 of 22 against 0 of 28 | **+0.864** | 0.727 to 1.000 | **SUPPORTED**, bar 0.30 |
| **Same Kras G12C claim, a third set of studies** (161 to 240, read after the prediction) | 31 + 24 | 20 of 31 against 0 of 24 | **+0.645** | 0.484 to 0.806 | **SUPPORTED**, bar 0.30 |

In studies 161 to 240, 36 of 74 MC38 studies lack the published mutations, the same share as in the first two sets.

Receipts, in `frozen/signed/`: `loop_659fdd3831a59741`, `loop_dd1482f4c78f4478`, `loop_789bdc3f12ff62cc`,
`loop_0f5e1b5ac53f12f1`, `loop_4954fb9d7cbe318b`.

## The four tumors

Every possible single-letter change in eight cancer genes was counted in all 240 MC38 studies
(`frozen/case-counts/tumor_calls_240.csv`, `frozen/tumor_calls_240_summary.txt`).

| Change | Published MC38 | KRAS G12C tumor | KRAS G13R tumor | APC Q186\* tumor |
|---|---|---|---|---|
| Trp53 G242V | 103 of 105 | 0 of 67 | 0 of 7 | 0 of 2 |
| Ptpn11 G503V | 90 of 90 | 0 of 66 | 0 of 7 | 0 of 2 |
| Kras G12C | 0 of 79 | 68 of 68 | 0 of 5 | 0 of 2 |
| Trp53 R245L | 0 of 42 | 64 of 68 | 0 of 7 | 0 of 2 |
| Kras G13R | 0 of 81 | 0 of 46 | 7 of 7 | 0 of 2 |
| Trp53 V170L | 0 of 95 | 0 of 68 | 7 of 7 | 0 of 2 |
| Trp53 R178P | 0 of 98 | 0 of 68 | 7 of 7 | 0 of 2 |
| Trp53 G263V | 0 of 100 | 0 of 68 | 0 of 7 | 2 of 2 |

Denominators are the studies with at least 8 reads at that position. Of the four KRAS G12C studies below the
call line for Trp53 R245L, three show it in 8 to 9% of reads (8 of 90, 28 of 333 and 15 of 164), just under the 10%
line, and the fourth is the Lewis lung carcinoma study described below.

![The defining changes of each tumor, study by study](docs/figures/figure3_defining_changes_per_study.png)

*One column per study, one row per defining change, colored by the share of reads carrying it. Each tumor lights up its own rows and no other. Grey means fewer than 8 reads at that position.*

**These tumors share no ancestry, and that is measured.** Two cancers that come from one tumor keep its founding mutations: the two MC38 stocks compared in 2023 still share 101 of the published sites. Added up over its 87 studies, the KRAS G12C tumor carries the published MC38 mutations at 61 of 8,380 covered sites (0.7%). Normal mouse skin shows 2 of 204. The five CT26 studies, a colon tumor from a different mouse strain, show 2 of 468. The KRAS G12C tumor is as far from MC38 as a tumor from another strain of mouse is (`frozen/final_assignments_summary.txt`).

- **The published MC38** also carries Smad4 G351R and Braf W487C in part of its studies.
- **The KRAS G12C tumor** also carries Pten E201V, Apc V1489L and a silent Nras change in part of its studies. It was
  found in the first 80 studies, written down as a prediction, and confirmed twice on studies not yet read.
- **The KRAS G13R tumor** was found in the open scan of studies 161 to 240 and then looked for everywhere. It matches
  the small third group the conjecture describes.
- **The APC Q186\* tumor** was found by reading the lacking studies that carried none of the other drivers. Both of
  its studies (PRJNA698537 and PRJNA1378553) carry Apc Q186\* and Trp53 G263V. They are the two studies the
  conjecture names as its fourth tumor, which it describes as carrying Apc stop mutations.
- **One study is B16-F10 melanoma.** PRJNA1055481, whose sample text says MC38 tumors, carries the published
  B16-F10 mutations at 40 of 45 covered sites, including Trp53 N128D, and the published MC38 mutations at 1 of 105.
  It links to a 2025 paper.
- **One laboratory's MC38 is a separate tumor with Trp53 R270C.** In PRJNA1226250 the parental cells, read twice,
  and both liver-metastatic lines derived from them carry the published MC38 mutations at 1 of 111, 1 of 112, 0 of
  112 and 1 of 112 covered sites, with Trp53 R270C in about two thirds of reads and normal Kras. No other study
  carries that change (`frozen/prjna1226250_four_runs.tsv`).
- **One study is Lewis lung carcinoma.** PRJNA862743, whose sample text names MC38, carries Kras G12C together with
  Nras Q61H (32 of 57 reads) and Trp53 R334P (55 of 144 reads), and Trp53 R245L in 0 of 107 reads. Those are the
  published mutations of Lewis lung carcinoma, a different mouse tumor (He et al. 2024). The written rule counts it
  among the 68 because it lacks the published MC38 mutations and carries Kras G12C; it has no linked paper.
- **Five studies are CT26.** CT26 is the standard colon tumor of BALB/c mice, and every copy of its Kras gene
  carries two changes 13 letters apart, V8M and G12D (Castle et al. 2014). Read as one 31-letter window, the five
  studies PRJNA1176460, PRJNA627790, PRJNA801871, PRJNA1226636 and PRJNA1129022 show that pair on all 172, 50, 136,
  27 and 44 of their Kras reads, with no normal Kras read. They also carry the three Apc differences from the
  C57BL/6 reference that all five BALB/c control runs carry. The sample text of the first four names only MC38;
  the fifth names both CT26 and MC38. Three public runs labelled CT26, read the same way, show the pair on 45 of
  50, 28 of 33 and 64 of 64 Kras reads (`code/kras_haplotypes.py`, `frozen/kras_haplotype_summary.txt`). A sixth
  study, PRJNA1534888, carries the same three BALB/c Apc differences with normal Kras: it is neither MC38 nor CT26.

## The other 140 studies

The remaining 140 MC38 studies sequenced sorted cells, other tissues or samples whose text does not name the line,
so a sample may hold little tumor. Their rule was written before any was read: a study gets a tumor call only on
positive evidence, and is never counted as lacking anything (`code/select_rest.py`,
`frozen/case-counts/tumor_calls_rest.csv`).

| Tumor found | Studies |
|---|---|
| Published MC38 | 36 |
| KRAS G12C tumor | 20 |
| KRAS G13R tumor | 1 |
| No tumor call | 83 |

**Across all 380 MC38 studies read, 259 have a tumor call: 161 are the published MC38, 88 carry Kras G12C,
8 are the KRAS G13R tumor and 2 the APC Q186\* tumor.** One of the 88 is Lewis lung carcinoma under the MC38 label
(shown below), so the KRAS G12C tumor itself is 87 studies. On this page 88 always counts every study carrying
Kras G12C, and 87 always counts the KRAS G12C tumor alone; every total is given both ways in
`frozen/count_layers.txt` (`code/count_layers.py`).

## Where the KRAS G12C tumor came from in the record

The 240 studies whose run names the line, by year of deposit:

| Deposit year | Published MC38 | KRAS G12C tumor | KRAS G13R tumor | APC Q186\* tumor | Other lacking |
|---|---|---|---|---|---|
| 2015 to 2019 | 16 | 0 | 0 | 0 | 0 |
| 2020 | 9 | 2 | 0 | 0 | 1 |
| 2021 | 12 | 3 | 1 | 1 | 2 |
| 2022 | 10 | 6 | 2 | 0 | 2 |
| 2023 | 16 | 6 | 0 | 0 | 2 |
| 2024 | 14 | 18 | 0 | 0 | 4 |
| 2025 | 25 | 8 | 1 | 0 | 3 |
| 2026 | 23 | 25 | 3 | 1 | 9 |

![MC38-labelled studies per deposit year, by tumor](docs/figures/figure4_tumor_by_deposit_year.png)

Every callable study deposited before 2020 is the published MC38. The KRAS G12C tumor first appears in a deposit
dated February 2020. In 2024 and in 2026 it is in more new studies than the published MC38.

**Of the 88 studies carrying Kras G12C, 87 have a known country, and 82 of those were deposited by laboratories in
China.** The Lewis lung carcinoma study is one of the 82, so the KRAS G12C tumor alone is 81 of 86. The archive
records the depositing laboratory's address for 247 of the 259 studies with a tumor call (`code/study_country.py`,
`frozen/study_country.tsv`).

| Country of the depositing laboratory | Published MC38 | KRAS G12C tumor | KRAS G13R tumor | APC Q186\* tumor |
|---|---|---|---|---|
| China | 29 | 82 | 3 | 0 |
| USA | 77 | 3 | 4 | 1 |
| Canada | 6 | 2 | 0 | 0 |
| Japan | 7 | 0 | 0 | 0 |
| Korea | 5 | 0 | 0 | 0 |
| 14 other countries | 26 | 0 | 1 | 1 |
| Not in the record | 11 | 1 | 0 | 0 |

- Outside China, 5 studies hold the KRAS G12C tumor and 121 hold the published MC38 (Fisher's exact test,
  4.2 x 10^-32).
- It holds inside every year since 2021. China: 3 of 4, 7 of 9, 11 of 14, 18 of 24, 12 of 21 and 30 of 38 studies
  are the KRAS G12C tumor. Everywhere else: 1 of 18, 0 of 18, 0 of 12, 0 of 10, 1 of 18 and 2 of 21.
- Shuffling the country labels within each deposit year 10,000 times never reached 82; the largest shuffled value
  was 63.
- Both sources of the country agree: the archive's submitter record gives China 77 of 105 and everywhere else 3 of
  87, and the GEO sample contact gives China 5 of 6 and everywhere else 2 of 39.
- It is not a few laboratories that deposit often. Counting each depositing institution once, 55 of 72 institutions in China deposited the KRAS G12C tumor, against 4 of 104 elsewhere (Fisher's exact test, 1.8 x 10^-25), and four institutions in China deposited both tumors (`frozen/review_checks.txt`).
- Laboratories in China deposit the published MC38 too (29 studies), so both tumors are in use there
  (`code/country_certify.py`, `frozen/study_country_summary.txt`).
- **No single supplier.** 87 of the 165 linked papers say where their MC38 came from; the sentences were read by
  hand. Inside China, 23 of the 31 such papers are the KRAS G12C tumor and no kind of source (national cell banks,
  commercial suppliers, foreign vendors as stated, gifts) departs from that rate: the tumor is in every channel.
  Outside China one vendor is the stated source of 4 KRAS G12C papers and 11 published-MC38 papers, against 1 and
  35 for every other stated source (Fisher, 0.022). These are the papers' own statements; no vial or shipment was
  checked. The sources are known to the author and are not named here; the table that names them is held privately.

## The papers

Each study was linked to its paper through NCBI project links and through full-text mentions of its accession in
Europe PMC: 257 of the 380 studies link to a paper (`frozen/study_tumor_calls_240_papers.tsv`,
`frozen/study_tumor_calls_rest_papers.tsv`).

| Tumor | Studies | Studies linked to a paper | Papers |
|---|---|---|---|
| Published MC38 | 161 | 115 | 113 |
| Carrying Kras G12C: the KRAS G12C tumor (87) and Lewis lung carcinoma (1) | 88 | 46 | 45 |
| KRAS G13R tumor | 8 | 6 | 6 |
| APC Q186\* tumor | 2 | 1 | 1 |

The 45 papers on the KRAS G12C tumor include seven in Nature Communications, five in the Journal for ImmunoTherapy
of Cancer, four in Cell Reports Medicine, three in Science Advances and two in the Journal of Experimental
Medicine; 34 of the 45 were published in 2024, 2025 or 2026. None of the 51 titles on either KRAS tumor names KRAS.

## DNA

Eighteen public exome or genome studies labelled MC38 were read with the same instrument, under a prediction
registered before any DNA run was read (`hyp_7960f2723e8a`).

- **The published MC38 is confirmed in DNA.** 16 of the 17 readable DNA studies carry the published MC38 mutations,
  with Ptpn11 G503V in 12 of 12, Trp53 G242V in 10 of 11 and normal Kras in 11 of 11.
- **No public DNA study labelled MC38 is the KRAS G12C tumor.** One DNA study lacks the published mutations
  (1 of 126 sites) and has normal Kras and Trp53. With one study in that arm the registered DNA claim could not be
  evaluated; the server's refusal is kept (`frozen/signed/loop_0640c54d97f062dc-dna-refused.json`).
- **The KRAS G12C tumor's Trp53 mutation is in its genome.** One project whose RNA shows the KRAS G12C tumor
  (PRJDB41032) also deposited ATAC-seq, which reads genomic DNA. In its six ATAC runs read in full, Trp53 R245L is
  in 25 of 54 DNA reads, Trp53 G242V is in 0 of 30, Ptpn11 G503V in 0 of 20, and the
  published MC38 mutations show at 3 of 107 covered sites. Kras codon 12 is thinly covered by ATAC: 2 of 4 reads
  carry G12C (`frozen/atac_dna_summary.txt`).
- The laboratories that sequenced MC38 exomes hold the published MC38. An exome of a KRAS G12C stock is the one
  measurement still missing, and it is the direct confirmation any laboratory holding that stock can produce in a
  single run. The prediction for it is fixed here: Kras G12C and Trp53 R245L present, Trp53 G242V and Ptpn11 G503V absent, and the published MC38 mutations at fewer than 10% of covered sites.

## Everything we threw at it

- **Chance does not produce it.** Shuffling which line each study belongs to 10,000 times never reached the observed
  difference in either controlled batch: the largest shuffled values were 0.32 and 0.26, against 0.40 and 0.37
  observed. Fisher's exact test gives 1.2 x 10^-8 and 1.0 x 10^-9.
- **It happened three times.** Three separate sets of MC38 studies show 35 of 75, 29 of 76 and 36 of 74 lacking the
  published mutations.
- **The Kras G12C prediction was made blind and held twice.** It cleared a bar of 0.30 in two sets of studies that were unread when it was registered.
- **The order of events is on record.** The main claim was registered at 21:56 UTC on 21 December, registered before the mutation panels were built (22:05), before the study lists were written (22:08) and before the first run was counted (22:10). The Kras G12C claim was registered at 00:13 on 22 December, two minutes after Kras G12C was first seen in the first 80 studies and before any table of the next 80 studies existed (01:22); the third set of studies was first downloaded at 02:03. The DNA claim was registered at 02:05, before the first DNA run (02:21). Three later records apply those same rules and bars to further sets after their tables were scored, and say so. The hash of each registered text is inside its signed result. Ten orderings are tested and all hold (`code/chronology.py`, `frozen/chronology.tsv`, `frozen/chronology_summary.txt`).
- **A second kind of interval says the same.** Newcombe score intervals need no resampling and behave properly when one group has zero cases. They give 0.265 to 0.518 and 0.253 to 0.482 for the two controlled batches (bar 0.20) and 0.633 to 0.953 and 0.422 to 0.789 for the two Kras G12C tests (bar 0.30). Every lower limit clears its bar. Over all readable studies MC38 lacks its published mutations 11.3 times as often as B16-F10 (`frozen/review_checks.txt`).
- **The bigger MC38 panel does not create it.** The MC38 panel has 155 sites and the B16-F10 panel 49. Cutting the MC38 panel to 49 random sites, 1,000 times, and calling every study again gives a lacking share of 0.478 at the median and never below 0.448, against 0.444 with all sites (`frozen/panel_downsample_49.txt`).
- **Ordinary read alignment gives the same calls.** The reads of 20 runs, ten of each main tumor, were aligned with bwa and counted from the pile-up at Kras G12C, Kras G13R, Trp53 G242V, Trp53 R245L and Ptpn11 G503V. Alignment and exact matching make the same call at all 72 positions covered by both (`frozen/align_check.tsv`).
- **A second run from the same study gives the same tumor.** One run stands for each study, so a second run was read from 30 studies, 15 of each main tumor. 26 of the 30 second runs get a call, and all 26 are the tumor of the first run. Three of the other four are samples of different lines by their own records (human HCT116 cells, a B16-F10 tumor, an SA1N tumor) and show none of the MC38 mutations, as they should; the fourth has too few reads (`frozen/second_run_summary.txt`).
- **The lacking studies are the well-covered ones.** Their median is 102 covered sites in the first batch and 103 in
  the second, against 92 and 79 for the carrying studies. In the 54 lacking studies of those batches with 50 or more
  covered sites, the mutant allele shows at 37 of 5,390 covered sites.
- **That is exactly what normal mouse tissue shows.** Two normal C57BL/6 skin runs show the mutant allele at 1 of 101
  and 1 of 103 MC38 sites, and at 0 of 47 and 0 of 37 B16-F10 sites.
- **The lacking studies are tumor.** 75 of them carry a Kras codon 12 or 13 mutation,
  a change that no study of the published MC38 shows.
- **It is clean groups.** Across the first two batches, 64 MC38 studies sit below 10% of sites, 84 sit at 50% or more, and
  3 fall between.
- **The cut-off does not matter.** Calling a study lacking below 5%, 10%, 20% or 30% of sites gives a difference of
  0.413, 0.400, 0.400 and 0.387 in the first batch, and 0.369, 0.369, 0.343 and 0.291 in the second. Every one clears
  the bar.
- **Depth does not matter.** The first batch was signed twice, once with 61 runs read at reduced depth and once with
  every run audited at full depth: +0.435 and +0.400, both SUPPORTED.
- **The KRAS tumors are neither known MC38 stock.** Schrors et al. 2023 sequenced two MC38 stocks, from a commercial
  vendor and from Leiden, and found they share 35% of their variants. Of our 155 panel sites, 101 are in both of their stocks
  and 51 are in the Leiden stock only, and both stocks carry the same Ptpn11 change: they are two branches of the
  published MC38. The lacking studies carry none of the 101 shared sites (typical counts: 0 of 75, 0 of 70, 0 of 68)
  and none of the Leiden-only sites.
- **The KRAS G12C tumor is not Lewis lung carcinoma under another name.** Lewis lung carcinoma is the well-known
  mouse tumor that carries Kras G12C, so every run was read at its two other published markers, Nras Q61H and Trp53
  R334P. All 88 studies carrying Kras G12C were covered at both positions: 87 carry neither, and one is Lewis lung
  carcinoma. No study of the published MC38 (0 of 135 and 0 of 134 covered), the KRAS G13R tumor (0 of 8) or the APC tumor (0 of 2)
  carries either marker (`code/lewis_check.py`, `frozen/lewis_lung_check.txt`).
- **One letter tells tumor line from host animal.** At Kras coding position 96 the C57BL/6J reference has T, and two
  normal C57BL/6 tissue runs show T on all 26 and 52 reads. Every tumor line read here carries C: all 86 covered
  studies of the published MC38, all 68 and 20 of the KRAS G12C tumor, all 8 of the KRAS G13R tumor, both of the APC
  tumor, the three CT26 control runs and 75 of 76 covered B16-F10 studies. Of the 16 lacking studies with normal Kras
  and none of the drivers, 7 show T only: no Kras read from any of these tumor lines
  (`code/tumor_share.py`, `frozen/tumor_share_summary.txt`).
- **The KRAS G12C tumor is one tumor.** Its studies share more than Kras. Reads carrying Trp53 R245L are in 86 of
  the 88 studies carrying Kras G12C, and reads carrying its silent Nras change are in 83 of the 85 covered there. The same two studies
  are the exceptions both times. One is the Lewis lung carcinoma study. The other, PRJNA1005920, sequenced immune
  cells sorted out of tumors, so each sample holds only a few tumor cells: its first run shows Kras G12C alone (10
  of 47 reads), and its three other runs show Trp53 R245L (78 of 162, 22 of 22 and 10 of 174 reads), the Nras
  change (24 of 54) and Pten E201V (17 of 52). It is the KRAS G12C tumor (`code/g12c_marks.py`,
  `frozen/g12c_tumor_marks_summary.txt`).
- **Kras was read a second way and gave the same answer.** The first reading counts single-letter changes. The
  second counts the whole 31-letter stretch over Kras codons 8 to 13 in each form. All 88 studies carrying Kras G12C show
  G12C on it, all 7 covered KRAS G13R studies carry G13R, and all 87 covered studies of the published MC38, all 62
  covered B16-F10 studies and all 36 covered studies with no tumor call show normal Kras only
  (`frozen/kras_haplotypes_mc38.tsv`, `frozen/kras_haplotypes_b16f10.tsv`).
- **The signatures check out.** All five signed results verify against the server's own signer key, and the hash
  of each result matches the one that was signed (`code/verify_signatures.py`, `frozen/signature_check.txt`).
- **Every number on this page is recomputed by one command.** `python code/replay_numbers.py` rebuilds the five
  signed case tables from the frozen study tables with the frozen adapters, and each rebuilt table has the sha256
  inside the server's signed receipt. It then recomputes the counts on this page and compares them with what the
  page says (`frozen/replay_certificate.txt`).
- **A second line read the same way is clean.** 40 public studies labelled CT26 were read with the same rules. Of
  the 28 with enough Kras reads, 27 carry CT26's own Kras pair, and the 28th is a 4T1 sample by its own text. The
  mix-up is a property of MC38 (`code/ct26_pilot.py`, `frozen/ct26_pilot_summary.txt`).
- **Nobody has reported it.** Of 13 PubMed abstracts that mention MC38 and KRAS, none reports Kras G12C in MC38.
  Four state or use MC38 as KRAS wild-type, one of them as the wild-type control for KRAS G12C inhibitors, and one
  calls MC38 "KRAS G13R".
- **The control line behaves.** B16-F10 studies carry their published mutations in 146 of 152 cases, read by the
  same genotyper from the same kind of public run.
- **The calls are independent of the conjecture's tools.** Panels come from two published lists, the genotyper counts
  exact 31-letter sequences in raw reads, and the conjecture's own markers and group assignments were never used.
- **The sample could not be steered.** Studies were taken in the order of the sha256 of their BioProject accession,
  the run within a study is the smallest eligible accession, and every threshold was fixed before any read was
  counted.

The checks were run on the frozen study tables (`code/robustness.py`, `frozen/robustness_first80.json`,
`frozen/robustness_81_160.json`, `frozen/driver_summary_both_batches.txt`).

## How it was done

- **Studies.** Every public NCBI SRA RNA-seq run of mouse samples labelled MC38 (7,920 runs, 384 studies) or
  B16-F10 (14,109 runs, 369 studies) was listed. A run is eligible when its own sample text names the line, names no
  sorted immune cell or other tissue, and does not name both lines. One run per study. All 240 MC38 studies with an eligible run were read, and the first 160 B16-F10 studies; the 140 further MC38
  studies were then read under their own rule.
- **Panels.** Each published mutation was turned into exact 31-letter reference and mutant sequences from NCBI RefSeq
  GRCm39 coding sequence, keeping only sites where the published wild-type amino acid sits at the published
  position: 155 MC38 sites, 49 B16-F10 sites.
- **Reading.** The first 6,000,000 spots of each RNA run (20,000,000 for DNA) were read from NCBI and the 31-letter
  sequences counted. A site is covered at 8 or more reads; the mutant allele is seen at 2 or more. A depth audit
  confirmed every run delivered its reads.
- **Signing.** The per-study tables went to the OracleHope server, which built the case tables with frozen adapters
  and signed each verdict against the registered claim. Registered before their data: `hyp_c4b12a1c5d11` (main
  claim), `hyp_4d38b1386f9b` (Kras G12C), `hyp_7960f2723e8a` (DNA). Registered to carry the same rule and bar onto a
  further table: `hyp_78a95e912f49`, `hyp_9eaa4ecd19e9`, `hyp_23abb6237754`.
- **Level of evidence.** This is evidence about mouse tumor samples: which experiments were run on which cancer.

## Next steps

1. **DNA of the KRAS G12C tumor.** Sequence Kras codon 12 and 13 and Trp53 codons 170, 178, 242 and 245 in MC38
   stocks from repositories, vendors and originating labs. One amplicon tells a lab which tumor it holds.
2. **The 83 studies with no tumor call.** Their runs are sorted cells or other tissue with too little tumor to read;
   a second run from the same study may carry it.
3. **The two lacking studies still unread at Kras.** The other sixteen without a call are each accounted for
   (`frozen/lacking_sixteen.tsv`).
4. **Date the tumor's entry into the supply.** No single supplier accounts for it. The sources named in the papers
   are known to the author and are not named here; their own lot records would date the first shipment.
5. **Read the literature by tumor.** Split published MC38 immunotherapy results by tumor and see which effects belong
   to the KRAS G12C cancer.
6. **Preprint.** The draft is in `docs/MANUSCRIPT-DRAFT.md`, with 30 references, 23 of them retrieved from PubMed by
   `code/verify_refs.py` (`frozen/reference_check_pubmed.tsv`).

## Reproduce it

1. `code/select_studies.py <line> <dir>` lists every public SRA RNA-seq run for a line; `code/reselect.py <dir>` writes
   the final ordered study lists (`frozen/study-lists/final_studies_*.tsv`); `code/select_dna.py` lists the DNA
   studies.
2. `code/build_panel.py` turns each published list into 31-letter reference and mutant sequences
   (`frozen/panels/`); `code/make_patterns.py` writes the search patterns.
3. `code/count_run.sh RUN 6000000` counts those sequences in the first 6,000,000 spots of a run and keeps the reads
   that touch the eight cancer genes; `code/audit_depth.py` checks every run delivered its reads.
4. `code/score_runs.py` writes the per-study tables (`frozen/case-counts/`).
5. The adapters `code/cell_line_panel_identity_adapter.py` and `code/mc38_kras_g12c_adapter.py` turn a study table
   into the case table the server tests.
6. `code/build_driver_kmers.py`, `code/driver_calls.py`, `code/driver_sites.py`, `code/driver_table.py`,
   `code/driver_summary.py` and `code/tumor_calls_all.py` give the driver-gene tables and the tumor call per study.
7. `code/papers_all.py`, `code/study_papers_geo.py` and `code/study_papers_epmc.py` link studies to papers.
8. `code/three_way.py` and `code/schrors_overlap.py` give the comparison with the two 2023 stocks.
9. `code/kras_haplotypes.py` and `code/kras_haplotype_summary.py` read Kras codons 8 to 13 as one window;
   `code/remote_queue_ctrl.sh` reads the CT26 and 4T1 control runs; `code/lewis_check.py` reads the Lewis lung markers;
   `code/g12c_marks.py` reads the KRAS G12C tumor's other changes in each of its studies; `code/tumor_share.py` reads
   the Kras letter that separates tumor line from host; `code/lacking_sixteen.py` writes the account of the sixteen
   lacking studies with normal Kras; `code/study_country.py` and `code/country_certify.py` give the country of each
   study and its checks; `code/source_sentences.py` extracts each paper's sentence about where its MC38 came from;
   `code/remote_queue_ct26.sh` and `code/ct26_pilot.py` read the CT26 studies; `code/final_assignments.py` writes the registered call and the final assignment of every study side by side (`frozen/final_assignments.tsv`); `code/count_layers.py` gives every total for the 88 studies carrying Kras G12C and for the 87 of the KRAS G12C tumor (`frozen/count_layers.txt`); `code/review_checks.py`, `code/panel_sites.py`, `code/align_check.py`, `code/select_second_runs.py` and `code/second_run_check.py` are the interval, panel-size, alignment and second-run checks (`code/remote_queue_review.sh` runs them); `code/make_figures.py` draws the figures and `code/make_preprint.py` builds the submission files.
10. `python code/replay_numbers.py` recomputes every number on this page from the frozen tables, with no network.

Sources, with checksums in `frozen/SHA256SUMS.txt`: Yadav et al. 2014 Supplementary Table 1
(doi:10.1038/nature14001); Castle et al. 2012 (doi:10.1158/0008-5472.CAN-11-3722), validated mutations as reproduced
in US patent 10155031 B2 Table 6; Schrors et al. 2023 Supplementary Table S1 (doi:10.3389/fimmu.2023.1102282);
NCBI RefSeq GRCm39 coding sequences (GCF_000001635.27).

OracleHope: question [ask_2b1e4b684b8a](https://oraclehope.com/question/ask_2b1e4b684b8a), Kras question
[ask_19c7e6e551c4](https://oraclehope.com/question/ask_19c7e6e551c4), finds `fnd_732ba9907971` and
`fnd_18bb4926d8de`.

Licence: everything here is released under Creative Commons Attribution 4.0 (`LICENSE`). Copy it, check it and
build on it, with credit to Jared Wilder.
