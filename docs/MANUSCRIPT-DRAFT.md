# At least four unrelated tumors circulate under the name MC38, and one of them is a KRAS G12C cancer

**Jared Wilder**, independent researcher

Draft 17, 22 December 2026. Published as a preprint at https://doi.org/10.5281/zenodo.25548103. Every number is taken from a frozen table or a signed
receipt in this repository.

![Figure 1](figures/figure1_what_mc38_studies_contain.png)

**Figure 1. What the public studies labelled MC38 contain.** Each bar counts the studies whose reads carry that tumor's defining mutations, which are named under each tumor (final assignment of every study in Supplementary Table 1). Blue is the tumor published as MC38 in 2014; orange is every other tumor found under the name. Of the 380 studies read, 266 have an assignment and are shown; the other 114 had too few reads at the deciding positions or were samples of non-tumor tissue.

## Abstract

MC38 is one of the most used mouse tumors in cancer immunotherapy research, and results obtained in it are compared across laboratories as results in one cancer. A catalog of computational conjectures (Genome Gazing, conjecture 290) proposed that public sequencing samples labelled MC38 derive from several unrelated tumors. We tested this with preregistered, deterministic analyses of public sequencing, genotyping one RNA-seq run per study at the somatic mutations published for its line. Of 225 assessable MC38 studies, 100 (44%) lack the published MC38 mutations, against 6 of 152 studies (4%) of a control line, B16-F10. The registered difference was 0.40 (95% interval 0.27 to 0.52; preregistered minimum 0.20) and it repeated in a second batch (0.37, 0.26 to 0.47). The studies that lack the published mutations carry other cancers. At least four tumors with mutually exclusive drivers circulate under the name: the published MC38 (Trp53 G242V, Ptpn11 G503V; 161 studies), a KRAS G12C tumor (Kras G12C, Trp53 R245L; 87 studies, after one further study carrying Kras G12C proved to be Lewis lung carcinoma), a KRAS G13R tumor (8 studies) and a tumor with Apc Q186* and Trp53 G263V (2 studies). The Kras G12C prediction was registered before two further sets of studies were read and held in both (19 of 22 against 0 of 28, difference 0.86; 20 of 31 against 0 of 24, difference 0.65; preregistered minimum 0.30). Summed over its studies, the KRAS G12C tumor carries the published MC38 mutations at 61 of 8,380 covered sites (0.7%), the rate of normal mouse tissue and of tumors from other strains, so it shares no ancestry with the published MC38. Three known lines also appear under the name: CT26 in five studies, Lewis lung carcinoma in one and B16-F10 in one. The KRAS G12C tumor first appears in public deposits in 2020, and in 2024 and 2026 it is in more new studies than the published MC38. Of the 88 studies carrying Kras G12C, 87 have a recorded country and 82 of those were deposited by laboratories in China, where 55 of 72 depositing institutions deposited it, against 4 of 104 elsewhere. Forty-five published papers report experiments on it and none names KRAS in its title. Results reported in MC38 therefore come from unrelated cancers, one of which carries the mutation targeted by sotorasib and adagrasib. We provide the assignment of every study and the seven sequenced positions that tell any laboratory which tumor it holds.

## Introduction

Syngeneic mouse tumors are the standard setting in which immunotherapies and their combinations are first tested
with an intact immune system. MC38, a colon tumor of C57BL/6 origin (ref. 5), is one of the most used. Syngeneic lines have been profiled as panels to guide the choice of model (refs. 24, 26), and MC38 has been sequenced as a model of hypermutated, microsatellite-instable colorectal cancer (ref. 25). Published MC38 studies
are compared with one another, pooled in reviews, and used to choose combinations for clinical trials, on the
assumption that MC38 is one tumor.

Cell lines that are not what their label says are a long-recognized problem. A 2010 register listed 360 cross-contaminated or misidentified lines (ref. 19), and a 2017 count found 32,755 articles reporting work on misidentified cells (ref. 22). The standard written in response authenticates human lines by short tandem repeat profiling (refs. 20, 21). Lines also diverge under one name: among 27 strains of the human line MCF7, at least 75% of the compounds that strongly inhibited some strains were inactive in others (ref. 23).

For MC38 the assumption has been questioned in part. Schrors et al. (2023) compared two MC38 stocks, one from a commercial vendor and
one from Leiden University Medical Center, and found that they share 35% of their non-synonymous variants and
differ in neoantigen expression and T cell recognition. That study established that sublines exist. It examined two
stocks.

The published literature treats MC38 as KRAS wild-type. Of 13 PubMed records whose title or abstract mentions MC38 together with KRAS, none reports Kras G12C in MC38; several state or use MC38 as KRAS wild-type, in one case as the wild-type control for KRAS G12C inhibitors tested against Lewis lung carcinoma (ref. 29), and one describes MC38 as KRAS G13R (ref. 30).

Genome Gazing conjecture 290 makes a stronger claim: that public sequencing samples labelled MC38 fall into at
least four groups that share almost no mutations, as unrelated tumors would. The conjecture's page does not publish
its marker mutations or its assignment of studies to groups, so the claim cannot be checked from the page.

We set out to test the conjecture independently: with published mutation lists instead of the conjecture's markers,
with a control line of single origin, with every analysis rule fixed before any read was counted, and with each
result evaluated and signed by a server that holds the registered claim. Figure 1 shows what the studies turned out to contain.

## Results

### Four in ten MC38 studies lack the published MC38 mutations

We listed every public NCBI SRA RNA-seq run from mouse samples labelled MC38 (7,920 runs in 384 studies) or B16-F10
(14,109 runs in 369 studies). A run was eligible when its own sample description named the line, named no sorted
immune population or other tissue, and did not name both lines; 240 MC38 studies and 237 B16-F10 studies had an
eligible run. Studies were ordered by the sha256 of their BioProject accession, and one run per study was read.

Each run was genotyped at the somatic mutations published for its line: 155 sites from the MC38 exome of Yadav et
al. (2014) and 49 of the 50 validated B16-F10 mutations of Castle et al. (2012). A site was covered at 8 or more
reads and the mutant allele was called at 2 or more reads. A study with 5 or more covered sites was assessable, and
it lacked its line's mutations when the mutant allele was called at fewer than 10% of covered sites.

In the first 80 studies per line, 35 of 75 assessable MC38 studies lacked the published MC38 mutations, against 5
of 75 B16-F10 studies (difference 0.400, 95% interval 0.267 to 0.520, bootstrap over studies). The registered minimum difference was 0.20. The claim, its rule and its minimum were registered at 21:56 UTC on 21 December 2026, before the mutation panels were built (22:05), before the study lists were written (22:08) and before the first run was counted (22:10). Its first signed result, on the first pass of these studies, was 34 of 69 against 4 of 69 (difference 0.435, signed at 23:10). A depth audit then found 61 runs that had been read short. They were re-read in full and the same rule gave the 35 of 75 against 5 of 75 reported here. We report the full-depth reading throughout because it is the complete one and the smaller of the two. In the next 80 studies per line, 29 of 76 MC38 studies lacked the published mutations,
against 1 of 77 B16-F10 studies (difference 0.369, 0.263 to 0.474). In the remaining 80 eligible MC38 studies, 36 of 74 lacked them. Newcombe score intervals, which use no resampling, give 0.265 to 0.518 for the first batch and 0.253 to 0.482 for the second. Over every assessable study, 100 of 225 MC38 studies lack their line's published mutations against 6 of 152 B16-F10 studies: a difference of 0.405 (0.328 to 0.474) and a ratio of 11.3 (`frozen/review_checks.txt`).

The MC38 studies form separated groups (Figure 2). In the first two batches, 64 studies carry the mutant allele at fewer than
10% of covered sites, 84 at 50% or more, and 3 in between. The 54 lacking studies with 50 or more covered sites
show the mutant allele at 37 of 5,390 covered sites (0.7%), the rate seen in normal C57BL/6 skin (1 of 101 and 1 of 103 sites in two runs).

![Figure 2](figures/figure2_mutant_fraction_per_study.png)

**Figure 2. Published-mutation sites carrying the mutant allele, per study.** A, studies labelled MC38; B, studies labelled B16-F10. These are studies 1 to 160 per line, the two batches in which both lines were read, so 151 of the 225 assessable MC38 studies appear here; Supplementary Figure 1 (`docs/figures/figureS1_all_readable_studies.png`) shows all 225. Each count is one study; the horizontal axis is the share of covered panel sites at which the mutant allele was called, in bins of ten percentage points. A study to the left of the dashed line lacks its line's published mutations under the registered rule.

Three further checks address the method itself. First, the MC38 panel has 155 sites and the B16-F10 panel 49, so the MC38 panel was cut to 49 randomly chosen sites 1,000 times and every study called again: the share of MC38 studies lacking the published mutations was 0.478 at the median and never below 0.448, against 0.444 with all sites and 0.039 for B16-F10 (`frozen/panel_downsample_49.txt`). The larger panel does not create the difference. Second, exact 31-nucleotide matching was checked against ordinary read alignment. The retained driver-gene reads of 20 runs, ten of each main tumor, were aligned with bwa mem and the bases at Kras G12C, Kras G13R, Trp53 G242V, Trp53 R245L and Ptpn11 G503V were counted from the pile-up. The two methods make the same call at all 72 positions covered by both (`frozen/align_check.tsv`). Third, one run stands for each study, so a second run was read from 30 studies. In 26 of the 30 the second run receives a call, and in all 26 it is the tumor of the first run: 13 of 13 for the KRAS G12C tumor and 13 of 13 for the published MC38. Of the four without a call, three are samples of other lines by their own archive records (human HCT116 cells, a B16-F10 tumor and an SA1N tumor in A/J mice) and show no published MC38 mutation at 0 of 4, 0 of 47 and 0 of 6 covered sites, as they should. The fourth is an MC38 tumor with the published mutations at 0 of 24 sites and Kras G12C on both of its two window reads, too few to call (`frozen/second_run_summary.txt`, `frozen/second_run_no_call_notes.txt`).

### The studies lacking the published mutations carry a different tumor, marked by Kras G12C

Lacking the published mutations could mean a sample contains little tumor. To find out what the lacking studies
contain, we counted every possible single-nucleotide substitution in the coding sequence of eight cancer genes
(Trp53, Kras, Nras, Ptpn11, Apc, Braf, Pten, Smad4) in the first batch. Studies carrying the published MC38
mutations carried Trp53 G242V and Ptpn11 G503V. Studies lacking them carried Kras G12C and Trp53 R245L, and no
Trp53 G242V.

We registered this as a prediction at 00:13 UTC on 22 December, two minutes after the driver scan of the first batch was written: Kras G12C would be at least 0.30 more frequent among studies lacking the published mutations than among studies carrying them. At that moment the runs of studies 81 to 160 had been downloading for five minutes and no table of them existed; the first was written at 01:22. The runs of studies 161 to 240 were first downloaded at 02:03, almost two hours after the prediction was registered (Table 4). In studies 81 to 160, Kras G12C was
present in 19 of 22 lacking studies and 0 of 28 carrying studies with coverage at the position (difference 0.864, 0.727 to 1.0; Newcombe 0.633 to 0.953). In studies 161 to 240 it was present in 20 of 31 lacking studies and 0 of 24 carrying studies
(difference 0.645, 0.484 to 0.806; Newcombe 0.422 to 0.789). Every one of these lower limits is above the registered minimum of 0.30.

### A third tumor, marked by Kras G13R

The unrestricted scan of studies 161 to 240 showed a second recurrent set among lacking studies without Kras G12C:
Kras G13R with Trp53 V170L and Trp53 R178P. Applied to all batches, this set identifies seven studies. It was found
after the data were read and is reported as an observation.

### A fourth tumor, marked by an Apc stop mutation

Lacking studies that carried neither Kras change were read one by one. Two (PRJNA698537 and PRJNA1378553)
share Apc Q186* and Trp53 G263V and carry none of the other tumors' drivers. These are the two studies the
conjecture names as its fourth tumor, which it describes as carrying nonsense mutations in Apc. The remaining sixteen are each accounted for (`frozen/lacking_sixteen.tsv`). Seven show only the host letter at Kras c.96, described in the next paragraph, and so contain no Kras read from a tumor line. Four are non-tumor samples by their own description (muscle, Schwann cells, a stromal vascular fraction, sorted intratumoral cells), one is omentum of tumor-bearing mice according to its paper, and one is a library with the layout of single-cell sequencing in which 30 of 34 Kras reads carry the host letter. One (PRJNA1055481), whose sample text says MC38 tumors, is B16-F10 melanoma: it carries the published B16-F10 mutations at 40 of 45 covered sites, including Trp53 N128D, and the published MC38 mutations at 1 of 105. One (PRJNA1534888) is on a BALB/c background with wild-type Kras. In the last (PRJNA1226250), the run first read was a liver-metastatic derivative of the laboratory's MC38; we then read the parental cells twice and the second derivative, and all four carry the published MC38 mutations at no more than 1 of 111 covered sites, Trp53 R270C in about two thirds of reads and wild-type Kras (`frozen/prjna1226250_four_runs.tsv`). That laboratory's MC38 is a further tumor, seen in this one study and not identified here.

One synonymous position separates tumor-line reads from host reads. At Kras c.96 the C57BL/6J reference carries T, and two normal C57BL/6 tissue runs carry T on all 26 and 52 reads. Every tumor line read here carries C: all 86 covered studies of the published MC38, all 88 studies carrying Kras G12C, all 8 of the KRAS G13R tumor, both of the Apc tumor, three CT26 control runs and 75 of 76 covered B16-F10 studies, with C on every read in 66 of the B16-F10 studies. Samples taken from mice show both letters. Of the sixteen lacking studies with wild-type Kras and none of the driver sets, seven show T only, that is, no Kras read from any of these tumor lines (`frozen/tumor_share_summary.txt`). We report the letter as an observed marker and have not traced its origin.

### Four tumors with mutually exclusive drivers

Every assessable MC38 study was assigned by fixed rules (Table 1).

**Table 1. Tumor assignment of 240 MC38-labelled studies.**

| Tumor | Studies | Defining changes (studies carrying / studies covered) |
|---|---|---|
| Published MC38 | 125 | Trp53 G242V 103/105; Ptpn11 G503V 90/90; Kras G12C 0/79; Kras G13R 0/81; Trp53 G263V 0/100 |
| KRAS G12C tumor | 68 | Kras G12C 68/68; Trp53 R245L 64/68; Trp53 G242V 0/67; Ptpn11 G503V 0/66 |
| KRAS G13R tumor | 7 | Kras G13R 7/7; Trp53 V170L 7/7; Trp53 R178P 7/7; Trp53 G242V 0/7 |
| APC Q186* tumor | 2 | Trp53 G263V 2/2; Apc Q186* in both (5 of 6 and 5 of 12 reads); Trp53 G242V 0/2; Kras G12C 0/2 |
| Lacks published mutations, none of these drivers | 16 | each accounted for in the text: 7 host Kras only, 6 non-tumor or mostly host samples, 1 B16-F10, 1 separate tumor with Trp53 R270C, 1 BALB/c background |
| CT26 (BALB/c colon carcinoma) | 5 | Kras V8M and G12D on one read in 172/172, 50/50, 136/136, 27/27 and 44/44 reads spanning codons 8 to 13; assigned after the written rules, see text |
| Lacks published mutations, Kras not read | 2 | not determined after reading to 30,000,000 spots |
| Not assessable | 15 | fewer than 5 covered panel sites |

Smad4 G351R and Braf W487C occur only with the published MC38 mutations; Pten E201V, Apc V1489L and a synonymous
Nras change occur only with Kras G12C. No tumor mutation is shared between the groups. Of the four KRAS G12C studies in which Trp53 R245L was not called, three carry it in 8 to 9% of reads (8 of 90, 28 of 333 and 15 of 164), just under the 10% threshold, and the fourth is the Lewis lung carcinoma study described below.

These are unrelated tumors, and the measurement that says so is direct. Two cancers that descend from one tumor share its founding mutations: the two MC38 stocks compared in 2023, which had diverged enough to differ in T cell recognition, still share 101 of the panel sites. Summed over its 87 studies, the KRAS G12C tumor carries the published MC38 mutations at 61 of 8,380 covered sites (0.7%). That is the rate in normal C57BL/6 skin (2 of 204), in the five CT26 studies (2 of 468) and in the B16-F10 study (1 of 105), and those are a colon tumor of another mouse strain and a melanoma. The KRAS G13R tumor carries them at 6 of 747 covered sites and the Apc tumor at 2 of 192 (`frozen/final_assignments_summary.txt`). The KRAS G12C tumor is as far from the published MC38 as a tumor of a different mouse strain is. Figure 3 shows the defining changes study by study.

![Figure 3](figures/figure3_defining_changes_per_study.png)

**Figure 3. The defining changes, study by study.** One column per study with a final assignment (266 studies), one row per change. Color is the share of reads carrying the change; grey marks fewer than 8 reads at that position. Columns are grouped by final assignment and ordered within a group by its own leading change. The three Kras rows are read on the whole 31-nucleotide window over codons 8 to 13. In the published MC38 the Trp53 R245L row is mostly grey because a read carrying Trp53 G242V, three codons away, does not match the sequence used to count R245L. The three other named tumors are Lewis lung carcinoma (which carries Kras G12C), B16-F10 and the tumor with Trp53 R270C.

The studies assigned to the KRAS G12C tumor share more than Kras. Here a change is counted as present at 2 or more mutant reads among 8 or more reads, without the 10% line, and a study with fewer than 8 reads at a position is left out of that position's count (Supplementary Table 3 gives the reads and the resulting status for every study and change). Across all 88 such studies (the 68 here and the 20 among sorted-cell studies below), reads carrying Trp53 R245L are present in 86 of 88 and reads carrying the synonymous Nras change c.33A>T in 83 of the 85 covered at that position; Pten E201V reads are present in 71 of 86 and Apc V1489L reads in 43 of 46. The same two studies lack both Trp53 R245L and the Nras change. One is the Lewis lung carcinoma study. The other, PRJNA1005920, sequenced tumor-infiltrating lymphocytes by SMART-seq, so each sample contains few tumor cells: the run first read shows Kras G12C alone (10 of 47 reads), and its three other runs show Trp53 R245L (78 of 162, 22 of 22 and 10 of 174 reads), the Nras change (24 of 54 reads) and Pten E201V (17 of 52 reads), with no read of Trp53 G242V or of the Lewis lung markers. It is the KRAS G12C tumor (`frozen/g12c_tumor_marks_summary.txt`).

Kras was also read a second way. The driver scan counts 31-mers that differ from the reference at one position; the second reading counts the whole 31-nucleotide window over Kras coding positions 20 to 50 (codons 8 to 13) in each form. All 88 studies carrying Kras G12C by the first reading carry it on that window, all 7 covered KRAS G13R studies carry G13R, and all 87 covered studies of the published MC38, all 62 covered B16-F10 studies and all 36 covered studies with no tumor call show reference Kras only (`frozen/kras_haplotype_summary.txt`).

### One study labelled MC38 is Lewis lung carcinoma, and the KRAS G12C tumor is not

Lewis lung carcinoma is a widely used C57BL mouse tumor that also carries Kras G12C, together with Nras Q61H and Trp53
E32* and R334P (ref. 27). We therefore read Nras c.183A>T (Q61H) and Trp53 c.1001G>C (R334P) in every run. All 88
studies carrying Kras G12C were covered at both positions. One of them, PRJNA862743, whose sample text names MC38,
carries Nras Q61H in 32 of 57 reads and Trp53 R334P in 55 of 144, with Kras G12C in 29 of 45 and Trp53 R245L in 0 of
107: it carries the published Lewis lung carcinoma mutations. The other 87 carry neither marker, so the KRAS G12C
tumor described here is a different cancer from Lewis lung carcinoma. No study of the published MC38 (0 of 135 and
0 of 134 covered), of the KRAS G13R tumor (0 of 8) or of the Apc tumor (0 of 2) carries either marker
(`frozen/lewis_lung_check.txt`). The study counts in this manuscript follow the written assignment rule and
include this one study in the 68; it has no linked paper. Supplementary Table 1 gives both layers for every study: the call made by the registered rule, which is never altered, and the final assignment with the evidence for it.

### Five studies labelled MC38 are CT26

Seven lacking studies showed no reads at Kras codon 12 in the driver scan although other genes were deeply covered. A run carrying two changes inside one 31-mer shows neither the reference nor any single change, so we read the window over codons 8 to 13 whole. In five of the seven (PRJNA1176460, PRJNA627790, PRJNA801871, PRJNA1226636 and PRJNA1129022), every read spanning the window carries Kras c.22G>A (V8M) together with c.35G>A (G12D): 172 of 172, 50 of 50, 136 of 136, 27 of 27 and 44 of 44 reads, with no reference read. This pair on every Kras allele is the published genotype of CT26, the colon carcinoma of BALB/c mice (ref. 28). The same five studies are homozygous for three Apc differences from the C57BL/6 reference (R1913L and two synonymous changes) that all five BALB/c control runs below carry, and they have wild-type Trp53 at every position read, as published for CT26. As positive controls, three public runs whose records name CT26 and two that name 4T1, a BALB/c breast carcinoma, were read the same way: the CT26 runs carry the pair in 45 of 50, 28 of 33 and 64 of 64 window reads, the covered 4T1 run shows reference Kras in 18 of 18, and all five carry the three Apc differences. The sample text of four of the five studies names only MC38; the fifth names both CT26 and MC38. One further lacking study (PRJNA1534888) carries the three BALB/c Apc differences with reference Kras, so it is neither MC38 nor CT26. The remaining two of the seven have too few Kras reads to call. The CT26 assignment was made after the data were read and is reported as an observation; these five studies stay in the count of 100 lacking studies, where the written rule put them.

### The two stocks compared in 2023 are both the published MC38

Of the 155 panel sites, 101 are reported in both stocks sequenced by Schrors et al. and 51 in the Leiden stock
only; both stocks carry Ptpn11 G503V. They are two branches of the published MC38. Studies of the KRAS tumors carry
none of the 101 shared sites (typical counts 0 of 75, 0 of 70, 0 of 68) and none of the Leiden-only sites.

### DNA sequencing

Eighteen public exome or genome studies labelled MC38 had an eligible run, 12 of them from projects not in the RNA
list. The prediction that DNA studies lacking the published mutations would carry Kras G12C was registered before
any DNA run was read. Of 17 assessable DNA studies, 16 carry the published MC38 mutations, with Ptpn11 G503V in 12
of 12, Trp53 G242V in 10 of 11 and wild-type Kras codon 12 in 11 of 11. One lacks the published mutations (1 of 126
sites) and is wild-type at Kras and Trp53. No DNA study is the KRAS G12C tumor, so the registered comparison could
not be evaluated.

DNA from the KRAS G12C tumor is available from one project (PRJDB41032) that deposited ATAC-seq alongside the RNA
run assigned to that tumor. In its six ATAC runs read in full, Trp53 R245L is present in 25 of 54 genomic reads, Trp53 G242V in 0 of 30, Ptpn11 G503V in 0 of 20, and the published MC38 mutations at 3 of 107 covered sites. Kras codon 12 is thinly covered by ATAC (2 of 4 reads carry G12C). The published MC38's drivers are thus
confirmed in DNA from 16 studies, and the KRAS G12C tumor's Trp53 mutation is confirmed in genomic DNA from one
stock; an exome of a KRAS G12C stock is the direct confirmation still to be made. No public archive holds one, and any laboratory holding that stock can produce it in a single run. The prediction for it is fixed here: Kras G12C and Trp53 R245L present, Trp53 G242V and Ptpn11 G503V absent, and the published MC38 mutations at fewer than 10% of covered sites.

### Studies of sorted cells and other tissue

The 144 MC38 studies without an eligible run sequenced sorted cells, other tissues or samples whose description
does not name the line. Under a rule written before any was read, such a study receives a tumor call only on
positive evidence (the published MC38 mutations or one of the driver sets) and is otherwise left uncalled. Of the
140 with a readable run, 36 carry the published MC38, 20 the KRAS G12C tumor and 1 the KRAS G13R tumor; 83 receive
no call. Across all 380 MC38 studies read, 259 have a tumor call: 161 published MC38, 88 carrying Kras G12C, 8 KRAS G13R tumor and 2 APC Q186* tumor. One of the 88 is the Lewis lung carcinoma study described above, so the KRAS G12C tumor itself is 87 studies. Throughout, 88 counts every study carrying Kras G12C and 87 counts the KRAS G12C tumor alone; `frozen/count_layers.txt` gives every total both ways.

### The KRAS G12C tumor entered the public record in 2020 and has overtaken the published MC38

Figure 4 and Table 2 give the tumor assignment by year of deposit.

![Figure 4](figures/figure4_tumor_by_deposit_year.png)

**Figure 4. MC38-labelled studies per year of deposit assigned to the published MC38 and to the KRAS G12C tumor.** A, studies per year. B, the KRAS G12C tumor as a share of the two, per year, with the counts above each bar. The 240 studies with an eligible run; 2026 runs to 21 December. A deposit follows its experiment by months to years, so the year of first deposit is the latest date by which the tumor was in use.

**Table 2. Tumor assignment by year of deposit.**

| Year | Published MC38 | KRAS G12C tumor | KRAS G13R tumor | APC Q186* tumor | Other lacking |
|---|---|---|---|---|---|
| 2015 to 2019 | 16 | 0 | 0 | 0 | 0 |
| 2020 | 9 | 2 | 0 | 0 | 1 |
| 2021 | 12 | 3 | 1 | 1 | 2 |
| 2022 | 10 | 6 | 2 | 0 | 2 |
| 2023 | 16 | 6 | 0 | 0 | 2 |
| 2024 | 14 | 18 | 0 | 0 | 4 |
| 2025 | 25 | 8 | 1 | 0 | 3 |
| 2026 | 23 | 25 | 3 | 1 | 9 |

### The KRAS G12C tumor is concentrated in one country's laboratories

The archive records the address of the depositing laboratory. We read it for every study with a tumor call: the submitter's country in the run's SRA record, and, for runs deposited through GEO, where the submitter recorded is the archive itself, the contact country of the GEO sample. Deposits made through the National Genomics Data Center of China reach the international archives through the Japanese mirror and were assigned to China by their submitter organisation; no accession prefix was used to set a country. A country was recorded for 247 of 259 studies (Table 3).

**Table 3. Tumor assignment by country of the depositing laboratory.**

| Country | Published MC38 | KRAS G12C tumor | KRAS G13R tumor | APC Q186* tumor |
|---|---|---|---|---|
| China | 29 | 82 | 3 | 0 |
| USA | 77 | 3 | 4 | 1 |
| Canada | 6 | 2 | 0 | 0 |
| Japan | 7 | 0 | 0 | 0 |
| Korea | 5 | 0 | 0 | 0 |
| 14 other countries | 26 | 0 | 1 | 1 |
| Not in the record | 11 | 1 | 0 | 0 |

Of the 88 studies carrying Kras G12C, 87 have a recorded country, and 82 of those were deposited by laboratories in China (81 of 86 for the KRAS G12C tumor alone, since the Lewis lung carcinoma study is one of the 82); outside China, 5 studies hold the KRAS G12C tumor and 121 the published MC38 (Fisher's exact test, one-sided, p = 4.2 x 10^-32). The difference is not an effect of deposit date. Within each year from 2021 to 2026 the KRAS G12C tumor accounts for 3 of 4, 7 of 9, 11 of 14, 18 of 24, 12 of 21 and 30 of 38 studies from China and for 1 of 18, 0 of 18, 0 of 12, 0 of 10, 1 of 18 and 2 of 21 from all other countries, and 10,000 permutations of country within deposit year never reached the observed 82 (largest permuted value 63). The result does not come from a few laboratories that deposit often. Counting each depositing institution once, however many studies it deposited, 55 of 72 institutions in China deposited the KRAS G12C tumor against 4 of 104 institutions elsewhere (Fisher's exact test, one-sided, p = 1.8 x 10^-25), and four institutions in China deposited both tumors (`frozen/review_checks.txt`). The two sources of the country agree: 77 of 105 against 3 of 87 from submitter records, and 5 of 6 against 2 of 39 from GEO contacts. Laboratories in China also deposit the published MC38 (29 studies), so both tumors circulate there. The earliest deposit of the KRAS G12C tumor is from a laboratory in the USA (February 2020), followed by one in China (August 2020). The KRAS G13R tumor shows no such concentration (3 studies from China, 4 from the USA, 1 from Europe).

We also read where each linked paper says its MC38 came from. Of 165 papers linked to a study with a tumor call, 87 state a source. Inside China, 23 of the 31 such papers concern the KRAS G12C tumor, and no class of source (national cell banks, commercial suppliers, foreign vendors as stated, gifts between laboratories) departs from that proportion, so the tumor is present in every supply channel there. Outside China a single vendor is the stated source of 4 KRAS G12C papers and 11 published-MC38 papers, against 1 and 35 for all other stated sources (Fisher's exact test, one-sided, p = 0.022), and a single repository is the stated source of 2 of the 3 KRAS G13R papers that name one, against 5 of 84 papers on the other tumors (p = 0.016); the paper that describes MC38 as KRAS G13R names the same repository (ref. 30). These are statements in Methods sections, not sequenced vials. The sources are known to the author and are not named here. The table that names them is held by the author and is available to the sources themselves and to editors on request.

### A second line read the same way is clean

To see whether the mixture is particular to MC38, 40 public studies whose sample text names CT26 were selected and read by the same rules, with the rule written beforehand that a study is CT26 when its Kras window carries V8M with G12D. Twenty-eight had 8 or more window reads; 27 carry the pair, and the remaining one is a 4T1 sample by its own description, with reference Kras on 15 of 15 reads (`frozen/ct26_pilot_summary.txt`). Together with B16-F10, in which 146 of 152 studies carry the published mutations, this places the problem in MC38 specifically.

### Published work on the KRAS tumors

Each study was linked to its publication through NCBI project links and through full-text mentions of its accession
in Europe PMC; 257 of the 380 studies read link to a paper. Forty-six studies of the KRAS G12C tumor link to 45
papers, including seven in Nature Communications, five in the Journal for ImmunoTherapy of Cancer, four in Cell
Reports Medicine, three in Science Advances and two in the Journal of Experimental Medicine; 34 of the 45 were
published in 2024 to 2026. Six studies of the KRAS G13R tumor link to six papers. None of these 51 titles names KRAS.
The assignment of every study, with its accession, registered call, final assignment and linked paper, is Supplementary Table 1 (`frozen/final_assignments.tsv`, `frozen/study_tumor_calls_240_papers.tsv`, `frozen/study_tumor_calls_rest_papers.tsv`).

## Discussion

At least four unrelated tumors are in use under the name MC38. The conjecture proposed four, and they are found here with independent markers, together with a fifth tumor in one laboratory and three other named mouse lines. This is different from subline drift. Sublines of one tumor share founding mutations, as the two stocks compared in 2023 do. The KRAS G12C tumor carries the published MC38 mutations at 61 of 8,380 covered sites, the rate of normal tissue and of tumors from other strains, and has its own drivers. It was never MC38.

The consequence is practical. A result in "MC38" is a result in one of four cancers that differ at the genes most
likely to change a response: Kras, Trp53 and Ptpn11. KRAS G12C is a clinical target (refs. 6, 7). About one in five cancers carries a RAS mutation (ref. 8), and KRAS G12C itself is found in about 9% of non-small-cell lung cancers and about 3% of colorectal cancers (refs. 10, 11; see also ref. 9). In colorectal cancer, the tissue MC38 is used to model, its inhibitors are given with an EGFR antibody (refs. 12, 13). Its inhibitors are also being combined with immunotherapy. In immune-competent mice, sotorasib produced durable cures alone and with checkpoint inhibitors (ref. 14), and adagrasib with anti-PD-1 gave durable complete responses in a CT26 colon tumor model carrying Kras G12C (ref. 15). In the clinic, adagrasib with pembrolizumab gave response rates of 49% and 57% in two first-line lung cancer trials (ref. 16), and sotorasib started soon after anti-PD-(L)1 therapy was followed by severe liver adverse events in 33% of cases against 11% (ref. 17; first case in ref. 18). A mouse tumor that carries Kras G12C and grows in mice with an intact immune system is the setting in which such combinations are studied, and one is already in use in 87 public studies under the name MC38. An experiment that tests such a combination in MC38 gives an answer that depends on
which tumor the laboratory holds. Disagreements between MC38 studies may reflect the tumor rather than the treatment. The 45 papers on the KRAS G12C tumor stand as experiments on the tumor their authors held. What changes is which tumor that was, and therefore which other studies their results can be compared with.

The concentration of the KRAS G12C tumor in the laboratories of one country points to supply. Within that country the tumor appears at the same rate in papers that name national cell banks, commercial suppliers, foreign vendors and gifts between laboratories, so it is now spread through every channel and no single source accounts for it; when and where it first entered the supply is not known, and the sources' own lot records are the evidence that could date it. Mouse lines of one inbred strain cannot be told apart by the short tandem repeat profiling used to authenticate human lines (refs. 20, 21), so a supplier can authenticate a stock in good faith and still distribute a different tumor of the same strain; a mutation panel of the kind used here closes that gap.

The remedy is cheap. Kras codons 12 and 13 and Trp53 codons 170, 178, 242, 245 and 263 distinguish the four tumors, so
one or two amplicons, or one look at existing RNA-seq reads, identifies a stock. We suggest that MC38 studies report
which tumor they used, and that repositories and vendors state it for the stocks they distribute.

Open points. The Kras G13R and Apc Q186* tumors were identified after the data were read and rest on eight and two studies. Two lacking studies have too few reads at Kras for a call. The tumor carrying Trp53 R270C in one laboratory's MC38 is not identified. The Trp53 mutation of the KRAS G12C tumor is confirmed in genomic reads; an exome of one of its stocks is the next experiment, and any laboratory that holds it can do it. Eighty-three studies of sorted cells or other tissue carry too little tumor in the run read for a call.

## Methods

**Preregistration and evaluation.** Each claim was registered on OracleHope (oraclehope.com) with its endpoint,
unit, direction and minimum effect. The server built the case table from the per-study table with a frozen adapter,
evaluated the registered estimand (risk difference, percentile bootstrap over studies, 10,000 draws) and signed the
result (Ed25519). All five signatures verify against the server's signer key, and the hash of each result equals the hash that was signed (`code/verify_signatures.py`, `frozen/signature_check.txt`). Registered before their data were read: hyp_c4b12a1c5d11 (main claim), hyp_4d38b1386f9b (Kras G12C; downloading of its test studies had begun five minutes earlier and no table of them existed) and hyp_7960f2723e8a (DNA). Registered after a table was scored, to evaluate the same
rule and minimum on that table: hyp_78a95e912f49 (first batch at full depth), hyp_9eaa4ecd19e9 (second batch),
hyp_23abb6237754 (Kras G12C, third batch; these studies were read after hyp_4d38b1386f9b was registered).

**Study selection.** NCBI SRA, Mus musculus, strategy RNA-Seq, source transcriptomic; query terms MC38 or MC-38, and
B16F10 or B16-F10. One BioProject is one study. Runs whose sample text named a sorted immune or stromal population,
another tissue or a single-cell library were excluded by a fixed term list, as were runs naming both lines; the
smallest eligible accession per study was read. DNA studies: strategy WXS or WGS, genomic source, the same rules,
samples naming a matched normal excluded, exome preferred.

**Panels.** Published mutations were converted to 31-nucleotide reference and mutant sequences in transcript
coordinates from NCBI RefSeq GRCm39 (GCF_000001635.27), keeping a site only when the published wild-type amino acid
is present at the published position. MC38: Yadav et al. (2014) Supplementary Table 1, missense variants. B16-F10:
the 50 validated mutations of Castle et al. (2012), as listed in US patent 10,155,031 B2, Table 6.

**Genotyping.** The first 6,000,000 spots of each RNA run (20,000,000 for DNA) were streamed from NCBI and matched
exactly against the panel sequences on both strands. A depth audit confirmed that every run delivered the expected
number of reads; 61 first-batch runs that had been read short from a mirror were re-read in full, and both readings
of that batch were evaluated (differences 0.435 and 0.400).

**Driver genes.** Reads sharing a 16-nucleotide seed with the coding sequence of the eight genes were retained, and
all 31-mers centred on each coding position were counted for the reference base and each alternative. A change was called at 2 or more mutant reads and at least 10% of 8 or more reads. The two Lewis lung carcinoma markers were read the same way in every run, keeping the deepest reading of a run read more than once (`code/lewis_check.py`). Kras codons 8 to 13 were also counted as one exact 31-nucleotide window (coding positions 20 to 50) in the reference form, with G12C, with G13R, with V8M and G12D together, and with every other single change at codons 12 and 13, under the same calling rule (`code/kras_haplotypes.py`). Control runs: SRR41108495, SRR41149054 and SRR42206495 (CT26), SRR41352596 and SRR41957868 (4T1), first 6,000,000 spots. The other changes of the KRAS G12C tumor were read in every study assigned to it, and in all four runs of PRJNA1005920 (`code/g12c_marks.py`). Kras c.96 was read in every run and in the two normal tissue runs re-read with driver-gene reads kept (`code/tumor_share.py`, `code/remote_queue_normal.sh`).

**Country of the depositing laboratory.** NCBI E-utilities, SRA record of each run (Organization, Address, Country); GEO sample record (contact country) when the SRA submitter is the archive; submitter organisation NGDC assigned to China (`code/study_country.py`). Fisher's exact test, the split within deposit year and 10,000 permutations of country within deposit year (seed 290) are in `code/country_certify.py`.

**Stated sources.** For each linked paper with open full text in PubMed Central, sentences naming MC38 together with a purchase, gift or source verb were extracted (`code/source_sentences.py`) and the source was classified by hand.

**CT26 studies.** NCBI SRA, the same search and exclusion rules with CT26 or CT-26 as the term; the first 40 studies in sha256 order with an eligible run; first 6,000,000 spots (`code/remote_queue_ct26.sh`, `code/ct26_pilot.py`).

**Tumor assignment.** Published MC38: mutant allele at 10% or more of covered panel sites. KRAS G12C tumor: lacking
the published mutations and carrying Kras c.34G>T. KRAS G13R tumor: lacking them and carrying Kras c.37G>C.

**Robustness.** Label permutation (10,000 draws), Fisher's exact test, alternative cut-offs (5%, 10%, 20%, 30%), coverage strata, deposit year, the opposite line's panel in each run, and two normal C57BL/6 tissue runs.

**Checks added before submission.** Newcombe intervals for a difference of proportions were computed from Wilson score limits (`code/review_checks.py`). Panel size: per-site counts for the 238 MC38 runs with counts were rebuilt from the frozen count files, 49 of the 155 sites were drawn at random 1,000 times (seed 290) and the registered rule was applied to each draw (`code/panel_sites.py`). Alignment: for the first ten studies of each main tumor in the order of the signed table, the retained driver-gene reads were aligned to the coding sequences of the eight genes with bwa mem 0.7.17 and counted with samtools mpileup without base-quality filtering; a call is 2 or more alternative reads and at least 10% of 8 or more reads, as for the 31-mer counts (`code/align_check.py`). Second runs: for the first fifteen studies of each main tumor in the same order that have another transcriptomic RNA-seq run of 4,000,000 spots or more, the run with the largest accession number was read by the unchanged pipeline (`code/select_second_runs.py`, `frozen/second_runs.tsv`). Institutions: the submitter organisation in the archive record, lower-cased, with the archives' own names left out (`code/review_checks.py`). Final assignments: `code/final_assignments.py`.

**Registration chronology.** Table 4 lists every registration and every reading in time order (`frozen/chronology.tsv`). Three claims were registered before their data: the main claim, the Kras G12C claim and the DNA claim. Three further records were created after a table had been scored. Each of those applies the rule and minimum of one of the three claims to a further set of studies, says so in its receipt, and adds no new claim. The sha256 of the registered text is inside each signed result, together with the sha256 of the case table and of the protocol, so a result cannot be attached to different wording afterwards. Registration and signing times are the server's records; file times are those of the analysis server. The ten orderings this manuscript relies on are tested by `code/chronology.py` and all hold (`frozen/chronology_summary.txt`). Studies enter each batch in the order of the sha256 of their accession, fixed before any run was read, so the membership of every batch was set in advance.

**Table 4. What was registered and what had been read, in time order (UTC).**

| Time | Event |
|---|---|
| 21 Dec, 21:56 | **Main claim registered** (hyp_c4b12a1c5d11), minimum difference 0.20 |
| 22:05 | Mutation panels built |
| 22:08 | Study lists written |
| 22:10 | First run of studies 1 to 80 counted |
| 23:10 | Main claim signed on the first pass of studies 1 to 80: 0.435 |
| 22 Dec, 00:08 | Downloading of studies 81 to 160 begins |
| 00:09 | Studies 1 to 80 scored at full depth; evaluation record hyp_78a95e912f49 created and signed: 0.400 |
| 00:10 | Driver scan of studies 1 to 80 written; Kras G12C seen in the lacking studies |
| 00:13 | **Kras G12C claim registered** (hyp_4d38b1386f9b), minimum difference 0.30 |
| 01:22 | First table of studies 81 to 160 written |
| 01:24 | Kras G12C claim signed on studies 81 to 160: 0.864 |
| 02:03 | First run of studies 161 to 240 counted |
| 02:05 | **DNA claim registered** (hyp_7960f2723e8a) |
| 02:21 | First DNA run counted |
| 02:57 | Table of studies 161 to 240 written |
| 03:16 | Evaluation records created and signed: main rule on studies 81 to 160 (hyp_9eaa4ecd19e9, 0.369) and Kras G12C rule on studies 161 to 240 (hyp_23abb6237754, 0.645) |
| 03:32 | DNA claim returned as not testable: no DNA study is the KRAS G12C tumor |

**Publication links.** NCBI E-utilities (BioProject to PubMed), then Europe PMC full-text search for each study's
BioProject and GEO accessions, keeping research articles and discarding accessions cited by more than three papers.

## Data and code availability

All inputs are public. Code, study lists, panels, per-study tables, registrations and signed receipts are frozen
with checksums in the public repository accompanying this manuscript, https://github.com/jaredwilder/mc38-at-least-four-unrelated-tumors. One command, `python code/replay_numbers.py`, rebuilds the five signed case tables from the frozen study tables, confirms that each has the sha256 recorded in its signed receipt, and recomputes the counts reported here (`frozen/replay_certificate.txt`).

## Acknowledgements

The hypothesis tested here was published as conjecture 290 in the Genome Gazing catalog (conjectures.claude.com),
produced by Anthropic's molecular biology team and teams of Claude agents. Analysis code was written with Claude
(Anthropic); every reported number was computed by deterministic code on public data.

## References

1. Genome Gazing, conjecture 290. Public samples of the mouse cancer line MC38 may derive from at least four
   unrelated tumors. https://conjectures.claude.com/genome-gazing/290
2. Yadav M, et al. Predicting immunogenic tumour mutations by combining mass spectrometry and exome sequencing.
   Nature 515, 572-576 (2014). doi:10.1038/nature14001
3. Castle JC, et al. Exploiting the mutanome for tumor vaccination. Cancer Research 72, 1081-1091 (2012).
   doi:10.1158/0008-5472.CAN-11-3722
4. Schrors B, et al. MC38 colorectal tumor cell lines from two different sources display substantial differences in
   transcriptome, mutanome and neoantigen expression. Frontiers in Immunology 14, 1102282 (2023).
   doi:10.3389/fimmu.2023.1102282

5. Corbett TH, Griswold DP, Roberts BJ, Peckham JC, Schabel FM. Tumor induction relationships in development of
   transplantable cancers of the colon in mice for chemotherapy assays, with a note on carcinogen structure.
   Cancer Research 35, 2434-2439 (1975). [Title, journal, volume and first page confirmed against bibliographic
   listings on 2026-12-22; the article itself has not been read.]
6. Skoulidis F, et al. Sotorasib for lung cancers with KRAS p.G12C mutation. New England Journal of Medicine 384,
   2371-2381 (2021). doi:10.1056/NEJMoa2103695 [Confirmed against PubMed 34096690.]
7. Janne PA, et al. Adagrasib in non-small-cell lung cancer harboring a KRAS G12C mutation. New England Journal of
   Medicine 387, 120-131 (2022). doi:10.1056/NEJMoa2204619 [Confirmed against PubMed 35658005.]

8. Prior IA, Hood FE, Hartley JL. The frequency of Ras mutations in cancer. Cancer Research 80, 2969-2974 (2020).
   doi:10.1158/0008-5472.CAN-19-3682 [PubMed 32209560.]
9. Nassar AH, Adib E, Kwiatkowski DJ. Distribution of KRAS G12C somatic mutations across race, sex, and cancer
   type. New England Journal of Medicine 384, 185-187 (2021). doi:10.1056/NEJMc2030638 [PubMed 33497555; a letter
   with no abstract, record confirmed, text not read.]
10. Salem ME, et al. Landscape of KRAS G12C, associated genomic alterations, and interrelation with immuno-oncology
    biomarkers in KRAS-mutated cancers. JCO Precision Oncology 6, e2100245 (2022). doi:10.1200/PO.21.00245
    [PubMed 35319967.]
11. Strickler JH, et al. Prevalence of KRAS G12C mutation and co-mutations and associated clinical outcomes in
    patients with colorectal cancer: a systematic literature review. The Oncologist 28, e981-e994 (2023).
    doi:10.1093/oncolo/oyad138 [PubMed 37432264.]
12. Fakih MG, et al. Sotorasib plus panitumumab in refractory colorectal cancer with mutated KRAS G12C. New England
    Journal of Medicine 389, 2125-2139 (2023). doi:10.1056/NEJMoa2308795 [PubMed 37870968.]
13. Yaeger R, et al. Adagrasib with or without cetuximab in colorectal cancer with mutated KRAS G12C. New England
    Journal of Medicine 388, 44-54 (2023). doi:10.1056/NEJMoa2212419 [PubMed 36546659.]
14. Canon J, et al. The clinical KRAS(G12C) inhibitor AMG 510 drives anti-tumour immunity. Nature 575, 217-223
    (2019). doi:10.1038/s41586-019-1694-1 [PubMed 31666701.]
15. Briere DM, et al. The KRAS G12C inhibitor MRTX849 reconditions the tumor immune microenvironment and sensitizes
    tumors to checkpoint inhibitor therapy. Molecular Cancer Therapeutics 20, 975-985 (2021).
    doi:10.1158/1535-7163.MCT-20-0462 [PubMed 33722854.]
16. Frontline promise for adagrasib-pembrolizumab combination. Cancer Discovery 13, OF2 (2023).
    doi:10.1158/2159-8290.CD-NB2022-0081 [PubMed 36541865; a news report with no listed authors. The full trial
    reports of the sotorasib and adagrasib combinations with checkpoint inhibitors were not found as PubMed
    articles on 2026-12-22.]
17. Chour A, et al. Brief report: severe sotorasib-related hepatotoxicity and non-liver adverse events associated
    with sequential anti-PD-(L)1 and sotorasib therapy in KRAS G12C-mutant lung cancer. Journal of Thoracic Oncology
    18, 1408-1415 (2023). doi:10.1016/j.jtho.2023.05.013 [PubMed 37217096; the published title writes PD-(L)1 out
    in full.]
18. Begum P, Goldin RD, Possamai LA, Popat S. Severe immune checkpoint inhibitor hepatitis in KRAS G12C-mutant NSCLC
    potentially triggered by sotorasib: case report. JTO Clinical and Research Reports 2, 100213 (2021).
    doi:10.1016/j.jtocrr.2021.100213 [PubMed 34590053.]
19. Capes-Davis A, et al. Check your cultures! A list of cross-contaminated or misidentified cell lines.
    International Journal of Cancer 127, 1-8 (2010). doi:10.1002/ijc.25242 [PubMed 20143388.]
20. American Type Culture Collection Standards Development Organization Workgroup ASN-0002. Cell line
    misidentification: the beginning of the end. Nature Reviews Cancer 10, 441-448 (2010). doi:10.1038/nrc2852
    [PubMed 20448633.]
21. Almeida JL, Cole KD, Plant AL. Standards for cell line authentication and beyond. PLoS Biology 14, e1002476
    (2016). doi:10.1371/journal.pbio.1002476 [PubMed 27300367.]
22. Horbach SPJM, Halffman W. The ghosts of HeLa: how cell line misidentification contaminates the scientific
    literature. PLoS One 12, e0186281 (2017). doi:10.1371/journal.pone.0186281 [PubMed 29023500.]
23. Ben-David U, et al. Genetic and transcriptional evolution alters cancer cell line drug response. Nature 560,
    325-330 (2018). doi:10.1038/s41586-018-0409-3 [PubMed 30089904.]
24. Mosely SI, et al. Rational selection of syngeneic preclinical tumor models for immunotherapeutic drug discovery.
    Cancer Immunology Research 5, 29-41 (2017). doi:10.1158/2326-6066.CIR-16-0114 [PubMed 27923825.]
25. Efremova M, et al. Targeting immune checkpoints potentiates immunoediting and changes the dynamics of tumor
    evolution. Nature Communications 9, 32 (2018). doi:10.1038/s41467-017-02424-0 [PubMed 29296022.]
26. Zhong W, et al. Comparison of the molecular and cellular phenotypes of common mouse syngeneic models with human
    tumors. BMC Genomics 21, 2 (2020). doi:10.1186/s12864-019-6344-3 [PubMed 31898484.]
27. He Q, Sun C, Pan Y. Whole-exome sequencing reveals Lewis lung carcinoma is a hypermutated Kras/Nras-mutant
    cancer with extensive regional mutation clusters in its genome. Scientific Reports 14, 100 (2024).
    doi:10.1038/s41598-023-50703-2 [PubMed 38167599; full text read, Table 3.]
28. Castle JC, et al. Immunomic, genomic and transcriptomic characterization of CT26 colorectal carcinoma. BMC
    Genomics 15, 190 (2014). doi:10.1186/1471-2164-15-190 [PubMed 24621249; full text read: "all alleles contain
    V8M ... and G12D mutations".]
29. Zhu Z, et al. Specific inhibitor to KRAS(G12C) induces tumor-specific immunity and synergizes with oncolytic
    virus for enhanced cancer immunotherapy. Journal for ImmunoTherapy of Cancer 13(7) (2025). [PubMed 40707131.]
30. Yan H, et al. Discovery of decreased ferroptosis in male colorectal cancer patients with KRAS mutations. Redox
    Biology 62, 102699 (2023). [PubMed 37086630; source sentence read in the full text.]

References 8 to 30 were each retrieved from PubMed on 2026-12-22 (`code/verify_refs.py`,
`frozen/reference_check_pubmed.tsv`); every statement attributed to one of them is taken from its PubMed abstract,
except where a note says otherwise.
