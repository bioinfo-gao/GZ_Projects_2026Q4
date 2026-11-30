# Dual Cut Project — Whole-Genome Sequencing of Ten RPE-1 Clones

**Report Date:** 2026-11-27
**Prepared by:** Zhen Gao, PhD, Principal Bioinformatics Scientist, Athenomics
**Analysis Platform:** Linux HPC server
**Species:** *Homo sapiens* (GRCh38)
**Tissue / Cell:** hTERT RPE-1 cell line, single-cell–derived clones (as stated by the client)

---

## 1. Objectives

This round answers the three questions set out in your questionnaire:
1. **Genome-wide off-target analysis** — did the dual guide RNA (gRNA) pair cut anywhere other than the intended site?
2. **Confirmation of the intended ~200 bp deletion** at the PPP1R2 target, clone by clone.
3. **Any further changes attributable to the CRISPR system** — whether the edited clones carry more new variation than clones that went through the same procedure without acquiring the deletion.

Ten clones were sequenced: three controls (Ctr_1 to Ctr_3) and seven edited clones (Sample_1 to Sample_7).
Abbreviations used throughout: **WGS** = whole-genome sequencing; **gRNA** = guide RNA; **PAM** = protospacer-adjacent motif; **RNP** = ribonucleoprotein (Cas9 protein pre-complexed with gRNA); **SNV** = single-nucleotide variant; **indel** = insertion or deletion; **SV** = structural variant; **PCR** = polymerase chain reaction; **BAF** = B-allele fraction (the share of sequencing reads carrying the non-reference base at a heterozygous site).

---

## 2. Core Conclusions

**In one sentence:** Ctr_1, Ctr_2 and Ctr_3 provide a sound genomic background for use as comparison clones;
Sample_3 and Sample_4 are pure single-allele deletion clones; and Sample_7 carries the 202 bp deletion on
both alleles and is ready for use as a two-allele deletion positive control.

The remaining four clones each require an action before use: Sample_1 and Sample_2 are mixed populations, Sample_5
carries two different disrupting events rather than two identical deletions, and Sample_6 must be re-prepared before
its genotype can be read.

**One fact to carry into every group-level statement below.** The seven edited clones and the three
control clones are **not matched in karyotype**: the short arm of chromosome 12 (chr12p) is present in
**four copies in all seven edited clones and in two copies in all three controls**, apart from one
1.68 Mb stretch of the arm where the controls carry three copies rather than two (Section 7.5). The
clone-by-clone genotypes in the table are unaffected by this; it bears on the two group comparisons
stated after the table and on everything in Section 7.5.

| Clone                         | What you have                                                                                                                                                                                                                                                               |                                                  What we suggest                                                  |
| :---------------------------- | :-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | :----------------------------------------------------------------------------------------------------------------: |
| **Ctr_1, Ctr_2, Ctr_3** | No trace of the 202 bp deletion. Both copies of PPP1R2 are intact.                                                                                                                                                                                                          |      Usable as your comparison clones, with the caveat in Section 8.3 that they were CRISPR-treated as well.      |
| **Sample_1**            | The deletion is present, but only in about **29%** of the cells in the vial — this is a mixed population, not a pure clone.                                                                                                                                          |                          Re-clone from a single cell before using it for phenotype work.                          |
| **Sample_2**            | Same situation: the deletion is present in about **32%** of cells.                                                                                                                                                                                                    |                                                Re-clone before use.                                                |
| **Sample_3**            | One of the two copies carries the deletion; the clone behaves as a clean heterozygote.                                                                                                                                                                                      |                                       Ready to use as a single-allele clone.                                       |
| **Sample_4**            | One of the two copies carries the deletion; clean heterozygote.                                                                                                                                                                                                             |                                       Ready to use as a single-allele clone.                                       |
| **Sample_5**            | **Not two deleted copies.** One copy carries the 202 bp deletion; the other carries an **8 bp deletion** at the first cut site. Both copies are disrupted — and both are predicted to lose the protein — but by two different events.                         | Usable if "both copies disrupted" is what you need; not usable if the experiment requires two identical deletions. |
| **Sample_6**            | The target region is contaminated by what looks like a PCR product (amplicon) of the same locus: ~16× more reads there than in any other clone. **The genotype cannot be read at face value**, and the contamination also inflates the vector signal for this clone. |                    Re-extract DNA from a fresh culture and re-check this clone before using it.                    |
| **Sample_7**            | Both copies carry the 202 bp deletion, cleanly.                                                                                                                                                                                                                             |                                        Ready to use as a two-allele clone.                                        |

**Across all ten clones:** we found **no evidence of off-target cutting** at any of the 1,584 candidate
sites the two gRNAs could plausibly reach, and **no increase in new variation** in the edited clones
relative to the controls.

**How that karyotype difference is handled in this report.** The most likely explanation is that the two
sets of clones were drawn from different subpopulations of the parental culture. Any difference between
the two groups therefore travels with lineage as well as with editing, and is reported throughout as
**"segregating with the edit"** rather than as "caused by the edit." All three control clones are
similar to one another and are in an equivalent position relative to the edited clones. Each carries two
copies of chr12p, compared with four in every edited clone. Outside chromosome 12, each control clone
differs from the median of all ten clones in only one or two small regions where DNA is gained
(0.35–2.2 Mb in total, less than 0.1% of the genome). This is a low level and is comparable to the edited
clones (0–2 regions each, excluding Sample_6). Excluding
any of the control clones would therefore not remove the karyotype difference between the two groups.

**Where the evidence for these conclusions is set out.** This section states the practical conclusion
for each clone; the measurements and the inference behind them follow later in the report.
Section 3 presents what was measured, grouped by topic rather than by clone.
Section 8.1 gives, for each conclusion above, the specific measurement it rests on.
Section 8.2 names the delivered file behind each finding, so that every statement can be checked
against the data.
Section 8.3 defines the boundary of these data — the questions they cannot settle.
Section 8.4 pairs each open question with the experiment that would close it.

---

## 3. Key Findings

1. **The intended deletion is exactly 202 bp and identical in every clone that carries it.** It removes
   chr3:195,542,948–195,543,149, with a single shared base (C) at the join — the signature of direct
   end-joining repair.
2. **No off-target cutting was detected.** The counts below are of *candidate positions* elsewhere in the
   genome, not of clones, and none of them is the intended site on chr3. Of 1,584 candidate sites, 1,556
   showed no evidence in any clone; 20 showed the same low-level signal in both edited and control clones
   (i.e. background); 7 were seen only in edited clones and 1 only in a control clone. None reached
   statistical significance (smallest p = 0.18). Read-level inspection of those 7 positions — which fall
   at 6 distinct loci, two of them being the same locus reached by two versions of gRNA2 — found
   **no shared repair product**: the one indel shared between clones is a placement artifact that the
   standard variant filters had already removed, and the other three were each confined to a single clone
   (Section 7.2). A genuine cut site shows the opposite: the same repair product recurring across
   independently derived clones, as the intended site does.
3. **The two gRNAs can also pair up at five PPP1R2 pseudogenes elsewhere in the genome. None of them was cut.**
   All ten clones showed zero junction-spanning reads at those five sites, with 8–26 intact reads per cut
   site confirming the region was well covered.
4. **No new vector integration was detected.** The two integration sites your parental line already
   carries were found in all ten clones, as expected. No vector–genome junction anywhere in the ten clones
   falls in the plasmid backbone, so no backbone is integrated; backbone DNA is nonetheless detectable in
   the libraries as residual free plasmid (Section 7.4). The Cas9 plasmid itself is absent — its Cas9
   coding sequence sits at 0.000–0.231 copies — consistent with your statement that Cas9 was delivered as
   RNP this round.
5. **Edited clones do not carry more new variation than controls** — not for SNVs (p = 0.15), indels
   (p = 0.64), the two combined (p = 0.45), or structural variants (p = 0.38).

---

## 4. Sample Information

| Clone    |  Role  | Expected genotype (your gel/Sanger) | Read pairs sequenced | Raw depth | Usable depth |
| :------- | :-----: | :---------------------------------: | :------------------: | :-------: | :----------: |
| Ctr_1    | Control |             no deletion             |     576,728,998     |  53.8×  |    27.6×    |
| Ctr_2    | Control |             no deletion             |     544,862,727     |  50.8×  |    23.4×    |
| Ctr_3    | Control |             no deletion             |     497,440,989     |  46.4×  |    25.6×    |
| Sample_1 | Edited |       single-allele deletion       |     567,126,162     |  52.9×  |    25.6×    |
| Sample_2 | Edited |       single-allele deletion       |     560,871,311     |  52.3×  |    22.7×    |
| Sample_3 | Edited |       single-allele deletion       |     596,138,972     |  55.6×  |    32.8×    |
| Sample_4 | Edited |       single-allele deletion       |     535,487,760     |  50.0×  |    24.6×    |
| Sample_5 | Edited |        both alleles deleted        |     499,253,985     |  46.6×  |    24.7×    |
| Sample_6 | Edited |        both alleles deleted        |     675,460,326     |  63.0×  |    20.7×    |
| Sample_7 | Edited |        both alleles deleted        |     569,098,815     |  53.1×  |    28.2×    |

**Two depth figures are given because they answer different questions.** *Raw depth* is total sequence
produced divided by genome size — this is the figure the 45× order refers to, and every clone exceeded it.
*Usable depth* is a deliberately conservative count: duplicate reads are removed, and where the two reads
of a pair cover the same DNA fragment, that fragment is counted once rather than twice, so that a single
molecule is never counted as two independent observations. All detection statements in this report are
based on usable depth (Figure 1).

Identity checking across 26,674 common variant sites confirmed that all ten samples come from the same
individual (pairwise agreement 99.73–99.81%) and that none carries detectable foreign human DNA
(0.12–0.26% mismatching reads, the level expected from sequencing error alone) — Figure 3.

---

## 5. Analysis Rationale and Decision Criteria

| Question                                   | How it was decided                                                                                                                                                                                                                                         |                                                      Threshold used                                                      |
| :----------------------------------------- | :--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | :-----------------------------------------------------------------------------------------------------------------------: |
| Is the deletion present?                   | Reads that span the join between the two cut sites, counted separately at each cut site. Combining the two cut sites would hide a clone carrying a deletion on one copy and a small indel on the other — which is exactly what Sample_5 turned out to be. |                    ≥20 bp of the read matching the far side of the deletion, ≥90% sequence agreement                    |
| How many copies carry it?                  | Two independent estimates that fail in different ways: sequencing depth across the deleted interval, and the proportion of junction reads among all reads crossing the cut site.                                                                           |                                            Agreement between the two estimates                                            |
| Was anything cut off-target?               | Every site in the genome matching either gRNA with up to 4 mismatches, then read-level inspection at each one.                                                                                                                                             |               ≥3 distinct reads showing an indel or a cut-site break, and ≥10% of reads at that position               |
| Is a vector integration new?               | The genomic breakpoints found in a clone are compared with those shared by all ten clones (inherited from the parental line).                                                                                                                              |                     ≥2 independent reads; read support compared against the two known parental sites                     |
| Do edited clones carry more new variation? | Variants private to one clone — present in that clone and confirmed absent, with adequate coverage, in all nine others.                                                                                                                                   | Quality ≥20, depth ≥10, allele balance ≥0.25; the other nine clones must each have ≥10 reads supporting the reference |

A note on the last row: because each clone was expanded separately from a single cell, every clone
accumulates its own private variants during culture. Attributing any individual variant to CRISPR is not
possible. What can be tested is whether the edited clones, as a group, carry **more** such variants than
the controls. With seven versus three clones the smallest achievable p-value is 0.008, so the test is able
to detect only a complete separation between the groups.

---

## 6. Methods

Reads were aligned to the GATK GRCh38 reference with bwa-mem2 2.2.1 and duplicate-marked with
GATK/Picard 3.4.0 MarkDuplicates. Coverage was computed with mosdepth 0.3.14 in its default mode, which
corrects for the overlap between the two reads of a pair. Mean library insert size was 145–187 bp
(150 bp paired-end reads), so the two reads of most pairs cover overlapping sequence and usable depth is
correspondingly lower than raw depth. Adapter trimming was deliberately not performed:
the aligner soft-clips adapter sequence rather than aligning it, which can only cause a true event to be
missed, never create a false one.

Germline SNVs and indels were called jointly across all ten clones with GATK 4.6.2.0 HaplotypeCaller in
GVCF mode followed by GenotypeGVCFs, and filtered with the GATK hard-filter thresholds. Base quality score
recalibration and variant quality score recalibration were not applied, as the required training resources
are not available on this platform; this is noted in Section 8.3.

Structural variants were called with DELLY 2.3.0, first per clone and then re-genotyped across all ten
clones at a unified set of 19,174 sites.

Off-target candidates were enumerated for three spacer versions (gRNA1 at 20 nt, gRNA2 as written at 19 nt,
and gRNA2 extended to 20 nt from the genome) allowing up to 4 mismatches, with the PAM read from the
reference afterwards. The intended target site was required to be recovered by this procedure with zero
mismatches as a positive control before any site was interpreted.

Vector screening used the two plasmid maps from the earlier round. Regions of the reporter vector that
share sequence with the human genome were masked before computing coverage; without this mask, the 53BP1
sequence carried by the vector produces an apparent integration signal at the endogenous 53BP1 locus.

Both plasmids share their backbone (origin of replication and AmpR) at 99.1% identity over 1,984 bp, so a
read from that backbone matches both equally and cannot be assigned to either. Backbone copy number was
therefore measured against each plasmid on its own, and the question of whether backbone sequence is
*integrated* was answered from junction reads rather than from copy number.

**Positive and negative controls built into the analysis.** The intended target site had to be detected by
the off-target pipeline; the two vector integration sites inherited from the parental line had to be
detected in all ten clones; and no vector-genome junction was allowed to fall in the plasmid backbone.
All three held.

---

## 7. Results

### 7.1 The intended deletion

The deletion removes **chr3:195,542,948–195,543,149 (202 bp)**, joining at chr3:195,542,947 and
chr3:195,543,150 with one shared base (C) at the junction. The same breakpoints were found in every clone
carrying the deletion.

| Clone                 | Junction reads | Deleted-allele fraction (cut 1 / cut 2) |                                                 Reading                                                 |
| :-------------------- | :------------: | :-------------------------------------: | :-----------------------------------------------------------------------------------------------------: |
| Ctr_1 / Ctr_2 / Ctr_3 |   0 / 0 / 0   |               0.00 / 0.00               |                     No deletion; 12–25 intact reads per cut site confirm coverage                     |
| Sample_1              |       6       |               0.29 / 0.32               |                                    Deletion present in ~29% of cells                                    |
| Sample_2              |       4       |               0.33 / 0.24               |                                    Deletion present in ~32% of cells                                    |
| Sample_3              |       20       |               0.54 / 0.61               |                                            One of two copies                                            |
| Sample_4              |       8       |               0.67 / 0.50               |                                            One of two copies                                            |
| Sample_5              |       13       |               1.00 / 0.50               | One copy deleted; the other carries an 8 bp deletion at cut 1, chr3:195,542,947–195,542,954 (12 reads) |
| Sample_6              |     8,379     |               1.00 / 1.00               |                                     Not interpretable — see below                                     |
| Sample_7              |       22       |               1.00 / 1.00               |                                           Both copies deleted                                           |

**Sample_6.** The target window contains 19,620 reads against 982–1,290 in every other clone, and
sequencing depth *rises* inside the supposedly deleted interval instead of falling. This is the signature
of a PCR product of this locus contaminating the DNA preparation, not of a genomic genotype. Notably, the
same contamination raises this clone's apparent vector copy number (Section 7.4). Its deletion status
should be re-assessed on freshly extracted DNA. All other clones showed 761–997 reads in the same window,
i.e. no detectable cross-contamination.

**Sample_1 and Sample_2** were each judged sub-clonal by two estimates that detect the deletion with very
different efficiency — depth across the interval, and the share of junction-spanning reads. Both gave the
same answer (0.29 and 0.32), which is why the result is not attributed to a quirk of either method.

### 7.2 Off-target screen

1,587 candidate sites were enumerated across the genome; 1,584 are off-target (the remaining 3 are the
intended site, recovered by all three spacer versions as required). Median coverage at candidate sites was
28 reads.

| Evidence pattern                                       | Candidate sites |
| :----------------------------------------------------- | :---: |
| No evidence in any clone                               | 1,556 |
| Signal in both edited and control clones (background)  |  20  |
| Signal in edited clones only                           |   7   |
| Signal in control clones only                          |   1   |

The smallest p-value across all 1,584 sites was 0.18; with seven edited and three control clones the
smallest value obtainable is 0.008, so nothing approached significance. The seven candidate positions at
which signal appeared in edited clones only — seven guide–position pairs falling at six distinct loci,
since one locus on chromosome 2 is reached by both the 19 nt and the 20 nt version of gRNA2 — were then
examined read by read, in two separate layers of evidence: the 395 reads whose soft-clipped ends mark a
possible break, and, separately, every insertion and deletion written into the
alignments themselves (24 such reads out of the 5,559
covering these loci).

At these seven positions we deliberately examined every read, including those the standard
variant-calling filters discard. The purpose is to avoid dismissing a real but weakly supported cut; the
cost is that placement artifacts also come into view. The indel described next is one of those: the
standard filters had already removed it, and it appears in no variant table in this delivery.

**Only one indel is shared between clones, and it is a mapping artifact rather than a repair product.**
At chr4:124,819,810 — 35 bp from the predicted cut site — a 1 bp insertion (G) is carried by nine of the
ten clones, Ctr_1 and Ctr_3 included, which makes it background by the definition used above. It is
supported by 16 reads in all — one to three per clone — so its absence from Ctr_2 reflects how few reads
carry it rather than any difference between the clones. All of its reads carry mapping quality 0, appear
only as supplementary alignments, and anchor on 8 bp of matching sequence flanked by long soft clips:
the hallmarks of a placement error, not of repair. The three remaining indels were each confined to a
single clone (one each in Ctr_2, Ctr_3 and Sample_4). A genuine
cut site produces the opposite pattern — the same repair product recurring across independently derived
clones, as the intended site does. All seven carry four mismatches to the guide — the weakest class in the
candidate list. We therefore read them as clone-specific background rather than as off-target activity
(Figure 5).

Because your experiment uses two guides, we also asked whether the pair could act together anywhere else.
Across the genome there are only **six** places where a gRNA1 and a gRNA2 match site lie 50–500 bp apart:
the intended target and five PPP1R2 pseudogenes (on chromosomes 5, 6, 13, 13 and 21). **All five
pseudogenes showed zero junction reads in all ten clones**, with 8–26 intact reads spanning each cut site
— a negative result with coverage behind it, not an absence of data.

### 7.3 Structural variants

Joint structural-variant calling produced 19,174 sites across the ten clones. Of these, **118 were private
to a single clone**: 6, 28, 19, 14, 4, 17 and 6 in the edited clones against 9, 13 and 2 in the controls
(p = 0.38). Two of the 118 — both breakpoints of one inversion in Sample_4 on chromosome 19 — fall within
600 bp of an off-target candidate. We do not read this as off-target activity: a Cas9 cut produces
breakpoints within about 10 bp of the cut site, not 550–590 bp away, and the surrounding region showed the
same read behaviour in all ten clones (237–296 reads, 0–14 split reads, with no separation between edited
and control clones).

### 7.4 Vector sequence

| Measurement                                            | Result                                                           |                                            Reading                                            |
| :----------------------------------------------------- | :--------------------------------------------------------------- | :--------------------------------------------------------------------------------------------: |
| Two integration sites inherited from the parental line | Found in all 10 clones                                           |                    Positive control passed; these are pre-existing, not new                    |
| Vector–genome junctions in the plasmid backbone       | 0 in all 10 clones (18–51 per clone in the expression cassette) |                  Negative control passed; **no backbone is integrated**                  |
| Cas9 coding sequence (unique to the Cas9-EGFP plasmid) | 0.000–0.231 copies                                              |               That plasmid is not present, consistent with Cas9 supplied as RNP               |
| mCherry coding sequence (unique to the reporter)       | 0.62–2.68 copies (Sample_6: 45.97)                              |         The inherited reporter; Sample_6 inflated by the contamination in Section 7.1         |
| Plasmid backbone (ori + AmpR), shared by both plasmids | 0.57–11.64 copies (Sample_6: 36.78)                             | Backbone **DNA is present** but not integrated: residual free plasmid in the preparation |

**Backbone sequence is present in the libraries, but it is not part of the genome.** Every clone carries
backbone DNA at 0.57–11.64 copy-equivalents (Sample_6: 36.78), yet not one of the 268 vector–genome
junctions in the ten clones falls in the backbone; they all fall in the expression cassette between the
two LTRs, which is the only part of a retroviral vector that integrates. The amount of backbone DNA also
tracks the library duplicate rate (4.5% duplicates with 0.57 copies in Sample_5, against 35.4% with 36.78
copies in Sample_6), which is what residual plasmid carried through the DNA preparation looks like, not
what an integrated sequence looks like. It does not affect the genotypes in Section 7.1.

143 vector–genome junctions were detected in total, 13 of them shared by all ten clones. Junctions seen in
only one clone are supported by a median of 2 reads, against a median of 16 reads for the two known
parental sites, so they sit at the level where sequencing artefacts occur. Seven single-clone junctions
have 5 or more supporting reads and are listed in the delivered table for completeness; four of those seven
are in Sample_6 (Figure 6).

### 7.5 Copy number and new variants

Across the genome, the largest systematic difference between the two groups is on chr12p: **chr12p is present at four
copies in all seven edited clones and two copies in all three controls.** This was established twice, by
methods that fail in different ways: sequencing depth relative to the ten-clone median, and allele ratios
at heterozygous sites. The allele-ratio evidence is shown in Figure 4 — median BAF 0.232–0.260 in edited
clones (the 3:1 ratio expected from four copies) against 0.417–0.423 in controls, while chr12q and
chromosome 7 show no difference between the groups. The boundary of the difference is the centromere:
the depth step falls at chr12:34.80–34.85 Mb, against a centromere that begins at 34.77 Mb, and no
copy-number segment in any control clone crosses into chr12q.

A second, smaller marker separates the two sets in the same way. All three control clones carry extra DNA
on chromosome 18 at about 8.3 Mb (chr18:8.31–8.65 Mb in Ctr_1 and Ctr_3; chr18:8.34–10.46 Mb in Ctr_2),
and none of the seven edited clones carries any change in this region. Like chr12p, this is consistent
with the two sets of clones having been drawn from different subpopulations of the parental culture.

One 1.68 Mb stretch inside chr12p behaves differently, and it is worth stating precisely. At
chr12:24,300,000–25,980,000 — 4.7% of the arm, carrying KRAS, BCAT1 and SOX5 — the three control clones
hold **three** copies rather than two, while the edited clones hold four there as they do across the rest
of the arm. The two groups still differ in this stretch, but by one copy instead of two. Three
measurements place it at three copies: the segmented depth ratio (−0.367, −0.406 and −0.386 for Ctr_1,
Ctr_2 and Ctr_3, against −0.415 expected for three copies out of four); each control's depth in the
stretch against its own chr12q (1.50, 1.45 and 1.47, against 1.50 expected); and the allele ratio
(median B-allele fraction 0.340 over 24 heterozygous sites, against 0.333 expected for a 2:1 ratio, and
0.429 at the equivalent sites elsewhere on the arm). The allele-ratio panel is sparse over so short an
interval, so it fixes the direction while the depth measurements carry the quantity.

This stretch tightens the reading of the karyotype difference rather than loosening it. Were the two sets
of clones separated only by two additional copies of chr12p, the edited clones would hold five copies
here; they hold four. The copy-number history of each set therefore cannot be derived from the other by a
single event — which is what is expected if the two sets were drawn from different subpopulations of the
parental culture, and not what editing at a chromosome 3 locus would produce.

Joint variant calling produced 7,308,235 variant sites, of which 5,679,637 passed filtering and 45,247
carry a ClinVar annotation. After requiring a variant to be present in exactly one clone and confirmed
absent with adequate coverage in the other nine, **27,644 private variants** remained.

| Group            | Private SNVs | Private indels |    Total    |
| :--------------- | :----------: | :------------: | :----------: |
| Controls (n = 3) |  622–1,463  |   644–2,353   | 1,266–3,816 |
| Edited (n = 7)   |  836–2,129  |   707–3,403   | 1,795–5,532 |

Neither comparison is significant (SNVs p = 0.15, indels p = 0.64, total p = 0.45). The highest counts in
both groups belong to the clones with the highest duplicate rates (Ctr_2 at 12.1%, Sample_2 at 15.2%,
Sample_6 at 34.7%), so part of the spread between clones reflects library preparation rather than biology
(Figure 7).

---

## 8. Conclusions, Limitations and Next Steps

### 8.1 Conclusions by clone, with the basis for each

| Clone             | Conclusion                                                 |                                         Basis                                         |
| :---------------- | :--------------------------------------------------------- | :-----------------------------------------------------------------------------------: |
| Ctr_1–Ctr_3      | No deletion on either copy                                 |                0 junction reads with 12–25 intact reads per cut site                |
| Sample_1          | Single-allele deletion, ~29% of cells                      |                 Two independent estimates agree (0.29 and 0.29–0.32)                 |
| Sample_2          | Single-allele deletion, ~32% of cells                      |                 Two independent estimates agree (0.32 and 0.24–0.33)                 |
| Sample_3          | Single-allele deletion, clean                              |                        Fractions 0.54/0.61, 20 junction reads                        |
| Sample_4          | Single-allele deletion, clean                              |                         Fractions 0.67/0.50, 8 junction reads                         |
| Sample_5          | One copy deleted + one copy with an 8 bp deletion at cut 1 |       Cut 1: 0 intact reads, 12 reads carrying an indel; cut 2: 13 intact reads       |
| Sample_6          | Genotype not determinable from this DNA preparation        |          19,620 reads in the window; depth rises inside the deleted interval          |
| Sample_7          | Both copies deleted                                        |       Fractions 1.00/1.00, 22 junction reads, 0 intact reads at either cut site       |
| All ten           | No off-target cutting detected                             | 1,584 candidates, smallest p = 0.18; the one clone-shared indel is a MAPQ 0 artifact also present in controls |
| All ten           | No new vector integration detected                         |             Backbone 0.00 copies; the 2 inherited sites present in all 10             |
| Edited vs control | No increase in new variation                               |                     SNVs p = 0.15, indels p = 0.64, SVs p = 0.38                     |

### 8.2 Practical reading, with the delivered file behind each statement

| Statement                                                | Where the evidence is                                                                     |
| :------------------------------------------------------- | :---------------------------------------------------------------------------------------- |
| The deletion is 202 bp and identical across clones       | `on_target/junction.tsv`, `on_target/ontarget_summary.tsv`                            |
| Sample_1 and Sample_2 are mixed populations              | `on_target/ontarget_summary.tsv`, columns `deleted_allele_frac_CUT1/2`                |
| Sample_5 carries two different events, not two deletions | `on_target/indels_near_cutsites.tsv`                                                    |
| Sample_6 is contaminated at the target locus             | `on_target/ontarget_summary.tsv`, column `reads_in_window`                            |
| No off-target cutting                                    | `off_target/offtarget_evidence_n10.tsv`, `off_target/treated_only_sites_reads.tsv`    |
| The one clone-shared indel is an artifact, not a repair product | `off_target/offtarget_indel_recurrence_n10.tsv` (how many clones share each indel), `off_target/offtarget_indel_records_n10.tsv` (the individual reads, with mapping quality and alignment flags), `off_target/offtarget_indel_window_audit_n10.tsv` (reads examined and excluded per clone and position) |
| The five pseudogene sites were covered and negative      | `off_target/paired_cut_offtargets_n10.tsv`                                              |
| No new vector integration                                | `vector/stage3_summary.json`, `vector/integration_sharing_n10.tsv`                    |
| No backbone is integrated                                | `vector/backbone_junction_crosscheck.tsv` (backbone vs cassette junctions per clone)    |
| Backbone DNA present as free plasmid                     | `vector/backbone_copies_single_reference.tsv`, `vector/backbone_free_dna_context.tsv` |
| Cas9 plasmid absent                                      | `vector/pMSCV_only_copies.tsv`                                                          |
| chr12p differs between the groups                        | `copy_number/chr12p_baf_crosscheck.tsv`                                                 |
| No increase in private variants                          | `variants/private_burden_per_sample.tsv`, `variants/private_sv_per_sample.tsv`        |

### 8.3 What these data cannot settle

1. **Detection sensitivity is set by usable depth** (21–33× per clone), not by the raw output (46–63×);
   Section 4 explains how the two figures differ.
2. **Off-target candidates were enumerated by mismatch only.** Sites that the guide could reach by looping
   out a base (a "bulge") are not covered by this screen.
3. **The control clones are not CRISPR-naive.** They received the same treatment and simply show no
   deletion. A difference seen only in edited clones therefore travels with the edit; it is not evidence of
   causation by the edit.
4. **The two groups differ in karyotype** (chr12p, Section 7.5). Group differences carry a lineage
   component that cannot be separated from an editing component in this design.
5. **Structural variants were called by one method.** Breakpoint-level statements are reported as
   candidates rather than as confirmed structures.
6. **Sample_6's target genotype is not readable** from this DNA preparation, and depth-based reasoning
   fails for that clone at that locus.
7. **Sample_1 and Sample_2 are sub-clonal**, so any measurement made on them is an average over a mixed
   population.
8. **Clone mix-ups between clones of the same parent cannot be detected** by the identity check, which
   confirms only that all samples come from the same individual.
9. **Base quality score recalibration was not applied** (no training resources on this platform), so
   variant quality values are as produced by the sequencer.
10. **Coding consequences are predictions from the gene annotation, not measurements.** That the 202 bp
    deletion removes the start codon and the first 26 codons, and that Sample_5's 8 bp deletion shifts the
    reading frame from residue 25 (predicting a 45-residue product against 205 in the normal protein),
    follows from the GENCODE v45 annotation of PPP1R2 (transcript ENST00000618156.5). No protein or RNA was
    measured in this project, so whether either allele still yields a product is not settled by these data.

### 8.4 Suggested next steps

| Open question                                         |                                                                        Experiment that would answer it                                                                        |
| :---------------------------------------------------- | :---------------------------------------------------------------------------------------------------------------------------------------------------------------------------: |
| Is Sample_6 edited on both copies?                    | Re-extract DNA from a fresh culture of Sample_6 and repeat PCR plus Sanger sequencing across the target, keeping the PCR product physically separate from the DNA preparation |
| Are Sample_1 and Sample_2 usable?                     |                                                      Re-clone each from a single cell, then genotype the daughter clones                                                      |
| Does either Sample_5 allele still make a protein?     |                The second allele is already identified (8 bp deletion at cut 1, Section 7.1); a protein blot would show whether either allele yields a product                |
| Does the chr12p difference matter for your phenotype? |                                                  Karyotype or digital PCR on the parental culture and on both sets of clones                                                  |
| Would a deeper off-target search change the answer?   |                         A higher sequencing depth on the current clones would raise sensitivity for low-frequency events at the same candidate sites                         |

---

## 9. Deliverable Files

| Folder                           | Contents                                                                                                                                                              |
| :------------------------------- | :-------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Dual_Cut_Project_WGS_1127.md` | This report — the entry point; every other file below is referenced from this section                                                                                |
| `Dual_Cut_Project_WGS_1127_CN.md` | A Chinese-language version of this report, with the same content                                                                                                  |
| `figures/`                     | Figures 1–7 (PDF)                                                                                                                                                    |
| `qc/`                          | Per-clone alignment statistics, depth summaries, MultiQC report                                                                                                       |
| `identity/`                    | Pairwise genotype agreement matrix, contamination estimates                                                                                                           |
| `on_target/`                   | Deletion structure, per-clone evidence table, junction reads, indels at cut sites                                                                                     |
| `off_target/`                  | Candidate site list, per-clone evidence, paired-cut sites, and the read-level inspection of the positions with signal in edited clones only — both the soft-clip evidence and the indel-level tables with their per-read mapping quality, alignment flags and exclusion audit |
| `vector/`                      | Vector coverage and copy number (measured against each plasmid separately), integration junctions and their sharing across clones, and the backbone free-DNA analysis |
| `copy_number/`                 | chr12p allele-ratio evidence, copy-number segments                                                                                                                    |
| `variants/`                    | Joint variant calls, private-variant tables, private structural variants                                                                                              |

**Figures**

| Figure   | Shows                                                                     |
| :------- | :------------------------------------------------------------------------ |
| Figure 1 | Sequencing depth under both conventions, insert size, duplicate rate      |
| Figure 2 | Deleted-allele fraction and junction reads per clone                      |
| Figure 3 | Sample identity matrix and cross-individual contamination estimates       |
| Figure 4 | chr12p copy number from allele ratios                                     |
| Figure 5 | Off-target evidence across 1,584 candidate sites                          |
| Figure 6 | Copy number of each plasmid's unique sequence, and of the shared backbone |
| Figure 7 | Private SNVs, indels and structural variants per clone                    |

---

*Zhen Gao, PhD*
*Principal Bioinformatics Scientist, Athenomics*
