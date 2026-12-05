# Mosaic SNV benchmark in the 80× GIAB trio

**Whole-genome replay at commit `2610686`.** The follow-up caller produced **1,134 child PASS** and **1,366 parental PASS** (766 paternal and 600 maternal). The child retained 79/85 truth variants at PASS and 79/187 precision in the scored range. Rerunning the reviewed commit `fda649c` on the same alignments gave 1,427 parental PASS. Its 22 gains and nine losses relative to the original caller include phase-associated changes in both directions. The tables below describe the original run unless labeled otherwise. [Paired genome results and optional thresholds](replays/README.md) · [Packaged regional replay evidence](replays/regions/README.md)

**Prioritizing low-VAF parental calls at 80×.** A parental imbalance z ≥ 5 plus a depth ceiling of 1.5× each parent’s coverage-QC median, without a partial-phase requirement, gave **19 parental PASS candidates (11 paternal, 8 maternal)** with the revised marker rules. We screened all 739,719 previously nominated alleles and remeasured every one of the 391 that could meet the numerical PASS criteria using the original trio BAMs and discovery VCFs. Two of the 21 previously projected candidates dropped. The direct regional BAM replay recovered 138/288 transmissions at 2–10% target VAF, 24/96 at 20%, and 0/96 at 35%. Defaults recovered 151/288 at 2–10%. The earlier phase-required z ≥ 3 profile recovered 22/288 on the `2610686` replay. These settings were selected on this trio. Genome-wide parental precision remains unmeasured. [Genome-wide remeasurement and shortlist](replays/README.md#genome-wide-parental-z--5-check-with-the-revised-marker-votes) · [Direct maternal and paternal spike-in results](replays/regions/README.md)

The archived 80× callset contains **1,126 child PASS calls and 1,414 parental PASS calls** (793 paternal and 621 maternal). For the child, **79/85 GIAB truth SNVs received PASS** and six received REVIEW. The often-quoted **42.2% precision (79/187)** applies to the 187 child PASS calls with 5–30% observed variant allele fraction (VAF) in the intersection of the GIAB benchmark regions and the trio coverage mask. Another 884 child PASS calls lay outside the GIAB regions and 55 inside were below 5% VAF. The sequenced reads overlap the Illumina data used to establish the child truth set, which can inflate apparent recall.

**Parental PASS has a high candidate burden and unmeasured genome-wide precision.** In the 480 simulated transmissions, 279 received correct-parent PASS and 412 received correct-parent PASS or REVIEW. In the unedited trio, the median VAF of the 1,414 parental PASS calls was 25.9%, and 1,034 fell outside the GIAB child benchmark regions. These calls need independent evidence before being used as parental mosaic findings. The callset and performance figures on this page record the original caller at commit `74c5a93`. [Genome-wide counts](child/genome_wide_burdens.tsv) · [Callset audit](audit/README.md)

![Child recall by reference VAF and maternal and paternal recall by target VAF, with 95% Wilson intervals](performance_by_vaf.png)

## Child detection by VAF

Recall uses the reference VAF estimated independently of the Illumina reads under test, pooling alternate and total counts from Duplex, BGI, Element and PacBio. Precision uses the child fragment VAF measured by TriosCompass. A true variant can fall in different bins under these two measurements. [All 85 truth alleles](child/child_per_truth.tsv) · [Recall and confidence intervals](child/child_recall_by_vaf.tsv) · [Recall using the published all-platform VAF](child/child_recall_published_vaf.tsv)

| VAF | PASS recall by reference VAF | PASS precision by observed VAF |
|---|---:|---:|
| <5% | 2/2 | Outside the scoring range |
| 5–<10% | 31/35 (88.6%) | 13/103 (12.6%) |
| 10–<20% | 46/47 (97.9%) | 64/80 (80.0%) |
| 20–30% | 0/1 | 2/4 (50.0%) |

All 85 truth sites passed the trio coverage mask. Precision used exact chromosome, position, REF and ALT matches in the 2,446,228,093 bases shared by the GIAB v1.1 mosaic BED and the trio coverage mask. Of 108 unmatched PASS calls, 90 had observed VAF below 10% and 12 matched known HG002 germline alleles. Including REVIEW captured all 85 truth sites. Of these, 81 fell in the observed 5–30% range, yielding 81/3,237 (2.5%) precision at that operating point. The outer recall bins have only two and one observations, respectively. [All child queries with scoring flags](child/child_queries.tsv.gz) · [Precision and confidence intervals](child/child_precision_by_vaf.tsv) · [Genome-wide counts](child/genome_wide_burdens.tsv) · [Run totals](child/child_score_summary.json)

### Child PASS threshold sensitivity

A single alternate fragment in either parent was present at 70/108 unmatched and 1/79 matched child PASS sites in the scoring range. The original classifier permits that pattern. At its default error rate (0.001), four alternate fragments already satisfy the error-likelihood threshold throughout the PASS depth range of 20–200. The following retrospective filters apply to the archived PASS calls. Precision uses scored queries, while recall keeps all 85 GIAB truth alleles in the denominator. The same trio was used to compare the filters, so choosing a deployment threshold requires independent data. [Reproducible audit](audit/README.md)

| Retrospective child rule | Matched / unmatched scored calls | Precision | PASS recall |
|---|---:|---:|---:|
| Archived PASS | 79 / 108 | 42.2% | 79/85 |
| At least 5 child ALT fragments | 78 / 54 | 59.1% | 78/85 |
| Zero ALT fragments in both parents | 78 / 38 | 67.2% | 78/85 |
| Zero in both parents and at least 5 in the child | 77 / 16 | 82.8% | 77/85 |
| Zero in both parents and at least 6 in the child | 74 / 6 | 92.5% | 74/85 |

## Transmitted parental mosaics

The spike-in tested whether TriosCompass could identify which parent transmitted a mosaic allele. We simulated a low or intermediate VAF in one parent, a heterozygous child carrying the same allele, and little or no support in the other parent. Editing copies of the 80× GIAB alignments gave us a known transmitting parent at each positive site.

![Child Mutect2 and joint trio calls converge on fragment counting and classification (left). The GIAB parental test edits inherited sites, reruns discovery across eight regions, and scores calls against the held-out labels (right).](../../img/trio_mosaic_workflow.png)

[Download the workflow diagram as a vector PDF](../../img/trio_mosaic_workflow.pdf)

### How the spike-ins were made and scored

1. **Select a known transmission.** Across eight 750 kb autosomal regions (6 Mb total), we selected sites where HG002 and exactly one parent were heterozygous. The other parent had zero alternate reads in the joint genotype. This identified the parent who contributed the original alternate allele. [Test regions](parental/blocks.bed)
2. **Edit real fragments to simulate mosaic transmission.** We chose a new alternate base. In the child, we replaced the original alternate base with the new one on every fragment carrying it, preserving the child’s heterozygous pattern. In the transmitting parent, we gave a sampled subset of those fragments the new base and changed the remainder to reference. The sampling probability was the target parental VAF divided by that parent’s original alternate fraction. A fixed seed (921476) made the choices reproducible. Overlapping mates received the same edit, the original alignments and base qualities were preserved, and the other parent’s reads were kept as sequenced. The target VAF is an expectation, so observed fractions vary by site. [Spike-in design and replay instructions](rebenchmark/SPIKES.md)
3. **Rediscover the alleles and score the transmitting parent.** We reran child Mutect2, trio DeepVariant/GLnexus and GATK HaplotypeCaller across the full eight regions. The callers and the trio classifier did not receive the spike-in coordinates or labels. The scorer then recounted observed VAF from the edited alignments and required an exact match on chromosome, position, reference base, alternate base and parent. All designed positives, including missed sites, counted toward the recall denominator. [Spike-in truth](parental/truth.tsv) · [Allele-level outcomes](parental/per_site.tsv)

**Worked paternal example.** At GRCh38 `chr1:35,205,756`, the original inherited allele was G→A. We replaced A with C in the child and targeted 10% C in the father. After editing, C was present in **6/70 paternal fragments (8.6%)**, **36/64 child fragments (56.25%)**, and **0/81 maternal fragments**. DeepVariant and HaplotypeCaller nominated G→C. The raw child Mutect2 VCF also contained G→C (AD 27 reference, 37 alternate). Its 37/64 alternate fraction exceeded the 0.50 cutoff for a Mutect2 nomination, so the archived source field lists only the two joint callers. TriosCompass recounted the trio and assigned **paternal mosaic, PASS**. [Per-site fragment counts and discovery sources](parental/per_site.tsv)

### Recovery by parental VAF

Each parent contributed 48 simulated transmissions at each target VAF, for 480 positives. The table counts sites assigned to the correct parent.

| Target parental VAF | Maternal PASS | Paternal PASS | Maternal PASS or REVIEW | Paternal PASS or REVIEW |
|---|---:|---:|---:|---:|
| 2% | 4/48 | 2/48 | 23/48 | 23/48 |
| 5% | 24/48 | 32/48 | 44/48 | 45/48 |
| 10% | 43/48 | 46/48 | 48/48 | 48/48 |
| 20% | 44/48 | 48/48 | 47/48 | 48/48 |
| 35% | 21/48 | 15/48 | 44/48 | 42/48 |

Across the 480 positives, 279 received correct-parent PASS and 412 received correct-parent PASS or REVIEW. None was assigned to the opposite parent. One 2% paternal transmission received child REVIEW. PASS recall was highest at 10–20%. At the 2% target, 21 of 96 sites had zero usable alternate fragments in the transmitting parent. At 35%, 49 of 96 sites received correct-parent REVIEW solely because parental allele balance approached ordinary heterozygosity, and nine of the 96 never reached the classifier. [Target VAFs and confidence intervals](parental/by_target_vaf.tsv) · [Measured VAF bins](parental/by_observed_vaf.tsv) · [Per-site review reasons](parental/per_site.tsv)

The 120 controls comprised 24 sites each for ordinary inheritance, a constitutional child de novo variant, one erroneous parental fragment, trace parental signal, and child-only mosaicism. None received a maternal or paternal mosaic call at PASS or REVIEW. In particular, all 24 single-fragment errors received unresolved REVIEW. Of the 24 balanced ordinary-inheritance controls, 23 were screened out before classification. Across these eight regions the caller also produced two parental PASS and 49 parental REVIEW calls at alleles outside the 600 designed sites. Their truth status is unknown. The 120 designed controls therefore give limited evidence about genome-wide false positives. The `fda649c` regional replay reproduced all 600 site outcomes and the same two PASS and 49 REVIEW calls outside the designed alleles. The subsequent default replay produced two and 50, respectively. [Raw evidence and independent verification](replays/regions/README.md) [Control outcomes](parental/controls.tsv) · [All calls in the test regions](parental/all_region_calls.tsv) · [Regional replay](rebenchmark/SPIKES.md#validation-of-the-revised-classifier)

### Interpreting the genome-wide parental calls

Only seven of the 1,414 parental PASS calls had a carrier VAF below 10%. Across all parental PASS calls, 901 had a standardized deficit from heterozygous balance of 3 ≤ z < 4, 305 had z ≥ 4, and 208 passed at z < 3 through the phasing rule. The 305 highest-z calls had median carrier depth 117. Across all z ranges, 162 parental PASS calls fell in chr15:20–24 Mb, including 128 of the 305 with z ≥ 4. The concentration and high depth warrant examination for duplication or copy-number effects. No cause was established for any individual call. [Regional counts and depth by z](audit/README.md)

For illustration, under a beta-binomial inherited-heterozygote model with 80 clean fragments per person, a balanced heterozygous child, reference-only other parent and no phase marker, the default classifier assigns parental PASS with probability 0.00147 per tested site. Across the 181 integer depths from 20× through 200×, this conditional probability peaks at 0.001704 at 44× and exceeds 0.0015 at 11 depths. This calculation omits discovery, phasing and mapping artifacts. [Exact null calculation](../../tests/test_mosaic_inherited_null.py)

The archived VCF also contains 427,382 unresolved REVIEW records, including 295,371 with conflicting trio evidence and 131,899 with insufficient or extreme depth. [Callset audit](audit/README.md)

For scale, deep sequencing of blood and sperm found 2–5 transmitted parental mosaics per family among targeted de novo candidates in five other trios. Seven of 20 were detectable only in sperm. If the GIAB trio contained at most five true transmitted mosaics and all five were called, at most 5/1,414 (0.35%) of its parental PASS calls would be true. That ceiling depends on the assumed count. The five families, tissue types and ascertainment do not establish a biological ceiling for the GIAB cell-line trio. [Lecoquierre et al., 2025](https://doi.org/10.1371/journal.pgen.1011651)

Among the 1,366 parental PASS candidates at `2610686`, 325 had another parental PASS within 150 bp. Six of the 21 candidates prioritized by z ≥ 5 had another member of that shortlist within 150 bp. The spike-ins were placed at least 800 bp apart, so they cannot measure the effect of rejecting nearby true variants. The revised family VCF flags close parental PASS alleles with `PARENT_CLUSTER` for inspection. [Reproducible context counts](replays/genome/followup_default/profile.json)

As a yield illustration, suppose this trio has five true transmissions at ≤10% parental VAF and their average sensitivity equals the three lowest spike-in arms. Multiplying five by 151/288, 22/288 and 138/288 gives about 2.6, 0.4 and 2.4 expected detections, respectively. Those account for 0.19% of the 1,366 broad candidates, 0.69% of the 55 phase-required candidates, and 11.4% of the 21 z ≥ 5 candidates. This calculation assumes a truth count and VAF distribution. It cannot estimate total parental precision. Lecoquierre and colleagues found 2–5 parental germline mosaics per trio by deep resequencing selected de novo variants in parental blood and sperm, with some detectable only in sperm. Their measurements do not provide truth labels for these GIAB cell lines. [Lecoquierre et al., PLOS Genetics](https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1011651)

The GIAB trio DNA came from lymphoblastoid cell lines. Somatic immunoglobulin rearrangements in B cells can alter local depth and allele balance. Using the NCBI Gene GRCh38 primary-assembly intervals, 25 default PASS calls at `2610686` fell in immunoglobulin loci. IGH contained 3 parental and 7 child calls, IGK contained 1 parental call, and IGL contained 8 parental and 6 child calls. Three of the 21 prioritized parental calls were in IGL. These loci are annotated here and included in the published totals. [NIST reference material](https://tsapps.nist.gov/srmext/certificates/8392.pdf) · [IGH](https://www.ncbi.nlm.nih.gov/gene/3492) · [IGK](https://www.ncbi.nlm.nih.gov/gene/50802) · [IGL](https://www.ncbi.nlm.nih.gov/gene/3535)

## Comparison with external HG002 calls

We scored 16 deposited VCFs from seven submitting groups under the same truth, region and observed-VAF rules. For example, the 300× Illumina DRAGEN mosaic-only submission recovered 85/85 truth sites and matched GIAB at 85/118 queries in the scored VAF range. Several submissions use the same reads or different quality cutoffs, and the participating groups helped refine the GIAB reference. Depth, library, DNA batch and submitted filters affect comparisons. HG003 and HG004 serve as controls in the external trio workflows, which predict mosaicism in the child. [Daniels et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13069850/) · [VCF and index download URLs and MD5 digests](external/downloads.tsv) · [Results by submission](external/comparison.tsv) · [External recall](external/recall_by_reference_vaf.tsv) · [External precision](external/precision_by_observed_vaf.tsv) · [Allele-by-allele overlap](external/allele_overlap.tsv) · [Reproduce the external VCF comparison](rebenchmark/EXTERNAL.md)

Behera et al. ran DRAGEN on their own 80× HG002 downsampling and reported 83/85. Each of the two missed loci in their Supplementary Figure S1 overlaps one GIAB truth SNV. Combining those two identities with the authors’ total gives a reconstruction of recall on all 85 positives. TriosCompass PASS and DRAGEN shared 77. Both DRAGEN misses received TriosCompass PASS. The other six DRAGEN detections received TriosCompass REVIEW. Calculating 80× DRAGEN precision under our rules would require the full set of its genome-wide predictions. [Study](https://doi.org/10.64898/2026.02.03.26345450) · [Authors’ original Supplementary Figure S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12889792.1/media-1.docx) · [Authors’ Supplementary Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12889792.1/media-2.xlsx) · [Two figure-matched alleles](external/figure_s1_misses.tsv) · [Reconstructed truth-site comparison](external/reconstructed_truth.tsv)

The IGV screenshots below show the child, father and mother from the TriosCompass 80× alignments. In the chromosome 3 REVIEW, the child had 35/96 alternate fragments (36.5%) and the only flag was allele balance. The independent GIAB measurement was 1,212/5,185 (23.4%). Four other REVIEW sites had only two or three supporting fragments. The chromosome 14 site had nine, all on one strand.

| Comparison | GRCh38 loci in our trio |
|---|---|
| TriosCompass PASS, DRAGEN missed | [chr7:153,197,322 G→A](external/igv/chr7_153197322.png) · [chr11:123,398,707 C→A](external/igv/chr11_123398707.png) |
| DRAGEN detected, TriosCompass REVIEW | [Six-site overview](external/igv/child_overview.png) · [chr2:178,057,258 A→G](external/igv/chr2_178057258.png) · [chr3:21,601,448 G→C](external/igv/chr3_21601448.png) · [chr4:90,522,330 C→G](external/igv/chr4_90522330.png) · [chr9:86,642,440 T→C](external/igv/chr9_86642440.png) · [chr14:87,057,840 G→C](external/igv/chr14_87057840.png) · [chr16:59,931,558 C→A](external/igv/chr16_59931558.png) |

## Inputs and reproduction

The benchmark used unedited GIAB reference DNA from HG002 (child), HG003 (father) and HG004 (mother). The public NIST HiSeq 300× Ashkenazi trio series supplies the source FASTQs and checksums. The archived BAM headers identify 4, 5 and 4 flowcells, respectively. BWA-MEM 0.7.17 aligned the prepared reads to the Broad GRCh38 reference, followed by duplicate marking and per-sample merging. Sambamba 1.0 sampled those merged alignments with seed 123, retaining 98.08% for the child, 93.05% for the father and 89.96% for the mother. These fractions apply to the selected flowcells. Other 80× subsets can give different allele counts. The source material overlaps the Illumina data used in GIAB truth discovery. Sequencing other cell-line batches or tissues can change measured mosaic VAFs. [Selected flowcells and sampling parameters](inputs.tsv) · [NIST FASTQ index with read-pair checksums](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_indexes/AshkenazimTrio/sequence.index.AJtrio_Illumina300X_wgs_07292015_updated) · [GIAB mosaic truth, regions and checksums](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/mosaic_v1.10/GRCh38/SNV/)

The evaluation covered all 22 autosomes in 300 nonoverlapping 10 Mb cores with 100 bp of discovery padding. Child discovery used GATK 4.3.0.0 Mutect2, with joint DeepVariant/GLnexus and HaplotypeCaller genotypes as additional candidate sources. Thresholds were fixed before scoring. The coverage mask required 20–200 reads in each trio member. Classifying candidates used a minimum base quality of 20 and mapping quality of 30 and counted one observation per read group and fragment name. The genome-wide run remeasured 721,755 candidate alleles. The three-sample VCF contains the complete PASS and REVIEW callset. Only the local reference path in the VCF header was shortened to its filename. [Complete callset](callset/GIAB.vcf.gz) · [Tabix index](callset/GIAB.vcf.gz.tbi) · [Trio callable regions](callset/GIAB.callable.bed.gz)

From the repository root, run the following to verify the recorded results.

```bash
python3 benchmarks/mosaic_giab80x/verify.py
```

[Verification script](verify.py) · [Genome-wide child rerun](rebenchmark/README.md) · [Maternal and paternal spike-in reruns](rebenchmark/SPIKES.md) · [Pipeline configuration](../../MOSAIC.md)
