# MitoRS discrepancy investigation: final measured findings

Local artifacts: [QC investigation addendum](../integration_test/mtdna_mitors_site_review_20261204/results/site_review_report/index.html) · [Measured result receipt](../integration_test/mtdna_mitors_site_review_20261204/validation/final_site_review.json).

Completed December 04, 2026, 09:16 PM EST. Both public raw MitoRS rechecks and their independent audits passed. The original WGS calls, source classifications, comparison denominators, QC report and ZIP remain unchanged. This investigation diagnoses four selected discrepancies; it is not a new exhaustive truth-set benchmark.

The evidence supports **differences in the observed sequencing data and assays**, plus a **known conservative NUMT filtering decision at maternal 1529**. No allele-specific extraction/realignment loss or coordinate/status defect was found in the examined WGS evidence. Biological differences between cell cultures or aliquots remain possible but unproven.

## Four-site comparison

WGS and raw MitoRS columns below use overlap-resolved fragments at MQ20/BQ30. MitoRS enriches mtDNA by rolling circle amplification (RCA); this raw reanalysis retains duplicates and native FASTQ qualities. WGS uses its existing duplicate/mate controls and BQSR/eight-bin qualities. The fractions are not interchangeable measurements of mitochondrial molecule frequency. Published figures are the paper's read fractions, not our fragments.

| Site | Published MitoRS | WGS final fragments | Full raw MitoRS fragments |
|---|---:|---:|---:|
| NA12892:1529 A>G | 70/4,604; 1.52% | 60/12,653 (0.4742%) | 936/62,332 (1.5016%) |
| NA12878:3582 C>G | 13/1,097; 1.19% | 1/10,606 (0.0094%) | 146/14,428 (1.0119%) |
| NA12878:10686 G>A | 218/9,890; 2.20% | 14/12,031 (0.1164%) | 2,495/106,402 (2.3449%) |
| NA12878:2645 G>A | No named positive; 20 unspecified alternatives/7,007 (0.29%) | 131/13,594 (0.9637%) | 251/79,033 (0.3176%) |

### NA12892:1529 A>G — lower WGS support and a deliberate filter tradeoff

Raw MitoRS contains **936/62,332 (1.5016%)**, with ALT forward/reverse 400/536. It retains 691/46,912 (1.4730%) at MQ50/BQ35; MQ20 with no BQ cutoff gives 1,122/73,354 (1.5296%). The signal is retained across quality tiers and closely agrees with the published 1.52%. These are measured full-read diagnostics, not proof of mitochondrial origin or exact historical reproduction.

WGS already had 65/14,716 eligible ALT fragments (0.4417%) in the staged original alignments at MQ20/BQ0. Realignment did not discard the original eligible ALT fragments; final MQ20/BQ30 evidence is 60/12,653 (0.4742%). Mutect2 discovered the variant and FilterMutectCalls passed it. The subsequent NUMT filter assigned `possible_numt` because caller FORMAT/AD 70 is below the **122-read** cutoff derived from sampled nuclear depth 49x. The final fragment count 60 is a different measurement from caller AD 70.

The installed GATK 4.3.0.0 rule was checked against versioned source and actual container bytecode: flag when maximum genotype ALT AD is strictly below PoissonPPF(0.99, nuclear depth ×4/2). A possible NUMT flag is a conservative screen, not proof of nuclear origin. A true low-level mitochondrial variant could be rejected by this policy; these different assay/material datasets cannot establish whether that rejection is correct for this WGS aliquot. No cutoff was lowered and the saved `possible_numt` result remains unchanged.

### NA12878:3582 C>G — dataset contrast, with a weak/biased MitoRS signal

Raw MitoRS gives 146/14,428 fragments (1.0119%) at MQ20/BQ30, versus only 1/10,606 (0.0094%) in final WGS. The original WGS input also had only one eligible ALT fragment before any BQ cutoff. Raising sensitivity after extraction therefore cannot recover a missing percent-level signal from those examined reads.

MitoRS falls to 99/11,373 (0.8705%) at MQ50/BQ35. Its BQ30 fragment REF strand counts are 11,569/2,705, versus ALT 93/53; the proportional imbalance also appeared in the published table (REF 934/150 versus ALT 6/7). The signal is near the paper's 1% reporting boundary and warrants independent confirmation. This does not reclassify its published PASS status or prove an artifact. Both ALT strands are present.

### NA12878:10686 G>A — substantially different input signal

Raw MitoRS gives 2,495/106,402 fragments (2.3449%), broadly consistent with the published 2.20%. Original WGS input had only 20/15,892 eligible ALT fragments before BQ selection, and final BQ30 retains 14/12,031 (0.1164%). Six ALT fragments are lost at the quality cutoff; that small effect does not explain the much larger cross-dataset difference. The allele is absent from both saved raw caller VCFs, so this is not a subsequent FilterMutectCalls or NUMT rejection. Raw VCF absence alone does not establish which internal caller assembly/emission step was limiting. This review does not establish whether another caller could emit the trace WGS allele at its actual fraction, or validate sensitivity at that level.

### NA12878:2645 G>A — present in both datasets, below the MitoRS reporting threshold

Raw MitoRS identifies A specifically: 251/79,033 fragments (0.3176%), with both ALT strands 133/118. This is below the paper's 1% reporting policy. The original workbook had `Var=.` and 20 unspecified alternatives/7,007 with p=0.009522; those 20 historical observations cannot individually be assigned to G>A from the full-read reanalysis. Absence from the published positive list is not evidence that our WGS call is a false positive.

The allele was already present in original WGS at 149/15,210 eligible fragments (0.9796%) before realignment. Final support is 131/13,594 (0.9637%), with strand 67/64, orientations 71/60, MQ60 and 131 distinct template boundaries. These are supportive diagnostics rather than molecular independence or orthogonal validation. Caller AD 143 exceeds the child's 113-read NUMT cutoff; the saved call is PASS. Its final fraction remains below the separate default 1% biological reporting tier. No trio interpretation or de novo claim is made.

## Sanger-supported controls and diagnostic processing effects

The controls remain distinct from the four investigated discrepancies. Sanger peak heights, published read fractions and our fragment fractions are different measures; their numerical differences do not establish failure or a biological cause.

| Sanger-supported control | Published MitoRS reads | Existing WGS fragments | Raw MitoRS MQ20/BQ30 fragments |
|---|---:|---:|---:|
| NA12878:16023 G>A | 5,421/8,557 (63.35%) | 10,004/14,377 (69.58%) | 62,443/97,239 (64.2160%) |
| NA12892:6266 A>G | 3,048/4,097 (74.40%) | 6,759/11,820 (57.18%) | 36,635/49,816 (73.5406%) |

The following modern samtools 1.23 pileups use Q35/q50 and its default overlap rules, with A/C/G/T observation denominators. They are separate from the custom fragment counts and the production mtDNA caller.

| Site | No BAQ, C0 | BAQ, C0 | BAQ, C50 |
|---|---:|---:|---:|
| NA12892:1529 | 695/46,244 (1.5029%) | 666/46,059 (1.4460%) | 0/18,011 (0.0000%) |
| NA12878:3582 | 98/11,139 (0.8798%) | 97/11,027 (0.8797%) | 1/8,925 (0.0112%) |
| NA12878:10686 | 2,069/89,254 (2.3181%) | 2,032/88,625 (2.2928%) | 2/79,257 (0.0025%) |
| NA12878:2645 | 220/65,650 (0.3351%) | 218/65,548 (0.3326%) | 1/59,118 (0.0017%) |
| NA12878:16023 | 48,051/74,920 (64.1364%) | 47,748/74,606 (64.0002%) | 57/25,238 (0.2258%) |
| NA12892:6266 | 29,720/39,918 (74.4526%) | 29,325/39,523 (74.1973%) | 49/9,297 (0.5271%) |

The [MitoRS paper](https://doi.org/10.1186/s12864-017-3695-5) explicitly reports Q35, q50 and C50 for samtools 0.1.19. In this modern diagnostic, C50 with minimum q50 nearly eliminates ALT even at the Sanger-positive child 16023 control (64.0002% with BAQ/C0 to 0.2258% with BAQ/C50). The [samtools 1.23 manual](https://www.htslib.org/doc/1.23/samtools-mpileup.html) describes the mapping-quality cap and mismatch penalty. The failed positive control prevents treating ALT depletion in that arm as evidence of artifacts. All arms are preserved; none changes passing workflow calls or source expectations.

## Scope, validation and next steps

This is a post hoc targeted reanalysis of full deposited FASTQs, using BWA 0.7.17 and samtools 1.23, canonical rCRS 16569 with N3107, no downsampling, duplicate marking or self-reference. It is not exact reproduction of historical BWA 0.7.4/samtools 0.1.19, the unknown approximately 1.5-million-read subset, N3107-omitting alignment reference or coverage-based reference merging. Raw inputs are GM12878/SRR5248854 and GM12892/SRR5248850. All four compressed files matched ENA sizes and MD5; SHA256 receipts are retained. Failed zero-byte proxy transfer attempts are preserved separately. Neither alignment was replayed.

All original eligible ALT fragments at the four WGS targets were emitted and retained through both alignments at the same tier. That check is limited to staged original chrM alignments, not arbitrary nuclear/unmapped original WGS reads. Eight-bin BQSR qualities cannot reconstruct original FASTQ qualities. mtDNA-only raw MitoRS alignment cannot itself exclude NUMTs or contamination. RCA reads and paired-read fragments are not independent mitochondrial molecules. Matched aliquots and culture passages are unknown. Contamination, identity and haplogroup assessments remain **UNKNOWN**; no clinical detection-limit, trio accuracy or inheritance claim is made.

The most informative next validation would use matched aliquots and an independent low-frequency assay, with replicate and NUMT-specificity controls. Prioritize 1529 for evidence distinguishing mitochondrial from nuclear-origin ALT support, and 3582 for its threshold and strand concerns. Assess any future filter change on independent material while retaining the existing conservative result; these four selected sites should not be used to tune thresholds and claim general accuracy.

The original comparison remains 52 published SNV sample-alleles (including two nested Sanger positives), with 49 caller PASS. This investigation changes neither that denominator nor the original statuses. MitoRS is not an exhaustive truth set, and additional WGS calls are not automatically false positives.

## Evidence and preserved reports

- Child raw audit: **2,548 checks passed**; 21,323,210 primary records match 2 × 10,661,605 SRA spots. [Audit](../integration_test/mtdna_mitors_site_review_20261204/validation/raw_result_audit/NA12878/audit.json).
- Mother raw audit: **2,544 checks passed**; 24,666,332 primary records match 2 × 12,333,166 SRA spots. [Audit](../integration_test/mtdna_mitors_site_review_20261204/validation/raw_result_audit/NA12892/audit.json).
- [WGS evidence review](../integration_test/mtdna_mitors_site_review_20261204/validation/wgs_evidence_review.json), [caller/filter trace](../integration_test/mtdna_mitors_site_review_20261204/results/caller_trace/caller_trace.md), [publication source review](../integration_test/mtdna_mitors_site_review_20261204/results/source_review/SOURCE_REVIEW.md).
- [Child raw counts](../integration_test/mtdna_mitors_site_review_20261204/results/mitors_raw_alignment/NA12878/target_counts.tsv), [mother raw counts](../integration_test/mtdna_mitors_site_review_20261204/results/mitors_raw_alignment/NA12892/target_counts.tsv), [child processing diagnostics](../integration_test/mtdna_mitors_site_review_20261204/results/mitors_raw_alignment/NA12878/modern_mpileup.counts.tsv), [mother processing diagnostics](../integration_test/mtdna_mitors_site_review_20261204/results/mitors_raw_alignment/NA12892/modern_mpileup.counts.tsv).
- [Preserved prior combined report](../integration_test/mtdna_na12878_mitors_20261204/results/bundle/index.html) and [prior QC report](../integration_test/mtdna_na12878_mitors_20261204/results/bundle/updated/report/mtdna_qc.html).
- [Preserved ZIP](../integration_test/mtdna_mitors_site_review_20261204/baseline/TriosCompass_mtDNA_NA12878_MitoRS_comparison.zip), SHA256 `f4ab41c6033c5add33b91fab0aa953ec3617d76e7d1dc48e0b27c9469ffc857d`. Original inventory contains 2,071 files, including 970 content hashes. [Final preservation check](../integration_test/mtdna_mitors_site_review_20261204/validation/baseline_unchanged_final.json) verified the original inventory and both original/copied archive hashes.
- [Current status](../integration_test/mtdna_mitors_site_review_20261204/status.md) and [frozen raw methods](../integration_test/mtdna_mitors_site_review_20261204/sources/mitors_alignment/plan.json).

No existing scientific result or prior report was overwritten. Documentation and investigation changes remain local; no GitHub push or PR is authorized.
