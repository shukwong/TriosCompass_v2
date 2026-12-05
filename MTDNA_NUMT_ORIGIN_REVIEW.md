# NA12892:1529 A>G — mtDNA versus NUMT investigation

Completed December 05, 2026, 09:32 AM EST. **The sequence evidence favors a mitochondrial origin over the two tested reference NUMTs, but does not establish an exhaustively validated true mtDNA variant.** The saved `possible_numt` flag remains unchanged. A simple filter relaxation increases SMaHT false positives, so no automatic rescue or production threshold change was adopted.

This is a new, bounded investigation. The previous calls, QC reports, source classifications and ZIP are preserved. No caller was rerun and no GitHub push or PR was performed.

## What the variant evidence shows

The previous WGS result remains **60/12,653 fragments (0.4742%)** at MQ20/BQ30. Raw MitoRS remains **936/62,332 (1.5016%)**, consistent with its published 1.52%. These are different assays/materials and fragment measurements, not independently measured mitochondrial molecule fractions. The installed NUMT filter uses caller FORMAT/AD **70**, rather than the final fragment count 60; at sampled nuclear depth **49×**, its four-copy Poisson cutoff is **122**. That count-based flag does not itself demonstrate nuclear origin.

Two nuclear alternatives in the original reads' alignment tags were investigated directly. GRCh38 chr5:80651189 and chr11:10509330 carry **T**, the reverse-complement equivalent of mitochondrial **1529 A**, rather than the questioned G allele. Their corresponding CHM13v2 reference windows contain shorter mitochondrial homologs: MT341–2697 on chromosome 5 and MT521–2972 on chromosome 11. These are reference-resident sequences. The [ANOMALY study](https://doi.org/10.1093/nargab/lqag014) reports near-full-length candidate spans at these regions, but its supplementary-alignment calls are not resolved insertion sequences. Our bounded PAV lookup did not recover such insertions; that negative lookup cannot exclude an unresolved insertion or reference-build difference.

New reads from the **same original WGS CRAM** show no G-equivalent C among high-quality nuclear-aligned fragments: **0/46 on chromosome 5 and 0/71 on chromosome 11**. Independent public HiFi nuclear-selected reads likewise carry **100 A / 0 G** at the mtDNA-equivalent position, with substantial nuclear alignment outside the homologous segment. These checks do not identify either tested reference copy as a source of 1529 G. Nuclear-aligned short-read absence alone would be insufficient, because misplaced nuclear reads could appear in the mitochondrial alignment.

### Nearby bases on the ALT-supporting fragments

Two linked bases provide evidence outside the questioned allele: mitochondrial **1451 T** differs from the chromosome 5 NUMT's **G**, and mitochondrial **1520 T** differs from the chromosome 11 NUMT's **C**. The frozen maternal mitochondrial reference contains T at both markers. Marker bases below require BQ≥30; ALT-group membership uses the independently audited MQ20/BQ30 target fragments. Marker observations are projected from original primary alignments, with original-MQ20 corroboration retained separately; supplementary/hard-clipped indices are excluded.

| ALT-supporting group | Total fragments | mtDNA-like 1451 T | mtDNA-like 1520 T | Both mtDNA-like markers | Tested nuclear-marker support |
|---|---:|---:|---:|---:|---:|
| WGS | 60 | 17 | 55 | 17 | 0 |
| Raw MitoRS | 936 | 543 | 865 | 530 | 0 |

Uncovered or low-quality marker positions remain unassessed: WGS 43 at 1451 and 5 at 1520; MitoRS 393 and 71, respectively. Both markers and 1529 G occur on the same read in **13 WGS** and **498 MitoRS** templates; additional support uses the paired mate. The WGS 1520 T observations are all on the target-G read. No qualifying nuclear-marker, other-base or conflicting-mate observations occurred in these two ALT groups. RCA templates are not independent molecules.

These physical links oppose the two known reference NUMT haplotypes where covered. They do not exclude an unrepresented or private NUMT carrying an mtDNA-like sequence, nor do they prove that every low-frequency G observation is biological. The appropriate interpretation is **mtDNA-favoring evidence with residual origin uncertainty**, rather than a confirmed NUMT artifact or a validated passing call.

## Why the separate mitochondrial HiFi counts are not a negative truth set

The public [Platinum pedigree long-read dataset](https://doi.org/10.1038/s41586-025-08922-2) provides only **0/109 primary MQ20/BQ30 reads for 1529 G**. Its Sanger-supported 6266 G control is also very different: **1/162 (0.62%)**, compared with 57.18% in the older WGS and 73.54% in raw MitoRS. Independent recounts verified both 61-base target contexts against rCRS and excluded a local coordinate or N3107 shift. All four read groups identify NA12892, but that metadata is not an identity assay. Matched aliquots, passage equivalence and the cause of the control discrepancy are unknown. Limited depth plus this control mismatch prevent treating absent 1529 G as proof that the older signal is false.

## Can the filter be relaxed without increasing false positives?

**Not by the tested count-threshold change.** Reducing the NUMT copy allowance from 4 to 2 lowers the mother's cutoff 122→66 and would remove this NUMT flag. Applied to the unchanged saved production SMaHT sources, the corresponding cutoff 223→118 has the following effects. These are offline counterfactuals; no call or filter was changed.

| SNV tier | Current TP / FP / FN | Hypothetical TP / FP / FN | Precision |
|---|---:|---:|---:|
| Caller PASS | 92 / 9 / 20 | 95 / 12 / 17 | 91.09% → 88.79% |
| PASS with measured VAF ≥0.5% | 91 / 7 / 21 | 91 / 8 / 21 | 92.86% → 91.92% |
| PASS with measured VAF ≥1% | 87 / 6 / 25 | 87 / 6 / 25 | 93.55% → 93.55% |

Caller-PASS recall would increase 82.14%→84.82%, while three additional benchmark false-positive SNVs appear: **879T>C,10101T>C and16488C>T**. Their caller AD values 177, 191 and 185 overlap the rescued truth support 183–205. At the measured 0.5% reporting tier there is **no true-positive gain and one extra false positive**. Removing NUMT filtering entirely gives the same SNV change because other filters continue to block candidates.

The separate, unadopted pooled-filter experiment would yield 96 TP / 12 FP after the same relaxation; its extra 10609 recovery requires a separate strand-filter change. It must not be counted as a NUMT-only improvement in the current workflow. The machine-readable results retain both branches. The mother's measured 0.4742% would also remain below the separate 0.5% biological discovery gate and default 1% reporting gate after a hypothetical NUMT rescue; emitted caller candidates and biological reporting tiers are distinct.

Reference competition alone is not a validated replacement filter. All matched 1529 REF controls and all sampled 6266 Sanger-control ALT/REF templates also have non-mitochondrial alternatives. Canonical-reference scores and an “any nuclear hit” rule therefore cannot establish origin. This selected-site investigation has not validated a general origin-based rescue rule on independent negatives. SMaHT is a development mixture; nominal donor proportions are not measured molecular VAF, and its benchmark false positives are alleles outside the frozen truth set.

## Decision, validation and preserved outputs

Keep the current conservative filter and expose these findings as a separate QC review. A useful next validation would test 1529 on matched material with an independent low-frequency assay and explicit NUMT-specificity controls, retaining the two known nuclear loci as controls. Any proposed automatic rescue needs a prespecified origin rule and evaluation on held-out mitochondrial and NUMT-positive material; improvements on these selected sites alone cannot establish unchanged false-positive risk.

All required independent recount, sequence, source-coordinate and preservation checks passed. The bounded analyses retain every tested condition and failed diagnostic attempt. Contamination, identity and haplogroup assessments remain **UNKNOWN**. No clinical detection limit, trio accuracy, inheritance or culture-drift claim is made.

- [Linked-marker counts](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_numt_1529_20261205/results/origin_nomination_summary/linked_markers.tsv) and [independent marker audit](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_numt_1529_20261205/validation/linked_marker_audit/audit.json).
- [Matched original-WGS nuclear counts](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_numt_1529_20261205/results/matched_wgs_nuclear/target_counts.json) and [independent audit](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_numt_1529_20261205/validation/matched_wgs_nuclear_audit/audit.json).
- [Audited nuclear/reference source findings](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_numt_1529_20261205/sources/numt_literature/NUCLEAR_SOURCE_SYNTHESIS_AUDITED.md) and [independent mitochondrial HiFi audit](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_numt_1529_20261205/validation/hifi_audit/HIFI_AUDIT.md).
- [Filter counterfactual and full validation](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_numt_1529_20261205/results/filter_review/FILTER_REVIEW.md) and [all counterfactual metric tiers](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_numt_1529_20261205/results/filter_review/metrics.tsv).
- [Prior combined QC report, unchanged](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_na12878_mitors_20261204/results/bundle/updated/report/mtdna_qc.html) and [prior four-site investigation](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_mitors_site_review_20261204/results/site_review_report/index.html).
- [Preserved prior ZIP](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_mitors_site_review_20261204/baseline/TriosCompass_mtDNA_NA12878_MitoRS_comparison.zip); SHA256`f4ab41c6033c5add33b91fab0aa953ec3617d76e7d1dc48e0b27c9469ffc857d`.
- [Final baseline preservation receipt](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_numt_1529_20261205/validation/baseline_unchanged_final.json): 456 prior files, 449 small-file hashes and the prior archive verified unchanged.
