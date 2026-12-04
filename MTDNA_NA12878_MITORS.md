# NA12878 trio WGS versus MitoRS: measured results

Completed scientific comparison and independent audit, December 4, 2026.

**49/52 published SNV sample-alleles (94.23%) pass the caller filters; 50/52 (96.15%) were discovered.**
Both separately Sanger-supported positives pass. The other published subset has **47/50 PASS**. The two Sanger positives are already included in the denominator of 52.

These are cross-assay agreement counts, not estimates of analytical sensitivity, precision, a clinical detection limit or trio accuracy.

## Per-sample agreement

| Sample and role | All published SNVs: discovered | All published SNVs: caller PASS | Sanger subset: PASS | Other published SNVs: PASS |
|---|---:|---:|---:|---:|
| NA12878 (child) | 16/18 | 16/18 | 1/1 | 15/17 |
| NA12891 (father) | 18/18 | 18/18 | No positive expectation | 18/18 |
| NA12892 (mother) | 16/16 | 15/16 | 1/1 | 14/15 |

## Separately Sanger-supported positives

| Sample, rCRS allele | Published MitoRS fraction | Sanger forward / reverse peak estimates | WGS ALT / eligible fragments | WGS BQ30 fragment fraction | Caller |
|---|---:|---:|---:|---:|---|
| NA12878, 16023 G>A | 63.35% | 37% / 46% | 10,004 / 14,377 | 69.58% | PASS |
| NA12892, 6266 A>G | 74.40% | 58% / 65% | 6,759 / 11,820 | 57.18% | PASS |

MitoRS read fractions, WGS fragment fractions and Sanger peak-height estimates are distinct measurements. Sanger support confirms the positive observations; it does not calibrate the WGS fractions. All 24 trio observations at eight Sanger sites remain in the detailed report. Background peaks are not validated low-frequency positives or validated negative truth.

## Published observations that do not pass the WGS caller

| Sample, rCRS allele | Published MitoRS fraction | WGS ALT / eligible fragments | WGS BQ30 fragment fraction | WGS outcome |
|---|---:|---:|---:|---|
| NA12878, 3582 C>G | 1.19% | 1 / 10,606 | 0.0094% | NOT_DISCOVERED |
| NA12878, 10686 G>A | 2.20% | 14 / 12,031 | 0.1164% | NOT_DISCOVERED |
| NA12892, 1529 A>G | 1.52% | 60 / 12,653 | 0.4742% | possible_numt |

The observed BQ30 support is much lower in these WGS data than the published MitoRS fractions. This does not establish whether cell-culture passage, assay differences, filtering or another cause explains the discrepancies. Targeted counting did not create calls or override the retained `possible_numt` filter.

| Published frequency class | Published SNV sample-alleles | WGS discovered | WGS caller PASS |
|---|---:|---:|---:|
| Above 98% | 45 | 45 | 45 |
| 10–98% | 3 | 3 | 3 |
| 1–10% | 4 | 2 | 1 |

## Additional WGS caller-PASS records

| Sample | Additional SNVs | Additional exact-normalized indel records |
|---|---:|---:|
| NA12878 | 1 | 2 |
| NA12891 | 0 | 4 |
| NA12892 | 0 | 3 |

The sole additional SNV is **NA12878:2645 G>A**, with 131/13,594 eligible fragments (**0.9637%**; 67 forward and 64 reverse ALT fragments). This falls below the MitoRS 1% reporting threshold. The source raw row has `Var=.` and generic alternative reads; it does not identify those reads as G>A or independently confirm this allele.

The nine additional indel records occur at rCRS positions 302, 310 and 513. Five exactly match named source raw indels excluded by coverage flags; four do not exactly match named source alleles. MitoRS supplies no eligible indel positives for this trio under its reporting policy. These records remain supplementary exact-normalized comparisons, without haplotype-equivalence or quantitative indel validation.

**These additional calls are not automatically false positives.** The published panel is not exhaustive orthogonal truth, so no precision or false-positive rate is calculated.

## Updated QC

| Sample | Mean final BQ30 fragment depth | Usable bases at ≥1,000 fragments | Original chrM duplicate fraction | Sampled autosomal median read depth | Estimated mtDNA copy number |
|---|---:|---:|---:|---:|---:|
| NA12878 | 11,832× | 99.903% | 24.91% | 45× | 477.0 |
| NA12891 | 15,087× | 99.958% | 35.92% | 45× | 609.9 |
| NA12892 | 12,431× | 99.928% | 28.50% | 49× | 460.8 |

Breadth uses the 16,568 A/C/G/T rCRS bases, including zero-depth positions and excluding N3107. Copy number is an estimate from original alignment depths and sampled autosomal windows, not a measured molecular assay. Contamination, identity, haplogroup and comprehensive NUMT assessments remain UNKNOWN. The report also retains coverage uniformity, circular-junction coverage, clipping, insert-size and BQ20/BQ30 diagnostics.

## Data, validation and preservation

- Matched public Platinum WGS: ERP001960; ERR194147/ERR194160/ERR194161 for child/father/mother. Original `_30x` read-group names are retained; the suffix is not measured depth.
- All chrM records plus the exact 220 deterministic 1 kb autosomal QC windows were extracted from indexed GRCh38 CRAMs. All 3,366 source contigs match the local reference. The complete remote CRAMs were not downloaded or content-hashed.
- Source qualities underwent BQSR and eight-bin lossy compression; original OQ/CQ/BQ tags are absent. Calling used the unchanged frozen pipeline: assembly BQ10, final fragment BQ30/MQ20, candidate AF floor zero, standard/shifted references and SNV self-reference. NUMT/strand/orientation controls were retained.
- Published expectations were frozen before WGS staging/calling. No published variants entered discovery. The source workbook already restores rCRS coordinates after omitting N3107; no additional downstream shift was applied.
- The NA12878/NA12884 assignment conflict at 12866 T>C remains unresolved and is excluded from Sanger-positive scoring. NA12878 has 0/12,873 eligible WGS ALT fragments there; this does not resolve the publication-label conflict.
- Independent audit passed **64,829 checks**, including raw-VCF allele lifting and filter interpretation, separate Sanger/source denominators, independent SNV fragment recounts, saved coverage summaries and artifact fingerprints. It independently recounted 125 sample-alleles.
- Previous HG002/HPRC, GIAB and SMaHT results are preserved. The prior archive SHA256 is `3e5a8b93227ead9742cac5d23b87519dd273e7b7ae8013de5cec973b3c05bc32`; its 533 members are retained byte-for-byte in the new bundle. No successful scientific analyses were rerun.
- Cell-culture passage and DNA-aliquot equivalence to MitoRS are unknown. Variant sharing alone does not validate inheritance, germline de novo mutations or paternal transmission. No clinical detection limit or trio accuracy is inferred.

Source: [Marquis et al., MitoRS (2017)](https://doi.org/10.1186/s12864-017-3695-5), Additional files 8 and 11, with methods and definitions in Additional files 2 and 14.

The detailed comparison, source evidence, seven-sample QC report and preserved earlier reports are linked from the portable bundle index. Browser and package verification receipts accompany final delivery. No GitHub push or PR was authorized.

## Run artifacts

The local work branch is `feat/mtdna-na12878-mitors`. Reporting support was committed as `0b65f379d1e445f7ceb8f369e1fbaa8281f73045`; scientific code and source expectations were frozen before the new analyses. No GitHub push is included.

- [Combined report](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_na12878_mitors_20261204/results/bundle/index.html)
- [Updated seven-sample QC](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_na12878_mitors_20261204/results/bundle/updated/report/mtdna_qc.html)
- [Portable ZIP](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_na12878_mitors_20261204/results/TriosCompass_mtDNA_NA12878_MitoRS_comparison.zip)
- [Detailed comparison JSON](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_na12878_mitors_20261204/results/comparison/comparison.json)
- [Independent audit](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_na12878_mitors_20261204/validation/comparison_audit/audit.json)
- [Execution status and reproduction paths](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_na12878_mitors_20261204/status.md)

## Final delivery verification

The seven-sample report passed 196 numeric/UNKNOWN checks, 188 local-link checks, and desktop/mobile table alignment checks, followed by visual inspection of nine final screenshots. The presentation-only header correction passed all 21 existing report tests; the original frozen scientific code, QC TSV and MultiQC JSON are unchanged. Failed reporting/packaging attempts remain preserved with their diagnoses.

The portable ZIP contains **1,115 files**, including all **533 prior baseline files byte-for-byte**. CRC and every packaged member checksum passed. Archive SHA256: `f4ab41c6033c5add33b91fab0aa953ec3617d76e7d1dc48e0b27c9469ffc857d` (188434127 bytes). Packaging uses distinct destinations for the compact baseline archive receipt and its execution/inventory receipt.

Final receipts are `validation/final_report/browser_validation.json`, `visual_review.json`, `package.json`, and `delivery_review.json` under the run root. All calling, QC, comparison and independent scientific audit stages completed successfully; no successful scientific stage was repeated during report finalization.
