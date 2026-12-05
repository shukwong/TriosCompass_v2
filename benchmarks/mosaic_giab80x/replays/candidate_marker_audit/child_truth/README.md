# Candidate phase guard at the 85 HG002 child truth SNVs

The guard retained **79/85 child PASS** and **85/85 PASS or REVIEW**. The integrated replay rediscovered all 85 truth alleles among 86 nominated SNVs. All 85 matched their published tiers before and after the guard. Twelve truth sites had child partial-haplotype evidence. None of the 79 passing sites required child phase for PASS, and all 19 chosen child markers lacked an exact nominated REF/ALT match.

| Orthogonal truth VAF | Child PASS before guard | Child PASS after guard |
|---|---:|---:|
| <5% | 2/2 | 2/2 |
| 5–<10% | 31/35 | 31/35 |
| 10–<20% | 46/47 | 46/47 |
| 20–30% | 0/1 | 0/1 |

This regression tests child recall in the GIAB GRCh38 mosaic SNV v1.1 truth set using broad caller settings. The source VCF matched the GIAB release MD5 `3513df3030a46faddc730d7137d784b6` and the 85 exact REF/ALT keys in the benchmark truth table. Each window extends 150 bp on either side of a truth coordinate. Using the original Mutect2, DeepVariant/GLnexus and HaplotypeCaller VCFs, the production classifier ran candidate nomination, trio BAM fragment counting, marker selection and class assignment throughout each window. The focal site was never forced to produce a call.

The script intersects windows with the original 10 Mb Mutect2 cores and reads the owning core VCF for each intersected segment. It reconciles marker candidates across all resulting segments. All 85 windows in this dataset fit wholly within their respective cores, using 78 distinct Mutect2 VCFs. The original joint VCFs, 300 Mutect2 core digests, BAM sizes and index digests, FASTA sequence file and FASTA index were verified against the archived GIAB inputs. The checker independently enumerates exact nominated marker alleles, removes one person's phase at a time to verify which roles support PASS, and verifies every truth site's before/after assignment. The per-truth table retains all 85 rows in its denominator. This bounded assay does not estimate child precision or genome-wide candidate burden. [Truth alleles and published bins](../../../child/child_per_truth.tsv) · [All nominations in the measured windows](evidence.tsv.gz) · [Per-truth decisions](per_truth.tsv) · [Run provenance and coordinates](manifest.json)

From this directory, run the offline check with Python 3.9+ and pysam. To repeat from the original BAMs, set the paths in the second command to the inputs identified in the manifest.

```bash
python check.py --check
python check.py --reference "$FASTA" --truth-vcf "$TRUTH_VCF" \
    --bam-dir "$BAM_DIR" --dv "$DV_VCF" --hc "$HC_VCF" --mutect-dir "$MUTECT_DIR" --output "$NEW_DIR"
```
