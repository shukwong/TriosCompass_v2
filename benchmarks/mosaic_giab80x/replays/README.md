# Genome-wide reclassification of the 80× GIAB trio

All three versions used the same HG002, HG003 and HG004 alignments, existing child Mutect2 and joint trio genotypes, reference, GIAB v1.1 truth and coverage mask. We reran fragment counting and classification across all 300 autosomal 10 Mb cores for `fda649c` and the subsequent caller. Reusing the discovery VCFs and the coverage mask fixes the reads and scored regions for the paired comparisons. The follow-up run used the default numerical thresholds and the additional child-quality checks for transmitted parental calls. [Original benchmark](../README.md) · [Regional replays and stricter operating points](regions/README.md)

| Genome-wide result | Original `74c5a93` | Reviewed `fda649c` | Follow-up defaults |
|---|---:|---:|---:|
| Remeasured candidate alleles | 721,755 | 737,346 | 739,719 |
| Child PASS | 1,126 | 1,131 | 1,134 |
| Child PASS outside GIAB regions | 884 | 889 | 892 |
| Paternal PASS | 793 | 799 | 766 |
| Maternal PASS | 621 | 628 | 600 |
| Parental PASS in chr15 20–24 Mb | 162 | 162 | 160 |
| Child PASS recall | 79/85 | 79/85 | 79/85 |
| Child precision at 5–30% observed VAF in scored regions | 79/187 | 79/187 | 79/187 |

[Original data](../callset/) · [Reviewed VCF, index and scoring tables](genome/fda649c/) · [Follow-up VCF, index, evidence and scoring tables](genome/followup_default/) · [Paired exact-allele gains and losses](genome/pairwise.json)

## What changed with mate-based phase in `fda649c`

Relative to the original 80× run, `fda649c` gained 22 parental PASS calls (10 paternal and 12 maternal) and lost nine (four paternal and five maternal), for a net increase of 13. The chr15 20–24 Mb cluster kept all 124 paternal and 38 maternal PASS alleles, with zero gains or losses there. Five child alleles gained PASS and none lost it. The 79/85 child PASS truth sites and the 79/187 matches in the scored VAF interval were unchanged.

Across the two callsets, 721,588 remeasured candidate alleles were shared. At 6,978 of those alleles, phase changed for at least one family member. At eight parental PASS gains the assigning parent went from uninformative to partial-haplotype evidence. At five losses the assigning parent gained complete-haplotype evidence, four from uninformative phase and one from partial phase. All 13 had matching nonphase fragment metrics in the comparison. Among shared alleles, 15 gains and all nine losses had a phase change in at least one family member with unchanged nonphase classifier metrics. The other seven gains were newly nominated. Anchor eligibility and mate linkage both changed in this version, so these comparisons cannot attribute every shift specifically to a marker carried only on the mate. [Alleles gaining or losing PASS](genome/fda649c/changed_pass_from_original.tsv.gz) · [Phase and classification transitions](genome/fda649c/comparison_from_original.json)

## Follow-up defaults and optional thresholds

Relative to `fda649c`, the follow-up lost 72 parental PASS calls and gained 11. Of the 72 losses, 63 received read-context or strand flags in the heterozygous child. Two losses were in chr15 20–24 Mb. The remaining 160 calls there include 126 with parental z ≥ 4. A third haplotype in duplicated sequence remains a plausible source of artifacts. These changes quantify candidate burden and leave the biological status of the parental calls unresolved. [Allele-level changes](genome/followup_default/changed_pass_from_fda649c.tsv.gz) · [Trio evidence transitions](genome/followup_default/comparison_from_fda649c.json)

Of 739,719 remeasured alleles, 33.5% had an eligible marker within 150 bp in the father and 33.9% in the mother. Only 11.8% and 12.1%, respectively, had an informative phase result. Among 1,366 parental PASS calls, 538 (39.4%) had an eligible marker in the assigned parent and 322 (23.6%) had informative carrier phase. These denominators count candidate alleles, rather than all autosomal bases. [Marker and threshold counts](genome/followup_default/profile.json)

The stricter child rule (≥5 child ALT fragments, zero in each parent) retained 455 of 1,134 genome-wide child PASS calls. In the scored range, 77/93 matched GIAB (82.8% precision) with 77/85 PASS recall (90.6%). The corresponding original callset post-filter retains 450. These are in-sample operating points. [Child threshold audit](genome/followup_default/audit.json)

| VAF interval | Child PASS recall, default → stricter | Child scored precision, default → stricter |
|---|---:|---:|
| <5% | 2/2 → 2/2 | Outside scoring range |
| 5–<10% | 31/35 → 30/35 | 13/103 → 12/26 |
| 10–<20% | 46/47 → 45/47 | 64/80 → 63/65 |
| 20–30% | 0/1 → 0/1 | 2/4 → 2/2 |

Recall bins use orthogonal truth VAF and precision bins use observed VAF. The two calls in the highest stricter precision bin give little information about its general performance.

| Additional parental requirements | Genome-wide parental PASS | PASS in chr15 20–24 Mb | Correct-parent PASS in 480 spike-ins |
|---|---:|---:|---:|
| Follow-up defaults | 1,366 | 160 | 279 |
| Carrier has partial-haplotype evidence | 322 | 40 | 78 |
| Carrier depth ≤1.5× its autosomal depth reference | 1,106 | 36 | 264 |
| Carrier has partial haplotype and depth ≤1.5× | 244 | 14 | 76 |
| Both requirements plus parental z ≥ 3 | 55 | 8 | 50 |

The additional gates demote otherwise passing calls to REVIEW. The genome-wide counts for those gates are projections from the new default fragment evidence. In the eight-region benchmark the combined profile was also executed through the classifier, and its classification and tier agreed with the projection at all 1,075 candidates. Suppressing off-design calls and reducing genome-wide burden do not establish parental precision. [Regional VAF sensitivity](regions/README.md) · [Full profile results](genome/followup_default/profile.json)

## Reproduce the measurements

The archived [coverage BED](../callset/GIAB.callable.bed.gz) is shared by both later genome runs. Each genome directory contains its indexed trio VCF, seven child scoring tables, the output from the genome-wide audit, and a provenance manifest. The follow-up evidence table provides marker positions and phase observations for each eligible allele and family member. Reference VAF determines recall bins. Observed VAF and the intersection of the GIAB BED with the trio mask determine the precision denominator. The child truth set provides no parental truth labels.

From `benchmarks/mosaic_giab80x`, rerun the paired audits and the projected strict profile with:

```bash
for version in fda649c followup_default; do
    run="replays/genome/$version"
    python3 audit/audit.py --genome-callset "$run/GIAB.vcf.gz" \
        --child-score-dir "$run/child" > "/tmp/giab-$version-audit.json"
done
run=replays/genome/followup_default
python3 replays/profile.py --label followup_genome --evidence "$run/GIAB.evidence.tsv.gz" \
    --child-score "$run/child" --father-median 77.187672 --mother-median 76.582828 \
    --output /tmp/giab-full-profile.json
```

For an independent replay from the source materials, use the [benchmark inputs](../inputs.tsv), the [child scorer](../rebenchmark/README.md) and the workflow version reported in each manifest. Run `python3 replays/check_genomes.py --check` to verify the gain/loss table directly against the VCFs. The `fda649c` classifier has SHA-256 `8c771a59e5f02c9c8a64446bebf4d32244377e849ed4290a1380e7b54a2be97e`. The follow-up default and stricter regional runs use `68681e10c0404496979cbe296c6fb563c5b8fab39e4a372b5140a92c77d77505`.
