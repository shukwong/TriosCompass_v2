# Genome-wide reclassification of the 80× GIAB trio

The current `f0e15ba` benchmark remeasures all autosomes from the trio’s alignments and rebuilds the coverage mask. The default family VCF has 1,134 child PASS and 1,176 parental PASS. The earlier replays below document how the candidate and marker policies evolved. [Current default and tuned genomes, with gained and lost alleles](current_genome/README.md) · [Independent public blood trio](../../mosaic_platinum1463/README.md)

A child ALT median MAPQ floor of 50 retained 79 truth PASS calls and reduced scored false positives from 108 to 40 in the archived HG002 genome replay. With at least five child ALT fragments and zero parental ALT fragments it retained 77 truth PASS and five false positives. The floor is optional for both child mosaics and the child in proposed parental transmissions. [Scored regions, by-VAF results and direct BAM checks](child_alt_mapq/README.md)

The candidate-phase dependency check leaves eight paternal and eight maternal PASS calls after demoting five of the 21 prior parental z ≥ 5 calls. The prior mean-depth plus MAPQ shortlist of five and pairwise plus MAPQ shortlist of three are unchanged. [Direct GIAB remeasurement and exact marker alleles](candidate_marker_audit/README.md)

In the historical `851b4d8` replay with the one-caller GQ marker rule, 21/391 remeasured alleles passed the parental z ≥ 5 screen. The 19 historical PASS calls were retained, and two paternal calls regained PASS. Both move to REVIEW at an ALT MAPQ floor of 50. Normalized mean-depth plus MAPQ leaves five candidates and normalized pairwise depth plus MAPQ leaves three. [Exact marker-driven changes](marker_gq_support/README.md) · [Sensitivity cost and VAF tables](coverage_gates/README.md)

The three historical genome-wide runs below used the same HG002, HG003 and HG004 alignments, existing child Mutect2 and joint trio genotypes, reference, GIAB v1.1 truth and coverage mask. We reran fragment counting and classification across all 300 autosomal 10 Mb cores for `fda649c` and the caller published in `2610686`. Reusing the discovery VCFs and the coverage mask fixes the reads and scored regions for the paired comparisons. The follow-up run used the default numerical thresholds and the additional child-quality checks for transmitted parental calls. [Original benchmark](../README.md) · [Regional replays and stricter operating points](regions/README.md)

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

[Original data](../callset/) · [Reviewed VCF, index and scoring tables](genome/fda649c/) · [Follow-up VCF, index, evidence and scoring tables](genome/followup_default/) · [Paired exact-allele gains and losses](genome/pairwise.json) · [Rebuild the historical evidence and every phase transition](genome/history/README.md)

## What changed with mate-based phase in `fda649c`

Relative to the original 80× run, `fda649c` gained 22 parental PASS calls (10 paternal and 12 maternal) and lost nine (four paternal and five maternal), for a net increase of 13. The chr15 20–24 Mb cluster kept all 124 paternal and 38 maternal PASS alleles, with zero gains or losses there. Five child alleles gained PASS and none lost it. The 79/85 child PASS truth sites and the 79/187 matches in the scored VAF interval were unchanged.

Across the two callsets, 721,588 remeasured candidate alleles were shared. At 6,978 of those alleles, phase changed for at least one family member. At eight parental PASS gains the assigning parent went from uninformative to partial-haplotype evidence. At five losses the assigning parent gained complete-haplotype evidence, four from uninformative phase and one from partial phase. All 13 had matching nonphase fragment metrics in the comparison. Among shared alleles, 15 gains and all nine losses had a phase change in at least one family member with unchanged nonphase classifier metrics. The other seven gains were newly nominated. Anchor eligibility and mate linkage both changed in this version, so these comparisons cannot attribute every shift specifically to a marker carried only on the mate. [Alleles gaining or losing PASS](genome/fda649c/changed_pass_from_original.tsv.gz) · [Phase and classification transitions](genome/fda649c/comparison_from_original.json)

## Follow-up defaults and optional thresholds

Relative to `fda649c`, the follow-up lost 72 parental PASS calls and gained 11. Of the 72 losses, 63 received read-context or strand flags in the heterozygous child. The other nine had unchanged nonphase fragment metrics and changed phase evidence after the marker rules were revised. Four assigning parents lost partial-haplotype support, three gained complete-haplotype support, and two calls changed tier or class because the child’s phase changed. Two losses were in chr15 20–24 Mb. The remaining 160 calls there include 126 with parental z ≥ 4. A third haplotype in duplicated sequence remains a plausible source of artifacts. These changes quantify candidate burden and leave the biological status of the parental calls unresolved. [Allele-level changes](genome/followup_default/changed_pass_from_fda649c.tsv.gz) · [Trio evidence transitions](genome/followup_default/comparison_from_fda649c.json)

Of 739,719 remeasured alleles, 33.5% had an eligible marker within 150 bp in the father and 33.9% in the mother. Only 11.8% and 12.1%, respectively, had an informative phase result. Among 1,366 parental PASS calls, 538 (39.4%) had an eligible marker in the assigned parent and 322 (23.6%) had informative carrier phase. These denominators count candidate alleles, rather than all autosomal bases. [Marker and threshold counts](genome/followup_default/profile.json)

The stricter child rule (≥5 child ALT fragments, zero in each parent) retained 455 of 1,134 genome-wide child PASS calls. In the scored range, 77/93 matched GIAB (82.8% precision) with 77/85 PASS recall (90.6%). The corresponding original callset post-filter retains 450. These are in-sample operating points. [Child threshold audit](genome/followup_default/audit.json)

| VAF interval | Child PASS recall, default → stricter | Child scored precision, default → stricter |
|---|---:|---:|
| <5% | 2/2 → 2/2 | Outside scoring range |
| 5–<10% | 31/35 → 30/35 | 13/103 → 12/26 |
| 10–<20% | 46/47 → 45/47 | 64/80 → 63/65 |
| 20–30% | 0/1 → 0/1 | 2/4 → 2/2 |

Recall bins use orthogonal truth VAF and precision bins use observed VAF. The two calls in the highest stricter precision bin give little information about its general performance.

### Parental PASS at 80×

For prioritizing low-VAF parental transmissions in this trio, use carrier z ≥ 5 and a depth cap of 1.5× the parent’s autosomal coverage-QC read-depth median, with no requirement for partial phase. This is an optional setting selected on HG002. All three settings retain the default read-quality, child-transmission and inherited-allele checks. The extra gates send otherwise passing alleles to REVIEW.

The historical 19-call shortlist uses the marker rules in `6a171b8`. For the one-caller GQ policy, see the [marker remeasurement](marker_gq_support/README.md) and [coverage-normalized gate comparison](coverage_gates/README.md). The broad genome-wide total and the earlier comparison profiles below are labeled with the version that produced them.

| Caller and parental settings | Genome-wide parental PASS | PASS in chr15 20–24 Mb | Correct-parent PASS at 2–10% target VAF / 288 | Correct-parent PASS at all VAFs / 480 | Off-design parental PASS in 6 Mb |
|---|---:|---:|---:|---:|---:|
| `6a171b8` broad defaults | Unmeasured genome-wide | Unmeasured | 151 | 271 | 2 |
| `6a171b8` depth cap + z ≥ 5 | 19 | 3 | 138 | 162 | 0 |
| `2610686` broad defaults | 1,366 | 160 | 151 | 279 | 2 |
| `2610686` partial phase + depth cap + z ≥ 3 | 55 projected | 8 projected | 22 | 50 | 0 |
| `2610686` depth cap + z ≥ 5 | 21 projected | 3 projected | 138 projected | 162 projected | 0 projected |

The 19-call result comes from remeasuring every allele that could reach parental PASS under the stated profile. Both `6a171b8` regional profiles ran directly on the edited BAMs. The z ≥ 5 profile retained 0/96 transmissions at 35% target VAF. All profiles gave zero parental PASS among the 120 designed controls. The regional controls do not supply genome-wide negative truth. [Per-parent VAF counts](regions/README.md) · [Historical projections](genome/followup_default/profile.json)

In the 19-call shortlist, 9 had relative carrier depth outside 0.7–1.4 and a further 5 had median ALT MAPQ below 50. Selecting the remaining five alleles would retain 161/162 correct-parent PASS spike-ins. Four of the 19 have another parental PASS within 150 bp. Nine have a parental PASS or REVIEW neighbor when both parents are considered, including eight with a same-parent neighbor. None of the five survivors has a parental neighbor under either definition. [19 alleles with depth, MAPQ and exact neighbors](context_audit/shortlist.tsv) · [Independent long-read counts](long_reads/README.md)

The depth ceiling acts on usable fragments. The read-depth medians were 77.19 for HG003 and 76.58 for HG004. Across all candidate alleles, median usable fragment depths were 66 and 64, respectively. The 1.5× read-depth rule therefore allows up to 115 and 114 usable fragments, about 1.75× and 1.79× the corresponding candidate medians using the unrounded ceilings. With four ALT fragments and the benchmark overdispersion of 0.005, z ≥ 5 requires at least 46 usable fragments at the locus. A read-depth median of 35 permits depths 46–52 to pass both cuts. A median of 40 permits up to 60, at which only 4–7 ALT (6.7–11.7% observed VAF) meet these two allele-support requirements. Other PASS gates still apply.

With the 1.5× cap on candidate-fragment medians instead, 13/19 shortlisted alleles and 107/288 low-VAF spike-ins pass. The read-depth calibration retains 138/288. Both the depth ratio and MAPQ flags were assessed on this trio and the regional spike-ins were at least 800 bp apart. [Depth calibration and clustering audit](context_audit/README.md)

## Reproduce the measurements

The archived [coverage BED](../callset/GIAB.callable.bed.gz) is shared by both later genome runs. Each genome directory contains its indexed trio VCF, seven child scoring tables, the output from the genome-wide audit, and a provenance manifest. The follow-up evidence table provides marker positions and phase observations for each eligible allele and family member. Reference VAF determines recall bins. Observed VAF and the intersection of the GIAB BED with the trio mask determine the precision denominator. The child truth set provides no parental truth labels.

From `benchmarks/mosaic_giab80x`, run the following commands to check the deposited genome-wide and regional profile summaries and repeat the genome-wide audits.

```bash
python3 replays/profile.py --check-packaged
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

## Genome-wide parental z ≥ 5 check with the revised marker votes

The marker-vote change affects marker selection and fragment phase. Candidate nomination and nonphase fragment counting use the same rules as commit `2610686`. We screened all 739,719 archived candidate alleles for necessary conditions for parental PASS, testing both parents regardless of the previous class, tier or phase. The child needed 25–75% ALT by exact fragment counts. A possible carrier needed at least four ALT fragments, z ≥ 5 and usable depth at most 1.5 times its coverage-QC read-depth median. The other parent could have at most one ALT fragment. Every possible parental PASS lies within the 391 alleles that met those conditions (204 paternal, 187 maternal).

For each screened allele, the production classifier read the three original 80× BAMs, the owning 10 Mb core's raw child Mutect2 VCF, and both full joint trio VCFs. A one-base output interval retains the caller’s 180 bp of joint-VCF padding on either side, overlapping variant records and the entire 150 bp marker window. The BAM fetch includes the selected marker for mate linkage. This checks the genome-wide parental PASS set under the specified thresholds. Child calls, default-threshold outcomes and phase outside the screen were not reassayed.

The revised marker rules yielded **19 parental PASS** (11 paternal and eight maternal), with no gains relative to the 21 projected from `2610686`. Two paternal calls changed to REVIEW at chr5:51,331,878 T>A and chr22:23,319,312 G>A. Both sites lost complete-haplotype evidence in the child and received `borderline_child_balance`. The child had 20/60 and 20/59 ALT/total fragments respectively. Across all 391 remeasured alleles, 96 changed a selected marker and 38 changed phase in at least one family member. Every nomination and nonphase fragment measurement agreed with the archived evidence. Of the 19 passing alleles, four had a second PASS within 150 bp, 16 had uninformative carrier phase, three fell in IGL and three in chr15 20–24 Mb. [All 391 historical evidence rows](genome/marker_veto_z5/evidence.tsv.gz) · [Exact gains, losses and input provenance](genome/marker_veto_z5/manifest.json)

Use the `6a171b8` checkout for the historical BAM remeasurement below. From `benchmarks/mosaic_giab80x`, run the following commands to verify the complete screen, list each retained allele with its transmitting parent, ALT and total fragments and phase, or remeasure from the original indexed inputs. For remeasurement, supply the BAM directory containing the three `SAMPLE_80X.bam` files and the directory containing raw Mutect2 `CORE.vcf.gz` files. The output directory must be new. The [original input manifest](genome/followup_default/manifest.json) records sample identities and upstream input hashes.

```bash
python3 replays/check_parent_z5.py --check
python3 replays/check_parent_z5.py --list-pass
python3 replays/check_parent_z5.py --reference "$FASTA" --bam-dir "$BAM_DIR" \
    --mutect-dir "$MUTECT_DIR" --dv "$DV_VCF" --hc "$HC_VCF" \
    --output /tmp/giab-marker-veto-z5
```
