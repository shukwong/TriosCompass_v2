# GIAB replay of genotype quality at phase markers

For each person, TriosCompass considers a nearby germline SNV as a phase marker when the called diploid genotypes agree on the same REF/ALT heterozygote. Each caller with a genotype must supply adequate allelic depths (sum ≥20 and ALT fraction 0.35–0.65). At least one of those callers must report GQ ≥20. A missing genotype casts no vote. A missing GQ cannot supply support, and a competing allele or overlapping called indel still vetoes the marker. The marker test applies to the child and to either parent. It affects which fragments can be phased after candidate nomination.

## Measurement

The regional replay called all sites in the eight blinded blocks from the edited trio BAMs and their original joint and discovery VCFs. Each profile completed the eight calls before the scorer accessed the design. Among 600 designed sites, 480 are transmitted parental spikes and 120 are controls. Each parent contributes 48 positives at each target VAF. The scorer also bins by the carrier's measured fragment VAF and reports Wilson intervals. The default profile uses the usual balance/phase routes. The z5 profile adds minimum parental balance z = 5 and maximum parental site depth of 1.5 times that parent's archived coverage-QC median.

The genome comparison screened all 739,719 archived HG002 alleles using fragment counts independent of phase. All 391 alleles eligible for parental z5 PASS were remeasured from the unedited family BAMs and the original discovery inputs, including the 300 hashed Mutect2 shards. This establishes genome-wide parental PASS under that profile and those nominations. The regional and genome manifests record the frozen caller, software, outputs and input provenance.

The comparison isolates the marker change from the optional reporting gates and other changes made during the same review. The earlier marker-veto replay uses the rule from `6a171b8`. It matches `16cdf41` on nominations, selected markers and tiers. For the new measurement, `replay.py` reconstructs the classifier from commit `16cdf41cc2dbc0104d7bed4a1487813642663fe5` plus [the marker-only patch](marker.patch) and verifies SHA-256 `04059bb59bdc65b14c7ee1bd7453442690d24c35abc25859c9a8a7c20b604579`.

## Regional spike-ins

Correct-parent PASS counts below use 48 designed transmissions per cell. The default gained eight calls at 35% VAF. All eight had partial-haplotype evidence restored. All 19 previously displaced carrier markers were rechecked against the earlier audit. Eighteen returned to their original position. At chr14:65,311,386, the old marker at 65,311,461 still failed DeepVariant allelic balance. [Per-allele marker restorations](restored_markers.tsv) · [Complete before/after VAF table](by_target_vaf.tsv)

| Target VAF | Default father, previous → new | Default mother, previous → new | z5 father, both rules | z5 mother, both rules |
|---|---:|---:|---:|---:|
| 2% | 2 → 2 | 4 → 4 | 1 | 4 |
| 5% | 32 → 32 | 24 → 24 | 28 | 22 |
| 10% | 46 → 46 | 43 → 43 | 43 | 40 |
| 20% | 48 → 48 | 44 → 44 | 13 | 11 |
| 35% | 13 → 15 | 15 → 21 | 0 | 0 |

Both profiles yielded the same 1,075 candidate alleles as before, with identical nomination and nonphase evidence. All 120 control outcomes were unchanged, including 23/24 child-only mosaic controls at PASS and zero parental PASS among controls. The default profile had one off-design child, one paternal and one maternal PASS. The z5 profile had one off-design child PASS. Two adjacent off-design chr1 alleles (35,211,892 and 35,211,893) shifted from paternal REVIEW to inherited REJECT in both profiles. Off-design calls have no comprehensive truth labels. [Regional outcomes including off-design calls](regional_outcomes.tsv) · [Changed rows and per-person phase](transitions.tsv)

The third-haplotype regression feeds a balanced GQ 9/99 marker from two indexed joint VCFs into phasing. Eight REF fragments accompany ALT on the same marker haplotype. Both synthetic paternal mixtures (28/76 and 19/76 ALT) satisfy the default partial-haplotype route. The 19/76 case also passes z ≥3. At z ≥5 both are REVIEW with `parent_balance_z_below_minimum`. A restored marker can support this confounding pattern under the default profile. [Indexed input regression](../../../../tests/test_mosaic_discovery_inputs.py) · [Inherited-null regression](../../../../tests/test_mosaic_inherited_null.py)

## Historical genome-wide parental z5 result, before the candidate-phase guard

Remeasuring the 391 eligible candidates yielded **21 parental PASS** (13 paternal and 8 maternal), up from 19. The two gains reproduce the two paternal candidates that the previous marker rule demoted. No other parental candidate gained or lost PASS. Across the 391, 63 alleles changed a marker, phase or decision field and 24 changed at least one person's phase category. A parental PASS in this screen is a classifier decision. Genome-wide parental precision cannot be estimated without a parental mosaic truth set. [Genome evidence and manifest](genome_z5/) · [Allele and phase transitions](transitions.tsv)

| Candidate | Paternal ALT / fragments | Newly selected child marker | Child phase | Paternal phase | Earlier → marker-GQ tier |
|---|---:|---:|---|---|---|
| chr5:51,331,878 T>A | 9/70 | 51,331,884 | complete haplotype | uninformative | REVIEW → PASS |
| chr22:23,319,312 G>A | 4/46 | 23,319,273 | complete haplotype | uninformative | REVIEW → PASS |

The later candidate-phase guard returns chr5:51,331,878 to **REVIEW** because the two alleles serve as each other’s markers. It leaves chr22:23,319,312 at **PASS** under the z5 profile with MAPQ gating off. Five paternal calls were demoted in total, leaving 16 of these 21. [Guarded shortlist and exact marker identities](../candidate_marker_audit/README.md)

Both candidates had previously received `borderline_child_balance`. At chr5:51,331,878, the marker at 51,331,884 is a second paternal mosaic candidate, and the child phase at each site uses the other site. This establishes co-occurrence across six bases but gives no independent evidence for transmission. The chr22 marker at 23,319,273 is absent from the archived genome-wide nomination table. Both paternal ALT medians are MAPQ 40, below the optional MAPQ 50 reporting threshold. [Per-allele rechecks](paternal_rechecks.tsv) · [Coverage and mapping quality gate benchmark](../coverage_gates/)

## Reproduction

From this directory, check every deposited before/after profile, reproduce the comparison tables and exercise the synthetic third-haplotype cases:

```sh
python audit.py
python ../check_parent_z5.py --check --output genome_z5
python -m unittest discover -s ../../../../tests -p 'test_mosaic_discovery_inputs.py'
python -m unittest discover -s ../../../../tests -p 'test_mosaic_inherited_null.py'
```

To reproduce the BAM remeasurements, point the following commands to the inputs identified by the manifests. The regional input directory contains the original edited family BAMs, indexed DV/HC/Mutect2 VCFs, blocks and truth. The genome inputs are the original unedited 80× BAM directory, joint VCFs and original per-core Mutect2 VCF directory. Use a fresh output directory for each invocation. The frozen replay used pysam 0.21.0.

```sh
for profile in default z5; do
  python replay.py regions --inputs "$SPIKES" --reference "$REF" --profile "$profile" --output "reproduced/regions_$profile"
done
python replay.py genome --reference "$REF" --bam-dir "$BAMS" --dv "$DV" --hc "$HC" \
  --mutect-dir "$MUTECT_CORE_DIR" --output reproduced/genome_z5
```
