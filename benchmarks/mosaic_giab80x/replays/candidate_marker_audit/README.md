# Independent phase markers in the GIAB trio

Five of the 21 parental z ≥ 5 PASS calls in `851b4d8` needed the child’s complete-haplotype phase from another exact allele nominated as a parental mosaic. All five now go to REVIEW with `candidate_phase_marker_child`. The revised shortlist has **eight maternal and eight paternal PASS calls**. In the edited 6 Mb, correct-parent PASS remains **279/480** at broad thresholds and **162/480** at z ≥ 5 with the 1.5× absolute carrier depth cap. All eight restored transmissions in the 35% arm retain broad PASS. [Exact required markers and counterfactual decisions](required_markers.tsv) · [Before/after decisions for all 21 alleles](genome_shortlist.tsv) · [All profiles](profiles.tsv) · [Sensitivity by target VAF and parent](by_vaf.tsv)

The separate child regression recovered all 85 HG002 truth alleles and found 79 PASS and six REVIEW before and after the guard. [Child truth neighborhoods and per-allele calls](child_truth/README.md)

## Which genome calls needed another candidate?

| Paternal candidate, GRCh38 | Exact child phase marker | Marker classification |
|---|---|---|
| chr5:51,331,878 T>A | chr5:51,331,884 G>A | Paternal mosaic |
| chr5:51,331,884 G>A | chr5:51,331,878 T>A | Paternal mosaic |
| chr5:54,199,364 C>T | chr5:54,199,378 A>C | Paternal mosaic |
| chr5:54,199,378 A>C | chr5:54,199,364 C>T | Paternal mosaic |
| chr21:13,871,423 C>A | chr21:13,871,405 C>G | Paternal mosaic |

Both chr5 pairs use reciprocal child markers. At each of these five sites, changing only the measured child phase to uninformative yields `borderline_child_balance`. The chr21 marker position has two nominated alleles. The production classifier and independent audit match the exact chromosome, position, REF and ALT. At chr22:23,319,312 G>A, also restored in the earlier marker-GQ replay, the child’s marker chr22:23,319,273 has no matching nomination. That paternal candidate keeps z ≥ 5 PASS and goes to REVIEW with an optional carrier ALT MAPQ floor of 50. [Direct read measurements for the 48 local nominees](live/genome_z5.tsv.gz)

For this genome result, we started from the prior remeasurement of all 391 potentially passing alleles among 739,719 original nominations. The guard only demotes existing PASS calls. We remeasured the complete 150 bp on both sides of all 21 previous parental PASS alleles from the original family BAMs and joint calls. Their 18 merged windows held 48 nominees, including marker alleles outside the 21. The replay routes each output interval to its owning Mutect2 core, retains padded joint-genotype lookups for phasing, then joins the exact markers across all measured rows. All necessary phase markers lay within the measured intervals. The analysis estimates burden conditional on the earlier discovery and z ≥ 5 screen. A separate targeted regression covers the 85 HG002 child truth alleles. The later whole-genome run remeasured both the child and broad parental burdens. [Full comparison with the historical genome](../current_genome/README.md) [Child truth-window regression](child_truth/README.md) [Prior screen and read sources](../marker_gq_support/README.md) · [Windows and input identities](live/manifest.json)

## Spike-ins and depth gates

We ran the updated production caller on all eight edited 750 kb blocks twice, once at broad thresholds and once with parental z ≥ 5 and the absolute depth cap. Each run produced 1,075 nominated alleles. Every archived source, measured fragment field and phase state reproduced. All classification, tier and reason values in the two regional runs matched the preceding marker-GQ replay. The scorer loaded the 600 truth labels after calling. There were no parental PASS calls among the 120 controls, and no wrong-parent PASS calls. Two off-design parental alleles passed broad thresholds and zero passed z ≥ 5. [Broad run](live/regions_default.tsv.gz) · [z ≥ 5 run](live/regions_z5.tsv.gz)

Of the correct-parent spike-in PASS calls, 27/279 at broad thresholds and 1/162 at z ≥ 5 needed phase from at least one person. The only necessary marker nominated in either profile was classified as inherited. For the simulated paternal chr14:65,294,573 T>C at 35% target VAF, the father’s partial haplotype used chr14:65,294,600 C>T. That marker was called inherited and carried 36 ALT out of 64 paternal fragments. The focal transmission retains PASS. [All necessary markers, including inherited and un-nominated alleles](required_markers.tsv)

| Parental z ≥ 5 profile | Genome shortlist passing / 21 | Correct-parent spike PASS at 2–10% / 288 | Correct-parent spike PASS / 480 |
|---|---:|---:|---:|
| Absolute cap only | 16 | 138 | 162 |
| Also require normalized mean depth and ALT MAPQ ≥50 | 5 | 137 | 161 |
| Also require normalized pairwise depths and ALT MAPQ ≥50 | 3 | 130 | 153 |
| Normalized mean depth with 95% interval and ALT MAPQ ≥50 | 5 | 137 | 161 |
| Normalized pairwise depths with matching 95% intervals and ALT MAPQ ≥50 | 3 | 131 | 154 |

The four added depth/MAPQ rows use production reclassification of the live measurements. The interval-aware rules demote a depth outlier only if the corresponding interval also excludes 1. All 412 correct-parent PASS-or-REVIEW spike calls are retained across these profiles. [By-parent, by-target-VAF counts](by_vaf.tsv) · [Calibration and sampling noise](../coverage_gates/interval/README.md)

The designed spikes were at least 800 bp apart, beyond the 150 bp marker window. These assays leave the sensitivity cost at real clustered mosaic alleles unmeasured. The guard requires the exact marker allele among the nominees, so a different nominated ALT at the same coordinate or a marker absent from the nominations can escape it. Conversely, a genuine untransmitted parental heterozygote classified as an artifact can send another candidate that depends on it to REVIEW.

## Historical positional audit

In the `2610686` broad genome run, **242/1,366 parental PASS** alleles depended on phase at a coordinate containing another nominee. Dependency means the same parental classification loses PASS when just that individual’s phase is set to uninformative. There were 196 necessary child complete-haplotype links and 50 necessary carrier partial-haplotype links. Four alleles needed both. Among the 242, 199 linked to a coordinate with a mosaic or unresolved nominee. Including an artifact nominee brings the non-inherited count to 200. Historical evidence contains the chosen marker position only. Two links were at positions with multiple nominated ALTs. The exact-allele measurement above is available for the current shortlist and spikes. [Historical marker links](historical_dependencies.tsv) · [Counterfactual counts](historical.json)

In the same archived broad run, 70 of 1,134 child PASS calls depended on child phase. One required marker position had an inherited nominee. None had a non-inherited nominee, and none of the 79 passing child truth calls needed phase. These are positional matches under the archived marker rule. [Independent child evidence audit](../child_alt_mapq/README.md)

The historical counterfactual also evaluates a different policy that erases all phase evidence linked to nominated coordinates before classifying. Such erasure can turn a complete-haplotype veto for an inherited allele into an apparently mosaic call. Erasing every nominated-position phase observation created **71 additional parental PASS** and moved **5,896 inherited** alleles to REVIEW. The implemented guard preserves all measured phase and never promotes an existing REVIEW or REJECT. Restricting erasure to marker coordinates with a non-inherited nominee created 37 additional parental PASS calls and moved 797 inherited alleles to REVIEW. Counts for both erasure policies were generated with the SHA-verified original `2610686` classifier. The checker verifies the unmodified class, tier and reason for every one of the 739,719 archived nominations before interpreting the counterfactual. [Counterfactual definitions and reproduction](historical.py)

## Reproduction

The following commands use Python 3.9+ and pysam from this directory. The default audit rederives phase dependence one individual at a time, independently joins exact marker alleles by dictionary lookup, checks every live classification/tier/reason on both full regional runs and every reported genome window, and scores the prior 21 plus all 480 designed positive sites. The historical checker reads the full genome evidence twice. The optional historical source argument verifies the frozen script SHA-256 and uses its classifier. The measured caller’s Git blob and SHA-256 are checked against the live manifest. A shallow clone with a newer caller can supply the measured script to `audit.py --classifier-source`.

```bash
python audit.py
python historical.py
git show 2610686:workflow/scripts/mosaic_snv.py > "$TMPDIR/mosaic_snv_2610686.py"
python historical.py --archived-caller "$TMPDIR/mosaic_snv_2610686.py"
```

For a BAM remeasurement, use the files identified by the archived input manifests and a new output directory. The genome inputs are the unedited 80× BAM directory, raw child Mutect2 core VCF directory and the two full joint VCFs. The spike directory contains the previously generated eight-region edited BAMs and discovery calls. Regional input files, the reference and index, genome BAM sizes and indexes, joint VCFs, and the owning genome Mutect2 VCFs were verified against the original inputs. [Live evidence and checksums](live/)

```bash
python replay.py --reference "$FASTA" --spike-dir "$SPIKES" --bam-dir "$BAM_DIR" \
  --mutect-dir "$MUTECT_DIR" --dv "$DV_VCF" --hc "$HC_VCF" --output "$NEW_DIR"
```
