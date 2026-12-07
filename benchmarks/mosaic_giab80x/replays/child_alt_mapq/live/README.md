# Read-backed check of the child ALT MAPQ floor

We ran the production shard caller and family reporter twice on the original HG002/HG003/HG004 80× trio alignments. The paired runs differed only in the child ALT fragment median MAPQ floor, disabled or set to 50. The child runs used broad defaults. The parental runs used balance z ≥ 5 and the 1.5× carrier depth cap. Both used the candidate-phase guard.

The child targets comprised all 85 GIAB v1.1 mosaic SNVs plus the 108 scored false positives from the archived default replay. This covers every one of the prior 187 scored PASS calls, including the 79 GIAB positives. The parental targets comprised all 16 guarded z ≥ 5 PASS calls. For each target we measured every nomination within 150 bp, merged overlapping neighborhoods, used the original discovery VCF for each 10 Mb core, and gathered all shards in reference order. The input VCFs provided the nominated alleles. The truth set specified neighborhoods and supplied labels after calling.

All 85 GIAB truth sites had child ALT median MAPQ 60. Both broad runs called 79 PASS and six REVIEW. Across the historical scored PASS sites, the current ungated family VCF reproduced all 187 child-mosaic PASS calls. At a floor of 50, 79/79 true positives kept PASS and 68/108 scored false positives moved to REVIEW, including all 12 known germline alleles and 56 of the 96 other nontruth alleles. The other 40 remained PASS. Within this tracked cohort, precision increased from 79/187 (42.2%) to 79/119 (66.4%).

For example, chr1:13,046,126 T>G had four usable child ALT fragments among 51, median ALT MAPQ 40. The gathered family VCF changed from child-mosaic PASS to REVIEW with reason `child_alt_mapq_below_minimum`.

The allele-level table pairs the current off and on decisions, reasons, child depths and ALT mapping qualities. The truth table uses orthogonal VAF. The score table uses observed 80× VAF and counts calls within the historical scored PASS cohort. The later whole-genome run tests for newly passing alleles outside these neighborhoods across all 22 autosomes. [Complete genome comparison](../../current_genome/README.md) [Paired targets](paired_targets.tsv) · [Recall by orthogonal VAF](paired_truth_by_vaf.tsv) · [Historical scored PASS cohort by observed VAF](paired_scored_by_vaf.tsv)

In the original 16 parental candidates, enabling the child floor leaves 5 paternal and 7 maternal PASS. Three of the four demotions are also sensitive to a carrier floor of 50. At chr12:22,995 G>C, child ALT median MAPQ was 43 and paternal ALT median MAPQ was 60. The family VCF records the child-side review reason and the `CHILD_LOW_ALT_MAPQ` flag. The ungated family VCF also flags its low child ALT MAPQ. [All 16 and both floors](parent_z5.tsv) · [Paired family files and exact CLI settings](manifest.json)

## Parental spike-ins

We independently re-scored the two deposited sets of 1,075 guarded nominations across the eight edited blocks. Every design entered its VAF denominator, including sites without a nominated ALT. A correct-parent PASS remained PASS when the enabled floors were satisfied. A failed floor moved the call to REVIEW. Both single-floor rules and their combination demoted the same three correct-parent calls at broad thresholds and the same one at z ≥ 5. Direct reruns of the child floor on the edited alignments reproduced every regional origin and tier as well as all 20 strata for the two profiles. [Direct regional measurement](../regions/verified.json) [All 480 transmissions by parent and target VAF](spikes_by_vaf.tsv) · [Aggregate outcomes including the 120 controls](spikes_summary.tsv)

| Settings | Correct-parent PASS, floors off | Child floor 50 | Carrier floor 50 | Both floors 50 | Correct-parent PASS or REVIEW throughout |
|---|---:|---:|---:|---:|---:|
| Broad | 279 | 276 | 276 | 276 | 412 |
| z ≥ 5 and depth cap | 162 | 161 | 161 | 161 | 412 |

At baseline, 27 of the 279 broad correct-parent PASS calls required measured phase to pass (12 father, 14 mother, 1 child). At z ≥ 5, only one of the 162 required phase, in the child. Each required marker satisfied the existing exact-allele guard. With the child MAPQ floor, the respective counts were 26/276 and 1/161. These counts quantify dependence on measured phase in this benchmark. [Per-role phase counterfactuals](../../candidate_marker_audit/required_markers.tsv)

The spike generator edited observed bases on existing, separately aligned child and parent templates. It retained alignment MAPQs. Of the 480 transmissions, 449 had a measured child and carrier ALT median. Of those, 448 medians agreed and one differed (chr5:65,406,575 T>G, child 43.5 versus father 45). Another 22 nominations had zero carrier ALT fragments and nine designed alleles had no nomination. All 449 measured pairs fell on the same side of 50. That leaves zero discordant pairs with which to estimate incremental sensitivity loss from the child floor at this threshold. [All 480 MAPQ pairs](spike_mapq_pairs.tsv) · [Read editing](../../../rebenchmark/spike_generate.py)

## Reproduction

From this directory, run `python verify.py` to verify the saved outputs and rebuild the child, parental and spike tables in memory. The checker uses the Python standard library and the packaged evidence. It checks the independently pinned measurement manifest, the caller and reporter identities, both members of each VCF/TSV pair, and every derived table. Supply `--source-dir /path/to/workflow/scripts` to verify an exported copy of the measured source code. The four family VCFs have indexes and include local neighbors as well as target calls.

To measure the original alignments again, use Python 3.9+ with pysam and provide the original indexed inputs. Alternatively, export the measured caller and reporter together and supply `--source-dir`. Input verification checks the reference and discovery VCFs by SHA-256 and the trio BAMs by file size and index SHA-256. The run checks all 300 Mutect2 shard digests before selecting window owners. Use a separate output directory for a new measurement. [Input and output digests](manifest.json)

```sh
python measure.py --reference "$REF" --truth-vcf "$GIAB_MOSAIC_TRUTH" \
  --dv "$TRIO_DV" --hc "$TRIO_HC" --mutect-dir "$MUTECT_DIR" \
  --bam-dir "$BAM_DIR" --output "$OUTPUT"
```
