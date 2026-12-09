# Direct replay of the eight parental spike-in blocks

The caller reread the edited BAMs and the indexed Mutect2, DeepVariant and HaplotypeCaller nominations across 6 Mb with the child ALT MAPQ floor set to 50. Each of the two profiles measured 1,075 alleles. All fragment measurements, origin classifications and tiers matched the prediction from the archived evidence at every allele. At the 480 transmitted targets, broad calling yielded 276 correct-parent PASS and 136 correct-parent REVIEW. Requiring parental z ≥ 5 and capping carrier depth at 1.5× its autosomal median yielded 161 correct-parent PASS and 251 correct-parent REVIEW. Neither profile produced a wrong-parent PASS, a parental PASS among the 120 controls, or an off-design parental PASS. [Input identities and regions](../../candidate_marker_audit/live/manifest.json) · [Direct-run checksums](verified.json)

Each target VAF includes 48 paternal and 48 maternal transmissions. Numbers below are correct-parent PASS counts. The native scorer tables also give the remaining outcomes and confidence intervals. [Broad by target VAF](default_by_target_vaf.tsv) · [z ≥ 5 by target VAF](z5_by_target_vaf.tsv) · [Broad by observed carrier VAF](default_by_observed_vaf.tsv) · [z ≥ 5 by observed carrier VAF](z5_by_observed_vaf.tsv)

| Target carrier VAF | Broad paternal | Broad maternal | z ≥ 5 paternal | z ≥ 5 maternal |
|---|---:|---:|---:|---:|
| 2% | 2 | 4 | 1 | 4 |
| 5% | 31 | 24 | 27 | 22 |
| 10% | 46 | 43 | 43 | 40 |
| 20% | 48 | 43 | 13 | 11 |
| 35% | 15 | 20 | 0 | 0 |

This replay tests the gate on the original edited alignments. At the scored sites the child's and carrier's median ALT MAPQs yield the same PASS outcomes under either floor. The additional value of a child-side floor therefore requires evidence beyond this spike-in design. [Paired child and carrier measurements](../live/spike_mapq_pairs.tsv)

## Reproduction

Run `python verify.py` from this directory for the offline comparison. It verifies the recorded site count, number of correct-parent PASS calls, per-allele classifications and tiers, caller and scorer identities, and the checksums of the four native VAF tables. To repeat the BAM measurements, use the reference and indexed spike-in files identified by the archived manifest. Set `OUT` to a directory with fresh `default` and `z5` output paths. The measured caller used Python 3.9.15 and pysam 0.21.0.

```sh
for profile in default z5; do
  python ../../run_marker_regions.py --inputs "$SPIKES" --reference "$REF" \
    --profile "$profile" --min-child-alt-mapq 50 --output "$OUT/$profile"
done
python verify.py --results "$OUT"
```
