# Eight-region parental spike-in replays

Checking each required marker against the nominated alleles retained every regional call at its prior classification and tier. Under z ≥ 5 and ALT MAPQ ≥50, interval-aware pairwise depth recovered one additional 5%-target paternal transmission (154/480 correct-parent PASS). [Latest allele-level replay](../candidate_marker_audit/README.md) · [Depth-window calibration](../coverage_gates/interval/README.md)

The `851b4d8` one-caller GQ replay restored 18 of 19 lost carrier markers and all eight broad PASS calls lost at 35% target VAF. Broad PASS reached 279/480 simulated transmissions. The parental z ≥ 5 profile reached 162/480, with 161 retained by the normalized mean-depth and ALT MAPQ gate or 153 by its pairwise counterpart. [Marker remeasurement](../marker_gq_support/README.md) · [By-parent, by-VAF gate comparison](../coverage_gates/README.md)

The historical runs below used the same eight GRCh38 blocks, three edited sample BAMs, upstream VCFs and 600 truth labels. The full candidate evidence from each block was concatenated in BED order. Each gzip file has a header and one row per remeasured allele. The raw data let a reader distinguish a designed control, a transmission missed during nomination, and a call elsewhere in the 6 Mb. [Common design and labels](../../parental/truth.tsv) · [Input generation](../../rebenchmark/SPIKES.md)

| Classifier and settings | Candidates | Correct parent PASS / 480 | Correct parent PASS or REVIEW / 480 | Parental PASS / REVIEW outside design |
|---|---:|---:|---:|---:|
| Original publication, `74c5a93` | 1,058 | 279 | 412 | 2 / 49 |
| Reviewed caller, `fda649c` | 1,073 | 279 | 412 | 2 / 49 |
| `2610686`, default thresholds | 1,075 | 279 | 412 | 2 / 50 |
| `2610686`, partial phase + depth cap + z ≥ 3 | 1,075 | 50 | 412 | 0 / 52 |
| `6a171b8`, broad defaults | 1,075 | 271 | 412 | 2 / 52 |
| `6a171b8`, depth cap + z ≥ 5 | 1,075 | 162 | 412 | 0 / 54 |

The two parental PASS and 49 parental REVIEW calls outside the design matched exactly by chromosome, position, both alleles, parent and tier between the original publication and `fda649c`. The follow-up default added one off-design parental REVIEW. No run assigned a parental mosaic tier to any of the 120 designed controls. The biological status of the off-design alleles is unknown.

## Effect of extra parental PASS requirements

The earlier stricter settings require partial-haplotype evidence, local depth at most 1.5 times the transmitting parent’s autosomal depth reference and independent parental imbalance at z ≥ 3. The directly measured references were 77.187672 for the father and 76.582828 for the mother. Among 480 true transmissions, the phase requirement alone retained 78 PASS. The depth requirement alone retained 264. Requiring both retained 76. Adding independent imbalance retained 50. The 26 additional sites demoted by the imbalance requirement were all in the 35% VAF arm. The full stricter CLI run matched the projection for all 1,075 candidate alleles. [Component-by-component counts](profile.json)

The alternative 80× parental settings use the same depth cap with z ≥ 5 and no partial-phase requirement. They retained the correct parent in 138/288 transmissions at the 2%, 5% and 10% targets, 24/96 at the 20% target and 0/96 at 35%. These counts come from projecting thresholds onto the archived default evidence. A regression test also reclassifies all 1,075 evidence rows through the production classifier and checks the projected class and tier. No additional discovery or BAM fragment counting was needed for that check.

| Target VAF | Default PASS, maternal / paternal | Partial phase + depth + z ≥ 3 PASS, maternal / paternal | Depth + z ≥ 5 PASS, maternal / paternal |
|---|---:|---:|---:|
| 2% | 4 / 2 | 2 / 0 | 4 / 1 |
| 5% | 24 / 32 | 3 / 5 | 22 / 28 |
| 10% | 43 / 46 | 8 / 4 | 40 / 43 |
| 20% | 44 / 48 | 14 / 12 | 11 / 13 |
| 35% | 21 / 15 | 1 / 1 | 0 / 0 |

Each cell gives correct-parent PASS out of 48 maternal and 48 paternal transmissions in that target VAF arm, including alleles missed at discovery. The depth + z ≥ 5 setting yielded 162/480 correct-parent PASS and 412/480 PASS or REVIEW, zero parental PASS at 120 controls and zero off-design parental PASS. The source trio and regions also informed threshold selection. Independent trios are needed to estimate sensitivity on new samples. [Counts by parent and target VAF](profile.json)

## Inspect or repeat the comparison

- **Original publication** — [candidate evidence](original.evidence.tsv.gz) · [per-site scores](../../parental/per_site.tsv)
- **`fda649c`** — [candidate evidence](fda649c/evidence.tsv.gz) · [per-site scores](fda649c/per_site.tsv.gz) · [VAF table](fda649c/by_target_vaf.tsv)
- **Follow-up defaults** — [candidate evidence](followup_default/evidence.tsv.gz) · [per-site scores](followup_default/per_site.tsv.gz) · [VAF table](followup_default/by_target_vaf.tsv)
- **Follow-up phase-required run** — [candidate evidence](followup_strict/evidence.tsv.gz) · [per-site scores](followup_strict/per_site.tsv.gz) · [VAF table](followup_strict/by_target_vaf.tsv)

The `fda649c` classifier file has SHA-256 `8c771a59e5f02c9c8a64446bebf4d32244377e849ed4290a1380e7b54a2be97e`. Both follow-up runs used `68681e10c0404496979cbe296c6fb563c5b8fab39e4a372b5140a92c77d77505`. From `benchmarks/mosaic_giab80x`, run the following to reconcile the packaged site records and regenerate the profile summary.

```bash
python3 replays/check_regions.py
python3 replays/profile.py --label followup_regional \
    --evidence replays/regions/followup_default/evidence.tsv.gz \
    --profile-evidence replays/regions/followup_strict/evidence.tsv.gz \
    --spike-truth parental/truth.tsv --father-median 77.187672 --mother-median 76.582828 \
    --output /tmp/giab-regional-profile.json
```

## Direct BAM replay with the all-caller GQ requirement (`6a171b8`)

The revised caller requires each available diploid SNV call at a marker to support the same balanced heterozygote. A called overlapping indel or other competing allele vetoes that marker for the carrier. We remeasured all eight regions from the edited BAMs twice. Both runs kept the default child settings. The second added parental z ≥ 5 and a depth ceiling of 1.5 times the [parental coverage-QC reference](parent_qc_depth.tsv), with no requirement for partial phase.

| Target VAF | Default PASS, maternal / paternal | z ≥ 5 + depth PASS, maternal / paternal |
|---|---:|---:|
| 2% | 4 / 2 | 4 / 1 |
| 5% | 24 / 32 | 22 / 28 |
| 10% | 43 / 46 | 40 / 43 |
| 20% | 44 / 48 | 11 / 13 |
| 35% | 15 / 13 | 0 / 0 |

Each cell gives correct-parent PASS out of 48 per parent. At 2–10% target VAF the default recovered 151/288 transmissions (52.4%) and the z ≥ 5 profile recovered 138/288 (47.9%). Both runs recovered 412/480 across all VAFs when REVIEW was included. The default had 271/480 correct-parent PASS and two off-design parental PASS calls. The z ≥ 5 profile had 162/480 correct-parent PASS and zero off-design parental PASS. Both had zero parental PASS or REVIEW among 120 designed controls. [Default per-site scores](marker_veto_default/per_site.tsv.gz) · [Default target-VAF table](marker_veto_default/by_target_vaf.tsv) · [z ≥ 5 per-site scores](marker_veto_z5/per_site.tsv.gz) · [z ≥ 5 target-VAF table](marker_veto_z5/by_target_vaf.tsv)

At default thresholds the same 1,075 alleles were nominated as in `2610686`. At 70 alleles at least one trio member's selected marker changed, and 34 had a change in reported phase. Eight designed 35% transmissions moved from PASS to REVIEW (six maternal, two paternal), and two off-design alleles moved from inherited REJECT to paternal REVIEW. This measures the effect of the marker correction across these 6 Mb. The genome-wide projections above use the archived `2610686` evidence. [Default regional evidence](marker_veto_default/evidence.tsv.gz) · [z ≥ 5 regional evidence](marker_veto_z5/evidence.tsv.gz)

To repeat the two historical BAM runs, use the `6a171b8` checkout. Start in `benchmarks/mosaic_giab80x` with Python and pysam. Set `SPIKE_RUN` to a completed [GIAB spike-in input preparation](../../rebenchmark/SPIKES.md), `REFERENCE_FASTA` to its indexed GRCh38 FASTA and `RESULTS` to a new output location. The runner reads the 600 truth labels in the scoring step, after classifying the eight full intervals. Each manifest records the BAM, VCF, index, reference, script and output checksums. [Default manifest](marker_veto_default/manifest.json) · [z ≥ 5 manifest](marker_veto_z5/manifest.json)

```bash
for profile in default z5; do
    python3 replays/run_marker_regions.py --inputs "$SPIKE_RUN" --reference "$REFERENCE_FASTA" \
        --profile "$profile" --output "$RESULTS/marker_veto_$profile"
done
python3 replays/check_regions.py
```

The upstream genotype evidence attributes all eight lost 35% PASS calls to DeepVariant/GLnexus marker GQ below 20. The new per-person evidence records each veto and its source. [Marker GT, AD and GQ audit](../marker_veto_audit/README.md)
