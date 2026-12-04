# Eight-region parental spike-in replays

These runs used the same eight GRCh38 blocks, three edited sample BAMs, upstream VCFs and 600 truth labels. The full candidate evidence from each block was concatenated in BED order. Each gzip file has a header and one row per remeasured allele. The raw data let a reader distinguish a designed control, a transmission missed during nomination, and a call elsewhere in the 6 Mb. [Common design and labels](../../parental/truth.tsv) · [Input generation](../../rebenchmark/SPIKES.md)

| Classifier and settings | Candidates | Correct parent PASS / 480 | Correct parent PASS or REVIEW / 480 | Parental PASS / REVIEW outside design |
|---|---:|---:|---:|---:|
| Original publication, `74c5a93` | 1,058 | 279 | 412 | 2 / 49 |
| Reviewed caller, `fda649c` | 1,073 | 279 | 412 | 2 / 49 |
| Follow-up, default thresholds | 1,075 | 279 | 412 | 2 / 50 |
| Follow-up, combined stricter criteria | 1,075 | 50 | 412 | 0 / 52 |

The two parental PASS and 49 parental REVIEW calls outside the design matched exactly by chromosome, position, both alleles, parent and tier between the original publication and `fda649c`. The follow-up default added one off-design parental REVIEW. No run assigned a parental mosaic tier to any of the 120 designed controls. The biological status of the off-design alleles is unknown.

## Effect of extra parental PASS requirements

The combined settings require partial-haplotype evidence, local depth at most 1.5 times the transmitting parent’s autosomal depth reference and independent parental imbalance at z ≥ 3. The directly measured references were 77.187672 for the father and 76.582828 for the mother. Among 480 true transmissions, the phase requirement alone retained 78 PASS. The depth requirement alone retained 264. Requiring both retained 76. Adding independent imbalance retained 50. The 26 additional sites demoted by the imbalance requirement were all in the 35% VAF arm. The full stricter CLI run matched the projection for all 1,075 candidate alleles. [Component-by-component counts](profile.json)

| Target VAF | Default PASS, maternal / paternal | Phase + depth PASS, maternal / paternal | Phase + depth + z PASS, maternal / paternal |
|---|---:|---:|---:|
| 2% | 4 / 2 | 2 / 0 | 2 / 0 |
| 5% | 24 / 32 | 3 / 5 | 3 / 5 |
| 10% | 43 / 46 | 8 / 4 | 8 / 4 |
| 20% | 44 / 48 | 14 / 12 | 14 / 12 |
| 35% | 21 / 15 | 15 / 13 | 1 / 1 |

Each count is out of 48 designed transmissions in that parent and target VAF. The stricter child settings were ≥5 ALT fragments and zero ALT fragments in either parent.

## Inspect or repeat the comparison

- **Original publication** — [candidate evidence](original.evidence.tsv.gz) · [per-site scores](../../parental/per_site.tsv)
- **`fda649c`** — [candidate evidence](fda649c/evidence.tsv.gz) · [per-site scores](fda649c/per_site.tsv.gz) · [VAF table](fda649c/by_target_vaf.tsv)
- **Follow-up defaults** — [candidate evidence](followup_default/evidence.tsv.gz) · [per-site scores](followup_default/per_site.tsv.gz) · [VAF table](followup_default/by_target_vaf.tsv)
- **Follow-up stricter run** — [candidate evidence](followup_strict/evidence.tsv.gz) · [per-site scores](followup_strict/per_site.tsv.gz) · [VAF table](followup_strict/by_target_vaf.tsv)

The `fda649c` classifier file has SHA-256 `8c771a59e5f02c9c8a64446bebf4d32244377e849ed4290a1380e7b54a2be97e`. Both follow-up runs used `68681e10c0404496979cbe296c6fb563c5b8fab39e4a372b5140a92c77d77505`. From `benchmarks/mosaic_giab80x`, run the following to reconcile the packaged site records and regenerate the profile summary.

```bash
python3 replays/check_regions.py
python3 replays/profile.py --label followup_regional \
    --evidence replays/regions/followup_default/evidence.tsv.gz \
    --profile-evidence replays/regions/followup_strict/evidence.tsv.gz \
    --spike-truth parental/truth.tsv --father-median 77.187672 --mother-median 76.582828 \
    --output /tmp/giab-regional-profile.json
```
