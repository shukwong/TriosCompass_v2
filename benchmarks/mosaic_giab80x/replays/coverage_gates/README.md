# Coverage-normalized parental PASS in GIAB

The tables below isolate the point-estimate gates using the archived `851b4d8` marker decisions. For the current phase-dependency check and the optional interval-aware depth gates, see the [exact marker replay](../candidate_marker_audit/README.md) and [depth calibration](interval/README.md).

After the parental z ≥ 5 and 1.5× absolute depth criteria, the caller can use one additional relative-depth gate and a minimum ALT mapping quality. The mean rule compares the carrier with the average depth of the child and opposite parent. The pairwise rule requires both comparisons to fall in 0.7–1.4, inclusively. Both divide each person's local usable fragment depth by their own autosomal coverage-QC median first. At 60/30/30 local depth in a 60× child with two 30× parents, an ordinary parental locus has a raw mean-based ratio of 0.67 and a normalized ratio of 1.00. These measurements use the standard chromosome-coverage report from the same GIAB samples, with child/father/mother medians of 77.468281/77.187672/76.582828. The QC baseline is the median of 22 autosomal mean read depths. [Original three-person QC table](trio_qc.tsv)

## Genome shortlist

Of 391 remeasured alleles in the genome-wide z ≥ 5 screen, **21** passed with the revised marker rule (eight maternal and 13 paternal). With minimum ALT MAPQ 50 and normalized mean depth in 0.7–1.4, **five** passed (three maternal and two paternal). Requiring both individual-relative ratios in that window retained **the three maternal sites**. The only two gains over the historical 19-call list were paternal chr5:51,331,878 T>A and chr22:23,319,312 G>A. Both had ALT median MAPQ 40. The chr22 allele also had a normalized carrier-to-other-parent ratio of 0.671. Both receive REVIEW when MAPQ ≥50 is enabled. [All allele-level decisions and reasons](genome_shortlist.tsv)

## Maternal and paternal sensitivity

Each cell gives **maternal / paternal correct-parent PASS**, out of 48 designed transmissions per parent and VAF. The first column uses the revised marker vote with broad thresholds. The other three require z ≥ 5 plus the 1.5× absolute depth cap. The last two also require carrier ALT median MAPQ ≥50. All 480 transmissions remain in the denominator.

| Target VAF | Broad | z ≥ 5 | Normalized mean + MAPQ | Normalized pairwise + MAPQ |
|---|---:|---:|---:|---:|
| 2% | 4 / 2 | 4 / 1 | 4 / 1 | 4 / 1 |
| 5% | 24 / 32 | 22 / 28 | 22 / 27 | 21 / 25 |
| 10% | 43 / 46 | 40 / 43 | 40 / 43 | 39 / 40 |
| 20% | 44 / 48 | 11 / 13 | 11 / 13 | 11 / 12 |
| 35% | 21 / 15 | 0 / 0 | 0 / 0 | 0 / 0 |
| **All 480** | **279** | **162** | **161** | **153** |

The z ≥ 5 profile retained 138 of 288 transmissions at 2–10% VAF. The normalized mean rule with MAPQ retained 137 and the normalized pairwise rule with MAPQ retained 130. Under each of the three z ≥ 5 profiles, 412/480 transmissions received a correct-parent PASS or REVIEW. No designed control, wrong transmitting parent or off-design allele received parental PASS at z ≥ 5. The broad profile produced two off-design parental PASS calls. [Scores by gate, target VAF and parent](by_target_vaf.tsv) · [Broad profile including observed VAF and controls](../marker_gq_support/regions_default/)

## Raw versus normalized depth

On the historical 19-call shortlist, the raw mean + MAPQ recipe retained five candidates and 137 of 138 previously passing low-VAF transmissions. Raw pairwise + MAPQ retained three candidates and 131 of the 138. Normalizing the three depths retained the same five and three historical candidates, respectively. At this trio's nearly equal coverage, normalization moved one additional low-VAF transmission below pairwise PASS. Comparing only against the mean can conceal a shallow child or opposite parent. Both paternal chr15 sites pass the mean rule but have unusually high paternal-to-child ratios. At chr15:20,258,914, long reads show both REF and ALT on the paternal ALT-bearing haplotype. Pairwise failure identifies that depth imbalance and merits REVIEW even when there is independent ALT support. [Per-allele ratios and reasons](genome_shortlist.tsv) · [Long-read counts](../long_reads/README.md)

## Reproduction and scope

The genome screen started with 739,719 autosomal nominations in the original GIAB discovery inputs. The marker-only BAM replay remeasured all 391 meeting the phase-independent conditions for parental z ≥ 5 PASS. The regional analysis used all 1,075 nominated alleles from eight spike-in blocks (6 Mb). The scoring script reclassifies every measured allele using the production classifier and checks its ungated result against the source file before comparing the profiles. In the raw-depth comparison only, setting the three relative-depth calibration factors to one reproduces the original ratios. The absolute parental depth cap always uses the actual coverage-QC medians. These counts describe candidate burden and simulated sensitivity in this trio. Genome-wide parental precision requires independent truth. [All profiles and denominators](profiles.tsv) · [Marker remeasurements](../marker_gq_support/README.md)

The current production caller excludes MAPQ 255 before fragment counting and phasing. The original three short-read BAMs contained 0 such records among 944,106 primary alignment–window overlaps within ±180 bp of the 391 screened genome alleles. The same alignment can contribute to overlapping windows. This check covers the neighborhoods where the marker-only genome replay derived its evidence. It does not test whether any of the other original nominations could enter the screen under a different read filter. [MAPQ window counts by sample](mapq_windows_summary.tsv)

Run these commands from this directory with Python 3.9+ and pysam. The direct pairwise-gated production run used the original spike-in assay without an optional callable mask. Replaying with the caller and reporter from commit `851b4d8` reproduced all five deposited output files byte for byte. The manifest records the commit and both SHA-256 digests. The offline checker compares them with independent pins in the replay script, and fresh runs verify the bytes of both programs before execution. A fresh run from a later revision needs the pinned Git commit available locally. The run reproduced every classification and reason across 1,075 alleles in the eight blocks. Its indexed family VCF contains 756 reportable alleles, including 75 maternal, 78 paternal and 24 child PASS. The family summary recorded a pairwise depth reason on 27 REVIEW alleles and low ALT MAPQ on 10. A REVIEW allele can carry several reasons. [Direct family VCF and summary](live/results/)

```bash
python3 score.py --check
python3 mapq_windows.py --check
python3 live/replay.py --check
```

To remeasure the eight blocks, supply the original spike inputs and an indexed benchmark FASTA to `live/replay.py --inputs "$SPIKES" --reference "$FASTA" --output "$NEW_DIR"`. To repeat the 391-window measurement, supply `--bam-dir "$BAM_DIR"` to `mapq_windows.py`. [Direct replay manifest and family outputs](live/) · [Classifier options](../../../../MOSAIC.md)
