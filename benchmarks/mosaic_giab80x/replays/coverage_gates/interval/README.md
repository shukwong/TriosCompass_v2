# Depth-dependent review rates

The optional `mean_ci` and `pairwise_ci` modes send a parental call to REVIEW when a normalized depth ratio falls outside the inclusive 0.7–1.4 window **and the 95% interval for that same ratio excludes 1**. If either pairwise comparison meets both conditions, the pairwise gate flags the site. The original `mean` and `pairwise` modes apply the point window alone. Relative-depth gating defaults to `"off"`. [Workflow settings](../../../../../MOSAIC.md)

## Equal-copy model

| Expected depths (child / father / mother) | All three depths eligible | Mean | Mean with interval | Pairwise | Pairwise with intervals |
|---|---:|---:|---:|---:|---:|
| 30 / 30 / 30 | 93.58% | 10.11% | 3.42% | 26.87% | 6.33% |
| 60 / 30 / 30 | 95.67% | 8.85% | 3.60% | 22.84% | 6.69% |
| 77 / 77 / 77 | ~100% | 1.42% | 1.42% | 6.20% | 6.17% |

The last four columns give the **probability of a depth flag conditional on all three observed site depths being 20–200**. Each of these hypothetical trios has two equal-depth parents, so both possible carrier assignments give the same probabilities. The underlying counts are independent Poisson with the listed means and constant copy number. The normalizing medians equal those means and are treated as known. The calculation conditions only on the caller's depth eligibility, before any ALT, VAF, MAPQ, phase, nomination or z-score selection. The probabilities quantify chance fluctuations under this model. Real fragment-depth variation, alignment, shared biases between samples and copy-number variation can change the rates. [Probabilities including the measured unequal GIAB calibrations](poisson.tsv)

The calculation enumerates every eligible child and opposite-parent count from 20 through 200. For each combination it integrates the eligible carrier counts using the conditional Poisson distribution. The interval for each individual relative uses the Wilson interval for the carrier share of the two counts, transformed to a ratio and scaled by the two coverage medians. The mean-relative CI uses the scaled-Poisson moment match for the normalized sum of the two differently covered relatives. The pairwise mode uses two marginal intervals with a common carrier count. Its combined chance-flag probability can exceed 5%. [Exact enumeration under the stated model](null.py)

## GIAB gate comparison

These measurements isolate the depth change on the `851b4d8` marker policy. The genome replay includes all 391 alleles from the historical phase-independent z ≥ 5 screen. The table below counts how many of the 21 baseline parental PASS satisfy each additional rule. The regional benchmark covers eight edited blocks with 480 designed transmissions. Each entry counts correct-parent PASS, including undiscovered transmissions in the 480 denominator. The depth-only columns isolate sampling effects. [All gate combinations, with each target VAF and transmitting parent](giab.tsv) · [All 21 genome alleles](genome.tsv)

| Dataset | Baseline PASS | Mean → mean with interval | Pairwise → pairwise with intervals | Pairwise + MAPQ ≥50 → pairwise with intervals + MAPQ ≥50 |
|---|---:|---:|---:|---:|
| Genome z ≥5 | 21 | 12 → 12 | 7 → 7 | 3 → 3 |
| Correct-parent spike PASS, broad | 279 | 278 → 278 | 264 → 265 | 262 → 263 |
| Correct-parent spike PASS, z ≥5 | 162 | 162 → 162 | 154 → 155 | 153 → 154 |

The fixed pairwise gate flagged 8/162 (4.94%) baseline z ≥5 spikes and 15/279 (5.38%) broad-profile spikes. The interval check retained one additional genuine transmission in each profile. At paternal 5%-target chr1:35,218,666 T>A the observed depths are 86 / 65 / 45 in child / father / mother. The normalized father-to-mother ratio of 1.433 has an interval of 0.982–2.091, and the father-to-child ratio of 0.759 is within bounds. Under `pairwise_ci` this site retains PASS and carries `PARENT_NORM_PAIR_OUTLIER`. That flag and `PARENT_NORM_DEPTH_OUTLIER` always describe the point estimates. The decision also uses the corresponding interval when an interval-aware mode is enabled. For the two paternal chr15 sites that pass normalized mean depth plus MAPQ 50, the father-to-child ratios are 1.756 (95% interval 1.267–2.435) at chr15:20,258,914 and 1.769 (1.287–2.432) at chr15:22,273,384. Both remain pairwise REVIEW under the interval-aware mode. These data measure gate sensitivity in a single trio and a regional spike-in design. [Parental shortlist and long-read results](../README.md)

From this directory, run `python3 audit.py --check` with Python 3.9+ and pysam to regenerate and compare all three deposited tables.
