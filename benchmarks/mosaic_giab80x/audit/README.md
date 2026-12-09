# Retrospective audit of the published 80× HG002 callset

The original run produced **1,414 parental PASS** and **1,126 child PASS** calls genome-wide. The published 42.2% child precision applies to 187 child calls. The 480 designed parental transmissions measure sensitivity at selected sites. This audit uses the archived calls to quantify the burden beyond those denominators and the trade-off from tightening read-support thresholds. [Original calls](../callset/GIAB.vcf.gz) · [Machine-readable audit](results.json)

## Child PASS filters

Precision counts exact matches to GIAB v1.1 among child PASS calls with observed child VAF 5–30% in the intersection of the GIAB regions and trio coverage mask. Recall uses all 85 reference alleles, irrespective of their observed VAF. We applied each rule to existing PASS calls without repeating discovery. The genome-wide column counts every surviving child PASS, including calls outside the benchmark. [Scoring flags for individual calls](../child/child_queries.tsv.gz)

| Additional requirement | Scored matches | Scored unmatched | Precision | PASS recall | Genome-wide child PASS |
|---|---:|---:|---:|---:|---:|
| Published rule | 79 | 108 | 42.2% | 79/85 | 1,126 |
| ≥5 child ALT fragments | 78 | 54 | 59.1% | 78/85 | 635 |
| Zero parental ALT fragments | 78 | 38 | 67.2% | 78/85 | 749 |
| Zero parental ALT and ≥5 child ALT | 77 | 16 | 82.8% | 77/85 | 450 |
| Zero parental ALT and ≥6 child ALT | 74 | 6 | 92.5% | 74/85 | 309 |

Exactly one parental ALT fragment was present in 70/108 unmatched and 1/79 matched scored calls. Across the genome, 491/1,126 child PASS calls had exactly four child ALT fragments. Of the 242 inside the GIAB regions, 55 had observed VAF below 5%, including 48 with exactly four ALT fragments. Among all 242, the exactly-four group included one truth allele and 102 unmatched calls. The exactly-five group included three truth alleles and 33 unmatched calls. [Results](results.json)

The remaining **884** child PASS calls lay outside the GIAB regions. Within the trio coverage mask their density was 46.5 times as high outside as inside those regions (884 calls across 192,184,258 bases versus 242 across 2,446,228,093 bases). The true allele count outside these regions is unknown. This concentration limits extrapolation of the measured precision to the whole genome. Each candidate rule was examined on HG002, so estimating its performance in other families needs independent data.

As a separate corroboration check, 20 of the 108 scored unmatched alleles appeared in at least one of the 14 external submissions retained after excluding unfiltered ITER Mutect2 and the 40× CMKC DRAGEN submission. Nine of those 20 matched an HG002 germline allele. Differences in depth, tissue material and submitted filters limit interpretation of absence from an external callset. [External allele overlap](../external/allele_overlap.tsv)

## Genome-wide parental burden

The VCF contains 793 paternal and 621 maternal PASS calls. Median VAF in the assigned parent was 25.9%, with only seven calls below 10%. Of the 1,414 calls, 1,034 (73.1%) were outside the GIAB child benchmark regions. Those regions characterize where the child was benchmarked. They provide no truth labels for either parent. [Counts by classification and region](../child/genome_wide_burdens.tsv)

We reconstructed the published caller’s one-sided heterozygous balance score from each assigned parent’s usable fragment depth `d` and ALT count `a`, using `(d / 2 − a) / sqrt(d × 0.25 × (1 + (d − 1) × 0.005))`. The original classifier allowed strict mosaic balance at z ≥ 3 or evidence that ALT occupied only part of a parental haplotype. Thus a PASS below z = 3 required the phasing route. Some higher-z calls may also have had phasing support.

| Parental balance score | PASS calls | Median parental depth | Median parental VAF | Parent depth >115 | In chr15 20–24 Mb |
|---|---:|---:|---:|---:|---:|
| z < 3 | 208 | 75 | 37.3% | 22 | 8 |
| 3 ≤ z < 4 | 901 | 64 | 26.0% | 78 | 26 |
| z ≥ 4 | 305 | 117 | 21.9% | 157 | 128 |

In the 4 Mb interval from BED start 20,000,000 to end 24,000,000 on chr15, there were 162 parental PASS calls overall, including 128 with z ≥ 4. A cluster of calls with high local depth warrants checking mapping ambiguity and copy number. Neither the balance score nor the clustering resolves the origin of an individual allele. Direct parental validation is needed to measure precision in this callset.

## What the parental spike-ins test

Of 24 ordinary inherited controls, 23 failed candidate selection and one was classified as inherited. Across the same eight edited regions, the callers also returned two parental PASS alleles and 49 parental REVIEW alleles outside the 600 designed alleles. Their true status is unknown. Counting only the 120 designed controls omits this background. [Allele-level spike outcomes](../parental/per_site.tsv) · [All calls in the eight regions](../parental/all_region_calls.tsv)

| Target parental VAF | Correct-parent PASS | z ≥ 4 alone | z ≥ 4 or original phase | z ≥ 5 alone | z ≥ 5 or original phase |
|---|---:|---:|---:|---:|---:|
| 2% | 6/96 | 6 | 6 | 6 | 6 |
| 5% | 56/96 | 56 | 56 | 56 | 56 |
| 10% | 89/96 | 89 | 89 | 87 | 88 |
| 20% | 92/96 | 70 | 76 | 26 | 45 |
| 35% | 36/96 | 1 | 29 | 0 | 28 |
| **All** | **279/480** | **222** | **256** | **175** | **223** |

At 35%, nine of 96 designed transmissions never entered the classifier, and 26 of 36 correct-parent PASS calls had z < 3 and required partial-haplotype evidence. Across all target VAFs, the z values alone establish lower bounds of 248 and 201 surviving PASS calls if the original phasing exception is retained at z ≥ 4 and z ≥ 5. To recover the exact counts we also extracted the carrier’s phase label for each correct-parent PASS from the original regional evidence. With the original phase test retained, 256 or 223 survive, respectively. These figures estimate filtering of existing calls. Altering discovery or phasing requires another benchmark. [Carrier phase for all 279 correct-parent PASS calls](spike_pass_phase.tsv)

From the repository root, run the following check with Python 3. It uses the packaged VCF and tables without downloading data or rerunning variant calling.

```bash
python3 benchmarks/mosaic_giab80x/audit/audit.py --check
```

To regenerate the supplemental phase table after reproducing the original eight-region spike-in run, pass its `classified` directory and compare the output with `spike_pass_phase.tsv`.

```bash
python3 benchmarks/mosaic_giab80x/audit/audit.py --extract-spike-phase "$SPIKE_RUN/classified"
```

## Audit a new genome-wide classification

Supply a three-sample GIAB VCF and the matching directory produced by `score_child.py`. This mode checks child PASS allele identities and counts against the fresh score tables, and reports the new child thresholds and parental burdens. The retrospective external comparison and regional spike-in labels belong to the archived experiment and run through the separate `--check` command above. [Paired whole-genome replays](../replays/README.md)

```bash
python3 benchmarks/mosaic_giab80x/audit/audit.py \
    --genome-callset "$run_dir/results/GIAB.vcf.gz" \
    --child-score-dir "$run_dir/results/child_score"
```
