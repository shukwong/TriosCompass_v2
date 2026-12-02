# SMaHT mtDNA sensitivity rerun: measured results

The corrected workflow recovered **92 of 112 truth SNVs as caller PASS**, up
from 63, with **9 benchmark false-positive SNVs**, up from 5. Recall increased
from 56.25% to 82.14%; precision decreased from 92.65% to 91.09%. All three
previously missing high-support variants now pass. No baseline PASS truth SNV
was lost. The nominal 0.5% group remains incompletely detected.

This is a development comparison on one six-donor mixture library. It does not
establish independent validation, clinical detection limits, trio inheritance
accuracy, or measured contamination, identity or haplogroup assays.

## Input and execution provenance

- Same original SMaHT HAPMAP6 source `SMAFIOVM3CI4`, sample `SMACUIX7SY21`.
- Same staged original reads, reference and v1.1.0 truth; fresh extraction emitted
  2,372,799 pairs, with R1/R2 checksums identical to baseline.
- Same unchanged evaluator and seven scoring tiers. Truth contains 112 evaluable
  SNVs and 8 supplementary exact-normalized indels. The published `chrM:3106
  CN>C` allele spanning rCRS N is explicitly excluded in both runs.
- Baseline documentation/source revision `9ca9d4e`; sensitivity code revision
  `4ab3875925ea967d6a6bf8e93ff7a1a90bda7db2`, branch `feat/mtdna-sensitivity`.
- Batch `37486791` on `cn0145` completed all five stages with exit 0 in 3h07m43s:
  caller, evaluator, mixture QC, independent audit and comparison. Requested
  resources were 2 CPUs/16 GB; scientific settings remained one caller thread
  and a 2,500 MB Java heap. Recorded peak batch RSS was approximately 4.32 GiB.
- Scientific sources/configuration were frozen and fingerprinted before running.
  Original baseline files and the original report ZIP remain unchanged. No GIAB
  analysis was repeated and no GitHub push was performed.

The new run root, with paths below relative to it, is:

```text
/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_sensitivity_20261201
```

## Evidenced correction

The old BQ30 measurement threshold was also passed to Mutect2 assembly. GATK
splits graph input at low-quality bases, so a strong base-level pileup need not
supply contiguous assembly support. At 8860, no ALT read supplied a continuous
25-base BQ30 segment spanning the site despite 17,146 ALT reads passing BQ30 at
that base. Matched calls changed only the assembly BQ argument and output paths:
BQ30 missed all three selected high-support targets, BQ10 recovered them, both
controls persisted, and paired activity-region maps were byte-identical.

The fix separates `assembly_min_baseq=10` from final `min_baseq=30`. It also
separates candidate `filter_min_allele_fraction=0` from final measured-VAF tiers
and unchanged biological reporting/eligibility thresholds. The low-level review
showed that the former hard 0.005 candidate floor rejected otherwise evaluable
candidates. NUMT, strand and orientation filters remain enabled. Both corrections
are included in the full rerun; its overall gain cannot be partitioned between
them from this one experiment. Explicit legacy configurations remain supported.

## Primary SNV comparison

TP/FP/FN are shown in that order. Every row retains all 112 truth SNVs as its
recall denominator; raising a query VAF threshold does not remove low-HL truth.

| Query tier | Before TP/FP/FN | After TP/FP/FN | Precision before → after | Recall before → after |
| --- | ---: | ---: | ---: | ---: |
| All discovered | 80/27/32 | 102/66/10 | 74.77% → 60.71% | 71.43% → 91.07% |
| Caller PASS | 63/5/49 | 92/9/20 | 92.65% → 91.09% | 56.25% → 82.14% |
| PASS, fragment VAF ≥0.5% | 63/4/49 | 91/7/21 | 94.03% → 92.86% | 56.25% → 81.25% |
| PASS, fragment VAF ≥1% | 63/4/49 | 87/6/25 | 94.03% → 93.55% | 56.25% → 77.68% |
| PASS, fragment VAF ≥3% | 44/2/68 | 60/3/52 | 95.65% → 95.24% | 39.29% → 53.57% |
| PASS, fragment VAF ≥5% | 37/1/75 | 53/2/59 | 97.37% → 96.36% | 33.04% → 47.32% |
| PASS, fragment VAF ≥10% | 33/1/79 | 48/2/64 | 97.06% → 96.00% | 29.46% → 42.86% |

Caller-PASS F1 increased from 0.7000 to 0.8638. At the same PASS plus measured
fragment VAF ≥0.5% tier, F1 increased from 0.7039 to 0.8667. The latter tier gives
28 additional truth SNVs and 3 additional false-positive SNVs. No previously
passing truth SNV was lost at either tier.

## High-support variants and low-level heteroplasmies

| Group | Before | After |
| --- | ---: | ---: |
| High-support targets 263 A>G, 8860 A>G, 11719 G>A, caller PASS | 0/3 | 3/3 |
| Nominal 0.5% truth SNVs, discovered | 8/12 | 8/12 |
| Nominal 0.5% truth SNVs, caller PASS | 0/12 | 4/12 |
| Nominal 0.5% truth SNVs, PASS and measured VAF ≥0.5% | 0/12 | 3/12 |
| Nominal 2% truth SNVs, discovered | 33/46 | 41/46 |
| Nominal 2% truth SNVs, caller PASS | 29/46 | 39/46 |

Final BQ30 fragment evidence for the three high-support targets is respectively
14,565/14,570, 17,204/17,207 and 33,441/34,631 ALT/total fragments. All three are
called and PASS; force-count support was never promoted into a call.

The unchanged count of eight discovered nominal 0.5% SNVs masks turnover:
5585 G>A, 5587 T>C and 12406 G>A disappeared from discovery. They were filtered
in baseline and did not contribute to baseline PASS. Four nominal 0.5% truth
SNVs remain absent from the updated candidate set, and four more are discovered
but filtered: three have `possible_numt` and one has
`possible_numt;strand_bias`. One of the four PASS calls has measured fragment
VAF below 0.5%. In the nominal 2% group, five remain undiscovered and two
(456 C>T and 489 T>C) have `strand_bias`. The retained NUMT and artifact filters
must not be reinterpreted as passing calls.

Nominal `HL` reflects mixture composition and donor assemblies, not independently
measured mitochondrial molecule fractions in this library. These group results
are not assay detection-limit estimates.

## False positives and regressions

There are five newly passing nontruth SNVs and one previously passing nontruth
SNV now filtered, producing the net increase from 5 to 9. The new PASS SNVs are:

| rCRS allele | Measured fragment VAF | ALT/total fragments | Retained at ≥0.5% |
| --- | ---: | ---: | --- |
| chrM:3976 T>C | 0.4026% | 141/35,025 | No |
| chrM:4357 T>C | 0.3216% | 121/37,619 | No |
| chrM:5532 G>A | 0.5341% | 191/35,761 | Yes |
| chrM:15150 G>A | 1.4345% | 511/35,621 | Yes |
| chrM:15622 T>C | 15.7437% | 5,001/31,765 | Yes |

The former PASS false positive `chrM:8255 G>A` now has
`base_qual;orientation;strand_bias`. Four other baseline PASS false positives
remain. These are false positives against the supplied truth, not independently
adjudicated sequencing artifacts. No specificity estimate is available from a
variant-only truth set.

Raw discovery is noisier: SNV false positives rose from 27 to 66, and discovery
precision fell from 74.77% to 60.71%. The three lost discovery truth SNVs above
are genuine regressions in candidate recovery even though no PASS truth call
was lost. The report's detailed recovered/lost-allele lists include **all variant
types**: 31 new PASS truth alleles comprise 29 SNVs and 2 indels; six newly passing
nontruth alleles comprise five SNVs and one indel.

## Supplementary indels

Exact normalized matching gives caller-PASS indels of 3 TP/0 FP/5 FN before and
5 TP/1 FP/3 FN after. At measured VAF ≥0.5%, the updated counts are 5 TP/0 FP/3 FN.
The new low-VAF nontruth indel is `chrM:302 A>AC` (7/12,322 fragments, 0.0568%).
All eight truth indels were discovered in the updated run, but eight nontruth
indels were also discovered. Equivalent multi-record haplotypes are not
reconciled and indel force counts remain exploratory; SNVs are the primary score.

## QC and validation

Final mean fragment depth changed only from 31,915.0139x to 31,915.0398x; median
34,937x, minimum 30x and ≥3,000x breadth 99.9819% were unchanged. Original-read
measurements were identical: sampled autosomal median 95x, mtCN estimate 693.70,
duplicate-flag fraction 30.3891%, soft-clipped-read fraction 2.9922%, and
2,372,799 retained pairs. These depth measurements do not establish callability
or a validated low-level detection limit.

Candidate QC rows increased from 113 to 184 across all variant types. The new
report retains coverage/strand/clipping/orientation and NUMT evidence. The audit
identified 35 possible-NUMT candidates; none was counted as PASS. Unperformed
contamination, identity and haplogroup assessments remain UNKNOWN. The baseline
GIAB QC and its independent 1,543-check audit are preserved unchanged.

The 22 caller tests and 16 workflow tests passed before launch. The independent
raw-VCF audit reconstructed candidate alleles and effective final-stage filters,
verified the fixed truth denominator and every reported score, and kept NUMT
candidates distinct from PASS. Coverage validation checked all 16,569 positional
rows and 220 nuclear windows; it did not recount BAM bases. Source/input checks
and the independent baseline comparison passed. No successful analyses or tests
were repeated merely for final reporting. The browser checks and root visual
review passed, including supplemental views of low-fraction/false-positive
tables, QC measurements and coverage plots.

## Deliverables and receipts

- `results/comparison_bundle/index.html`: before/after comparison with links to
  preserved baseline/GIAB QC, updated mixture QC, allele changes and metrics.
- `results/report/mtdna_qc.html`: updated standalone mixture QC and benchmark.
- `results/TriosCompass_mtDNA_sensitivity_comparison.zip`: portable offline
  bundle; extract the complete archive and open `index.html`.
- `validation/comparison/results/comparison.json` and `metrics.tsv`: exact scores.
- `validation/benchmark_audit/audit.json` and `coverage_audit.json`: independent
  audit receipts; `validation/final_integrity_review.json`: final provenance review.
- `report_execution.json` and `validation/final_report/`: data/browser/package
  checks, screenshots and final review receipts.

The ZIP contains 80 members; its manifest verifies 79 payload files. All 49
members of the preserved baseline ZIP are byte-identical under `baseline/`.
Archive SHA256:

```text
85041ca03b490a3c5e15e91c01fb2c9653d8b76062d24796945b7031f7265c7e
```

The final report uses measured values without changing thresholds to improve
scores. Remaining low-level misses, noisier discovery and extra PASS false
positives require further work and validation on independent material before
broader assay claims.
