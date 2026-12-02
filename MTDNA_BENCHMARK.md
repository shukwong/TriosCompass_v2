# SMaHT mitochondrial mixture benchmark

`workflow/scripts/benchmark_mtdna.py` evaluates the mtDNA **per-sample caller**
against the SMaHT six-cell-line HapMap mixture. The mixture is not a pedigree;
this benchmark does not establish the accuracy of child-only classification,
maternal transmission, or the blood-cohort biological QC gates.

The published GRCh38 v1.1.0 truth is available in the
[SMaHT HapMap mixture release](https://zenodo.org/records/19636324), within
`HapMapMixture_GRCh38.zip` as
`SMHTHAPMAP6_GRCh38_v1.1.0_somatic_benchmark_mito.vcf.gz`.
See [Kong et al., Cell Genomics](https://doi.org/10.1016/j.xgen.2026.101358).
Use the matching mixture sequencing data. The truth must not be used directly
against unmixed HG002/HG003/HG004 calls. Identify donors by verified sample and
assembly accessions; the release README contains erroneous demographic labels.

## Reference and truth checks

The evaluator verifies the 16,569-base rCRS reference and independently runs
`bcftools norm -m -any --check-ref e` on both truth and query alleles. It reads
`FORMAT/HL` (Number=A) from truth sample `HapMap_Mixture`. Missing heteroplasmy,
conflicting duplicate alleles, wrong contigs and reference mismatches are errors.
The truth VCF's missing FILTER (`.`) is accepted as supplied by its publisher;
it is not interpreted as a successful caller filter for a query.

The downloaded release has 121 biallelic records. Of these, **120 are evaluable
ACGT alleles: 112 SNVs and 8 indels**. The `chrM:3106 CN>C` deletion overlaps the
ambiguous rCRS base and is explicitly retained in the exclusion audit rather
than silently counted as a true/false call. Each output reports its own evaluated
and excluded counts.

```bash
python workflow/scripts/benchmark_mtdna.py inspect-truth \
  --truth-vcf /path/to/SMHTHAPMAP6_GRCh38_v1.1.0_somatic_benchmark_mito.vcf.gz \
  --reference /path/to/rcrs.fa --bcftools /path/to/bcftools \
  --output-dir /path/to/new/truth-audit
```

## Matching read data and calling

The initial validation selects paired Illumina NovaSeq X Plus WGS file
[SMAFIOVM3CI4](https://data.smaht.org/output-files/0b52825c-52b4-4bbe-84ee-0bedae93da84/).
The source BAM/CRAM read-group sample is `SMACUIX7SY21`; no sample rename is
needed. The metadata's official `open_data_url` points to the public
`smaht-open-data-public` S3 distribution. The portal download endpoint may require
login even when this public distribution is available.

Use the original indexed GRCh38 CRAM or a documented indexed subset containing
all chrM records and the same deterministic autosomal windows used by
`mtdna_reads.autosomal_windows`; retrieve mates as needed. Preserve the original
header and reference identity. A chrM-only BAM cannot provide the nuclear depth
required by the existing NUMT filter. Nuclear-window coverage from a subset must
never be described as measured whole-genome coverage.

Call the sample with `mtdna_call.py run` using the same scientific settings as
normal BAM-mode execution. Supply tool argv prefixes under `--settings-json`
when necessary; the pipeline configuration is documented in [MTDNA.md](MTDNA.md).
Keep a provenance JSON alongside the staged BAM:

```json
{
  "benchmark_sample": "SMaHT_HapMap6_mixture",
  "analysis_sample": "SMACUIX7SY21",
  "analysis_bam": "/path/to/SMAFIOVM3CI4.mt_qc.bam",
  "source_accession": "SMAFIOVM3CI4",
  "source_url": "https://smaht-open-data-public.s3.amazonaws.com/smaht-production/wfoutput/0b52825c-52b4-4bbe-84ee-0bedae93da84/SMAFIOVM3CI4.cram"
}
```

Record retrieval commands, reference checks, source metadata, intervals and
checksums separately. Provenance is an auditable assertion of input identity;
the five fields above alone do not prove sample identity.

```bash
python workflow/scripts/benchmark_mtdna.py evaluate \
  --truth-vcf /path/to/SMHTHAPMAP6_GRCh38_v1.1.0_somatic_benchmark_mito.vcf.gz \
  --reference /path/to/calling/SMACUIX7SY21/rcrs.fa \
  --call-manifest /path/to/calling/SMACUIX7SY21/call.json \
  --input-provenance /path/to/input_provenance.json \
  --bcftools /path/to/bcftools --output-dir /path/to/new/benchmark
```

Output directories must be new or empty. The evaluator refuses an incomplete
caller run or an input BAM whose size/mtime differs from the calling manifest.

## Metrics and interpretation

Outputs include `benchmark.json`, normalized truth/query VCFs,
`force_counts.tsv`, `alleles.tsv`, and normalization logs. Scores include TP,
FP, FN, precision, recall, F1 and nominal binomial confidence intervals for:

- All discovered candidates, including caller-filtered records.
- Caller PASS alleles, preferring the self-reference stage where available.
- Caller PASS alleles with measured VAF at least 0.5%, 1%, 3%, 5% and 10%.

Recall denominators retain all evaluable truth alleles, including low-depth
sites and loci excluded from biological trio endpoints. Additional strata use
the truth's nominal HL. Missing calls are not dropped from the denominator.
Truth-only alleles are force-counted for VAF/coverage diagnostics, but measured
support never turns them into discovered calls. A variant-only truth VCF does
not establish a true-negative count or specificity.

SNVs are the primary score. Indels are supplementary exact-normalized-allele
comparisons: these do not resolve equivalent multi-record haplotypes, and the
workflow's indel force counts remain exploratory. MNVs are reported separately.
Published `HL` is based on mixture composition and donor assemblies; it is not
an independently measured molecular fraction for every sequenced library.
Reported VAF bias/absolute error against it is therefore descriptive, especially
when donor mtDNA copy numbers differ. Confidence intervals do not model
correlation among variants or uncertainty in the truth set.

## Expanded QC report

Compute QC from each completed caller manifest using `mtdna_qc.py`, then render
`mtdna_qc_report.py --qc-jsons ... --benchmark-json /path/to/benchmark.json
--output-prefix /path/to/report`. This supports a mixture sample without a
fabricated family. Optional family summaries overlay the existing biological
eligibility gates for actual trios. The standalone HTML links per-base coverage,
per-allele evidence and the benchmark audit; companion TSV and MultiQC JSON
retain the measurements and explicitly unavailable assessments.

## Measured run: 1–2 December 2026 (UTC)

The matching `SMAFIOVM3CI4` library, sample `SMACUIX7SY21`, completed calling,
benchmark evaluation and QC with scientific source revision `6cf2dd0` and the
source hashes preserved in the run receipts. **Sensitivity remains limited in
this run:** the caller-PASS SNV tier recovered 63 of 112 truth SNVs. High mtDNA
coverage did not establish empirical callability.

The persistent run directory is:

```text
/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_20261201
```

Paths below are relative to that directory. The input subset contains all chrM
records plus 220 deterministic autosomal windows, with matching sample and
reference provenance. Extraction retained 2,372,799 complete read pairs; there
were no ambiguous, orphan or missing-sequence/quality pairs among the extracted
pair groups. This is one mixture library, without technical replicates.

### Primary SNV results

All rows retain the same denominator of 112 evaluable truth SNVs. VAF thresholds
use the workflow's measured fragment counts, independently of the truth's
nominal `HL`.

| Query tier | TP | FP | FN | Precision | Recall | F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All discovered SNVs | 80 | 27 | 32 | 74.77% | 71.43% | 0.7306 |
| Caller PASS | 63 | 5 | 49 | 92.65% | 56.25% | 0.7000 |
| PASS, measured VAF ≥0.5% | 63 | 4 | 49 | 94.03% | 56.25% | 0.7039 |
| PASS, measured VAF ≥1% | 63 | 4 | 49 | 94.03% | 56.25% | 0.7039 |
| PASS, measured VAF ≥3% | 44 | 2 | 68 | 95.65% | 39.29% | 0.5570 |
| PASS, measured VAF ≥5% | 37 | 1 | 75 | 97.37% | 33.04% | 0.4933 |
| PASS, measured VAF ≥10% | 33 | 1 | 79 | 97.06% | 29.46% | 0.4521 |

For PASS with measured VAF ≥0.5%, the nominal 95% binomial intervals are
85.41–98.35% for precision and 46.56–65.61% for recall. These intervals do not
account for correlated sites or uncertainty in the truth set. Increasing the
query VAF threshold does not remove lower-HL truth variants from the recall
denominator, so these rows are not threshold-specific assay sensitivity claims.

Of the 49 caller-PASS SNV false negatives, 32 were absent from the discovered
candidate set and 17 were discovered but filtered. Recorded annotations for
those 17 were `strand_bias` alone (8),
`low_allele_frac;possible_numt;strand_bias` (7), `possible_numt` alone (1), and
`low_allele_frac;possible_numt` (1). All 12 truth SNVs in the nominal 0.5–<1% HL
stratum had nominal HL 0.5%: eight were discovered and none passed. The separate
nominal 1–<3% **SNV** stratum had 46 truth variants, 33 discovered and 29 PASS;
`benchmark.json` also supplies strata across all variant types, with different
denominators. These are nominal mixture strata, not measured molecular VAF bins.

The five caller-PASS SNVs absent from the supplied truth were:

| rCRS allele | Measured VAF | Fragment DP | ALT fragments |
| --- | ---: | ---: | ---: |
| chrM:8255 G>A | 0.299% | 4,355 | 13 |
| chrM:9342 G>A | 23.474% | 29,526 | 6,931 |
| chrM:10092 C>T | 1.868% | 25,964 | 485 |
| chrM:12731 T>C | 1.242% | 37,769 | 469 |
| chrM:16162 A>G | 4.053% | 37,283 | 1,511 |

The additional measured-VAF ≥0.5% requirement removes chrM:8255 G>A. These are
benchmark false positives, not independently adjudicated sequencing artifacts.
Three high-support truth SNVs were also absent from discovery:

| rCRS truth allele | Diagnostic ALT fragments / fragment DP | Measured VAF |
| --- | ---: | ---: |
| chrM:263 A>G | 14,557 / 14,564 | 99.95% |
| chrM:8860 A>G | 17,146 / 17,151 | 99.97% |
| chrM:11719 G>A | 33,422 / 34,613 | 96.56% |

Independent tracing found these alleles absent already in the raw Mutect2 VCFs
from both first-reference and self-reference passes. They were not dropped by
candidate postprocessing, and none was an applied self-reference substitution.
This was a discovery/emission problem in the measured baseline. The subsequent
[controlled sensitivity investigation](MTDNA_SENSITIVITY_RESULTS.md) traced the
three high-support misses to assembly quality filtering and recovered them.
Sensitivity loss cannot therefore be attributed solely to low nominal mixture
fractions. Forced support was not promoted into a call or used
to repair the score.

### Supplementary indel results

Exact independently normalized indel matching gave 4 TP, 2 FP and 4 FN among
all discovered indels (66.67% precision, 50.00% recall). Caller PASS gave 3 TP,
0 FP and 5 FN (100% precision, 37.50% recall); only three PASS indels contribute
to that precision estimate. All measured-VAF PASS thresholds retained those
same three indels. Equivalent multi-record haplotypes were not reconciled, and
indel force counts remain exploratory. The ambiguous-reference `chrM:3106 CN>C`
truth allele was excluded explicitly; eight other truth indels were evaluated.
There were no evaluable truth or query MNVs.

### Measured technical QC

Final depth counts eligible fragments at A/C/G/T reference bases with MQ ≥20
and BQ ≥30, deduplicating agreeing overlapping mates and excluding disagreements.
The 16,568-base denominator includes zero-depth usable bases and excludes the
single ambiguous rCRS base. Standard and shifted alignments each contribute
only their owned regions.

| Mixture measurement | Result |
| --- | ---: |
| Final fragment mean / median / minimum depth | 31,915.01 / 34,937 / 30 |
| Final fragment depth p10 / p90 | 20,699.5 / 38,649.3 |
| Final fragment depth CV | 0.2325 |
| Breadth at ≥100 / ≥500 / ≥1,000 / ≥3,000 fragments | 99.9940% / 99.9879% / 99.9819% / 99.9819% |
| Control-region / noncontrol mean-depth ratio | 0.8757 |
| Circular-junction / genome mean-depth ratio | 0.8269 |
| Original chrM read mean depth | 32,950.93 |
| Original sampled autosomal median read depth | 95 |
| mtCN estimate from original read depths | 693.70 |
| Original chrM duplicate-flag fraction | 30.3891% |
| Extraction retention: 2 × emitted pairs / original chrM records | 68.7792% |
| Original chrM nuclear-mate fraction | 0.4185% |
| Original primary-read mean MQ / mean BQ | 56.75 / 29.49 |
| Original primary reads with soft clipping | 2.9922% |
| Original proper-pair read1 median insert size | 373 bp |
| Disagreements / overlapping eligible base-observation events | 0.00987% |

Original-read MQ/BQ/clipping summaries include duplicates and are not restricted
to bases passing the final depth filters. Original read depth counts overlapping
mates separately; it is distinct from final fragment depth. The nuclear depth
is a sampled-window estimate, not a whole-genome median. The junction ratio uses
rCRS positions 1–100 and 16470–16569. The three usable bases below 3,000 fragments
were positions 315 (325), 3106 (30) and 8856 (820).

Contamination, identity, haplogroup assignment, reviewed NUMT status, cohort
background, recurrence, replicate reproducibility and empirical callability
remain `UNKNOWN`. The
reported depth-only binomial sampling probabilities are model calculations,
not an experimentally validated detection limit. This single cell-line mixture
run does not establish trio inheritance accuracy, a clinical LoD or assay
validation; elevated cell-line mtCN is not itself a technical failure.

The same QC implementation also completed on the existing GIAB trio alignments:
final fragment mean depths were 34,980.10 (HG002), 29,498.61 (HG003) and 28,700.97
(HG004). The independent GIAB comparison passed 1,543 checks against historical
family-union SNV evidence and independently recomputed summary metrics. That
comparison validates consistency of the new QC measurements; it does not supply
an mtDNA truth set for these GIAB samples.

### Reproducibility, audits and recovery

`results/benchmark/benchmark.json` contains all counts, confidence intervals,
normalization commands and hashed input/output identities.
`results/benchmark/alleles.tsv` and `force_counts.tsv` retain allele-level score
membership and diagnostic counts. Mixture QC is in
`results/qc/smaht/SMACUIX7SY21.{json,coverage.tsv,variants.tsv}`; the variants table
includes strand counts and allele-specific quality, read-position, clipping and
orientation summaries.

`validation/benchmark_audit/audit.json` passed an independent reconstruction of
113 normalized candidate alleles from the four first/self standard/shifted VCFs
and reproduced the benchmark counts without importing the evaluator or caller
modules. Its coverage audit checked all 16,569 positions and circular ownership;
it did not recount BAM bases. `validation/results_review.json` records the
independent review of tier counts, false negatives and low-HL strata.
`validation/high_support_miss_trace.json` preserves the raw/source VCF checks,
rotated coordinates and ALT/depth evidence for the three high-support misses.
The GIAB comparison receipt is
`validation/giab80x_qc_independent_validation.json`.

The first attempt was killed by Slurm/cgroup memory limits during the first
standard Mutect2 command. Recovery used a separate 16 GB, two-CPU batch allocation
(job `37466584`, host `cn4400`, requested wall time 03:59:00). Caller threads
remained 1 and Java heap remained 2,500 MB; MQ/BQ, VAF thresholds, reference,
input reads and all other calling settings were unchanged. The completed
extraction and five successful reference/alignment/index commands were reused
only after checksums and pair validation passed. The failed attempt's manifests,
logs and partial outputs were retained in `attempts/attempt1_oom/`. The recovery
receipt records original command timestamps/durations, exact reused commands
and successful post-run integrity checks; 16 mocked recovery tests passed.

The resumed caller, evaluator and mixture QC all exited zero; the batch analysis
ran from 2026-12-01 21:44:15 to 2026-12-02 00:30:58 UTC (about 2 h 47 min).
`execution.json` records their exact argument vectors, tools, settings, times
and log paths. `validation/recovery1/resume_argv.json` preserves the one-use
recovery invocation; it must not be replayed over a completed run. For an
independent evaluator rerun, use the `evaluate` command above with these saved
inputs and a new output directory. Recomputing QC likewise requires a new output
prefix. Analysis/audit completion here is separate from downstream report
rendering and package validation.

## Completed sensitivity rerun

The follow-up correction and full rerun improved caller-PASS SNV recovery from
63/112 to 92/112, with false positives increasing from 5 to 9. All three
high-support misses now pass. Nominal 0.5% recovery improved from 0/12 to 4/12
PASS, while important low-level and discovery limitations remain. See
[measured before/after results](MTDNA_SENSITIVITY_RESULTS.md) for identical-tier
comparisons, false positives, regressions, QC, provenance and report locations.


## Remaining low-level misses and false-positive review

The December 2, 2026 investigation retained the completed sensitivity run and its settings. Pooling the saved mitochondrial calls for artifact filtering changed no scoring tier: caller-PASS SNVs remain 92 TP / 9 FP / 20 FN, with 4/12 nominal 0.5% truth SNVs passing. The five newer nontruth calls remain benchmark false positives; their observed ALT support was already present before mtDNA remapping.

QC now adds a BQ20-versus-final-cutoff comparison for existing candidate alleles, including reference/alternate strand support, VAF differences and support ratios. These are measurement diagnostics and do not change caller filters or reporting gates. Holding caller PASS fixed, BQ20 measurements at the 0.5% reporting gate gain one truth allele and two nontruth alleles; precision declines from 92.86% to 91.09%. No scientific threshold change was selected.

See [MTDNA_REFINEMENT_RESULTS.md](MTDNA_REFINEMENT_RESULTS.md) for the measured comparisons, remaining causes and uncertainties, validation, preserved reports and portable archive. All 31 focused QC/report tests passed, and the 184-candidate refresh preserves all 5,520 prior QC fields.
