# Mitochondrial trio evidence analysis

For the design, flowchart, tools and a guide to the validation results, start with the [reviewer overview](MTDNA_OVERVIEW.md).

The optional `mtdna` module analyzes the pedigree-defined father, mother and child.
It can process indexed BAM/CRAM files (`mode: bam`) or consume prepared allele
evidence (`mode: evidence`, the backward-compatible default). Both routes produce
family VCF/TSV evidence, sample QC, cohort summaries and MultiQC custom content.
The module is disabled by default.

The implementation follows the supplied *TriosCompass mtDNA trio module design*
(10 November 2026), with the implemented boundaries below. A child-only finding
in blood can be germline or somatic; the output does not establish its origin or
provide a clinical interpretation.

## Process BAM/CRAM inputs

BAM mode uses the workflow's existing effective sample alignments: supplied
BAM/CRAM files, read-group-corrected BAMs when `bam_input.reset_RG` is enabled, or
BAMs produced from FASTQs. The source files must be indexed, the sample's `@RG/SM`
identity must match the sample sheet/PED, and the supplied whole-genome reference
must match the alignments. Its `chrM` (or explicitly selected `MT`) must be rCRS;
legacy hg19 mitochondrial coordinates cannot be relabeled into this mode.

The environment pins GATK 4.3.0.0. The old `--autosomal-coverage` option of
`FilterMutectCalls` was retired in GATK 4.1.7; this module does not pass
that obsolete option ([Broad's version clarification](https://gatk.broadinstitute.org/hc/en-us/community/posts/360077083311-Mitochondrial-analysis-FilterMutectCalls-autosomal-coverage-is-not-an-option)).
Retained nuclear-mate evidence and copy-number estimates support NUMT review;
they do not by themselves constitute a validated clean NUMT assessment.

The per-sample stage:

1. Uses indexed extraction to retain complete primary, nonduplicate read pairs
   whose two mates map to the mitochondrial contig. Mitochondrial reads with
   nuclear mates are retained separately for NUMT review. Incomplete or ambiguous
   pairs are counted in extraction diagnostics rather than supplied as invented
   mates. Pair grouping uses a disk-backed lexicographic name sort with a
   128 MiB sort buffer; it does not retain the entire sample in memory. Temporary
   BAMs stay within the sample output directory and are removed after extraction.
2. Aligns paired reads against rCRS and an 8,000-base rotated reference, calls
   with Mutect2 mitochondrial mode, and applies FilterMutectCalls. Standard and
   rotated calls are restricted to the non-control and control regions
   respectively (`chrM:577-16023` and rotated `chrM:8024-9145`), with
   shifted coordinates returned to rCRS and source calls retained. The caller
   learns read-orientation artifact priors and applies the separate GATK
   `NuMTFilterTool` with the estimated autosomal coverage.
   Assembly uses `assembly_min_baseq: 10`; final fragment counts and coverage QC
   use the separate `min_baseq: 30`. Caller-quality filtering uses
   `filter_min_allele_fraction: 0`, with NUMT, strand and orientation filters
   still applied. Quantitative biological tiers are applied downstream.
3. By default builds a sample reference from passing near-homoplasmic SNVs and
   repeats alignment/calling on that sequence and its rotation. This reference
   keeps the rCRS length and coordinates. Indels are **not** inserted into the
   self-reference: indel-aware reference construction and coordinate liftover
   remain later work.
4. Combines candidates across all family members and counts every candidate in
   every member's final alignments with fixed mapping/base quality filters and
   fragment-aware overlap handling. Missing support is measured, not inferred
   from a singleton VCF. Sequence indels use exploratory read-span evidence and
   remain excluded from the SNV endpoint; these counts are not a replacement for
   assembly-based indel force-genotype confidence.

Original-alignment mitochondrial depth and a deterministic sample of autosomal
windows provide a matched-filter mtCN estimate. The nuclear denominator is a
**sampled autosomal median**, not an exact whole-genome coverage statistic; the
selected windows and usable bases are recorded. Final alignment/calling and
extraction artifacts remain under the sample's calling directory for review.

BAM mode does not manufacture a cohort background model from a single trio or
mark unperformed contamination/NUMT/identity reviews as clean. Its generated QC
and annotation tables preserve unavailable evidence as unknown. Without the
independent background and QC evidence required by the analysis contract,
qualified child-only endpoints remain unavailable even when raw variants have
clear read support. Use imported-evidence mode after any external QC review or
calibration to supply those reviewed assessments explicitly.

### BAM-mode configuration

```yaml
mtdna:
  enable: true
  mode: bam
  background: ''  # independently fitted family-excluded models, if available
  calling:
    contig: chrM
    shift: 8000
    threads: 2
    java_heap_mb: 3000
    min_mapq: 20
    min_baseq: 30
    assembly_min_baseq: 10
    autosomal_windows: 10
    autosomal_window_size: 1000
    self_reference: true
    filter_min_allele_fraction: 0
  mem_mb: 6000
  runtime_minutes: 240
```

Omit `counts` and `sample_qc` in BAM mode: they are generated per family. All
calling options above have these defaults; the implemented control-region split
requires `shift: 8000`. Snakemake's effective thread count,
including any reduction by `--cores`, is passed to the caller. The Java heap must
be smaller than the rule memory allocation. Resource defaults are 6,000 MB and
240 minutes in BAM mode, versus 2,000 MB and 60 minutes in evidence mode.

The two base-quality settings have different purposes. `assembly_min_baseq`
controls Mutect2's `--min-base-quality-score`, including the bases available for
local assembly; its default 10 matches the pinned GATK 4.3.0.0
[assembly argument](https://github.com/broadinstitute/gatk/blob/4.3.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/haplotypecaller/AssemblyBasedCallerArgumentCollection.java).
`min_baseq` still controls extraction coverage estimates, final fragment evidence
and QC. Both accept integers from 0 through 93. Keeping the assembly cutoff
separate prevents a strict evidence-counting threshold from also restricting
haplotype reconstruction.

`filter_min_allele_fraction` is a hard cutoff on GATK's likelihood-derived
`FORMAT/AF`, which can differ from the final fragment VAF. It accepts finite
fractions from zero up to, but excluding, 0.95. Its default zero matches GATK's
default and the initial filter in the pinned
[mitochondrial workflow](https://github.com/broadinstitute/gatk/blob/4.3.0.0/scripts/mitochondria_m2_wdl/AlignAndCall.wdl).
It does not change `mtdna.thresholds.discovery_vaf: 0.005`, the reportable or
child-only thresholds, or the independent QC requirements. A caller-quality
passing candidate below the final measured 0.5% tier remains below that tier.
These settings distinguish stages of the method; they are not thresholds fitted
to individual benchmark truth alleles, and do not establish a validated detection
limit.

Explicit `mtdna.calling.discovery_vaf` values remain supported as a deprecated
alias for `filter_min_allele_fraction`, preserving their historical strict range
`0 < value < 0.95` and their filtering value. If both names are supplied they
must be valid and exactly equal; conflicting settings are rejected. New call
manifests record the canonical name. Historical manifests are interpreted using
their original effective assembly and AF settings when comparing family inputs.
To reproduce the former calling defaults, explicitly set
`assembly_min_baseq: 30` and `filter_min_allele_fraction: 0.005` in a new output
directory. Existing baseline calls and benchmark reports retain their recorded
settings and results; the changed defaults do not revise them retroactively.

With a suitable Conda environment or container, run just this module with the
`mtdna_all` target shown below. A complete strict-mode `containers.mtdna` image
must provide the Python dependencies plus BWA, samtools, bcftools and GATK.
In non-strict execution only, `mtdna.calling.commands` can map those four tool
names to explicit argv prefixes, for example `gatk: ["/path/to/gatk"]`. Prefixes
are argument lists, not shell strings. Strict container mode requires the native
commands `["bwa"]`, `["samtools"]`, `["bcftools"]` and `["gatk"]` inside that image;
nested container launch prefixes are rejected.

## Read and coverage QC reports

BAM mode now runs `mtdna_sample_read_qc` after each completed sample call. It
reads the final standard and shifted alignments and combines their owned rCRS
regions exactly once. It does not repeat alignment or calling. The
`mtdna_qc_report` rule produces a standalone HTML report, a flat TSV, provenance,
and a second MultiQC custom-content table. These outputs are included in
`mtdna_all` and the normal MultiQC input list.

The report distinguishes original-alignment read coverage from final usable
fragment coverage. It includes mean, median, minimum and percentile depth,
coverage breadth at 100/500/1,000/3,000 fragments, depth variation, control-region
and circular-junction coverage ratios, mtCN, extraction retention, duplicate and
nuclear-mate fractions, mapping/base-quality summaries, soft clipping, template
length and overlapping-mate disagreements. Per-allele TSVs retain strand counts,
VAF, strand-bias statistics, REF/ALT quality and read-position summaries,
clipping and read-orientation counts. Sequence-indel evidence remains exploratory.

Coverage breadth and nominal binomial sampling power do **not** establish a
validated detection limit or callable genome. The nominal support calculations
assume independent fragments, a fixed true VAF and no sequencing/mapping error;
they do not model caller filtering, strand balance, NUMTs or contamination.
Unperformed contamination, identity, haplogroup, NUMT, background, recurrence and
replicate assessments remain `UNKNOWN`. No new technical pass/fail thresholds are
assigned. A single haplogroup interpretation is unsuitable for the six-donor
SMaHT mixture; the report does not perform haplogroup assignment.
Existing family eligibility and its reasons are shown separately and are not
changed by these reports. In particular, mtCN above 500 can reflect cell-line
origin and does not alone establish a technical sequencing failure.

Evidence mode produces the same report layout using its family summaries; final
alignment metrics and coverage tracks remain unavailable. Explicitly reviewed
contamination/identity statuses supplied through imported evidence are retained.
Raw counts and technical QC never manufacture those independent assessments.

To add QC to saved calls without rerunning the caller:

```bash
python workflow/scripts/mtdna_qc.py \
  --manifest /path/to/calling/SAMPLE/call.json --output-prefix qc/SAMPLE
python workflow/scripts/mtdna_qc_report.py \
  --qc-jsons qc/SAMPLE.json --output-prefix qc/report
```

For a family report, also pass `--family-summaries FAMILY.summary.json` to the
report helper. A sample-only report is valid for a mixture benchmark and does not
require an invented pedigree. Optionally pass `--benchmark-json benchmark.json`
to display a completed SMaHT per-sample benchmark, including explicit truth
exclusions, selection tiers and exact normalized-allele metrics. A failed or
truth-inspection-only receipt is labelled as an unavailable read benchmark.
The helper preserves nominal mixture VAF limitations and does not claim
trio-classification accuracy. The per-sample QC helper refuses existing output
files; use a new output prefix for another run.

## Prepare imported evidence

Use rCRS coordinates (16,569 bases; GRCh38 chrM or b37 MT) and one consistent,
normalized representation of each sequence allele. Do not mix `chrM` and `MT`
within a trio. UCSC hg19 chrM is a different
sequence and cannot be relabeled into rCRS. Lift shifted/self-reference calls back
to rCRS and normalize indels before preparing the tables. The module validates
coordinates and count structure; it cannot verify reference identity or how the
upstream reads were processed from a TSV alone.

For each family, form the union of candidate alleles from all three members and
any relevant cohort candidates. Force-count every allele in every family member,
even if the singleton caller has no variant record for that member. Suggested
upstream read filters from the design are MAPQ >=20, base quality >=30 and
excluded duplicates. Preserve strand counts and count overlapping read pairs
consistently. Supply indel counts from an allele-aware force caller. An absent row
or zero depth is unresolved evidence, never maternal absence.

### Counts TSV

Use a tab-separated header and one row per sample and normalized allele:

```text
sample  chrom  pos  ref  alt  depth  ref_forward  ref_reverse  alt_forward  alt_reverse  filter  numt_status  recurrence_status
```

The displayed spaces separate column names; the actual file uses tabs. `pos` is
one-based. Counts are nonnegative integers; `depth` is total usable coverage and
may include reads supporting other alleles. REF plus this ALT must not exceed
`depth`. Multi-allelic sites therefore need a separate row for each ALT and a
consistent total depth and reference strand counts. The sum of distinct SNV
ALT counts plus reference counts must also fit within that depth. `filter` reports the upstream caller/read-quality review;
`numt_status` and `recurrence_status` report allele-specific NUMT and recurrence
review. `filter` must equal `PASS` to pass; upstream named failure filters are
retained. For `numt_status` and `recurrence_status`, use `PASS`, `FAIL` or
`UNKNOWN`; an omitted review column is unknown.
Never label an unperformed review `PASS` to obtain an endpoint.

Explicit uppercase sequence alleles are accepted, including MNVs; symbolic and
breakend alleles are rejected. Indels and MNVs remain separate review records and
do not enter the initial SNV endpoint or informative-site summaries.

The table may contain multiple families. Sample IDs must match the PED exactly.
The PED determines biological roles; row order in either input does not.

### Import measured VCF fields

The companion helper converts normalized force-genotyping VCFs with explicit
`FORMAT/DP`, `AD`, `ADF` and `ADR` measurements into the counts table. The
allele-indexed field ordering follows the [VCF 4.3 specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf):

```bash
python workflow/scripts/mtdna_evidence.py import-vcf \
  --vcf family.force_counts.vcf.gz --output mtdna.force_counts.tsv --contig chrM
```

Repeat `--vcf` for multiple inputs. Import totals and omitted sample-record counts
are printed as JSON to stderr. Every record must use the requested contig.
The importer expands multi-allelic sites, requires `AD = ADF + ADR` for every
allele, and rejects conflicting duplicate measurements. Missing count fields
omit that sample/record; a missing genotype does not erase explicit measured
counts. It never fills in a reference call from a missing record. VCF site FILTER
and sample FT are preserved in `filter`; unperformed NUMT and recurrence reviews
remain `UNKNOWN` for subsequent review. This conversion does not force-genotype
reads or complete a sparse singleton VCF.

### Sample QC TSV

```text
sample  mt_mean_depth  autosomal_median_depth  contamination_mt  contamination_nuclear  contamination_status  identity_status
```

The module computes `mtCN = 2 * mt_mean_depth / autosomal_median_depth`. Supply
these depth estimates under comparable read filters, using appropriate usable
regions. In deletion carriers, depth estimates need upstream handling of deleted
segments. Contamination values are fractions, not percentages: `0.01` means 1%.
Unknown measurements (`NA`, `.`, or empty numeric fields) cannot pass sample QC.
Every trio member must have a sample QC row; a missing row is an input error. `contamination_status` records the
combined review, including haplocheck, nuclear contamination and family-informed
contamination evidence. `identity_status` records the nuclear/sample-identity and
mother-child mitochondrial identity review. Both use `PASS`, `FAIL` or `UNKNOWN`.
The program consumes these assessments; it does not run those assays or QC tools.

### Background TSV (optional)

```text
family  chrom  pos  ref  alt  error_rate  overdispersion  n_controls  model_status
```

Provide one model for each family and allele. `error_rate` is the background
allele probability and `overdispersion` is the beta-binomial intraclass
correlation; zero overdispersion uses the binomial limit. The beta-binomial tail
uses [SciPy's beta-binomial distribution](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.betabinom.html)
with concentration `(1 - overdispersion) / overdispersion`, alpha equal to
`error_rate * concentration`, and beta equal to `(1 - error_rate) * concentration`. `n_controls` counts
unrelated usable controls. `model_status` is `PASS`, `FAIL` or `UNKNOWN`.

The upstream model must exclude the family, its relatives and confident carriers
of the tested allele, and must use the same evidence filters. `PASS` asserts
that this model has been fitted and reviewed under that contract. The table does
not prove the controls are unrelated; retain fitting provenance separately.
The module does not fit a cohort error model in this implementation. Missing or
insufficient background evidence leaves classifications under review and prevents
qualified child-only endpoints; it is never interpreted as a zero error rate.

## Configure and run

Retain the workflow's sample PEP, reference and PED configuration, then add:

```yaml
mtdna:
  enable: true
  mode: evidence
  counts: /path/to/mtdna.force_counts.tsv
  sample_qc: /path/to/mtdna.sample_qc.tsv
  background: /path/to/mtdna.background.tsv  # '' if unavailable
  thresholds: {}
  mem_mb: 2000
  runtime_minutes: 60
```

All paths are relative to the run directory unless absolute. Evidence mode uses
these tables and PED files; the existing workflow still parses its PEP and
reference configuration. BAM mode adds the effective alignment/reference inputs. Run just the evidence module with:

```bash
snakemake --snakefile /path/to/TriosCompass_v2/workflow/Snakefile \
  --configfile /path/to/run.yaml --cores 2 --use-conda mtdna_all
```

For a dry run, append `--dry-run`. Without an explicit target, `all` retains the
nuclear workflow and additionally includes enabled mtDNA outputs. If MultiQC is
enabled, its normal target receives the mtDNA custom-content JSON. `mtdna_all`
produces that JSON without running the combined MultiQC report or nuclear callers.

`workflow/envs/mtdna.yaml` pins the Python/statistical, read-processing and calling
dependencies. In container-only mode, supply `containers.mtdna` with an image
containing those dependencies and use the existing container profile/arguments;
Conda is disabled in that mode. There is no unverified default mtDNA image.

The helper can also run independently of Snakemake:

```bash
python workflow/scripts/mtdna.py analyze \
  --ped family.ped --family FAMILY --counts mtdna.force_counts.tsv \
  --sample-qc mtdna.sample_qc.tsv --background mtdna.background.tsv \
  --settings-json '{}' --output-prefix results/FAMILY
python workflow/scripts/mtdna.py aggregate \
  --summaries results/FAMILY.summary.json --output-prefix results/mtdna
```

## Thresholds and interpretation

Override values under `mtdna.thresholds`; misspelled options are errors. The
defaults implement the design's proposed research thresholds, which still need
validation against the intended sample preparation and sequencing protocol.

| Option | Default | Meaning |
| --- | ---: | --- |
| `discovery_vaf` | 0.005 | Internal candidate tier |
| `reportable_vaf` | 0.01 | Reportable heteroplasmy tier with appropriate QC |
| `denovo_vaf` | 0.03 | Child-only candidate threshold |
| `maternal_max_vaf` | 0.003 | Strict upper limit for maternal one-sided 95% bound |
| `homoplasmy_vaf` | 0.95 | Near-homoplasmy threshold |
| `transmission_min_vaf` | 0.03 | Lower maternal informative-frequency bound |
| `transmission_max_vaf` | 0.97 | Upper maternal informative-frequency bound |
| `min_mtcn` / `max_mtcn` | 50 / 500 | Sample mtCN window |
| `reportable_min_mtcn` | 100 | Minimum mtCN for the 1% reporting tier |
| `max_contamination` | 0.02 | Maximum contamination fraction |
| `min_depth` | 100 | Minimum evidence depth; maternal bound is stricter |
| `min_controls` | 20 | Minimum unrelated controls for an accepted model |
| `presence_alpha` | 0.000001 | Background-model presence-test threshold |
| `background_alpha` | 0.01 | Background-consistency threshold |

A missing singleton call is not evidence of absence. The maternal upper bound is
a one-sided exact binomial (Clopper–Pearson) 95% interval, calculated from observed
ALT counts and depth and compared strictly with 0.003. It is not error-corrected
and does not incorporate background-model overdispersion; the background
presence/consistency tests are calculated separately.
Even zero ALT reads at shallow coverage cannot satisfy this requirement. Presence
in the child additionally needs both ALT strands, appropriate background support,
and explicit upstream sample and allele QC. Outputs retain uncertain/filtered
alleles for review rather than silently removing them. The fixed 5% and 10%
sensitivity flags apply the same evidence/QC gates independently of a changed
primary `denovo_vaf` threshold. Reportable heteroplasmy
tallies require the entire family's biological QC gates to pass, so an unresolved
parent can suppress a sample's reportable tally. Raw observed VAF and counts remain
available regardless of that summary gate.

The artifact positions 301, 302, 310, 316, 3107 and 16182 are excluded where an
allele overlaps them. Homopolymer intervals 300–317 and 16180–16193 exclude SNV
endpoints; indel and length-variation evidence is reported separately. Maternal
heteroplasmies in the configured informative window support transmission/loss
summaries, including 95–97% maternal ALT fractions when a minor allele remains
measurable. A sequence-identity mismatch requires an effectively fixed ALT
(non-ALT upper bound below the discovery threshold), rather than using the
near-homoplasmy reporting tier alone. Father-child sharing with maternal background is flagged as possible
NUMT or contamination, never labeled paternal mitochondrial transmission.

## Outputs

Under `{output_dir}/mtdna/`:

| File | Contents |
| --- | --- |
| `calling/{sample}/` (BAM mode) | Extracted read evidence, alignments, per-pass calls and completion/provenance manifest |
| `evidence/{family}.counts.tsv` (BAM mode) | Force-counted family candidate union |
| `evidence/{family}.sample_qc.tsv` (BAM mode) | Generated QC estimates with unknown external assessments preserved |
| `evidence/{family}.diagnostics.json` (BAM mode) | Family preparation diagnostics and provenance |
| `evidence/{family}.union.vcf` (BAM mode) | Candidate alleles gathered across the trio |
| `families/{family}.variants.tsv` | Per-allele family evidence, classification, bounds and QC reasons |
| `families/{family}.vcf` | The same allele set with trio read evidence for downstream review |
| `families/{family}.qc.tsv` | Per-family sample QC and mtCN |
| `families/{family}.summary.json` | Machine-readable family summary and settings |
| `mtdna.cohort.tsv` | One row per family/sample with QC and family candidate/review counts |
| `mtdna_mqc.json` | Family-evidence MultiQC custom-content table |
| `qc/samples/{sample}.json` (BAM mode) | Measured read/fragment QC, definitions, unknown external assessments and provenance |
| `qc/samples/{sample}.coverage.tsv` (BAM mode) | Per-rCRS-base read and fragment depth, reference mask and owning alignment |
| `qc/samples/{sample}.variants.tsv` (BAM mode) | Candidate-level fragment support and read-bias measurements |
| `qc/mtdna_qc.html` / `.tsv` | Standalone coverage/read QC report and flat sample metrics |
| `qc/mtdna_qc_mqc.json` | Additional MultiQC table with measured QC and unavailable assessments |
| `qc/mtdna_qc.provenance.json` | Report inputs and output hashes |

Logs are written to `{output_dir}/logs/mtdna/`. The candidate union is an
ascertained set, not a callable genome: no genome-wide callable-site denominator,
mutation rate or radiation-exposure estimate is produced from it.

## Remaining design work

The following design stages remain beyond the implemented BAM-to-evidence path:

- Indel-aware self-reference construction and full indel-coordinate liftover;
  assembly-based indel force genotyping and orthogonal mutserve2 calls.
- Cohort error-model fitting with relationship-aware control exclusion.
- Haplogrep/haplocheck, full-sequence identity, family contamination, NUMT and
  linked-read evidence, recurrence review and complete coverage/callability QC.
- Candidate visualizations, large deletion calling, bottleneck estimation and
  exposure models with sample-era/tissue and age covariates.
- Technical mixtures, replicate and orthogonal validation on appropriate data.

Synthetic tests check evidence handling, circular coordinates, read filters and
workflow integration. GIAB HG002/HG003/HG004 runs test execution on public trio
sequencing data. These engineering checks do not by themselves establish mtDNA
truth-set sensitivity/specificity, clinical validity, or appropriate blood-tissue
thresholds; GIAB material is not a calibration cohort for the proposed blood
heteroplasmy endpoint.

Completed engineering-validation results are recorded in [MTDNA_VALIDATION.md](MTDNA_VALIDATION.md).
