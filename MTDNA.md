# Mitochondrial trio evidence analysis

The optional `mtdna` module compares explicit allele counts in the pedigree-defined
father, mother and child. It produces per-family variant evidence, sample QC and a
cohort summary, including MultiQC custom content. It is disabled by default.

This is the first implementation of the supplied *TriosCompass mtDNA trio module
design* (10 November 2026): the family evidence and classification layer. It
consumes prepared evidence rather than calling mtDNA directly from BAM/CRAM.
A child-only finding in blood can be germline or somatic; the output does not
establish its origin or provide a clinical interpretation.

## Prepare evidence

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
  counts: /path/to/mtdna.force_counts.tsv
  sample_qc: /path/to/mtdna.sample_qc.tsv
  background: /path/to/mtdna.background.tsv  # '' if unavailable
  thresholds: {}
  mem_mb: 2000
  runtime_minutes: 60
```

All paths are relative to the run directory unless absolute. The mtDNA analysis
itself uses only these tables and PED files; the existing workflow still parses
its PEP and reference configuration. Run just the evidence module with:

```bash
snakemake --snakefile /path/to/TriosCompass_v2/workflow/Snakefile \
  --configfile /path/to/run.yaml --cores 2 --use-conda mtdna_all
```

For a dry run, append `--dry-run`. Without an explicit target, `all` retains the
nuclear workflow and additionally includes enabled mtDNA outputs. If MultiQC is
enabled, its normal target receives the mtDNA custom-content JSON. `mtdna_all`
produces that JSON without running the combined MultiQC report or nuclear callers.

`workflow/envs/mtdna.yaml` pins Python 3.11 and SciPy 1.11.4. In container-only
mode, supply `containers.mtdna` with an image containing those dependencies and
use the existing container profile/arguments; Conda is disabled in that mode.
There is deliberately no unverified default image for mtDNA.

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
| `families/{family}.variants.tsv` | Per-allele family evidence, classification, bounds and QC reasons |
| `families/{family}.vcf` | The same allele set with trio read evidence for downstream review |
| `families/{family}.qc.tsv` | Per-family sample QC and mtCN |
| `families/{family}.summary.json` | Machine-readable family summary and settings |
| `mtdna.cohort.tsv` | One row per family/sample with QC and family candidate/review counts |
| `mtdna_mqc.json` | MultiQC custom-content table |

Logs are written to `{output_dir}/logs/mtdna/`. The candidate union is an
ascertained set, not a callable genome: no genome-wide callable-site denominator,
mutation rate or radiation-exposure estimate is produced from it.

## Remaining design work

The following stages still require implementation and validation before an
end-to-end mtDNA analysis is available:

- Read-pair extraction with retained nuclear-mate evidence; rCRS and rotated-rCRS
  alignment, coordinate liftover, self-reference alignment and two-pass calling.
- Mutect2 mitochondrial calls and indel force calls; orthogonal mutserve2 calls.
- Cohort error-model fitting with relationship-aware control exclusion.
- Haplogrep/haplocheck, full-sequence identity, family contamination, NUMT and
  linked-read evidence, recurrence review and complete coverage/callability QC.
- Candidate visualizations, large deletion calling, bottleneck estimation and
  exposure models with sample-era/tissue and age covariates.
- Technical mixtures, replicate and orthogonal validation on appropriate data.

Synthetic tests check evidence handling and workflow integration. They do not
establish sensitivity, specificity or clinical validity on real sequencing data.
