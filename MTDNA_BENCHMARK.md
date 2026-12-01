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
