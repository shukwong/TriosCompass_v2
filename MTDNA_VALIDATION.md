# mtDNA GIAB engineering validation

Validation snapshot for scientific code commit `15981b0`, updated 17 November 2026.
These checks establish execution and output consistency on GIAB data; they do
not measure mtDNA truth-set sensitivity/specificity or calibrate the proposed
blood heteroplasmy endpoint. See [MTDNA.md](MTDNA.md) for the module contracts
and remaining design work.

The complete repository suite passed **225 tests**, with no failures, errors or
skips and unchanged source hashes during testing. An actual GATK empty-input
check also passed Mutect2, LearnReadOrientationModel, FilterMutectCalls and
NuMTFilterTool, producing valid zero-variant VCFs.

The completed HG002/HG003/HG004 smoke run sampled templates at **5%**, using seed
`20261116`. Indexed `samtools view -M -P` selected chrM and the same 220 exact
1-kb autosomal windows used for depth estimation, then retrieved mates outside
those intervals. Original BAMs and indexes were read only. The sampled nuclear
median was 4× in all three samples.

The run completed all seven Snakemake steps in **30.9 minutes**, using one CPU
and a 1,000-MB Java heap. All **111 recorded external commands** succeeded;
**1,723 independent output checks** passed, covering references and rotations,
normalized candidate keys, BAM headers/indexes, sample evidence, QC gates and
family/cohort outputs. MultiQC 1.33 rendered successfully: all three sample
labels were retained and its raw table exactly matched the source custom JSON.

| Sample | Extracted pairs | Mean mtDNA depth | Estimated mtCN | Candidate alleles | Self-reference SNVs |
| --- | ---: | ---: | ---: | ---: | ---: |
| HG002 (child) | 106,322 | 1,760.59 | 880.29 | 30 | 12 |
| HG003 (father) | 89,052 | 1,473.00 | 736.50 | 48 | 36 |
| HG004 (mother) | 87,427 | 1,439.16 | 719.58 | 31 | 11 |

The family union contains **87 alleles and 261 measured sample–allele rows**.
The descriptive candidate comparison found zero near-homoplasmic differences
between mother and child, versus 36 between father and child. This comparison
does not replace a calibrated identity or contamination assessment.

All 87 alleles remain review records. Each sample exceeds the default mtCN
upper limit of 500; contamination and identity assessments remain `UNKNOWN`,
and no unrelated-control background model was supplied. Consequently, no
qualified child-only endpoints were emitted. This is not an estimate of zero
biological mutations, and the thresholds were not relaxed to obtain a result.

Runtime versions were GATK 4.3.0.0, BWA 0.7.17, samtools/bcftools 1.23,
pysam 0.23.3 and SciPy 1.11.4. Execution used native read-processing tools and
Python dependencies with an existing GATK container. The pinned Conda package
metadata has a compatible Linux build selection; a fresh environment solve or
combined mtDNA container was not tested.

The full **80× GIAB run completed successfully** on 16 November at 23:25 EST,
using the original indexed BAMs with three CPUs and a 3,000-MB Java heap.
All **111 recorded external commands** succeeded, and **1,819 independent
output checks** passed. MultiQC 1.33 rendered all three samples with raw table
values exactly matching the source JSON.

| Sample | Extracted pairs | Mean mtDNA depth | Nuclear median depth | Estimated mtCN | Candidate alleles | Self-reference SNVs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HG002 (child) | 2,128,179 | 35,240.36 | 83 | 849.17 | 30 | 12 |
| HG003 (father) | 1,785,542 | 29,528.30 | 82 | 720.20 | 47 | 36 |
| HG004 (mother) | 1,744,561 | 28,738.55 | 81 | 709.59 | 40 | 11 |

The full-depth union contains **93 alleles and 279 measured sample–allele
rows**. All 93 remain review records, with zero qualified child-only endpoints
under the same conservative QC gates described above. Descriptive
near-homoplasmic differences remain zero for mother–child and 36 for
father–child. These results establish engineering consistency, not biological
absence of mutations or calibrated sensitivity/specificity.

The mother extraction produced 1,744,561 pairs with all counters and
coverage-QC values identical to the earlier implementation. An independent
streaming comparison passed **19 checks**, including original read identity,
sequence and quality content regardless of generated name or output order.
Observed extraction-worker peak RSS fell from 5,163,740 KiB to 239,552 KiB
with disk-backed pairing. These figures exclude separate GATK processes.

The initial full-run process tree stopped unexpectedly while its allocation
remained active. No caller error or OOM was recorded; the exact termination
cause is unknown. Recovery reused the completed mother and finished the
remaining work in a detached Slurm step without changing scientific code.
The postrun wrapper then failed on MultiQC's `--require-logs` option for custom
content. Rendering succeeded after removing that option; the checker also
needed the filename-derived `multiqc_report_data` directory. Explicit sample
label and data equality checks passed. Calling was not repeated for these
reporting corrections, and original failure receipts were retained.

Durable evidence is under
`integration_test/mtdna_giab_20261116/validation/` in the enclosing workspace:
`final_validation.json` records the final passing result; it links the original
workflow exit receipt, the 1,819-check output audit, the 19-check extraction
comparison and the rendered report. Historical `resume.json` and `postrun.json`
retain the wrapper failure rather than rewriting scheduler history. There are
no remaining execution or validation jobs for this run.
