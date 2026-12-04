# NA12878 trio WGS versus MitoRS

Status: fresh WGS calling submitted on December 4, 2026. Results are pending;
no agreement rate or detection limit is asserted here.

The run directory is
`../integration_test/mtdna_na12878_mitors_20261204`. Its `status.md`, per-sample
`execution/*.json`, and `validation/submission.json` are the execution record.
Slurm array 37783682 maps tasks 0/1/2 to NA12878/NA12891/NA12892. Each task has
2 CPUs, 16 GB and a 12-hour maximum; the scientific caller uses one thread and
a 2500 MB Java heap. No GitHub push is part of this task.

## Data and independent source review

The public Platinum WGS files are from study ERP001960: ERR194147 (NA12878,
child), ERR194160 (NA12891, father), and ERR194161 (NA12892, mother). The exact
CRAM URLs, header/index hashes, decoding probes and reference checks are saved
in `validation/input_inventory.json` and `config/wgs_inputs.json`. The original
read-group sample identifiers end in `_30x`; this is an identifier, not a
measurement of coverage. All 3,366 source contigs match the local GRCh38
reference dictionary and FASTA index. The mitochondrial sequence is rCRS.

Indexed staging retains every chrM record plus the exact 220 deterministic
1 kb autosomal windows used for sampled nuclear depth and NUMT filtering.
It does not download the complete WGS CRAM, and its full-file checksum is not
verified. A synthetic full-alignment versus subset check verified identical
extracted mtDNA reads, counters, nuclear-mate evidence and sampled depth.
The source CRAMs underwent BQSR and eight-bin lossy quality compression;
native FASTQ qualities are not recovered by this analysis.

The external comparison is based on [Marquis et al., MitoRS (2017)](https://doi.org/10.1186/s12864-017-3695-5),
Additional files 8 and 11, with methods/column definitions in Additional files
2 and 14. Expected alleles were frozen before any WGS calling or comparison.
The source workbook already restores rCRS numbering after deleting N3107 from
its alignment reference; downstream positions must not be shifted again.

| Source panel | NA12878 | NA12891 | NA12892 | Total |
|---|---:|---:|---:|---:|
| Reported eligible SNVs | 18 | 18 | 16 | 52 |
| Sanger-supported positive subset | 1 | 0 | 1 | 2 |

The two Sanger-supported positives are **NA12878:16023 G>A** and
**NA12892:6266 A>G**. They are included in the 52 SNVs, not an additional
denominator. All 24 trio observations at the eight Sanger-interrogated sites
are retained. Background Sanger peaks are neither validated low-frequency
positive truth nor validated negative controls. Independent visual review
checked all 24 rows and 72 numerical values against the original image.

Additional file 11 slide 9 reverses the NA12878/NA12884 assignment of
12866 T>C relative to its quantitative table and the workbook. That observation
remains a source conflict, not a Sanger-positive expectation for NA12878.
At NA12892:6266 A>G, workbook frequency, rounded MitoRS/Sanger table values and
the differing slide label are retained separately.

The paper reports SNVs at least 1% and indels at least 10%, excluding low
complexity and coverage-flagged observations. The preserved raw table contains
120 named indel observations, but none meets its reporting policy. These
remain supplementary observations, with explicit source filters.

## Calling and comparison rules

The frozen current caller uses assembly BQ10, final fragment BQ30/MQ20,
candidate caller AF floor zero, standard and shifted references, and a
coordinate-preserving SNV self-reference. NUMT, strand and orientation
controls remain unchanged. Published alleles are never discovery input.

Comparison separates discovered candidates, caller-PASS alleles and targeted
fragment evidence. Targeted counts at published sites are diagnostics; they
do not create or promote passing calls. Sanger-confirmed positives, other
published calls, source-excluded observations and unreported WGS calls have
separate tables. Independent raw-VCF and fragment/coverage checks precede
report finalization.

MitoRS used rolling-circle-enriched mtDNA from cell lines. DNA batch/passage
equivalence to the WGS material is unknown. Published read fractions, WGS
fragment fractions and Sanger peak-height estimates are different measures.
An additional WGS call absent from MitoRS is not automatically a false
positive. Cross-assay agreement cannot establish clinical detection limits,
germline de novo status, paternal transmission, trio accuracy or measured
contamination/identity/haplogroup assessments.

## Preservation and reporting

The preceding HG002/HPRC report archive is preserved byte-for-byte under
`baseline/`, SHA256
`3e5a8b93227ead9742cac5d23b87519dd273e7b7ae8013de5cec973b3c05bc32`.
All 533 members were checked by size, SHA256 and CRC. Existing HG002, GIAB and
SMaHT analyses are not rerun.

The report renderer now accepts multiple external comparison receipts,
validates exact sample identities, rejects duplicate receipt paths and gives
each comparison a separate anchor. Its 21 focused tests passed, including
seven-sample QC value preservation. Final measured comparison, browser review
and portable package verification remain pending the new calls.
