TriosCompass expects to use the parent folder of TriosCompass_v2 (the repo clone folder) as the working space, so as to separate the Snakemake workflow from the working space.  

Three configure files are required:
1. *Profile yaml file*: workflow/profiles/<PROFILE_NAME>/config.yaml
2. *Config yaml file* 
3. *Sample yaml file* 

The *config yaml file* can be specified by Snakemake command-line argument "\-\-configfile" or in the "*profile yaml file*, for example:

```yml
configfile: TriosCompass_v2/config/fullbam_config.yaml
snakefile: TriosCompass_v2/workflow/Snakefile
```

In turn, the *sample yaml file* is specified in the *config yaml file*, to [define sample input via PEPs](https://snakemake.readthedocs.io/en/stable/snakefiles/configuration.html#configuring-scientific-experiments-via-peps)

```yml
pepfile: "config/fullbam_pep.yaml"
pepschema: "../schemas/bam_schema.yaml"
```

+ Example of the PEP configure file for FASTQ input files
  + config/fastq_pep.yaml
    ```yml
    pep_version: 2.0.0
    sample_table: sample_fastq.csv
    
    # In manifest file, Sample_ID + Flowcell should be unique
    sample_modifiers:
      append:
        sample_name: "sn"
      derive:
        attributes: [sample_name]
        sources:
          sn: "{SAMPLE_ID}_{FLOWCELL}"
    ```

  + config/sample_fastq.csv 
    ```csv
    SAMPLE_ID,FLOWCELL,LANE,INDEX,R1,R2
    HG002,BH2JWTDSX5,1,CGGTTGTT-GTGGTATG,data/fq/HG002_NA24385_son_80X_R1.fq.gz,data/fq/HG002_NA24385_son_80X_R2.fq.gz
    HG003,BH2JWTDSX5,1,GCGTCATT-CAGACGTT,data/fq/HG003_NA24149_father_80X_R1.fq.gz,data/fq/HG003_NA24149_father_80X_R2.fq.gz
    HG004,BH2JWTDSX5,1,CTGTTGAC-ACCTCAGT,data/fq/HG004_NA24143_mother_80X_R1.fq.gz,data/fq/HG004_NA24143_mother_80X_R2.fq.gz
    ```
  + workflow/schemas/fastq_schema.yaml 
(schemas to validate config/fastq_pep.yaml) 
    ```yml
    workflow/schemas/fastq_schema.yaml 
    description: A example schema for a pipeline.
    imports:
      - http://schema.databio.org/pep/2.0.0.yaml
      # - TriosCompass_v2/workflow/schemas/2.0.0.yaml
      
    properties:
      samples:
        type: array
        items:
          type: object
          properties:
            SAMPLE_ID:
              type: string
              description: "sample id"
            FLOWCELL:
              type: string
              description: "Flowcell"
            INDEX:
              type: string
              description: "Library index"
            LANE:
              type: string
              description: "Lane number in flowcell"
              enum: ["1", "2"]
            R1:
              type: string
              description: "path to the R1 fastq file"
            R2:
              type: string
              description: "path to the R2 fastq file"
          required:
            - FLOWCELL
            - SAMPLE_ID
            - INDEX
            - R1
            - R2
    ```
+ Example of the PEP configure file for BAM input files
  + config/bam_pep.yaml
    ```yml
    pep_version: 2.0.0
    sample_table: sample_bam.csv
    
    
    sample_modifiers:
        append:
        sample_name: "sn"
        derive:
        attributes: [sample_name]
        sources:
            sn: "{SAMPLE_ID}"
    ```

  + config/sample_bam.csv 
    ```csv
    SAMPLE_ID,BAM
    HG002,sorted_bam/HG002_NA24385_son_80X.bam
    HG003,sorted_bam/HG003_NA24149_father_80X.bam
    HG004,sorted_bam/HG004_NA24143_mother_80X.bam
    ```
  + workflow/schemas/fastq_schema.yaml 
(schemas to validate config/bam_pep.yaml) 
    ```yml
    description: A example schema for a pipeline.
    imports:
      - http://schema.databio.org/pep/2.0.0.yaml
      # - TriosCompass_v2/workflow/schemas/2.0.0.yaml
      
    properties:
      samples:
        type: array
        items:
          type: object
          properties:
            SAMPLE_ID:
              type: string
              description: "sample id"
            BAM:
              type: string
              description: "path to the bam file"
          required:
            - SAMPLE_ID
            - BAM
    ```

## Portable v1.1.0 migration

`config/config.yaml` supplies defaults. Pass a run-specific YAML with
`--configfile`; Snakemake merges it over those defaults. Replace all example
BAM/FASTQ, reference, BED and pedigree paths before running. The new example
PEPs/PED are synthetic: `example_bam_pep.yaml`, `rerf_fastq_pep.yaml`, and
`example_ped/FAMILY.ped`. No study manifest is included in this migration.

The FASTQ schema `workflow/schemas/rerf_fastq_schema.yaml` is self-contained
and allows lanes 1–8. `pepfile` is relative to the repository root (absolute
paths also work); sample-table paths are relative to the PEP file. Set
`fastq_input.enable: true`, the FASTQ PEP, and
`pepschema: ../schemas/rerf_fastq_schema.yaml` for FASTQ input. BAM paths in
sample tables, reference paths and output paths are relative to the run working
directory unless absolute.

The shared SV exclusion BED is now `dnSV.exclude_bed`. A nonempty legacy
`dnSV.GraphTyper2+smoove.exclude_bed` remains supported when the top-level value
is absent or null. Global `dnSV.enable` gates the existing Manta/GraphTyper2/smoove
branches. Rufus and IGV have independent enable flags. `all` is the default target
and works with MultiQC disabled.

### RUFUS

```yaml
rufus:
  enable: true
  executable: /path/to/RUFUS/runRufus.sh
  # For a container, executable names the program INSIDE that image.
  container: null
  runtime: apptainer
  runtime_args: []
  extra_args: []
  kmer_size: 25
  threads: 24
  mem_mb: 256000
  runtime_minutes: 5760
```

RUFUS receives the workflow reference and PED-derived child/father/mother BAMs.
The helper checks BAM sample names, stages distinct filenames plus indexes,
and retains each attempt under `{output_dir}/rufus/work/{family}/attempt-*`.
The reference needs `.fai` and BWA `.amb/.ann/.bwt/.pac/.sa` indexes; the workflow
provides indexing dependencies. Use the correctness-fixed RUFUS installation
validated for your inputs; this PR integrates the caller, not its source patch.
Record the chosen build/version in the run configuration or provenance.

Successful calls are published to `rufus/{family}.rufus.vcf`; the raw caller
VCF, log and `run.json` remain with the attempt. The exported VCF uses PED sample
IDs in verified child/father/mother order. `rufus/rufus_summary.tsv` reports total
records, allele classes and source `SVTYPE` counts. Total records are **not** an
SV-only count or a count of validated de novo events. Failed attempts do not
publish a new final VCF. Reruns retain previous work; large k-mer databases need
an explicit retention/cleanup policy for production cohorts.

The default CPU/memory/time values are starting requests for WGS, not measured
resource guarantees. Override them for your data. Native RUFUS must have all its
external dependencies installed. `container` may name a local image or a runtime
URI; input/reference parents are bound read-only and the attempt directory is
bound read-write. Additional installation binds go in `runtime_args`.

### Chromosome coverage and parental sex checks

The two checks run by default for human WGS FASTQ input. ONYX reads the original R1/R2 pairs from the alignment PEP and compares each pedigree member with the expected X/Y pattern. Both parents in every family must pass before `fq2bam` or any variant caller starts. After alignment, the workflow measures chromosome depth on the effective BAM or CRAM and generates the heatmap. Callers also depend on that coverage check. Child discrepancies are reported for review.

```yaml
fastq_input:
  onyx:
    enable: true
    pairs: 50000
    database: null
    manifest: null
bam_qc:
  chromosome_coverage:
    enable: true
    method: bedcov
```

**Raw-read check.** The default budget is 50,000 pairs per sample. Sampling uses bounded prefixes of the supplied lane pairs in deterministic order. ONYX compares distinct X and Y marker hits against its human hg38 k=33 preset. A normalized Y marker score of at least 0.26 yields an XY-like pattern. This workflow requires at least 1,000 sampled pairs and 1,000 distinct X marker hits for an interpretable call. A parental mismatch, a conflicting parental PED sex code or an indeterminate parental ONYX result blocks alignment and calling. The report records the measured inputs, scores and decision for each family member. [ONYX](https://github.com/omics-tools/onyx)

The first ONYX run downloads the published `human_hg38_k33_v1` database and checks its SHA-256. For offline runs or shared installations, set `fastq_input.onyx.database` to the extracted preset directory containing `build_info.json` and `kmc/k33/`. The workflow supplies a pinned Conda environment and BioContainers image. Set `containers.onyx` to use a local image. For BAM input, supply `fastq_input.onyx.manifest` to apply the same raw-read gate. It is a tab-separated table with `SAMPLE_ID`, `R1` and `R2` columns, one row per pair of files, with paths absolute or relative to that table. BAM-only runs without such a table use the post-alignment gate.

**Post-alignment check.** The default `bedcov` method reads 32 evenly spaced, non-overlapping 1 kb windows per nuclear chromosome. It measures nuclear contigs of 32 kb or less in full. For MT, it uses one centered 1 kb window (or the entire contig if shorter), which bounds work on high-depth mitochondrial reads. Depth and breadth include uncovered positions in the measured intervals. The workflow uses a matching adjacent BAI, CSI or CRAI when available and builds a missing index in the output directory. BAM/CRAM contig names and lengths must agree with the supplied FASTA. To measure whole contigs and obtain selected read counts, set `method: whole`. Resource settings `mem_mb` and `runtime_minutes` can be overridden for either method. [Samtools bedcov](https://www.htslib.org/doc/1.19/samtools-bedcov.html)

Both methods use MAPQ ≥20 and exclude unmapped, duplicate, failed-QC, secondary and supplementary records. The autosomal baseline is the median of the mean depths on chromosomes 1–22. X/A and Y/A use the same measurement territory as that baseline. A coverage call requires all 24 nuclear contigs, median autosomal depth ≥5×, median autosomal breadth ≥50% and X breadth ≥25%. A missing nuclear chromosome is reported as `NA`. A measured chromosome with no aligned bases has zero depth.

| Coverage pattern | X/A | Y/A | Additional condition |
| --- | --- | --- | --- |
| XX-like | 0.75–1.25 | ≤0.05 | — |
| XY-like | 0.30–0.70 | 0.08–0.80 | Y breadth ≥5% |

Both checks use PED column 5, or the parent ID in the child’s PED record when a parent's sex code is unknown. A confident parental coverage mismatch or a contradiction between parental role and recorded sex blocks calling. An indeterminate coverage pattern is flagged for review. The window measurements screen for broad discrepancies and are sensitive to window placement, reference masking and sequencing design.

| File under the output directory | Contents |
| --- | --- |
| `onyx/sex_checks.tsv` | FASTQ sample size, distinct X and Y markers, ONYX scores, expected and observed patterns, and status for each pedigree member. |
| `chromosome_coverage/chromosomes.tsv` | Chromosome length, measured bases, windows, mean depth, breadth, autosomal baseline and relative depth. Selected read counts are available in whole-contig mode. |
| `chromosome_coverage/sex_checks.tsv` | Post-alignment parental and child checks, including X/A, Y/A, status and reason. |
| `chromosome_coverage/coverage_heatmap.svg` | Standalone heatmap of chromosome depth relative to the sample’s autosomal median. |
| `chromosome_coverage/coverage.html` | Offline heatmap and pedigree report with absolute depth and breadth tooltips. |

Target `onyx_sex_report` to inspect raw-read results, or `onyx_parental_sex_gate` to enforce them. Target `chromosome_coverage_qc` for the post-alignment report, or `parental_sex_gate` to enforce all enabled parental checks. These targets do not start variant callers. Each stage has its own `enable` switch. After correcting sample assignments or pedigree metadata, rerun the original target.

### Telomerecat and filtered BAM exports

```yaml
bam_qc:
  telomerecat:
    enable: true
    threads: 2
    mem_mb: 16000
    runtime_minutes: 720
  bam2bam:
    enable: true
    threads: 4
    mem_mb: 16000
    runtime_minutes: 720
  collectmultiplemetrics:
    enable: true
    mode: seq_artifact  # use all to retain the previous all-metrics behavior
containers:
  telomerecat: docker://quay.io/wtsicgp/telomerecat:4.0.0
```

Telomerecat runs `bam2length` separately for each BAM, passing the allocated
process count. CSVs are written to `telomerecat/{sample}.csv`; per-attempt working
files live under `telomerecat/work/{sample}`. This reproduces the reference's
per-sample analysis, not pooled cohort correction. CSVs are workflow outputs;
they are not automatically incorporated into MultiQC. The pinned CLI and image
are documented by [Telomerecat](https://github.com/cancerit/telomerecat/tree/4.0.0).

`bam2bam` exports two indexed BAMs under `bam2bam/`: one removes duplicate-flagged
reads; the other also requires a proper pair, MAPQ >=60, excludes secondary
alignments, and accepts CIGARs containing M but no S/H/P/N. Supplementary records
are retained when they meet those filters, matching the reference. Inputs must
be coordinate sorted. Despite the legacy `.addRG` filename, this step does not
change read groups. These are additional products and do not replace the BAMs
used by variant callers or Telomerecat. The filters remove evidence useful for
SV review, so IGV uses the original workflow BAMs.

### Interactive SV reports with igv-reports

```yaml
igv_reports:
  enable: true
  source: joint  # joint, manta or rufus
  igv_js: /path/to/igv.3.5.2.min.js
  flank: 2000
  initial_window: 400
  coverage_max: 200
  sampling_depth: 500
  min_sv_length: 50
  max_variants: 0  # all eligible records; set a limit explicitly if needed
  mem_mb: 4000
  runtime_minutes: 60
```

Enable the selected caller when its VCF still needs to be generated. Existing
VCFs can be supplied through `igv_reports.vcf_template`, for example
`/results/{fam}.vcf.gz`, without enabling that caller. Use `source: joint` for
SURVIVOR/caller-summary files; the viewer suppresses genotype/support attribution
for those columns. `vcf_samples_are_trio: true` can explicitly enable exact-ID
mapping for a custom true multisample VCF. Missing GT/PR/SR remain NA, never an
inferred reference genotype or zero support. Parent evidence absent from the
input VCF cannot be recovered from that VCF.

Download [IGV.js 3.5.2](https://cdn.jsdelivr.net/npm/igv@3.5.2/dist/igv.min.js)
once to persistent software storage and supply its local path. It is embedded
at generation time; the resulting HTML can be opened offline. The report records
the asset hash. The pinned `workflow/envs/igv-reports.yaml` environment is selected
with `--use-conda`. Runtime images similarly require `--use-singularity` or an
already provisioned native tool environment.

Open `{output_dir}/igv_reports/{family}/index.html`. The report embeds the reference
and child/father/mother read slices and provides zoom, pan, reset, read-size and
track-height controls. DEL/DUP/INV/BND use paired anchors; INS uses its insertion
anchor. Both panels retain reference-forward orientation. Browsing is limited to
embedded windows; long-event interiors are not included. Source END/SVLEN and
raw records are retained, and unsupported/malformed records are listed in
`skipped_records.tsv`. Unannotated sequence alleles shorter than `min_sv_length`
are skipped; explicit supported SVTYPE annotations remain eligible regardless of
length. Empty inputs produce a valid empty report. Manifest/source hashes and
displayed support are exported alongside the HTML.

This replaces the experimental Samplot workflow. IGV reports are inspection
artifacts, not independent validation of germline de novo status.

### Runtime changes and Biowulf

The main environment now matches the validated Snakemake 7.32.4/Python 3.11
runtime, with `pulp<2.8` and `setuptools==69.1.1` for Snakemake 7 compatibility
(including its `pkg_resources` version check), and Peppy 0.40.4.
TRTools retains 5.0.2 with Python 3.10,
SciPy 1.11.4 and `libdeflate<1.25`. FastQC defaults to the reference's
`v1.3.2/bio/fastqc` wrapper and four threads; override
`fastq_input.fastqc.wrapper` or `.threads` when needed. HipSTR outputs and indexes
are staged beside their configured destination and published only after the
commands succeed. GATK normalization also works with hard filtering disabled.

`containers` supports `samtools`, `picard`, `telomerecat`, `hipstr`, `manta`,
`manta_joint` and `multiqc`; replace defaults with locally tested immutable
images/digests as appropriate. The original HipSTR image still uses `latest`
because the supplied sandbox did not identify an equivalent public release.
For a different joint-Manta image set `dnSV.Manta.config_command` to its actual
`configManta.py` path. `parabricks.singularity_cmd` remains the configurable
runtime command; the default image is 4.3.1-1 and
`parabricks.fq2bam_extra` defaults to `--num-gpus 1 --low-memory`.

Use the new Snakemake 7 profile from the repository root:

```bash
snakemake --snakefile workflow/Snakefile --configfile /path/to/run.yaml --dry-run all
snakemake --profile workflow/profiles/biowulf --configfile /path/to/run.yaml all
```

The second command submits jobs. The existing `slurm` profile remains available
for its original site settings. The Biowulf profile uses `gpu` rather than
`gpuq`, submits at bounded rates and preserves the new rules' configurable
resource requests. GPU declarations are translated into a Slurm GRES request,
while explicit GPU/GRES choices remain authoritative. Configure container binds
for all input/output files; cache environments and images in persistent storage.

Unit tests use synthetic data. Full DAG checks and mocked launchers do not
establish whole-genome caller concordance, telomere accuracy, or GPU performance.


## Container-only execution
The supplied Slurm jobscript forwards `CUDA_VISIBLE_DEVICES` into Apptainer/Singularity, including an explicitly empty assignment, so clean container environments retain the scheduler GPU allocation.


Use `workflow/profiles/biowulf-container` to execute scientific tools through
Apptainer/Singularity with `--cleanenv`. This profile disables host Conda and
environment modules and forces `container_only=true`. Workflow parsing rejects
missing images, native executable rules, and mixed Conda execution before any
analysis is submitted. The Snakemake controller and scheduler helpers still run
in their orchestration environment.

Provide local SIF paths in the run configuration. Container files should contain
the tools and their dependencies; binding a host Conda prefix into a generic
image does not make a self-contained runtime. The tested GIAB images package the
verified environments at `/opt/env`, with `PATH`, `CONDA_PREFIX`, and (for GATK)
`JAVA_HOME` set inside the image. GNU Parallel and `bc` are included where used.
Other GATK images may expose `gatk` and Java on `PATH` without `CONDA_PREFIX`.
The GATK rule selects `$CONDA_PREFIX/bin/gatk` and that environment's Java only
when Snakemake's Conda deployment is enabled; otherwise it uses the configured
runtime's `PATH` and `JAVA_HOME`. GATK and Picard clear inherited Java option
variables and pass their resource-derived maximum heap through launcher
arguments. Picard also sets a 1 MiB initial heap so its default initial heap
cannot exceed small allocations.

```yaml
runtime:
  container_only: true
  executable: apptainer  # singularity is also supported
  args: [--cleanenv]
containers:
  utility: /absolute/path/utility.sif
  bcftools: /absolute/path/bcftools.sif
  tabix: /absolute/path/tabix.sif
  gatk4: /absolute/path/gatk4.sif
  glnexus: /absolute/path/glnexus.sif
  slivar: /absolute/path/slivar.sif
  csvtk: /absolute/path/csvtk.sif
  graphtyper: /absolute/path/graphtyper.sif
  vcflib: /absolute/path/vcflib.sif
  survivor: /absolute/path/survivor.sif
  whatshap: /absolute/path/whatshap.sif
  trtools: /absolute/path/trtools.sif
  igv-reports: /absolute/path/igv-reports.sif
  rufus: /absolute/path/rufus.sif
  bwa: /absolute/path/bwa.sif
parabricks:
  singularity_cmd: apptainer exec --cleanenv --nv /absolute/path/parabricks.sif
rufus:
  enable: true
  executable: /opt/rufus/runRufus.sh
  container: null
```

Configure only the optional branches you enable, plus the common calling tools.
Existing container tools also accept local images through `samtools`, `picard`,
`telomerecat`, `hipstr`, `manta`, `manta_joint`, `smoove`, `svimmer`, `monstr`,
`jigv`, and `multiqc`. FASTQ processing additionally requires `fastp` and, when
enabled, `fastqc`. BWA is required for FASTQ alignment or RUFUS reference indexing.
The utility image must include Python/Python3, Perl, GNU Parallel, `bc`, and standard
GNU shell utilities. A GraphTyper image must include GNU Parallel.
The HipSTR image must include Python 3, `VizAln_rev` on `PATH`, and its
adjacent `generate_aln_html.py` helper. STR report generation uses the VCF
`INFO/START` and `INFO/END` coordinates while retaining VCF `POS` filenames.

Parabricks runs through its explicit GPU container command. Its `bgzip` and `tabix`
steps use a separate configured HTS image, avoiding a container within a container.
`containers.rufus` contains the complete rule, including its Python adapter; do
not also set `rufus.container`, which is the older caller-only mode. Set the
RUFUS executable to its path inside the image.

```bash
snakemake --snakefile workflow/Snakefile \
  --profile workflow/profiles/biowulf-container \
  --configfile /absolute/path/run.yaml all
```

Supply filesystem binds through `APPTAINER_BINDPATH`/`SINGULARITY_BINDPATH` in
the launch environment and jobscript. On Biowulf include both `/data` and its
`/vf` targets and allocated scratch. Forward intentional thread/RUFUS tuning
variables with `APPTAINERENV_`/`SINGULARITYENV_` prefixes; `--cleanenv` removes
ordinary host variables, including conflicting Python packages.

The IGV environment pins Python 3.11, pysam 0.23.3, and igv-reports 1.17.0.
The 1.17.0 package was unavailable in the configured Conda channels, so the
recipe installs that same pinned release through pip. The container packages
that verified environment; workflow execution requires no pip/Conda installation.

## Nuclear mosaic SNVs

Set `mosaic.enable: true` to include autosomal child and transmitted-parent mosaic SNVs. `mosaic_all` runs that branch using the existing pedigree, indexed alignments and upstream trio callsets. See [MOSAIC.md](../MOSAIC.md) for input templates, outputs and scoring assumptions.

The mosaic workflow writes a TSV and an offline IGV report for final maternal and paternal mosaic PASS calls. Open `mosaic/families/{fam}.transmitted_parental_mosaic.igv.html` under the output directory to inspect each candidate in the child and both parents. The viewer is bundled with the workflow. Set `mosaic.igv_report: false` to skip these two outputs. In container mode the reporting rule uses `containers.igv-reports`. [Parental candidate report](../MOSAIC.md#inspecting-transmitted-parental-candidates-in-igv)

`min_child_alt` sets the minimum alternate fragments in the child (4–200, default 4). `max_parental_alt` sets the maximum in each parent for child mosaic PASS (0 or 1, default 1). For example, `min_child_alt: 5` and `max_parental_alt: 0` select the five-fragment, zero-parental-support rule. Candidates that fail an additional PASS criterion remain available in REVIEW.

Set `min_child_alt_mapq` to an integer from 0 to 254 to require a known median MAPQ at least that high among the child’s ALT-supporting fragments. The default is `null`. The child median applies to both child mosaics and transmitted parental mosaics. The independent `min_parent_alt_mapq` examines the transmitting parent. Newly measured mosaic candidates have child ALT fragments with known MAPQ 30–254, so child floors ≤30 have no effect on those decisions. An enabled floor can flag a missing median when reclassifying legacy evidence. The opt-in threshold of 50 and fixed low-MAPQ annotations were evaluated on HG002 alignments made with BWA-MEM 0.7.17. Calibrate the cutoff for other aligners. [Child MAPQ results by VAF and scored region](../benchmarks/mosaic_giab80x/replays/child_alt_mapq/README.md)

For an 80× low-VAF parental shortlist, set `min_parent_balance_z: 5`, `max_parent_depth_ratio: 1.5` and `require_parent_phase: false`. This in-sample GIAB profile retains calls without an informative marker. The existing broad defaults keep the imbalance and depth options unset. Check both thresholds against the carrier’s coverage median before applying the 80× profile. At the default overdispersion, even the minimum four ALT fragments require at least 46 usable fragments for z ≥ 5. The measured caps in the independent blood trio were 43 fragments in both parents, so parental PASS was impossible under the combined profile. [Independent trio results](../benchmarks/mosaic_platinum1463/README.md) The earlier profile with `require_parent_phase: true` and z ≥ 3 is available for comparisons that specifically require partial-haplotype evidence. [GIAB counts and sensitivity by VAF](../benchmarks/mosaic_giab80x/replays/README.md)

The cap compares the transmitting parent’s usable fragment count with a sample-specific reference. By default the denominator comes from chromosome-coverage QC, the median of the 22 chromosome mean **read** depths. Set `parent_depth_table` to a TSV with `sample` and `autosomal_median_depth` to supply a different reference. Each completed family run writes `.parent_fragment_depth.tsv` in this format, with the median **fragment** depth over all nominated allele rows before tier selection. To use it, save the table from a prior broad run under an independent path and supply that path in the next configuration. A run covering multiple families needs one table containing all parents. Changing the measurement scale changes the effective cutoff and requires its own evaluation.

To select child PASS calls with at least five child ALT fragments and zero parental ALT fragments, confirm that `bcftools query -l` lists the child, father and mother in that order. The count expression below returns 450 calls from the original `74c5a93` VCF and 455 from the later `2610686` VCF. [Original callset audit](../benchmarks/mosaic_giab80x/audit/README.md)

```bash
bcftools view -f PASS -i 'INFO/CLASS="child_mosaic" && FMT/AD[0:1]>=5 && FMT/AD[1:1]=0 && FMT/AD[2:1]=0' family.vcf.gz
```

Current family VCFs also have FORMAT/AMQ. To add a child ALT median MAPQ floor of 50 to the count filter, use the child’s first sample field:

```bash
bcftools view -f PASS -i 'INFO/CLASS="child_mosaic" && FMT/AD[0:1]>=5 && FMT/AD[1:1]=0 && FMT/AD[2:1]=0 && FMT/AMQ[0]>=50' family.vcf.gz
```

The `2610686` VCF predates FORMAT/AMQ. Its figure of **378** comes from applying the same count criteria and `child_alt_mapq >= 50` to its archived trio **evidence TSV**. In the fresh `f0e15ba` default family VCF both expressions were checked directly with bcftools 1.21. The count filter returned 455 alleles, and adding the child AMQ clause retained 378, with exact allele agreement against the fresh evidence. [Current family VCF](../benchmarks/mosaic_giab80x/replays/current_genome/default/GIAB.vcf.gz) · [VCF index](../benchmarks/mosaic_giab80x/replays/current_genome/default/GIAB.vcf.gz.tbi) · [Archived evidence and scoring inputs](../benchmarks/mosaic_giab80x/replays/genome/followup_default/manifest.json) · [Results by profile](../benchmarks/mosaic_giab80x/replays/child_alt_mapq/profiles.tsv)

Optional parental gates apply within `mosaic`. Set `parent_relative_depth_mode: mean` to compare the carrier with the mean of both relatives, or `pairwise` to require both relative-specific ratios in 0.7–1.4. All three local depths are normalized to the respective sample’s autosomal coverage median before comparison. The alternatives `mean_ci` and `pairwise_ci` also require that an out-of-range comparison’s own approximate 95% interval exclude 1. The VCF outlier flags describe the point window even when an interval-aware mode retains PASS. At 60/30/30 coverage, the independent Poisson model gives conditional flag rates of 8.85% (`mean`), 3.60% (`mean_ci`), 22.84% (`pairwise`) and 6.69% (`pairwise_ci`) among depth-eligible sites. [Calibration by depth and by VAF](../benchmarks/mosaic_giab80x/replays/coverage_gates/interval/README.md) The default mode is `"off"`. The standard workflow uses chromosome-coverage QC. For relative-depth gating, an external `trio_depth_table` must supply positive finite `autosomal_median_depth` values keyed by `sample` for all three members. When relative-depth gating is off, shard classification can run without that table. If a supplied calibration is missing or malformed, broad family reporting logs the issue, records the reason in the summary and omits the normalized annotations. Enabled relative-depth gates require a valid calibration. This calibration is separate from the parent-only absolute depth cap. Set `min_parent_alt_mapq: 50` to require a known median carrier ALT MAPQ of at least 50 (default null). A call failing either enabled gate goes to REVIEW with a reason. The cluster and IG annotations remain available for family-level review. [GIAB gate comparison by parent and VAF](../benchmarks/mosaic_giab80x/replays/coverage_gates/README.md)

For an archived VCF from `16cdf41`, this expression reproduces the historical raw-depth and ALT MAPQ recipe. It retains five of the 19 parental PASS alleles in the GIAB z ≥ 5 shortlist. `PARENT_REL_DP[1]` and `[2]` let you check whether the child and the other parent give different comparisons.

```bash
bcftools view -f PASS -i '(INFO/CLASS="paternal_mosaic" || INFO/CLASS="maternal_mosaic") && INFO/PARENT_REL_DP[0]>=0.7 && INFO/PARENT_REL_DP[0]<=1.4 && ((INFO/CLASS="paternal_mosaic" && FMT/AMQ[1:0]>=50) || (INFO/CLASS="maternal_mosaic" && FMT/AMQ[2:0]>=50))' family.vcf.gz
```

For a depth-aware review of individual sites, the following expression requires both a relative-depth flag and a sampling interval excluding equal carrier/relative depth. All nine relative-depth flags in the 19-call GIAB shortlist met this criterion. Windowed coverage and haplotype counts provide additional evidence for a segmental gain or loss. [GIAB context audit](../benchmarks/mosaic_giab80x/replays/context_audit/README.md)

```bash
bcftools view -f PASS -i 'INFO/PARENT_DEPTH_OUTLIER=1 && (INFO/PARENT_REL_DP_CI[1]<1 || INFO/PARENT_REL_DP_CI[0]>1)' family.vcf.gz
```
