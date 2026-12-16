TriosCompass expects to use the parent folder of TriosCompass_v2 (the repo clone folder) as the working space, so as to separate the Snakemake workflow from the working space.  

For chromosome-specific runs, set `ref.calling_contigs` to an ordered list such as
`[chr14]`. DeepVariant, HaplotypeCaller, and both Manta modes use those regions.
SVimmer and GraphTyper use the same list for merging and genotyping. Without
the setting, the primary callers use genome-wide defaults and SVimmer and
GraphTyper use chr1 through chr22. Configure the STR panel and the
`call_dnm.interval` BED for the same region when enabling those analyses.

### Use only MAPQ 60 reads for small-variant calling

Merge these keys into your run YAML to use the filter for both callers on chr14.
Choose a separate `output_dir` for each run when comparing against the baseline.

```yaml
ref:
  calling_contigs: [chr14]
deepvariant:
  mq60_only: true
gatk_hc:
  mq60_only: true
```

Each switch defaults to `false` and can be enabled independently. The workflow
selects alignments with MAPQ **exactly 60** from the sample's BAM or CRAM after
any configured mapping or read-group replacement. This excludes MAPQ 255
(unavailable) and applies no additional read-flag filters. Both enabled callers
share one temporary indexed BAM per sample under `<output_dir>/mq60/`.
Snakemake removes it after the callers finish. With `ref.calling_contigs` set,
the filter reads only those contigs and requires an indexed source alignment.
Omit the contig setting for whole-genome calling.

### Run small-variant DNMs on CPUs

For a trio with indexed BAM or CRAM inputs, set both caller backends to
`cpu` in the run YAML. For example, merge these settings into a chr14 pilot
configuration with a matching `call_dnm.interval` BED:

```yaml
output_dir: output_chr14_cpu_mq60
ref:
  calling_contigs: [chr14]
deepvariant:
  backend: cpu
  mq60_only: true
gatk_hc:
  backend: cpu
  mq60_only: true
```

Target `output_chr14_cpu_mq60/dnm_vcf/GIAB.dnm.vcf.gz` for family `GIAB`.
This schedules Google DeepVariant (short-read WGS), Broad GATK HaplotypeCaller,
and Broad GATK GenotypeGVCFs on CPUs. The family VCF uses the existing
joint-calling and DNM filters. Use a fresh `output_dir` when changing backends.
The caller output directories keep their historical `_pb` names so the same
downstream targets work with either backend.

Each caller defaults to `backend: parabricks` and can be switched independently.
With Apptainer/Singularity enabled, DeepVariant uses the pinned
`google/deepvariant:1.6.1` CPU image. Set `containers.deepvariant_cpu` to a local
CPU SIF on offline clusters. On Biowulf the installed image is
`/usr/local/apps/deepvariant/1.6.1/libexec/deepvariant-cpu.sif`.
GATK uses the existing `gatk4` environment or configured `containers.gatk4`
image. For native CPU DeepVariant, provide `run_deepvariant`, `python3` and
`tabix` on the worker `PATH`, plus `samtools` for chromosome jobs. The pinned
CPU image includes these tools. The CPU thread settings are `threads.deepvariant_cpu` (shards) and
`threads.gatkhc_cpu` (PairHMM threads).

For an MQ60 comparison, keep both backends fixed, run once with each
`mq60_only` switch set to `false` and once with both set to `true`, and give
each run its own output directory. Starting from FASTQs also schedules the
workflow's GPU alignment step. Targeting `all` can add GPU QC jobs.

### Parallelize CPU calling by chromosome on SGE

Set `small_variants.scatter_by_chromosome: true` to run an independent job for
each sample, chromosome and CPU caller. For each chromosome, GLnexus jointly
genotypes the family's three DeepVariant gVCFs. GATK combines the three
HaplotypeCaller gVCFs with CombineGVCFs and then runs GenotypeGVCFs. Once
the chromosomes finish, the workflow concatenates each caller's trio VCFs
in FASTA index order, indexes the result, and runs the existing DNM filters.
The scatter option defaults to `false` and applies to each selected CPU backend.

For a whole-genome MQ60 run, add this overlay *after* your existing dataset
and MQ60 pilot YAMLs. Set `output_dir` to a fresh directory and replace the
BED path with the whole-genome callable BED used by your original run:

```yaml
output_dir: output_wgs_cpu_mq60
small_variants:
  scatter_by_chromosome: true
ref:
  calling_contigs: []
call_dnm:
  interval: /path/to/your/whole-genome.callable.bed
deepvariant:
  backend: cpu
  mq60_only: true
gatk_hc:
  backend: cpu
  mq60_only: true
```

With `calling_contigs: []`, the workflow assigns every sequence in the
reference index to one BED. It builds a missing index before expanding the jobs. For a human
reference, the numbered chromosomes, X, Y and mitochondrial chromosome get
one job group each. Each auxiliary sequence shares a group with the preceding
chromosome in reference order (leading sequences share the first group).
For an explicit list such as `[chr5, chr14]`, the workflow requests only the
listed contigs and assigns each its own job. The BED under `call_dnm.interval`
limits the final DNM candidates independently.

DeepVariant 1.6.1 excludes some human contigs internally, including
`chr1_KI270706v1_random`. Each CPU DeepVariant job checks its gVCF index
against the requested contigs and warns in the job's stderr if any have
no records. Reference blocks count as records. The warning gives the count
and up to five names. The job can finish with an empty shard, but a DNM that
requires agreement between both callers cannot be reported on a contig
absent from the DeepVariant gVCF. This check detects missing contigs only.

Using the shell variables from your SGE pilot, save the overlay as
`$PILOT/wgs.yaml` and run from the original analysis working directory:

```bash
target="output_wgs_cpu_mq60/dnm_vcf/${FAMILY}.dnm.vcf.gz"
snakemake "$target" --snakefile "$REPO/workflow/Snakefile" \
  --profile "$PROFILE" --configfile "$BASE" "$PILOT/mq60.yaml" "$PILOT/wgs.yaml" \
  --conda-frontend conda --jobs 12 --dry-run --printshellcmds
```

Remove `--dry-run` to submit. Here `--jobs 12` is an example cap on concurrent
SGE jobs. Set it to fit your queue and memory allowance. Use the checkout's
`workflow/profiles/sge` or merge `config.yaml`, `cluster.yaml` and
`sge-submit.py` together into your site profile, preserving site settings.
The profile checks one job every two seconds across all jobs. Set
`max-status-checks-per-second` to your site's permitted rate. The submitter
converts Snakemake `runtime` minutes to Grid Engine wall time. An explicit
`h_rt` takes priority, with a ten-hour fallback in `cluster.yaml`. The
submitter only sets a per-file size limit when explicitly requested with
`h_fsize` or `file_size`.

The calling jobs inherit `threads.deepvariant_cpu` and `threads.gatkhc_cpu`.
In an SGE profile's `set-resources` list use `deepvariant_cpu_chrom` and
`gatkhc_cpu_chrom` for per-job memory and `h_rt` overrides. The chromosome
joint-calling rules are `glnexus_dv_chrom`, `gatk_combine_gvcf_chrom` and
`gatk_genotype_gvcf_cpu_chrom`. Both callers share the same indexed MQ60 BAM
per sample when enabled.

The scattered DeepVariant job uses samtools to check the alignment's read-group
sample ID against the pedigree. It then passes that ID explicitly so a
chromosome with no calls keeps the correct sample column. The pinned CPU image
includes samtools.

Per-sample chromosome gVCFs and indexes remain available under
`{output_dir}/deepvariant_cpu_chrom/{chromosome}/{sample}.g.vcf.gz` and
`{output_dir}/gatkhc_cpu_chrom/{chromosome}/{sample}.g.vcf.gz`. GATK's combined family gVCFs
are under `{output_dir}/gatk_combine_gvcf_chrom/{family}/`. To also materialize
whole-genome sample gVCFs or a combined GATK family gVCF, request the existing
`deepvariant_pb`, `gatkhc_pb` or `gatk_combine_gvcf` output paths as targets.
Chromosome gathers write compressed, indexed files by default. To obtain a
plain sample gVCF or genotyped GATK trio VCF, request its existing path with
the final `.gz` removed. The workflow decompresses the gathered file on demand.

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

### CRAM inputs for QC and structural variants

For CRAM samples, Telomerecat, Parabricks CollectMultipleMetrics, and smoove
share a temporary indexed BAM per sample. Snakemake removes the BAM and BAI
after their last consumer finishes. The default location is
`{output_dir}/cram_compatibility`. Set `bam_input.compatibility_dir` to use a
different directory with room for a decoded BAM per active sample. In a
multi-node workflow, this directory must be visible to every producing and
consuming job. Callers that support CRAM continue to receive the primary
alignment.

For a regional run, `bam_qc.collectwgsmetrics.intervals` accepts the path to
one Picard interval list with the same sequence dictionary as `ref.sequence`.
Omitting it preserves the default whole-genome metrics.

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

For prealigned inputs, put the child and parent BAM or CRAM paths in the sample
sheet's existing `BAM` column and set `bam_input.reset_RG: false` to pass them
directly to RUFUS. Each member can use either format. BAM requires a BAI or CSI
index and CRAM requires a CRAI. For CRAM, `ref.sequence` must match the encoding
reference. The wrapper passes it as both `-r` and `-cr` to a CRAM-capable RUFUS
build. Samtools must be available in the RUFUS environment for header validation.
The helper checks read-group sample names, stages distinct filenames and indexes,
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
