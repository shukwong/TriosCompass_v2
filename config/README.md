TriosCompass expects to use the parent folder of TriosCompass_v2 (the repo clone folder) as the working space, so as to separate the Snakemake workflow from the working space.  

For chromosome-specific runs, set `ref.calling_contigs` to an ordered list such as
`[chr14]`. DeepVariant, HaplotypeCaller, and both Manta modes use those regions.
SVimmer and GraphTyper use the same list for merging and genotyping. Without
the setting, the primary callers use genome-wide defaults and SVimmer and
GraphTyper use chr1 through chr22. Configure the STR panel and the
`call_dnm.interval` BED for the same region when enabling those analyses.

### Choose MQ60 filtering for small-variant calling

Set `mq60_only` and `mq60_mode` independently for each caller in the run YAML.
For example, to run both CPU callers on their original indexed alignments
for chr5 and chr13, merge these settings into the pilot configuration.

```yaml
output_dir: output_native
small_variants:
  scatter_by_chromosome: true
ref:
  calling_contigs: [chr5, chr13]
deepvariant:
  backend: cpu
  mq60_only: true
  mq60_mode: native
gatk_hc:
  backend: cpu
  mq60_only: true
  mq60_mode: native
```

| Settings | DeepVariant | HaplotypeCaller | Extra BAM |
| --- | --- | --- | --- |
| `mq60_only: false` (default) | Caller defaults | Caller defaults | None |
| `mq60_only: true`, `mq60_mode: native` | MAPQ ≥ 60 | MAPQ = 60 | None |
| `mq60_only: true`, `mq60_mode: bam` (default mode) | MAPQ = 60, proper pairs | MAPQ = 60, proper pairs | One per sample |

**Native mode** works with CPU backends only, with or without chromosome
splitting. It passes `--make_examples_extra_args=min_mapping_quality=60` to
[DeepVariant 1.6.1](https://github.com/google/deepvariant/blob/v1.6.1/deepvariant/make_examples_options.py#L269-L276)
and `--minimum-mapping-quality 60 --maximum-mapping-quality 60` to
[GATK HaplotypeCaller](https://github.com/broadinstitute/gatk/blob/4.3.0.0/src/main/java/org/broadinstitute/hellbender/engine/filters/MappingQualityReadFilter.java#L20-L42).
DeepVariant's minimum alone cannot exclude higher values, including MAPQ 255
(unavailable). Each caller retains its usual read filters. The workflow adds
no proper-pair requirement in this mode. Supply a matching index alongside
each input alignment, as for an unfiltered run.

**BAM mode** works with CPU and Parabricks backends. Samtools selects each
alignment with `-f 3 -F 12 -e 'mapq == 60'`. Both ends must be marked mapped
and the read must be flagged paired and properly paired. The MAPQ test is
per alignment, so a MAPQ 60 read can survive when its mate has MAPQ 59.
The filter runs after any configured mapping or read-group replacement.
Both callers can share the temporary indexed BAM under
`<output_dir>/mq60/proper_pairs/`. Snakemake removes it after use and leaves
the original alignment unchanged. With `ref.calling_contigs` set, the filter
reads only those contigs using the same alignment index as coverage QC, even
when QC is disabled. Whole-genome BAM filtering scans the alignment directly
and does not need a source index.

Finish active jobs before updating the checkout.
Existing configurations with `mq60_only: true` and no mode select BAM filtering,
which now excludes improper pairs. Use a fresh `output_dir` for each comparison
and update the Snakemake target to match, for example
`output_native/dnm_vcf/FAM_00803.dnm.vcf.gz`. Older MAPQ-only BAMs under
`<output_dir>/mq60/` used a different selection. Differences between native
and BAM results can reflect pairing as well as mapping quality.

#### Reusing results after an MQ60 change

Keep the `.snakemake` directory with the results. For a DNM or chromosome
gather target, the controller checks the recorded sample inputs and caller
arguments. This includes upgrades from the older MAPQ-only BAM path, even
if the temporary BAMs have already been removed. A current parental gVCF
can be reused after its source BAM and index are archived. If a changed filter requires
a new call and the necessary BAM is unavailable, the controller stops and
names the missing file. Restore that file and its index before retrying.

Use Snakemake's default rerun triggers when changing filters. For DNM
and chromosome gather targets, the controller also checks recorded inputs
and parameters for the MQ60 BAM filter and sample callers under
`--rerun-triggers mtime`. This extra check is specific to those stages.
When targeting an individual sample gVCF or joint-genotyping job directly,
timestamp-only checks can miss a mode change. Use the default triggers for
those targets. If metadata is missing, use a fresh output directory or
verify the original settings independently. The gVCF filenames are the
same across modes.

#### Reuse an index written just before its alignment

By default, the newest nonempty BAI, CSI or CRAI alongside an input BAM or CRAM
must be at least as recent as the alignment. For a verified matching pair with a
small timestamp difference, merge the following setting into the existing
`bam_input` section of your run YAML (for example, `config/common.yaml`).

```yaml
bam_input:
  reset_RG: false
  index_mtime_tolerance_seconds: 60
```

Use a nonnegative integer number of seconds. The default is `0`. With `60`, an
index exactly 60 seconds older qualifies. Missing, empty or older-than-allowed
indexes trigger a rebuild under `<output_dir>/chromosome_coverage/indexes/`.
Input files and timestamps are left untouched. The tolerance applies to regional
MQ60 BAM filtering and indexed chromosome coverage for existing alignments. It
does not relax checks for newly mapped or read-group-replaced alignments, or
change how native-mode or unfiltered callers locate their own indexes.

Only enable this for indexes known to match their alignments. A stale index can
silently omit reads. File times alone cannot establish a match. Regional MQ60
BAM workers recheck older indexes using GNU `date -r` with nanosecond precision.
Samtools may still warn about the timestamp of a matching older index.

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
  mq60_mode: native
gatk_hc:
  backend: cpu
  mq60_only: true
  mq60_mode: native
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
image. For native CPU DeepVariant, provide `run_deepvariant`, `python3`,
`tabix` and `samtools` on the worker `PATH`. The pinned CPU image includes
these tools. The CPU thread settings are `threads.deepvariant_cpu` (shards) and
`threads.gatkhc_cpu` (PairHMM threads).

CPU DeepVariant requires at least one read group. Every `@RG` must have
exactly one `SM` tag matching the pedigree sample ID. The workflow checks
the header before calling and supplies that ID explicitly, so even an empty
gVCF keeps the correct sample name for GLnexus. This applies with and without
chromosome splitting.

For an MQ60 comparison, keep both backends fixed, run once with each
`mq60_only` switch set to `false` and once with both set to `true`, and give
each run its own output directory. Starting from FASTQs also schedules the
workflow's GPU alignment step. Targeting `all` can add GPU QC jobs.

### SHIROKANE SGE profile

Use the [bundled profile](../workflow/profiles/sge) with Snakemake 7.32.4 on
HGC's Altair Grid Engine. Keep the checkout, analysis directory, environments
and images visible at the same paths on the controller and workers. Pass your
dataset YAML explicitly. For Parabricks, set `parabricks.singularity_cmd` in
that YAML to a working local image command with `--nv` and the required HGC
mounts. The example binds for `/data,/fdb,/lscratch` are specific to Biowulf.

The SGE profile disables Snakemake's per-rule benchmark TSVs for all rules.
This avoids a `psutil.NoSuchProcess` failure when Snakemake starts monitoring
a container. The same setting applies when you run Snakemake directly inside
a Grid Engine job with `JOB_ID` and one of `SGE_ROOT`, `SGE_O_WORKDIR` or
`SGE_TASK_ID` set. Use `qreport -j JOB_ID` for elapsed time, CPU usage and
peak virtual memory. Existing TSVs are left in place. Local and Slurm runs
continue to collect benchmarks.

#### Check the scheduler before running a family

From an HGC session with the workflow environment activated, set `REPO` to
your checkout. The following example only previews a command.

```bash
PROFILE="$REPO/workflow/profiles/sge"
"$PROFILE/sge-submit.py" --preview /dev/stdin <<'EOF'
# properties = {"type":"single","rule":"deepvariant_cpu_chrom","threads":8,"jobid":1,"resources":{"mem_mb":65536}}
EOF
```

Expect `-pe def_slot 8`, `-l s_vmem=8192M`, `-l h_rt=10:00:00` and no GPU.
A Snakemake dry run shows job totals, without invoking the submitter.

**One-time site check.** [Snakemake's synchronous executor](https://github.com/snakemake/snakemake/blob/v7.32.4/snakemake/executors/__init__.py)
uses `qsub -sync y`. Confirm that HGC's local wrapper accepts it and `h_rt`,
waits for completion and returns a failed job's nonzero status. The following
commands submit two tiny jobs on SHIROKANE. Run them from a writable shared
directory. The first must print `expected 0, got 0` and the second must return
a nonzero code. Check both log files for the corresponding worker message.

```bash
(
  pilot=$(mktemp -d "$PWD/age-check.XXXXXXXX") || exit 1
  cd "$pilot" || exit 1
  for rc in 0 17; do
    printf '#!/bin/bash\necho "worker exit %s"\nexit %s\n' "$rc" "$rc" > "probe-$rc.sh"
    status=0
    qsub -sync y -cwd -S /bin/bash -pe def_slot 1 -l s_vmem=2000M -l h_rt=00:05:00 \
      -o "$pilot/probe-$rc.out" -e "$pilot/probe-$rc.err" "probe-$rc.sh" || status=$?
    printf 'expected %s, got %s\n' "$rc" "$status"
    cat "$pilot/probe-$rc.out"
  done
)
```

Stop before running the workflow if either job returns immediately, fails to
start, or reports the wrong outcome. Use [`qstat` and `qreport -j JOB_ID`](https://gc.hgc.jp/uge/uge-essential/)
to diagnose the problem. The default profile does not parse accounting text.
Each `qsub` process waits for its own job and returns its exit status to
Snakemake. Other independent jobs can run in parallel. The profile allows up
to 100 queued and running jobs combined, with one new submission every 10
seconds. Actual concurrency depends on available slots, memory and GPUs.
Check [`qfree`](https://gc.hgc.jp/uge/uge-qfree/) for group limits. Use
`--jobs 1` for a small pilot and omit it to use the default. Keep the
controller alive. After an interruption, check `qstat` before restarting.
Synchronous mode does not use the asynchronous cancellation hook.

#### Resource mapping

- [HGC multiplies `s_vmem` by the slot count](https://gc.hgc.jp/uge/uge-def-slot/).
  The profile rounds `mem_mb / threads` up to whole `M` units. An explicit
  `s_vmem` is a per-slot override. Remove old overrides that repeat job totals.
  `disk_mb` never becomes a file-size cap. Use `h_fsize` only when intentional.
- The worker template limits math libraries to one thread while Python
  loads the workflow. Snakemake sets thread counts for each shell command.
  The MQ60 BAM filter requests 8192 MB total, or `s_vmem=2048M` per slot
  with its default four threads.
- Each `deepvariant_cpu_chrom` job requests 64 GiB total for all its
  processes, including the parallel example generators. The default eight
  slots receive `s_vmem=8192M` each. Check `maxvmem` in `qreport -j JOB_ID`
  against the job total when diagnosing a worker that received SIGXCPU.
  Grid Engine can send this signal for excess virtual memory or CPU time.
- CPU HaplotypeCaller and GenotypeGVCFs each request 32 GiB of virtual
  memory per chromosome job.
  `gatkhc_cpu_chrom` uses four slots at `s_vmem=8192M` each and
  `gatk_genotype_gvcf_cpu_chrom` uses one slot at `s_vmem=32768M`.
  These overrides leave the default `mem_mb=16000` and Java heap limit
  (`-Xmx12800m`) unchanged. If you change the slot count, adjust
  `s_vmem` to keep the same job total.
- An explicit `h_rt` in `HH:MM:SS` takes priority over `runtime` in minutes.
  With neither, the fallback is 10 hours. The profile requests `ljob` for
  CPU jobs over 48 hours and `lmem` instead when rounded memory exceeds
  768 GiB. [HGC's limits](https://gc.hgc.jp/uge/queue/) are 62 days for
  long CPU jobs, 14 days for high-memory jobs and four days for GPU jobs.
- Only rules requesting `gpu` get a GPU. The default is `l4`. Set
  `SHIROKANE_GPU=a100` or `SHIROKANE_GPU=h100` in the controller environment
  after confirming allocation and image compatibility. [HGC retired `v100`
  on March 31, 2026](https://gc.hgc.jp/uge/uge-resource/). The profile
  uses the workflow's own Parabricks image.
- Host memory for `collectmultiplemetrics`, `gatkhc_pb`, `deepvariant_pb`
  and optional structural variant jobs starts from the project's Biowulf
  estimates. Check peak memory, elapsed time and output completeness on a
  representative family before scaling. A 144-hour chromosome job will
  request `ljob`. Lower its `h_rt` if measurements justify the shorter queue.

For a different Grid Engine site with working `qacct`, the old asynchronous
path remains available. In a site copy, replace `cluster-sync` with
`cluster: "/absolute/path/to/sge-submit.py --async"`, `cluster-status: sge-status.py`,
`cluster-cancel: sge-cancel.py` and `cluster-cancel-nargs: 1`. Set a site-approved
`max-status-checks-per-second`. Review the PE, memory and GPU mappings in
`cluster.yaml` before using that copy. The asynchronous status hook requires
both `failed` and `exit_status` to be zero in the latest matching master job
record. If the job leaves `qstat` during migration or rescheduling
(`qacct` field `failed` equal to 24 or 25), the hook waits for the next
attempt. It allows up to ten minutes for a final accounting record to
appear before reporting failure. This does not change synchronous submission.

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
  mq60_mode: native
gatk_hc:
  backend: cpu
  mq60_only: true
  mq60_mode: native
```

With `calling_contigs: []`, the workflow assigns every sequence in the
reference index to one BED. With a current index, Snakemake sees the chromosome
jobs during initial planning. This lets it rerun interrupted shards before
gathering and apply `--until` and `--omit-from` to the chromosome rules.
For a gather target, `--omit-from small_variant_scatter_index` stops the
scatter before chromosome jobs are created. The same applies when omitting
`<output_dir>/small_variant_intervals/reference.fai`. Snakemake can still
build the reference FASTA index if needed.

If the index is missing or needs rebuilding (for example, after a changed
samtools image, a symlink timestamp change or an interrupted indexing job),
ordinary runs wait for `genome_faidx` before discovering chromosomes.
If a rebuild coincides with incomplete job markers or with `--until` or
`--omit-from` on chromosome jobs, Snakemake needs those jobs during initial planning.
In that case the workflow scans the FASTA once for sequence names in order,
even for a dry run. This scan skips empty records that `samtools faidx`
omits. The BEDs still use the rebuilt index for lengths.

With the FASTA archived, keep the complete `.fai`, interval BEDs and
`.snakemake` directory with the results. If all GLnexus chromosome VCFs
are ready, the DeepVariant DNM target can build or refresh the combined
trio VCF and run slivar in one invocation. If you restrict the controller
with `--allowed-rules`, include `deepvariant_trio_gather` to permit a refresh.
With only `call_dnm_dv` allowed, the workflow can reuse a current combined
VCF. Adding `deepvariant_trio_gather` permits concatenation of current
chromosomes. If a filter change requires new sample calls or GLnexus
genotypes, remove `--allowed-rules` or include all the rules named in the
error. These checks apply even when the FASTA is available.

For GATK, a controller restricted to `call_dnm_gatk` can reuse a current
normalized VCF. If the trio VCF has changed, allow `gatk_cgp` to normalize
it with the reference FASTA. If chromosome calls have changed, also allow
`gatk_trio_gather` to rebuild the trio first. Removing `--allowed-rules`
lets Snakemake run all required steps.

With the FASTA available, a restricted GATK run can stop at a reference
index, interval BED, or chromosome call even if normalization is stale.
For example, use `--until gatk_genotype_gvcf_cpu_chrom` for all selected
chromosomes or `--until` with a chromosome VCF path for just that file.
A rule name requests all its outputs, including compressed VCFs and their
indexes. A file path limits the request to that file and its prerequisites.
When stopping a merged trio run at one caller’s chromosome, the controller
checks only the requested branch and any shared prerequisites.

Allow every step needed to reach the stop. For example, after a failed
child call, a chromosome genotype retry needs `gatkhc_cpu_chrom`,
`gatk_combine_gvcf_chrom` and `gatk_genotype_gvcf_cpu_chrom`. If any of
those steps is excluded or the BAM needed for the retry is unavailable,
the workflow stops before it can reuse a stale combined gVCF. A current
parental gVCF can still be reused without its original BAM. An interruption
on another chromosome does not block a single-file retry.

If you also request a DNM output in `--until` or use `--omit-from`, the
workflow retains the full checks for stale calls.

Use `--until gatk_trio_gather` or `--until` with the specific
gathered trio VCF to stop before normalization. This leaves any incomplete
normalization records in place for a later retry. A full DNM run still
checks the VCF supplied to slivar, including GATK normalization, the trio
gather and the chromosome jobs that produced it. If you refreshed only the trio VCF
after changing `mq60_only` or `mq60_mode`, restore the FASTA so the workflow can normalize
the new calls before running slivar. The same applies if you change
`ref.calling_contigs` or force upstream work.

For an interrupted sample call, gather or normalization, keep the incomplete
markers, restore the FASTA and rerun with `--rerun-incomplete` (enabled in
the SGE profile). This covers a missing output and a partially written VCF
that can still be read. Ordinary cleanup of temporary chromosome files
leaves no such markers.

An archived BED must match the requested contigs and coordinates in order.
Extra annotation columns and a missing final newline are accepted. You can
use `--until small_variant_scatter_index` or `--until` with a specific BED
to prepare those files from a complete index without validating unrelated
BEDs. With the FASTA archived, run reference-only `--until` and `--omit-from`
separately. Snakemake 7 can otherwise reschedule a gather without its VCF
inputs, so the workflow rejects that combination before replacing files.

For a human reference, the numbered chromosomes, X, Y and mitochondrial
chromosome get one job group each. Each auxiliary sequence shares a group with the preceding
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
  --conda-frontend conda --dry-run --printshellcmds
```

After the [SHIROKANE site check](#shirokane-sge-profile), remove
`--dry-run` to submit. The example uses the profile default of 100 outstanding
jobs. To lower that cap for a specific run, add `--jobs 12`. When updating
an existing site copy, keep `config.yaml`, `cluster.yaml`, `sge-submit.py`
and `sge-jobscript.sh` together and reapply your local settings.

The calling jobs inherit `threads.deepvariant_cpu` and `threads.gatkhc_cpu`.
In an SGE profile's `set-resources` list use `deepvariant_cpu_chrom` and
`gatkhc_cpu_chrom` for per-job memory and `h_rt` overrides. The chromosome
joint-calling rules are `glnexus_dv_chrom`, `gatk_combine_gvcf_chrom` and
`gatk_genotype_gvcf_cpu_chrom`. Only callers using BAM mode share the temporary
indexed MQ60 BAM for each sample.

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

### De novo mutation clusters

The default workflow writes a cluster membership table and an SNV summary for each family using its final consensus child VCF. Set `call_dnm.cluster_reports: false` to skip the reports in the default run. To request just these reports for all configured trios, use the Snakemake target `dnm_cluster_summaries`. For one trio, target `{output_dir}/dnm_vcf_summary/{fam}.dnm_snv_summary.tsv`. The same rule also writes `{fam}.dnm_clusters.tsv` in that directory.

```yaml
call_dnm:
  cluster_reports: true
  cluster_distance_bp: 46415
```

Set the maximum gap to a nonnegative integer in base pairs. Within one chromosome, two or more distinct de novo SNV or indel alleles form a cluster when each consecutive pair of VCF start positions lies within the gap, inclusive. A chain can span more than the configured distance. An indel can connect two SNVs. A gap of zero groups only distinct alleles at the same position.

The SNV summary has three rows per trio (`all`, `clustered`, `unclustered`). Each row counts `C>A`, `C>G`, `C>T`, `T>A`, `T>C`, and `T>G`, combining each substitution with its reverse complement. Transitions are the `C>T` and `T>C` counts combined. The other four classes are transversions. Ts/Tv is `NA` when the transversion count is zero. A trio with no calls gets three zero-count rows and a cluster table containing just its header.

The GIAB 80× preset enables phasing by default. With `phasing.enable: true`, the rule joins the trio's parental-origin calls by chromosome, position, REF, and ALT. A cluster is maternal or paternal when at least one member has that origin and all resolved members agree. It is mixed when both parents are represented and undetermined when no member has a resolved origin. Each member retains its own origin, including undetermined calls. With phasing disabled, all origins are undetermined. The `all` row gives the trio's cluster counts by origin, including clusters made up entirely of indels.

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

### Chromosome coverage and parental sex checks

The two checks run by default for human WGS FASTQ input. ONYX reads the original R1/R2 pairs from the alignment PEP and compares each pedigree member with the expected X/Y pattern. Both parents in every family must pass before `fq2bam` or any variant caller starts. Each gate checks the report against every pedigree member. Updating a PED can rerun ONYX checks and downstream FASTQ alignments. After alignment, the workflow measures chromosome depth on the effective BAM or CRAM and generates the coverage report. Callers also depend on that coverage check. Child discrepancies are reported for review.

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
    method: mosdepth
```

**Raw-read check.** The default budget is 50,000 pairs per sample. Sampling uses bounded prefixes of the supplied lane pairs in deterministic order. ONYX compares distinct X and Y marker hits against its human hg38 k=33 preset. A normalized Y marker score of at least 0.26 yields an XY-like pattern. This workflow requires at least 1,000 sampled pairs and 1,000 distinct X marker hits for an interpretable call. A parental mismatch, a conflicting parental PED sex code or an indeterminate parental ONYX result blocks alignment and calling. The report records the measured inputs, scores and decision for each family member. [ONYX](https://github.com/omics-tools/onyx)

The first ONYX run downloads the published `human_hg38_k33_v1` database and checks its SHA-256. For offline runs or shared installations, set `fastq_input.onyx.database` to the extracted preset directory containing `build_info.json` and `kmc/k33/`. The workflow supplies a pinned Conda environment and BioContainers image. Set `containers.onyx` to use a local image. For BAM input, supply `fastq_input.onyx.manifest` to apply the same raw-read gate. It is a tab-separated table with `SAMPLE_ID`, `R1` and `R2` columns, one row per pair of files, with paths absolute or relative to that table. BAM-only runs without such a table use the post-alignment gate.

**Post-alignment check.** By default the workflow runs mosdepth 0.3.3 on each indexed BAM or CRAM. It supplies a BED of contiguous A/C/G/T reference positions on canonical chromosomes, including lowercase bases. The options `-Q 20 -F 3844` exclude low-mapping-quality, unmapped, secondary, supplementary, duplicate and QC-failed alignments. Mosdepth follows internal CIGAR operations and corrects overlapping mates. Set `containers.mosdepth` to use a local image containing mosdepth 0.3.3 and Python 3. The workflow supplies the mask with `--by` and uses `-n` to omit the genome-wide per-base file. It follows the [input index timestamp policy](#reuse-an-index-written-just-before-its-alignment), including the optional tolerance. [Mosdepth usage and counting method](https://github.com/brentp/mosdepth/tree/v0.3.3#usage)

For example, with four allocated CPUs, the native measurement for one BAM is equivalent to the following command. The workflow creates `eligible.bed` from the indexed FASTA and checks its contigs against the alignment header.

```sh
MOSDEPTH_PRECISION=12 mosdepth -n -Q 20 -F 3844 -t 3 -f reference.fa --by eligible.bed HG002 HG002.bam
```

The median table has one column per sample. The second table contains mean depth, mode, percent uncovered and percent at ≥20×. The mean is the native sum of depths divided by the A/C/G/T base count. The workflow recovers base counts from the native cumulative distribution, written with `MOSDEPTH_PRECISION=12`. The median averages the two middle ranks. If mosdepth omits enough of a sparse or very deep tail to leave a statistic uncertain, the workflow uses native per-base output for that chromosome. Zero-depth positions contribute to mean, median and both percentages. Equal-frequency modes use the lowest positive depth. A wholly uncovered chromosome has median zero and mode `NA`. A chromosome with no eligible positions has undefined depth statistics.

Native files are under `chromosome_coverage/mosdepth/{subj}/`. The `.mosdepth.summary.txt` file reports length, sum of depths, mean, minimum and maximum. Chromosome rows use the full reference span and `_region` rows use the supplied BED. The `.mosdepth.global.dist.txt` and `.mosdepth.region.dist.txt` files give the fraction of bases reaching each depth for those two territories. The indexed `.regions.bed.gz` contains the mean for each A/C/G/T interval. Mosdepth also supports per-base, threshold-count and quantized BED output when requested separately. [Native output formats](https://github.com/brentp/mosdepth/blob/v0.3.3/README.md)

Explicit `method: bedcov` and `method: whole` retain the earlier samtools collectors for reproducing historical reports. The sampled collector uses 32 evenly spaced 1 kb windows per nuclear chromosome and one centered window for MT. The legacy whole-chromosome A/C/G/T report also accepts the optional `mosdepth_table` comparison TSV with sample, chromosome, eligible base count, mean, median, positive mode, uncovered count and uncovered percentage.

The autosomal baseline is the median of the mean depths on chromosomes 1–22. X/A and Y/A use the same measurement territory as that baseline. The mean and breadth used for these checks also respect the reference-base setting. A coverage call requires all 24 nuclear contigs, median autosomal depth ≥5×, median autosomal breadth ≥50% and X breadth ≥25%. A missing nuclear chromosome is reported as `NA`. A measured chromosome with no aligned bases has zero depth.

| Coverage pattern | X/A | Y/A | Additional condition |
| --- | --- | --- | --- |
| XX-like | 0.75–1.25 | ≤0.05 | — |
| XY-like | 0.30–0.70 | 0.08–0.80 | Y breadth ≥5% |

Both checks use PED column 5, or the parent ID in the child’s PED record when a parent's sex code is unknown. A confident parental coverage mismatch or a contradiction between parental role and recorded sex blocks calling. An indeterminate coverage pattern is flagged for review. Coverage patterns depend on the measured reference territory and sequencing design.

| File under the output directory | Contents |
| --- | --- |
| `onyx/sex_checks.tsv` | FASTQ sample size, distinct X and Y markers, ONYX scores, expected and observed patterns, and status for each pedigree member. |
| `chromosome_coverage/samples/mosdepth/{subj}.tsv` | Chromosome statistics derived from native mosdepth output for one sample. |
| `chromosome_coverage/samples/bedcov/{subj}.tsv` | One row per sampled interval with zero-based, half-open coordinates, contig length, summed depth, covered bases, per-window median and mode, and a histogram of depth and base counts. |
| `chromosome_coverage/samples/{whole_acgt,bedcov_windows_acgt}/{subj}.tsv` | Counts of eligible reference bases at each depth, per whole chromosome or per sampled interval. |
| `chromosome_coverage/chromosomes.tsv` | Chromosome length and measurement span, eligible bases for A/C/G/T runs, covered and uncovered counts and percentages, mean depth, median, mode, autosomal baseline and relative depth. The native mosdepth report also includes `pct_ge20x`. |
| `chromosome_coverage/sex_checks.tsv` | Post-alignment parental and child checks, including X/A, Y/A, status and reason. |
| `chromosome_coverage/coverage.html` | Offline pedigree report and coverage table. Chromosomes run down the rows and samples across the columns. The default report has a median-depth table, a second table for the other mosdepth metrics, and a pedigree check. |

The minimum-depth control hides depth values strictly below the cutoff, keeps percentages visible, and preserves every row and column. Zero is a measured depth. `NA` indicates an absent contig, no eligible denominator, or an unavailable statistic. Older files with only window totals support a mean-depth table. Prior files with per-window median and mode also supply exact chromosome values for single-window contigs. Rerun sampled coverage to populate the full median and mode table from older data.

Target `onyx_sex_report` to inspect raw-read results, or `onyx_parental_sex_gate` to enforce them. Target `chromosome_coverage_qc` for the post-alignment report, or `parental_sex_gate` to enforce all enabled parental checks. These targets do not start variant callers. Each stage has its own `enable` switch. De novo callers require the enabled checks to pass even when they reuse an existing joint VCF. After correcting sample assignments or pedigree metadata, rerun the original target.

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

`containers` supports `samtools`, `mosdepth`, `picard`, `telomerecat`, `hipstr`, `manta`,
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
Existing container tools also accept local images through `samtools`, `mosdepth`, `picard`,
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
