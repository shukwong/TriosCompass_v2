# Running TriosCompass small-variant calibration on SGE

With completed TriosCompass family calls, the calibrator replays the DV and HC filters in one CPU job. You supply the original callsets and reviewed de novo TP/FP alleles. The outcome is a dataset-specific `call_dnm` overlay when the selected cutoffs improve on the original baseline in held-out families. If starting from BAMs or FASTQs, see the last section after step 1. [Branch calibration guide](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/SMALL_VARIANT_CALIBRATION.md)

## 1. Install the branch

Load your site's Conda module. In a Bash shell on the SGE submit host, replace the project path below. The project and Conda installation must be visible at the same paths on compute nodes.

```bash
work=/shared/project/trios-calibration
repo="$work/TriosCompass_v2"
envdir="$work/env"
conda_exe="$(conda info --base)/bin/conda"
mkdir -p "$work/logs"

git clone --single-branch --branch feat/small-variant-calibration \
  https://github.com/shukwong/TriosCompass_v2.git "$repo"
git -C "$repo" rev-parse HEAD
conda env create --prefix "$envdir" --file "$repo/workflow/envs/calibration.yaml"
"$conda_exe" run -p "$envdir" python "$repo/workflow/scripts/calibrate_small_variants.py" --help
```

The environment supplies Python 3.11, PyYAML, pysam, bcftools 1.17 and slivar 0.2.8. The standalone archive analysis runs without GPUs or Snakemake. [Environment definition](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/workflow/envs/calibration.yaml)

## 2. Identify the original trio archives

Create `$work/runs.tsv` with **one row per original analysis**. Choose a unique `run_id` for each output archive. Repeat that ID in `trios.tsv` for every trio reviewed from the archive. Absolute paths may point to different shared filesystems. The example uses literal tabs.

```text
run_id	config	workdir	output_dir
run_A	/projects/A/config/dataset.yaml	/projects/A	/archive/2024/A/calls
run_B	/analysis/B/effective.yaml	/analysis/B	/seq-storage/B/final
```

Use the **effective dataset YAML that generated each archive**, including the original `ped_dir`, `ref.sequence` and complete `call_dnm` settings with `interval`. A config's internal relative paths resolve from its `workdir`. The optional `output_dir` column overrides the location of the archived calls. Point it to the directory containing `glnexus/`, `gatk_cgp/`, `slivar/` and the other caller subdirectories. A blank uses the YAML's output path. Relative paths in `runs.tsv`, including an output override, resolve from the manifest directory. All analyses must use the same assembly.

You need the original reference FASTA and `.fai`, callable BED, `{ped_dir}/{family}.ped`, and these six files per reviewed family under `output_dir`. The first two also require a `.tbi` or `.csi` index.

```text
glnexus/{family}.dv_combined.vcf.gz
gatk_cgp/{family}.cgp_norm.vcf.gz
gatk_genotype_gvcf_pb/{family}.genotype_gvcf.g.vcf.gz
slivar/DV_{family}.dnm.vcf.gz
slivar/GATK_{family}.dnm.vcf.gz
GATK_DV/D_and_G.{family}.dnm.vcf.gz
```

The first three supply caller evidence. The last three supply the original DV, HC and consensus decisions for the baseline audit. [Archive lookup code](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/workflow/scripts/calibration_manifest.py)

## 3. Map each original review sheet to its trio

Save a tab-separated file, `$work/trios.tsv`, with one row per review sheet. Use the family and child IDs from the PED. Multiple trios from one analysis share its `run_id` from `runs.tsv`. The `review_tsv` paths can be absolute or relative to `trios.tsv`.

```text
run_id	family_id	child_id	review_tsv
run_A	FAM01	CHILD01	/reviews/round1/FAM01.tsv
run_B	FAM12	CHILD12	/other/reviewed/FAM12.tsv
```

Leave the original TSVs in their own directories with their current header.

```text
chr	pos	ref	alt	IGV_result	Remark	Source
```

- `Remark=TRUE` supplies a reviewed de novo TP. `Remark=FALSE` supplies an FP. A blank stays unreviewed and is excluded from scoring. Unexpected values stop import with the sheet's filename and line number. The importer ignores case and surrounding whitespace when reading the label. The evidence table keeps `IGV_result`, `Remark` and `Source` in `review_provenance`.
- Use 1-based VCF positions and contig names on the original reference. Include independently reviewed de novo TPs even if the archived callers missed them.
- **Before inspecting cutoffs, reserve entire families for validation.** Leave at least one other reviewed family for tuning. By default a recommendation requires five distinct TPs and five distinct FPs in the tuning split and again in the held-out split. Counts are pooled across families in each split. One-family studies can use a baseline audit or an exploratory named profile comparison with `--profiles`.
- Reviews drawn only from the final consensus mainly inform tighter filters. To assess looser cutoffs, review caller-only candidates and near-misses too. The branch's `prepare_calibration_review.py` can sample these. Handpicked lists measure retention among the submitted reviews. Estimating genome-wide sensitivity or cohort precision requires a suitable truth set or representative sampling, respectively. [Review sampling and scoring](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/SMALL_VARIANT_CALIBRATION.md)

## 4. Submit one CPU calibration job

In the same shell, replace `FAM12` with a reviewed PED family ID and `GRCh38` with the original assembly. Repeat `--heldout-family` for additional validation families. Choose the TP retention floor in advance. The example uses the branch default of 95%. Four hours and 4 GB are example starting resources for a reviewed-sites run. Substitute the memory resource, queue or project required by your SGE site.

```bash
cd "$work"
out="$work/results-01"
qsub -terse -cwd -N tc_cal -j y -o "$work/logs" \
  -l h_rt=04:00:00,h_vmem=4G -b y \
  "$conda_exe" run --no-capture-output -p "$envdir" \
  python "$repo/workflow/scripts/calibrate_small_variants.py" \
    --run-manifest "$work/runs.tsv" --reference-build GRCh38 \
    --trio-reviews "$work/trios.tsv" \
    --auto-search --heldout-family FAM12 --min-tp-retention 0.95 \
    --outdir "$out"
```

SGE prints a job ID. Use `qstat -u "$USER"` while it runs and `qacct -j JOB_ID` afterward if site accounting is available. The combined job log is in `$work/logs`. Retry in a new or empty output directory. To also audit genome-wide baseline decisions and measure candidate workload, add `--full-pool` and allow more time and temporary space under the output directory. [SGE job submission](https://gridengine.sourceforge.io/SGE/howto/basic_usage.html)

## 5. Read the result and apply validated cutoffs

```bash
cat "$out/baseline_audit.tsv"
cat "$out/selection.json"
awk -F '\t' 'NR == 1 || ($2 == "heldout" && $3 == "all")' "$out/profile_summary.tsv"
```

1. Check `mismatched_keys` in the audit. Each family should have zero mismatches for DV, HC and consensus. On a mismatch the comparison stops. Read `baseline_disagreements.tsv` and the job log, check the original thresholds, PED, reference, callable BED and VCFs, then retry in a fresh directory.
2. Automatic search considers child allele balance, parental alternate fraction and caller-specific GQ, PL and AD-derived depth. Among evaluated candidates meeting the tuning TP floor, it prioritizes fewer retained FPs, more retained TPs and fewer changes, in that order. Compare held-out `TP_retained`, `FP_retained` and `TP_fraction` for baseline and the chosen profile. Check the SNV and indel rows separately as well. The floor applies to their combined score.
3. When `selection.json` says `validated_improvement`, the winner met the held-out TP floor and either removed more FPs or retained more TPs at equal FP count compared with baseline. Open `recommended.yaml` and merge its `AB`, `max_err`, `dv` and `hc` entries into **a copy of the effective production YAML** under `call_dnm`. Preserve `call_dnm.interval` and other workflow settings. Use the copy for a subsequent production run in a separate output directory.
4. If a completed run has no recommendation, `selection.json` gives the reason. Keep the baseline for production. Inspect `reviewed_evidence.tsv` for caller measurements and `decisions.tsv` for individual gains and losses. [Selection and recommendation code](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/workflow/scripts/calibration_profiles.py)

## If your starting inputs are BAMs or FASTQs

Generate the family callsets first. The full branch uses the top-level `environment.yaml` (Snakemake 7.32.4), a site-supported Singularity runtime, a reference bundle, a populated dataset YAML, PEP sample inputs and PED files. The Parabricks calling steps require suitable GPU nodes. The bundled SGE profile assumes a PE called `def_slot` and a `v100` GPU resource. Adapt a profile copy to your site's PE, queue, memory, runtime and GPU names. [Workflow installation and inputs](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/README.md#i-installation) · [SGE profile](https://github.com/shukwong/TriosCompass_v2/tree/feat/small-variant-calibration/workflow/profiles/sge)

After preparing your dataset, dry-run a family consensus target. Replace the working directory, YAML path and target with yours. Match the target prefix to the YAML's `output_dir`, and add a target for each family you need.

```bash
conda env create --prefix "$work/workflow-env" --file "$repo/environment.yaml"
cp -R "$repo/workflow/profiles/sge" "$work/sge-site"
# Edit sge-site/cluster.yaml and sge-site/config.yaml for your SGE cluster.
cd /shared/project/batch_A
"$conda_exe" run --no-capture-output -p "$work/workflow-env" \
  snakemake output/GATK_DV/D_and_G.FAM01.dnm.vcf.gz \
  --snakefile "$repo/workflow/Snakefile" --profile "$work/sge-site" \
  --configfile /shared/project/batch_A/config/dataset.yaml --conda-frontend conda -n
```

Once the inputs and resources resolve, remove `-n` and run the same command from the site's designated workflow controller, keeping the driver alive through completion. Return to step 2 with the completed calls. [Small-variant workflow rules](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/workflow/rules/call_dnm.smk)
