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

Create `$work/trios.tsv` with one tab-separated row per trio. Give the analysis directory that contains `ped/` and `output/`, and the path to the original IGV sheet. Paths in the table, including `review_tsv`, may be absolute or relative to the directory containing `trios.tsv`.

```text
analysis_dir	review_tsv
/projects/A/trio01	/reviews/FAM01.tsv
/archive/B/trio12	/reviews/FAM12.tsv
/archive/B/trio13	/reviews/FAM13.tsv
#/archive/19403_analysis	/reviews/FAM_19403.tsv
```

The leading `#` excludes the entire `FAM_19403` row, so calibration skips that trio’s review sheet and archive. Remove the `#` to include the trio again. In a per-trio IGV sheet, prefix an individual variant row with `#` to skip just that variant. Keep the column headers uncommented.

For each row, calibration reads the single `.ped` file directly under `ped/` and locates the family VCFs under `output/`. Older analyses can use `peds/` when `ped/` is absent. The PED supplies the family and child IDs and must identify one child whose two parents are present in the family. If a directory contains multiple PEDs, add a `ped` column with the path to the correct one.

Calibration uses the original reference FASTA and callable BED. With the branch defaults, it looks in `<analysis_dir>/ref/` for `Homo_sapiens_assembly38.fasta`, `Homo_sapiens_assembly38.fasta.fai`, and `hg38.wgs_interval.bed`.

For one reference directory shared by all trios, pass `--ref-dir /shared/ref` to the calibration command. Supply the directory that directly contains the files and is visible on the compute nodes. For each archive the calibrator takes the filenames from its configured `ref.sequence` and `call_dnm.interval` and looks for both in the shared directory. If the FASTA and BED are stored separately, set their full paths in the effective YAML and omit `--ref-dir`.

The `.fai` index lists contig names, lengths and byte offsets for the matching FASTA. Calibration reads it to validate review coordinates. Indexed FASTA access also lets bcftools check REF alleles and left-align indels against the original sequence. If you manage the reference directory and its FASTA is missing the index, create it once with samtools. Replace the example path below.

```bash
ref_dir=/shared/ref
fasta="$ref_dir/Homo_sapiens_assembly38.fasta"
if [[ -f "$fasta" && ! -e "$fasta.fai" && -w "$ref_dir" ]]; then
  samtools faidx "$fasta"
fi
```

If an archive used different paths or cutoffs, set its `config` column to the effective YAML from that run. Multiple rows can reuse the same YAML. For an `analysis_dir` row, relative paths inside the YAML resolve from that analysis directory unless you supply `workdir`. Add `output_dir` to override the standard `output/` location.

Calibration checks replayed decisions against each archive at the reviewed alleles and stops on a mismatch. Use `--full-pool` for a genome-wide audit. A validated improvement writes `recommended.yaml`.

For other layouts, the explicit `ped`, `review_tsv` and `config` manifest format is also supported. [Explicit PED and config paths](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/SMALL_VARIANT_CALIBRATION.md#archives-with-explicit-ped-and-config-paths)

You need the original reference FASTA and `.fai`, callable BED, the selected trio PED, and these six files per reviewed family under `output_dir`. The first two also require a `.tbi` or `.csi` index.

```text
glnexus/{family}.dv_combined.vcf.gz
gatk_cgp/{family}.cgp_norm.vcf.gz
gatk_genotype_gvcf_pb/{family}.genotype_gvcf.g.vcf.gz
slivar/DV_{family}.dnm.vcf.gz
slivar/GATK_{family}.dnm.vcf.gz
GATK_DV/D_and_G.{family}.dnm.vcf.gz
```

The first three supply caller evidence. The last three supply the original DV, HC and consensus decisions for the baseline audit. [Archive lookup code](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/workflow/scripts/calibration_manifest.py)

## 3. Check the original review sheets

Leave the original TSVs in their own directories with their current header.

```text
chr	pos	ref	alt	IGV_result	Remark	Source
```

- Calibration ignores text in parentheses `()` and square brackets `[]` before matching whole verdicts in `IGV_result`, ignoring case. `TRUE` and `Estimated_TRUE` count as TP. `FALSE` counts as FP. For example, `TRUE (false till 20261110)` counts as TP and `FALSE [previously TRUE]` counts as FP. If both verdicts remain outside brackets, import stops with the sheet, line number and original text. Blank and annotation-only fields are unreviewed. Unbalanced brackets or other nonempty text with no recognized verdict stop import. `Remark` is an optional note. The evidence table keeps the original `IGV_result`, `Remark` and `Source` in `review_provenance`.
- Use 1-based VCF positions and contig names on the original reference. Include independently reviewed de novo TPs even if the archived callers missed them.
- **Before inspecting cutoffs, reserve entire families for validation.** Leave at least one other reviewed family for tuning. By default a recommendation requires five distinct TPs and five distinct FPs in the tuning split and again in the held-out split. Counts are pooled across families in each split. One-family studies can use a baseline audit or an exploratory named profile comparison with `--profiles`.
- Reviews drawn only from the final consensus mainly inform tighter filters. To assess looser cutoffs, review caller-only candidates and near-misses too. The branch's `prepare_calibration_review.py` can sample these. Handpicked lists measure retention among the submitted reviews. Estimating genome-wide sensitivity or cohort precision requires a suitable truth set or representative sampling, respectively. [Review sampling and scoring](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/SMALL_VARIANT_CALIBRATION.md)

## 4. Submit one CPU calibration job

The example uses the shared `ref_dir` from step 2. Omit `--ref-dir "$ref_dir"` to use the reference paths from each run. In the same shell, replace `FAM12 FAM13` with the reviewed PED family IDs you reserved and `GRCh38` with the original assembly. You can also write `--heldout-family FAM12 --heldout-family FAM13`. Choose the TP retention floor and any FP caps in advance. The example uses the branch default TP floor of 95% and requests profiles retaining strictly less than 40% and 30% of reviewed FPs. Four hours and 4 GB are example starting resources for a reviewed-sites run. Substitute the memory resource, queue or project required by your SGE site.

For the highest tuning TP retention under each strict FP cap even when the 95% TP goal is unreachable, add `--fp-ceiling-only` to the command below. The target summary still shows held-out TP retention against that goal, and the primary `recommended.yaml` still requires it.

```bash
cd "$work"
out="$work/results-01"
qsub -terse -cwd -N tc_cal -j y -o "$work/logs" \
  -l h_rt=04:00:00,h_vmem=4G -b y \
  "$conda_exe" run --no-capture-output -p "$envdir" \
  python "$repo/workflow/scripts/calibrate_small_variants.py" \
    --ref-dir "$ref_dir" --reference-build GRCh38 \
    --trio-reviews "$work/trios.tsv" \
    --auto-search --heldout-family FAM12 FAM13 --min-tp-retention 0.95 \
    --max-fp-retention 0.40 0.30 \
    --outdir "$out"
```

To evaluate the child's strand counts, FS and SOR alongside the existing cutoffs, add `--child-strand-bias` to the calibration command. Each trio then also needs its indexed `output/gatkhc_pb/{child}.gatk.g.vcf.gz`. Compare held-out TP/FP retention with the original search on the same families. [Child-specific GATK strand settings](SMALL_VARIANT_CALIBRATION.md#child-specific-gatk-strand-bias)

SGE prints a job ID. Use `qstat -u "$USER"` while it runs and `qacct -j JOB_ID` afterward if site accounting is available. The combined job log is in `$work/logs`. Retry in a new or empty output directory. To also audit genome-wide baseline decisions and measure candidate workload, add `--full-pool` and allow more time and temporary space under the output directory. [SGE job submission](https://gridengine.sourceforge.io/SGE/howto/basic_usage.html)

## 5. Read the result and apply validated cutoffs

```bash
cat "$out/baseline_audit.tsv"
cat "$out/selection.json"
cat "$out/fp_target_summary.tsv"
awk -F '\t' 'NR == 1 || ($2 == "heldout" && $3 == "all")' "$out/profile_summary.tsv"
```

1. Check `mismatched_keys` in the audit. Each family should have zero mismatches for DV, HC and consensus. On a mismatch the comparison stops. Read `baseline_disagreements.tsv` and the job log, check the original thresholds, PED, reference, callable BED and VCFs, then retry in a fresh directory.
2. Automatic search considers child allele balance, parental alternate fraction and caller-specific GQ, PL and AD-derived depth. Among evaluated candidates meeting the tuning TP floor, it prioritizes fewer retained FPs, more retained TPs and fewer changes, in that order. The held-out rows of `profile_summary.tsv` pool the reviewed families reserved for validation. Compare held-out `TP_retained`, `FP_retained` and `TP_fraction` for baseline and the chosen profile. Check the SNV and indel rows separately as well. The floor applies to their combined score.
3. Read one row per requested cap in `fp_target_summary.tsv`. Compare the retained TP/FP counts and fractions on held-out families with the archived baseline. By default the target search chooses the profile keeping the most tuning TPs among those meeting both the FP cap and the TP floor. With `--fp-ceiling-only`, the FP cap alone determines eligibility among evaluable profiles. A strict cap of 30% among 32 reviewed FPs allows at most nine FPs. `status` says whether the chosen profile also meets the held-out criteria. `config_file` points to its cutoff YAML when the chosen profile differs from baseline.
4. When `selection.json` says `validated_improvement`, the winner met the held-out TP floor and either removed more FPs or retained more TPs at equal FP count compared with baseline. Open `recommended.yaml` and merge its `AB`, `max_err`, `dv` and `hc` entries into **a copy of the effective production YAML** under `call_dnm`. Preserve `call_dnm.interval` and other workflow settings. Use the copy for a subsequent production run in a separate output directory.
5. If a completed run has no recommendation, `selection.json` gives the reason. Keep the baseline for production. Inspect `reviewed_evidence.tsv` for caller measurements and `decisions.tsv` for individual gains and losses. [Selection and recommendation code](https://github.com/shukwong/TriosCompass_v2/blob/feat/small-variant-calibration/workflow/scripts/calibration_profiles.py)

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
