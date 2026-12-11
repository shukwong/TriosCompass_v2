# Calibrating small de novo variant filters

Use IGV reviews of de novo SNVs and indels to compare dataset-specific `call_dnm` settings. Use automatic search to learn cutoffs from pooled TP and FP reviews, or supply named profiles for a comparison. The calibration command reads completed family callsets and replays the production slivar filters and DV/HC merge. It runs on CPUs. Calibration uses the branch defaults for the standard analysis directory layout, or an archived run’s effective YAML for custom settings. It reads the reference FASTA and index, callable BED, family PEDs, and the VCFs listed below. Run commands from the original workflow working directory if the dataset YAML uses relative paths.

For SGE installation and job submission, follow the [SGE calibration guide](SGE_SMALL_VARIANT_CALIBRATION.md).

## Quick start for reviewed trios

**1. Prepare the calling results and reviews.** Use completed trio runs with the original PED, caller VCFs, matching FASTA/index and callable BED. Create `trios.tsv` with one tab-separated row per trio. Each `review_tsv` is an IGV sheet with `chr`, `pos`, `ref`, `alt` and `IGV_result`. Label de novo positives `TRUE` and reviewed false positives `FALSE`. Reserve entire families for evaluation before choosing cutoffs.

```text
review_tsv	analysis_dir
reviews/FAM01.tsv	runs/FAM01
reviews/FAM02.tsv	runs/FAM02
reviews/FAM03.tsv	runs/FAM03
```

The manifest resolves paths relative to its own directory and reads sample IDs from the PED. The two-column manifest uses the shipped `config/config.yaml` (`max_err: 0.02`). If an original run used different cutoffs, add a `config` column pointing to its effective YAML. For older runs that used `max_err: 1`, the [original-run configuration](config/archive-baseline.yaml) is an option if its other settings also match. Calibration verifies that the supplied settings reproduce the original decisions before reporting a winner. [Original run layout and IGV formats](#use-an-original-igv-review-tsv-per-trio)

**2. Run the automatic search.** From the repository root, using the example manifest above, this command tunes on FAM01 and FAM02 and holds out FAM03. Replace those paths and the held-out PED family ID with your own. The command needs at least five distinct reviewed TPs and five FPs in each split for a recommendation by default.

```bash
conda env create -n trios-calibration -f workflow/envs/calibration.yaml
conda activate trios-calibration

python workflow/scripts/calibrate_small_variants.py \
  --trio-reviews trios.tsv --auto-search --heldout-family FAM03 \
  --min-tp-retention 0.95 --outdir calibration-run
```

The search chooses the profile with the fewest tuning FPs among profiles retaining at least 95% of tuning TPs, then tests that choice on FAM03. To compare strict FP-retention ceilings, add `--max-fp-retention 0.40 0.30 0.20 0.10`. Add `--fp-ceiling-only` if each target should maximize TP retention with that ceiling as its only retention requirement. A 10% ceiling refers to the fraction of **reviewed FPs retained**. To compare the value of strand evidence, repeat the command with the same families and targets, add `--child-strand-bias`, and choose a fresh `--outdir`. This requires the indexed original HC gVCF for each PED child. [Target selection details](#select-profiles-for-fp-retention-targets)

**3. Inspect the result and apply the chosen settings.** Read the `heldout` rows in `profile_summary.tsv` and the status in `selection.json`. With FP targets, `fp_target_summary.tsv` gives a row per ceiling with held-out TP/FP counts and the chosen profile file. `decisions.tsv` identifies individual calls gained or lost. A target can miss its ceiling on held-out families.

When `selection.json` reports `validated_improvement`, `recommended.yaml` contains the primary profile. Copy the dataset YAML for your next run and apply the fields present in that profile. A fitted numerical profile supplies `call_dnm.AB`, `call_dnm.max_err`, `call_dnm.dv` and `call_dnm.hc`. A BED-only profile supplies just the `call_dnm.exclude_regions_bed` setting and uses each dataset’s original numerical cutoffs. If the original runs used different BEDs and you fitted cutoffs without supplying a new BED, the numerical profile omits this field. Keep the appropriate BED in each dataset’s config when applying that profile. When the profile includes caller cutoffs, replace the two caller mappings so any child strand settings match the selected profile. Keep `call_dnm.interval` and the rest of your dataset settings. Run TriosCompass with the updated config and a fresh output directory. Target-specific YAMLs are available for inspection even when a target misses held-out validation. [Snakemake entry point](#snakemake-entry-point)

## Evaluate a repeat BED

Use a BED you trust for your reference assembly. Both production and calibration exclude a normalized allele when `start ≤ POS − 1 < end` on the same contig. A deletion with its anchor outside the interval still passes this step even if its REF sequence spans the interval. Additional BED columns are ignored. Plain and gzip-compressed files are supported, with no index required. An empty BED excludes no positions. The callable BED remains a separate input.

To test the BED on completed runs, supply it explicitly and choose a fresh output directory. The example compares the BED alone and fits numerical cutoffs while the BED is in place. Use the same reviewed alleles, held-out families and tuning objectives as your run without the BED.

```bash
python workflow/scripts/calibrate_small_variants.py \
  --trio-reviews trios.tsv --heldout-family FAM03 \
  --exclude-regions-bed ref/repeats.bed.gz --auto-search \
  --min-tp-retention 0.95 --max-fp-retention 0.40 0.20 \
  --outdir calibration-repeat-bed
```

For the Snakemake calibration target, set `calibration.exclude_regions_bed` in the dataset YAML. To measure just the BED with the original numerical cutoffs, use the CLI example with `--auto-search` and `--max-fp-retention` omitted. The `baseline` rows in `profile_summary.tsv` describe the original run. The `bed_only` rows show the effect of applying the supplied BED with the same numerical cutoffs. All eligible reviewed alleles remain in the TP and FP denominators, including excluded alleles. Use `decisions.tsv` to inspect individual calls.

If an original run already used a repeat BED, record it in that run’s effective configuration under `call_dnm.exclude_regions_bed`. The audit must reproduce the original run with its original BED. Supplying `--exclude-regions-bed` tests the new BED for candidate profiles in place of the original exclusion. Without the option, calibration uses each run’s recorded exclusion. Use `call_dnm.exclude_regions_bed` when deploying a BED in production, and keep the BED accessible to all compute nodes. [Production YAML example](README.md#optional-repeat-bed-for-small-variants)

## Supply de novo reviews

Give each alternate allele one row per family and child. A combined tab-separated file has this header.

```text
family_id	child_id	reference_build	chrom	pos_1based	ref	alt	label
```

Use `TP` when trio review supports a de novo allele. `FP` includes inherited child variants and read artifacts. Use `uncertain` when the reads leave the inheritance or allele unclear. The standalone command also accepts separate TP and FP TSVs with the same identity columns and an optional label column. Optional fields include `reason`, `reviewer`, `screenshot`, `sampling_group`, and `sampling_fraction`. A shared reference build can be supplied once with `--reference-build`.

Import verifies REF against the run FASTA, left-aligns and normalizes each sequence-defined alternate allele, and matches family, child, chromosome, position, REF, and ALT. Use the PED sample IDs and VCF contig names. Identical reviews collapse into one allele row. Conflicting labels, ambiguous source records, uncertain reviews, and unreviewed sites remain visible and are excluded from profile selection. Invalid coordinates or mismatched builds stop the run. An allele absent from both callsets stays in the evidence table, so a reviewed TP missed by both still counts in the TP denominator.

## Run against an archived dataset

Use the [calibration environment](workflow/envs/calibration.yaml) or supply Python with PyYAML, bcftools 1.17 and slivar 0.2.8 on PATH. The review-sampling utility also uses pysam. The commands below assume `repo` points to the TriosCompass_v2 checkout. Each run writes into a new or empty directory.

```bash
# Recover the evidence and audit the existing cutoffs.
python "$repo/workflow/scripts/calibrate_small_variants.py" \
  --config dataset.yaml --reviews reviews.tsv --outdir calibration-baseline

# Compare named settings on tuning families and evaluate the choice on reserved families.
python "$repo/workflow/scripts/calibrate_small_variants.py" \
  --config dataset.yaml --tp true.tsv --fp false.tsv --profiles profiles.yaml \
  --heldout-family FAM12 --heldout-family FAM13 --min-tp-retention 0.95 \
  --full-pool --outdir calibration-comparison
```

A profiles file maps each name to a partial change to the dataset’s existing thresholds. For example, this file compares two hypotheses. These values are illustrative.

```yaml
stricter_child_balance:
  AB: 0.35
lower_hc_depth:
  hc:
    min_dp: 25
```

`AB` is the shared minimum child heterozygote allele balance. `max_err` is the upper parental alternate fraction. Each caller also has `min_00_gq`, `min_01_gq`, `min_dp`, `max_dp`, and `min_PL`. Profile replay uses the production GQ-or-PL rule, strict allele-fraction bounds, sex-specific chrX handling, callable intervals and merge. Thresholds use AD-derived depth. For example, `max_err: 0.02` rejects one alternate read among 40 parental reads and accepts one among 80. The upstream HC site hard filter stays fixed during comparison. [Production logic](workflow/rules/call_dnm.smk)

### Child-specific GATK strand bias

Add `--child-strand-bias` to the calibration command to collect the child's strand evidence for reviewed alleles. With `--auto-search`, this also tests the three child cutoffs alongside the existing parental ALT fraction and genotype filters. The Snakemake equivalent is `calibration.child_strand_bias: true`. Each participating archive needs the PED child's indexed `gatkhc_pb/{child}.gatk.g.vcf.gz` and the matching reference. The reviewed evidence table adds `hc_child_SB`, `hc_child_FS`, `hc_child_SOR` and `hc_child_ALT_STRAND_MIN`. Compare TP and FP retention on the same held-out families with and without the new search axes.

In production, add `child_strand_bias: {}` under the existing `call_dnm.hc` mapping to annotate candidates. This step uses the calibration Conda environment or the configured `containers.calibration` image in container-only mode. The HC de novo and merged VCFs carry the child's four `FORMAT/SB` counts (REF forward, REF reverse, ALT forward, ALT reverse) on the HC sample column. The INFO fields `CHILD_FS`, `CHILD_SOR` and `CHILD_ALT_STRAND_MIN` summarize those counts for the PED child. Trio-wide `INFO/FS` and `INFO/SOR` retain their original meanings. DV-only records have no HC strand annotation. [GATK strand count definition](https://gatk.broadinstitute.org/hc/en-us/articles/35967558527131-StrandBiasBySample)

For **regular production calling**, edit the existing `call_dnm.hc` block in the dataset YAML and keep its genotype and depth settings. The following example shows all three optional cutoffs. Choose thresholds supported by your own held-out families, and include only the ones you intend to enforce.

```yaml
call_dnm:
  hc:
    child_strand_bias:
      min_alt_per_strand: 1  # at least one forward AND one reverse ALT read
      max_fs: 10             # child FS ≤ 10
      max_sor: 1.9           # child SOR ≤ 1.9
```

The caller applies all listed cutoffs together. For annotation alone use `child_strand_bias: {}`. Omit the key to run without this step. The final proband VCF is `{output_dir}/dnm_vcf/{family}.dnm.vcf.gz`. Inspect the child’s `FORMAT/SB` and `INFO/CHILD_FS`, `INFO/CHILD_SOR` and `INFO/CHILD_ALT_STRAND_MIN` there.

To compare a **named calibration profile** using `--profiles`, put the overrides under the profile name. This example tests a per-strand read minimum.

```yaml
both_child_strands:
  hc:
    child_strand_bias:
      min_alt_per_strand: 1
```

The same mapping under `call_dnm.hc` applies it in production. Use any combination of `min_alt_per_strand` (inclusive minimum), `max_fs` and `max_sor` (inclusive maxima). An enabled cutoff requires a measured value. With annotation alone, missing counts leave the candidate eligible. At an ambiguous multiallelic source, a four-count SB table can pool multiple ALTs, so allele-specific evidence is unavailable. A genuine inherited allele can have balanced strand support in the child. For suspected inheritance, inspect the mother's and father's ALT depths and fractions alongside these metrics.

### Sources and outputs

| Archived family files under `output_dir` | Use |
| --- | --- |
| `glnexus/{fam}.dv_combined.vcf.gz` and `gatk_cgp/{fam}.cgp_norm.vcf.gz` | Indexed, normalized DV and HC records entering slivar |
| `gatk_genotype_gvcf_pb/{fam}.genotype_gvcf.g.vcf.gz` | Recover pre-hard-filter HC evidence when the allele is absent from normalized HC. Normalization precedes exact matching so shifted indels can be found. |
| `slivar/DV_{fam}.dnm.vcf.gz`, `slivar/GATK_{fam}.dnm.vcf.gz`, `GATK_DV/D_and_G.{fam}.dnm.vcf.gz` | Archived decisions against which the baseline replay is checked |

| Calibration output | What to inspect |
| --- | --- |
| `reviewed_evidence.tsv` | One row per reviewed allele. For each caller and each PED-assigned trio member, GT, GQ, PL, DP, AD, AD-derived depth and alternate fraction. Includes caller presence, HC site annotations, callable status, and archived/replayed decisions and reasons. A dot denotes missing data. |
| `baseline_audit.tsv`, `baseline_disagreements.tsv` | Per-stage baseline parity and any mismatches. A mismatch stops comparison. Default scope is the exact reviewed alleles. `--full-pool` checks genome-wide allele multiplicities and measures workload. |
| `profile_summary.tsv`, `decisions.tsv`, `workload.tsv` | TP/FP counts and retention by split and variant type, individual allele gains/losses and reasons, and candidates per family. Whole-pool workload columns are populated only with `--full-pool`. |
| `fp_target_summary.tsv`, `target_profiles/*.yaml` | With FP targets, one row per requested cap with the selected profile, tuning and pooled held-out counts, fractions, baseline, status and cutoff file. Distinct nonbaseline choices have their own YAML. |
| `run.json`, `selection.json`, conditional `recommended.yaml` | Inputs and resolved profiles, selection decision, and a `call_dnm` configuration overlay if the validation criteria pass. Apply the overlay explicitly to the dataset configuration for a subsequent workflow run. |

Choose the TP retention floor and reserve whole families before comparing profiles. The default floor is 0.95. Selection minimizes retained reviewed FPs among profiles meeting that floor on tuning families. Manual profile comparisons prefer fewer changes to the baseline on ties. Held-out results cover the baseline, the tuning winner and any profiles selected for requested FP targets. A recommendation requires independent held-out families, adequate TPs and FPs in each split (default five per class, configurable with `--min-labels-per-class`), the held-out TP floor, and an improvement over baseline on the held-out reviews. A single-family run gives an exploratory comparison.

Retention fractions describe the submitted lists. Handpicked TP/FP lists do not estimate cohort precision or genome-wide sensitivity. Use representative reviews or sampling weights for estimating cohort precision, and an independent truth set with defined callable regions for genome-wide sensitivity. [Small-variant benchmarking guidance](https://www.nature.com/articles/s41587-019-0054-x)

## Learn cutoffs from your pooled reviews

Supply one PED-based trio manifest for per-trio IGV sheets, or a run manifest and canonical review TSVs as in the example below. Choose one or more PED family IDs for validation before inspecting the cutoff results. Leave at least one reviewed family for tuning. All runs of a family belong to the same split. This command learns cutoffs directly from the TSVs.

```bash
python "$repo/workflow/scripts/calibrate_small_variants.py" \
  --run-manifest runs.tsv --tp TP.tsv --fp FP.tsv \
  --auto-search --heldout-family FAM12 FAM13 \
  --min-tp-retention 0.95 --outdir pooled-auto-calibration
```

You can also pass `--heldout-family FAM12 --heldout-family FAM13`. The held-out rows of `profile_summary.tsv` pool TP and FP counts across all reserved families. Use `family_id` in `decisions.tsv` to inspect individual families.

The default search uses reviewed TP and FP measurements from tuning families to propose up to 16 complete cutoff profiles. It considers the shared child allele balance (`AB`) and parental alternate fraction (`max_err`), plus each caller’s child and parent GQ, PL, and minimum and maximum AD-derived depths. It samples up to seven distinct metric ranks per class and considers combinations that change up to four fields from the most common tuning-run baseline. A TP missing from either caller still counts in TP retention.

Each archive must reproduce its saved filter decisions. The script then replays the candidates at the reviewed tuning sites using the production filters. Among profiles meeting the requested TP floor, it selects the one retaining the fewest FPs, then the most TPs, then the fewest changes to the tuning baselines. It then evaluates the baseline and tuning winner on the held-out families. The default minimum for a recommendation is five distinct TPs and five distinct FPs **in each split**. The selected cutoffs must also meet the held-out TP floor and improve on the archived baseline by removing FPs or, at equal FP count, recovering more TPs.

Inspect `search.json` for the tuning families, search settings and proposed cutoffs, `profile_summary.tsv` for TP/FP counts by split, and `selection.json` for the outcome. A successful validation writes an explicit `call_dnm` overlay in `recommended.yaml`. Review that file before applying it to your dataset. With `--full-pool`, calibration also audits genome-wide baseline decisions and reports workload in `workload.tsv`.

### Select profiles for FP-retention targets

To search for settings retaining strictly less than 40% and 30% of reviewed FPs, add the following arguments to the automatic calibration command. Keep the held-out family split and write the new run to a fresh output directory.

```bash
--min-tp-retention 0.95 --max-fp-retention 0.40 0.30
```

The denominator is all eligible reviewed FPs in the split. With 32 held-out FPs, the two targets allow at most 12 and 9 retained FPs respectively. A profile retaining 12/32 (37.5%) meets the 40% target. If a split has ten FPs, retaining three fails a strict 30% target.

For each cap, the script chooses the production-replayed profile retaining the most tuning TPs subject to the TP floor and FP cap. Ties favor fewer retained FPs and then fewer cutoff changes. The same profile can satisfy multiple targets. The script fixes these choices before scoring the pooled held-out families. They may miss a target on held-out data, and some targets have no qualifying tuning profile.

Add `--fp-ceiling-only` to maximize tuning TP retention with the FP ceiling as the only retention requirement for each target. For example, if the best profile under the 30% ceiling keeps 88% of tuning TPs, it can be selected even with `--min-tp-retention 0.95`. The target summary reports the actual held-out TP and FP counts. A status of `heldout_fp_target_met_below_tp_floor` means the held-out FP fraction met the cap and the held-out TP fraction fell below the benchmark. The primary recommendation in `recommended.yaml` still requires the TP floor and improvement over baseline. If no evaluated profile meets the tuning FP ceiling, the target row has no selected profile.

Requesting FP targets keeps the default search candidates and their profile names and explores additional cutoffs using the tuning families. It samples up to 31 ranks per class per metric and includes breakpoints around the numbers of TPs or FPs needed at the targets. It tests paired GQ and PL changes, since either can rescue a genotype. The search expands up to four leading cutoff combinations per FP budget at each depth, changing up to six settings. Production replay evaluates up to 16 default candidates, the leading candidate from the expanded search, and up to four additional candidates per distinct FP count limit. Ceiling-only mode preserves that entire shortlist and its profile names, then adds up to four more candidates per distinct FP count limit. Identical cutoff sets are replayed once. The search is bounded, so an infeasible result means none of the evaluated profiles met the criteria. Review the numbers of proposed candidates and search settings in `search.json`.

Read `fp_target_summary.tsv` for each cap's status, baseline and selected-profile counts and fractions on both splits. The CLI also prints held-out TP and FP retention. With `--full-pool`, every distinct selected profile receives a genome-wide replay on the tuning and held-out families. Each selected nonbaseline profile's `config_file` contains its cutoffs, including when it misses a held-out target. `recommended.yaml` follows the primary tuning winner's held-out improvement rule. Choose the caps in advance for a confirmatory validation. If you select a deployment profile after inspecting several held-out results, reserve fresh families to evaluate that choice independently.

### Inspect retained held-out FPs

From the results directory, use the selected profile name to regenerate the origins table with the original IGV `Remark`, `Source`, and review sheet line.

```bash
python "$repo/workflow/scripts/inspect_heldout_fps.py" --profile auto_17 --gvcf dv hc
```

`heldout_fp_origins_auto_17.tsv` includes the kept and filtered reviewed FPs. The source and remark columns follow the same review order if several rows describe one allele. The optional `--gvcf` argument extracts records at kept FP positions from the original single-sample DeepVariant (`dv`) or GATK HaplotypeCaller (`hc`) gVCFs under each archive's `deepvariant_pb/` and `gatkhc_pb/` directories. The indexed slices are under `heldout_fp_gvcfs_auto_17/run_*/<family>/{child,mother,father}/`. A reference block can start before the requested 1-based position and cover it through `INFO/END`. The table can be generated on its own when the original single-sample gVCFs are unavailable.

To see whether each caller originally listed the reviewed ALT and what genotype it assigned to each family member, run the following from the same results directory.

```bash
python "$repo/workflow/scripts/classify_heldout_gvcfs.py" --profile auto_17
```

`heldout_fp_gvcf_classification_auto_17.tsv` compares the original single-sample gVCF to the joint genotype and allele depths for the child, father, and mother in each caller. Read the record classification and the original genotype together. For example, a caller can list the child's specific ALT in a father's gVCF record and still assign the father `0/0`. A reference block with only `<NON_REF>` or `<*>` gives no count of reads supporting that specific ALT.

The terminal table places HC and DV side by side and lists any sample whose original genotype called the reviewed ALT and whose joint genotype called reference. For an `other_alt` result, inspect the original REF and ALT in the TSV. For example, one multi-base substitution can cover two adjacent reviewed SNVs.

## Use an original IGV review TSV per trio

Create `trios.tsv` with one tab-separated row per trio. Give the analysis directory that contains `ped/` and `output/`, and the path to the original IGV sheet. Paths in the table, including `review_tsv`, may be absolute or relative to the directory containing `trios.tsv`.

```text
analysis_dir	review_tsv
/projects/A/trio01	/reviews/FAM01.tsv
/archive/B/trio12	/reviews/FAM12.tsv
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

### Archives with explicit PED and config paths

You can also supply `ped`, `review_tsv` and `config` directly when your files use a different layout. In that format, supply the effective YAML that produced the archive. Relative paths inside the YAML resolve from `workdir` or, if omitted, from the YAML's directory. The archive location defaults to the YAML's `output_dir`, and the manifest's optional `output_dir` overrides it.

If the workflow merged defaults and overrides, use the resolved values. To reconstruct a minimal YAML, copy the original reference, callable BED, and filter thresholds. The numbers below illustrate the file structure. Replace them with the settings actually used for that archive so the baseline replay can match the saved calls.

```yaml
ref:
  build: GRCh38
  sequence: /refs/GRCh38.fa
call_dnm:
  interval: /refs/GRCh38.callable.bed
  AB: 0.30
  max_err: 0.02
  dv:
    min_00_gq: 20
    min_01_gq: 3
    min_dp: 20
    max_dp: 250
    min_PL: 20
  hc:
    min_00_gq: 20
    min_01_gq: 20
    min_dp: 30
    max_dp: 250
    min_PL: 20
```

This example takes `output_dir` and `ped` from the manifest. Add a top-level `output_dir` to the YAML if you omit that manifest column. Supply the assembly via `ref.build` or `--reference-build`. The original `runs.tsv` interface also requires a top-level `ped_dir` in each YAML because it looks up `{ped_dir}/{family_id}.ped`.

### Supply the review labels

Keep each original sheet in place with its tab-separated header.

```text
chr	pos	ref	alt	IGV_result	Remark	Source
```

Calibration ignores text in parentheses `()` and square brackets `[]` before matching whole verdicts in `IGV_result`, ignoring case. `TRUE` and `Estimated_TRUE` count as TP. `FALSE` counts as FP. For example, `TRUE (false till 20261110)` counts as TP and `FALSE [previously TRUE]` counts as FP. If both verdicts remain outside brackets, import stops with the sheet, line number and original text. Blank and annotation-only fields are unreviewed. Unbalanced brackets or other nonempty text with no recognized verdict stop import. `Remark` is an optional note. The evidence table keeps the original `IGV_result`, `Remark` and `Source` in `review_provenance`. Use 1-based VCF positions and contig names on the original reference.

```bash
python "$repo/workflow/scripts/calibrate_small_variants.py" \
  --trio-reviews trios.tsv --ref-dir "$ref_dir" --auto-search --heldout-family FAM12 \
  --min-tp-retention 0.95 --outdir pooled-igv
```

For Snakemake, set `calibration.trio_reviews: trios.tsv` in the controlling workflow config. To share references there, set `calibration.ref_dir: /shared/ref`. If you already use separate run and review manifests, continue passing both `--run-manifest runs.tsv` and `--trio-reviews trios.tsv`, with `run_id`, `family_id`, `child_id`, and `review_tsv` in the review manifest.

## Pool trios from different run directories

Create a tab-separated manifest with one row per archived run. `config` points to the effective dataset YAML used to produce that archive. This example places the manifest beside two run directories.

```text
run_id	config	workdir
batch_A	batch_A/config/dataset.yaml	batch_A
batch_B	batch_B/config/dataset.yaml	batch_B
```

Relative `config` and `workdir` paths are resolved from the manifest’s directory. Each config’s relative output directory, pedigree directory, reference FASTA and interval paths are resolved from its `workdir`. If you omit `workdir`, the config’s own directory is used. The runs must use the same reference assembly. Each run keeps its own files, callable intervals and baseline thresholds.

Pass the manifest with your review files. Both a combined review TSV and separate TP/FP lists are supported. You can repeat a review option to read several files without concatenating them.

```bash
python "$repo/workflow/scripts/calibrate_small_variants.py" \
  --run-manifest runs.tsv \
  --tp batch_A/true.tsv --tp batch_B/true.tsv --fp review/false.tsv \
  --profiles profiles.yaml --heldout-family FAM12 --outdir pooled-calibration
```

When a family occurs in only one archive, its `family_id` identifies the run. If the same family was sequenced in multiple runs, add a `run_id` column to its review rows. Use the run ID from the manifest and the family and child IDs from that run’s PED. For example, a row for a reviewed TP found by another caller could read as follows (illustrative coordinates).

```text
run_id	family_id	child_id	chrom	pos_1based	ref	alt	label
batch_B	FAM12	child12	chr1	105	A	C	TP
```

Supply the externally reviewed allele even when neither DV nor HC emitted it. The evidence table keeps the TP in its original run, records missing caller fields as `.`, and counts it as missed in the reviewed TP denominator. The same allele observed in another trio cannot supply its evidence.

The baseline is replayed and audited separately for each run and family. Named candidate profiles must resolve to one set of absolute cutoffs across the pooled runs. If their baseline values differ, specify the fields that differ in the candidate YAML. For the per-run original audit alone, omit `--profiles`, `--auto-search` and `--exclude-regions-bed`. Output tables identify the run on individual decisions, evidence, archive audits and workload. The profile summary pools run-level observations. Repeated measurements of the same family/child/allele count once toward the minimum distinct labels needed for a recommendation. Keep family, child and contig naming consistent for repeated trios. Holding out a family holds out all its runs. Opposing TP and FP labels for the same biological allele across runs require adjudication before selection.

## Prepare additional IGV reviews

Default JIGV screenshots cover variants that survived both callers. To test a looser cutoff, sample candidates on both sides of the existing thresholds. Choose a discovery profile that relaxes the cutoff of interest, e.g. a YAML file containing `AB: 0.20`. It is a single partial `call_dnm` mapping. Use it to generate the review set before adjudicating labels.

```bash
python "$repo/workflow/scripts/prepare_calibration_review.py" \
  --config dataset.yaml --family FAM01 --discovery-profile relaxed.yaml \
  --per-group 20 --seed 7 --outdir review/FAM01
```

This replays the discovery profile on all family candidates. The output includes a trio sites VCF and an editable `review.tsv`. The review sheet and VCF omit sampling groups and filter decisions. A separate `sampling.tsv` records counts and inclusion probabilities by baseline consensus, caller-only, and near-miss groups, stratified by variant class. A near miss failed the baseline and passed the chosen discovery settings in one or both callers. Retain the manifest for interpreting the sample. An allele absent from a raw caller remains ineligible for two-caller consensus regardless of DNM cutoffs.

For JIGV set `JIGV.enable: true` and `JIGV.review_sites_template: "review/{fam}/{fam}.review.vcf"` in the workflow YAML. Request the family’s `{output_dir}/calibration_JIGV/FAM01.html` target. After review, pass the completed sheet to the calibration command.

## Snakemake entry point

To include calibration in the main workflow, add the settings below to the dataset YAML, then request `calibrate_small_variants` or run `all`. The workflow reads the families named in the review files and writes `{output_dir}/calibration/`. For an existing run, request the named calibration target. It checks for completed archived inputs and keeps the original decisions out of the build graph. Set `source_dir` explicitly to require a complete archive. For a new workflow run, omitting `source_dir` allows Snakemake to build the prerequisite callsets. For pooled PED-based reviews, set `calibration.trio_reviews: trios.tsv` in the controlling workflow config. For canonical reviews grouped by run, use `calibration.run_manifest: runs.tsv`. Omit `source_dir` when using either pooled input. The named target reads the contributing families and pedigrees from the archived runs. `reviews`, `tp`, and `fp` each accept a path or a list of paths. The standalone CLI also works when only archived VCFs and PEDs are available.

In container-only mode, set `containers.calibration` to an image containing Python, PyYAML, bcftools and slivar. Include pysam when using child strand annotations. For the GIAB 80× deployment, the archived slivar image passed a one-site Snakemake container-only check. The whole-genome audit used the original slivar 0.2.8 and merge tool bcftools 1.17.

```yaml
calibration:
  enable: true
  reviews: reviews.tsv           # alternatively set tp and/or fp
  auto_search: true             # alternatively, supply profiles: profiles.yaml
  heldout_families: [FAM12, FAM13]
  min_tp_retention: 0.95
  # child_strand_bias: true       # test child strand cutoffs during automatic search
  # exclude_regions_bed: ref/repeats.bed.gz  # evaluate cutoffs after excluding these regions
  # max_fp_retention: [0.40, 0.30]  # optional strict FP caps for automatic search
  # fp_ceiling_only: true           # maximize TPs subject to each FP cap alone
  full_pool: false
  # ref_dir: /shared/ref          # optional shared FASTA, index and BED directory
  # source_dir: /path/to/existing/output   # defaults to output_dir
```

## Pooled external-caller test

Two synthetic trio archives use different directories, callable intervals and baseline allele-balance thresholds. For the second trio, `bcftools mpileup` and `bcftools call` detected a heterozygous SNP from synthetic reads. The child had 20 reference and 20 alternate reads, and each parent had 40 reference reads and no alternate reads. The second trio’s archived DV and HC callsets lacked the allele. The first trio’s archives included the identical allele, which tests that the lookup uses the correct run and family.

The external TP stayed in the second trio’s evidence table with missing DV/HC metrics. Both the baseline and stricter profile retained one of two pooled TPs. Raising the child allele-balance threshold to 0.38 removed the single reviewed FP. All six per-run DV, HC and consensus baseline audits matched. [Reproducible CLI test](tests/test_calibration_manifest.py)

## Automatic search validation test

In a three-trio synthetic test, families A and B contributed six reviewed TPs and six FPs for tuning. The search learned a child allele-balance cutoff of 0.40625 that retained all six TPs and removed all six FPs. On held-out family C it retained five of six TPs and removed all five FPs. The sixth TP appeared only in an external caller. The test used a TP retention floor of 0.80, and all nine archive comparisons matched.

Changing only family C’s allele depths and review labels left all three proposed profiles and the tuning winner identical. The same winner then retained zero of six held-out TPs, so calibration withheld the recommendation. The threshold in this test comes from synthetic reads and labels. [Reproducible CLI test](tests/test_calibration_auto_search.py)

## GIAB 80× pilot

The completed GIAB 80× run supplied 18 technical probes, including the ten sites from the earlier IGV example set, caller disagreements, a hard-filtered HC allele, and chrX. Comparison with the source VCFs matched all 540 trio GT, GQ, PL, DP and AD cells (510 populated, 30 expected missing), all 432 derived allele-depth and fraction cells, and all 54 stage decisions on these probes. For example, at `chr1:9380376 G>C`, the child's ref/alt counts were 25/16 in DV and 22/6 in HC. DV passed. HC failed child allele balance and depth as well as paternal genotype quality and alternate fraction.

Genome-wide CPU replay of the original 80× thresholds gave the following exact matches, including allele multiplicity.

| Stage | Archived | Replayed | Differing alleles |
| --- | ---: | ---: | ---: |
| DeepVariant after DNM filtering | 2,558 | 2,558 | 0 |
| HaplotypeCaller after DNM filtering | 2,428 | 2,428 | 0 |
| Two-caller consensus | 1,560 | 1,560 | 0 |

As a functional check, raising `AB` from 0.30 to 0.42 reduced the consensus passes among the 18 probes from ten to five. All 18 probes were labeled uncertain. The pilot establishes extraction and replay fidelity and supplies no adjudicated basis for adopting a new cutoff.
