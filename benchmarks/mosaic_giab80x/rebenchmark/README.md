# Rerun the 80× HG002 child mosaic benchmark

The published run used HG002 as the child, HG003 as the father and HG004 as the mother. To reproduce its read evidence, use the selected public flowcells, per-sample downsampling fractions and seed in the [alignment input manifest](../inputs.tsv). Independently downsampled alignments can produce different VAFs and calls.

The archived numerical results describe commit `74c5a93`. To reproduce that caller, use a checkout of that revision for the workflow commands. Running the current caller on the same inputs is a comparison with the archived results. The replay and audit scripts can be invoked from the current checkout. The complete paired reclassifications and their measured effects on PASS calls are available in the [whole-genome replay report](../replays/README.md).

## Prepare the trio

1. Prepare indexed 80× BAMs against the Broad GRCh38 `Homo_sapiens_assembly38.fasta`. Supply the matching FASTA, index and sequence dictionary. The BAM read-group sample IDs must match the pedigree and sample table.
2. Configure the standard TriosCompass BAM workflow for these samples. Use the [example BAM sample table](../../../config/example_bam.csv) and [PEP manifest](../../../config/example_bam_pep.yaml) as templates. Set `pepfile`, `ped_dir`, `ref.sequence` and `call_dnm.interval` to paths accessible from your run directory. Set `output_dir` to `output` for the commands below. Use family ID `GIAB` and the following six-column, whitespace-delimited pedigree in `GIAB.ped`.

   ```text
   GIAB HG003_NA24149_father 0 0 1 -9
   GIAB HG004_NA24143_mother 0 0 2 -9
   GIAB HG002_NA24385_son HG003_NA24149_father HG004_NA24143_mother 1 -9
   ```

3. Add these settings to the project configuration. They enable discovery across the 22 autosomes and the trio coverage mask used in scoring. [Mosaic workflow inputs and outputs](../../../MOSAIC.md)

   ```yaml
   mosaic:
     enable: true
     shard_bp: 10000000
     callable_mask: true
     error_rate: 0.001
     het_rho: 0.005
   ```

## Call and score

From the repository root, set `run_dir` to the directory containing your project configuration. The example uses the Biowulf profile. Choose the appropriate TriosCompass execution profile for your installation.

```bash
repo=$(pwd)
bench="$repo/benchmarks/mosaic_giab80x/rebenchmark"
run_dir=/path/to/giab-run
snakemake mosaic_all output/dnm_vcf/GIAB.dnm.vcf.gz \
    --snakefile "$repo/workflow/Snakefile" --directory "$run_dir" \
    --profile "$repo/workflow/profiles/biowulf" --configfile "$run_dir/config.yaml"
```

For scoring, use Python with pysam, available in the [workflow environment](../../../workflow/envs/mosaic.yaml). The download step verifies each GRCh38 GIAB v1.1 truth file against its release checksum.

```bash
python "$bench/get_truth.py" "$run_dir/giab-truth"
python "$bench/score_child.py" --workflow-output "$run_dir/output" \
    --truth-dir "$run_dir/giab-truth" --out "$run_dir/child_score"
```

The scorer reads the trio evidence table, callable BED, indexed per-core Mutect2 VCFs, joint DeepVariant and HaplotypeCaller VCFs, and the germline de novo consensus VCF. The last file measures overlap with the germline workflow. For inputs stored elsewhere, use the path options listed by `score_child.py --help`. The [shard manifest](shards.tsv) records the original 300 GRCh38 cores.

Compare the resulting seven files with the [published child results](../child/). `child_per_truth.tsv` records discovery and classification at all 85 truth alleles. `child_queries.tsv.gz` records the region, VAF and exact-allele match status of each child query. The VAF summaries and genome-wide counts are described in the [benchmark report](../README.md).

[Replay the maternal and paternal spike-ins](SPIKES.md) · [Score the external HG002 callsets](EXTERNAL.md)
