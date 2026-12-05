# Rescore the external HG002 child callsets

The [download manifest](../external/downloads.tsv) identifies 16 GRCh38 VCFs from seven contributing groups in the GIAB mosaic v1.1 release, including three pairs of DeepSomatic quality thresholds. Each row gives the submission ID, VCF and index URLs, both release MD5 values and the compressed VCF size. The input directory for the scorer uses the NCBI contributor directory and filename, for example `vcfs/roche_neusomatic/neusomatic.hc.pass.final.vcf.gz`. [GIAB release and contributor methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13069850/)

Run these Bash commands from the repository root to download and verify the inputs. The Python environment needs pysam, as in `workflow/envs/mosaic.yaml`.

```bash
set -euo pipefail
bench=benchmarks/mosaic_giab80x
work=external_hg002_run
mkdir -p "$work/vcfs"
release=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/mosaic_v1.10/GRCh38/SNV
truth=HG002_GRCh38_MosaicSNVv1.1.bed
curl -fsSL --retry 3 "$release/$truth" -o "$work/$truth"
awk -v name="$truth" '$2 == name' "$bench/rebenchmark/truth.md5" | (cd "$work" && md5sum -c -)
while IFS=$'\t' read -r submission vcf index vcf_md5 index_md5 size; do
    group=$(basename "$(dirname "$vcf")")
    dir="$work/vcfs/$group"
    mkdir -p "$dir"
    curl -fsSL --retry 3 "$vcf" -o "$dir/$(basename "$vcf")"
    curl -fsSL --retry 3 "$index" -o "$dir/$(basename "$index")"
    printf '%s  %s\n' "$vcf_md5" "$dir/$(basename "$vcf")" "$index_md5" "$dir/$(basename "$index")" | md5sum -c -
done < <(tail -n +2 "$bench/external/downloads.tsv")

python "$bench/rebenchmark/compare_external.py" \
    --vcf-dir "$work/vcfs" --truth-bed "$work/$truth" --out "$work/results"
```

To use a subset of downloaded submissions, add `--submission Roche_NeuSomatic_HC` or repeat that option for several IDs. The scorer reads the packaged child truth and query tables and the trio-depth BED in `callset/GIAB.callable.bed.gz`. It writes four TSV files to the output directory.

| Output | Measurement |
|---|---|
| `comparison.tsv` | Per-submission recovery, matched queries in the scoring range and agreement with unmatched TriosCompass calls |
| `recall_by_reference_vaf.tsv` | Exact HG002 SNVs recovered among the 85 GIAB truth alleles, stratified by the independent non-Illumina reference VAF |
| `precision_by_observed_vaf.tsv` | Matched and unmatched query SNVs by observed child VAF in the intersection of the GIAB v1.1 BED and the published trio-depth mask |
| `allele_overlap.tsv` | Detection in each submission at the 85 truth SNVs and 108 unmatched TriosCompass PASS SNVs, irrespective of external VAF |

The scorer matches chromosome, position, reference and alternate base and counts each distinct SNV allele once per submission. It uses the submission's designated HG002 child column and explicit PASS records. The ITER Mutect2 file is unfiltered and is evaluated with the dot filter accepted. For precision it takes child FORMAT/VAF or FORMAT/AF, then alternate AD divided by DP, or the Strelka tier-1 alternate count divided by the sum of tier-1 A/C/G/T counts. It includes observed VAFs from 5% through 30% and counts known germline alleles among the unmatched queries. DNA batch, chemistry, sequencing depth and the submitted operating point vary across these datasets. The published 80× DRAGEN reconstruction from Behera et al. uses two identified truth-site misses and is reported separately. [Published results and interpretation](../README.md)
