#!/usr/bin/env bash
# Reproduce the regional discovery, trio classification, and scoring of the edited alignments.
set -euo pipefail
if [[ $# != 2 ]]; then
    echo "Usage: bash spike_call.sh REFERENCE_FASTA GENERATED_RUN_DIRECTORY" >&2
    exit 2
fi

reference=$(realpath "$1")
work=$(realpath "$2")
scripts=$(cd "$(dirname "$0")" && pwd)
classifier="$scripts/../../../workflow/scripts/mosaic_snv.py"
python_cmd=${SPIKE_PYTHON:-python3}
cd "$work"
samples_text=$("$python_cmd" -c '
import json
from pathlib import Path
samples = json.loads(Path("generation.json").read_text())["samples"]
print(*(samples[role] for role in ("child", "father", "mother")), sep="\n")
')
mapfile -t samples <<< "$samples_text"
scratch=$(mktemp -d "${TMPDIR:-$work}/mosaic-spikes.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
export OMP_NUM_THREADS=1

for role in child father mother; do
    samtools calmd -b "$role.uncal.bam" "$reference" > "$role.bam"
    samtools index "$role.bam"
    gatk --java-options "-Xmx8g -XX:ActiveProcessorCount=6" HaplotypeCaller \
        -R "$reference" -L blocks.bed -I "$role.bam" -O "$role.hc.g.vcf.gz" \
        -ERC GVCF --native-pair-hmm-threads 4
    if [[ $role == child ]]; then
        gatk --java-options "-Xmx8g -XX:ActiveProcessorCount=6" Mutect2 \
            -R "$reference" -L blocks.bed -I child.bam -O child.mutect.vcf.gz \
            --native-pair-hmm-threads 4
    fi
    run_deepvariant --model_type=WGS --ref="$reference" --reads="$work/$role.bam" \
        --regions="$work/blocks.bed" --output_vcf="$work/$role.dv.vcf.gz" \
        --output_gvcf="$work/$role.dv.g.vcf.gz" --num_shards=6 \
        --intermediate_results_dir="$scratch/dv-$role"
done

gatk --java-options "-Xmx6g -XX:ActiveProcessorCount=4" CombineGVCFs \
    -R "$reference" -L blocks.bed -V child.hc.g.vcf.gz -V father.hc.g.vcf.gz \
    -V mother.hc.g.vcf.gz -O family.hc.g.vcf.gz
gatk --java-options "-Xmx6g -XX:ActiveProcessorCount=4" GenotypeGVCFs \
    -R "$reference" -L blocks.bed -V family.hc.g.vcf.gz -O family.hc.vcf.gz
glnexus_cli --dir "$scratch/glnexus" --config DeepVariant_unfiltered --mem-gbytes 6 \
    --threads 4 --bed blocks.bed child.dv.g.vcf.gz father.dv.g.vcf.gz mother.dv.g.vcf.gz |
    bcftools view -Oz -o family.dv.vcf.gz
bcftools index -ft family.dv.vcf.gz

mkdir -p classified
while IFS=$'\t' read -r chrom start end; do
    "$python_cmd" "$classifier" --reference "$reference" --region "$chrom:$((start+1))-$end" \
        --child-id "${samples[0]}" --father-id "${samples[1]}" --mother-id "${samples[2]}" \
        --child-bam child.bam --father-bam father.bam --mother-bam mother.bam \
        --dv family.dv.vcf.gz --hc family.hc.vcf.gz --mutect child.mutect.vcf.gz \
        --output "classified/$chrom.tsv.gz"
done < blocks.bed
"$python_cmd" "$scripts/spike_score.py" "$work"
