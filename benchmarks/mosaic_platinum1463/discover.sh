#!/usr/bin/env bash
# Run regional discovery with previously generated full-genome DV gVCFs and a joint HC VCF.
set -euo pipefail
if [[ $# != 7 ]]; then
    echo "Usage: $0 WORK REF CHILD_BAM JOINT_HC CHILD_DV_GVCF FATHER_DV_GVCF MOTHER_DV_GVCF" >&2
    exit 2
fi
work=$(realpath "$1")
ref=$(realpath "$2")
child=$(realpath "$3")
hc=$(realpath "$4")
shift 4
cd "$work"
mkdir -p discovery
cd discovery
gvcfs=()
for sample in "$@"; do
    out=$(basename "$sample")
    bcftools view -R ../regions.bed --regions-overlap 1 "$sample" -Oz -o "$out"
    bcftools index -tf "$out"
    gvcfs+=("$out")
done
glnexus_cli --dir database --config DeepVariant_unfiltered --threads 2 --mem-gbytes 3 --bed ../regions.bed "${gvcfs[@]}" |
    bcftools view -Oz -o joint.dv.vcf.gz
bcftools index -tf joint.dv.vcf.gz
bcftools view -R ../regions.bed "$hc" -Oz -o joint.hc.vcf.gz
bcftools index -tf joint.hc.vcf.gz
# Restrict discovery to intervals; no list of expected variants is supplied to Mutect2.
gatk --java-options "-Xmx5g -XX:ActiveProcessorCount=2" Mutect2 -R "$ref" -I "$child" \
    -L ../regions.bed --assembly-region-padding 100 --native-pair-hmm-threads 2 -O child.mutect.vcf.gz
