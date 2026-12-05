#!/usr/bin/env bash
# Fetch the indexed SNV sites and both IGL endpoint windows. A samtools build with HTTPS is required.
set -euo pipefail
dest=${1:?usage: bash fetch_windows.sh output_directory}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$dest"
awk -F '\t' 'BEGIN {OFS="\t"} NR>1 {print $2,$3-1,$3}' "$here/sites.tsv" > "$dest/sites.bed"
printf 'chr22\t22355000\t22405000\nchr22\t22865000\t22915000\n' > "$dest/igl_ends.bed"
while IFS=$'\t' read -r dataset sample uri; do
    [[ "$dataset" == dataset ]] && continue
    prefix="$dest/$dataset.$sample"
    if [[ ! -s "$prefix.source.bai" ]]; then
        curl -fsSL --retry 2 --max-time 240 "$uri.bai" -o "$prefix.source.bai.part"
        mv "$prefix.source.bai.part" "$prefix.source.bai"
    fi
    samtools view --no-PG -b -M -L "$dest/sites.bed" -o "$prefix.bam.part" -X "$uri" "$prefix.source.bai"
    samtools quickcheck "$prefix.bam.part"
    mv "$prefix.bam.part" "$prefix.bam"
    samtools index "$prefix.bam"
    samtools view --no-PG -b -M -L "$dest/igl_ends.bed" -o "$prefix.igl.bam.part" -X "$uri" "$prefix.source.bai"
    samtools quickcheck "$prefix.igl.bam.part"
    mv "$prefix.igl.bam.part" "$prefix.igl.bam"
    echo "$dataset $sample complete"
done < "$here/sources.tsv"
