#!/usr/bin/env bash
# Recover the two historical TSVs from the deposited follow-up evidence.
set -euo pipefail
target=${1:?usage: bash restore.sh output_directory}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$target"
work=$(mktemp -d "$target/.restore.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
for version in 74c5a93 fda649c; do
    case "$version" in
        74c5a93) fields=51 ;;
        fda649c) fields=54 ;;
    esac
    gzip -dc "$here/../followup_default/GIAB.evidence.tsv.gz" | cut -f "1-$fields" > "$work/prefix.tsv"
    gzip -dc "$here/$version.patch.gz" | patch --batch --quiet --fuzz=0 \
        --output="$work/$version.tsv" "$work/prefix.tsv"
done
(cd "$work" && sha256sum --check "$here/evidence.sha256")
for version in 74c5a93 fda649c; do
    mv "$work/$version.tsv" "$target/$version.tsv"
done
