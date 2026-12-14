#!/usr/bin/env bash
# Collect depth histograms using the explicitly supplied BAM/CRAM and reference indexes.
set -euo pipefail
if (( $# < 5 || $# > 6 )); then
    echo "Usage: bash chromosome_bedcov.sh alignment index reference reference.fai output.tsv [bedcov_windows_acgt|whole_acgt]" >&2
    exit 2
fi
bam=$1
index=$2
reference=$3
fai=$4
output=$5
mode=${6:-legacy}
case "$mode" in
    legacy|bedcov_windows_acgt|whole_acgt) ;;
    *) echo "Unknown coverage mode: $mode" >&2; exit 2 ;;
esac
export LC_ALL=C
tmp=$(mktemp -d "$(dirname "$output")/.bedcov.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT

samtools quickcheck "$bam"
samtools view -H --reference "$reference" "$bam" > "$tmp/header.sam"
# Match both spelling and length to the supplied reference. Ignore decoys and
# retain missing canonical chromosomes as missing in the downstream report.
awk -F '\t' -v mode="$mode" '
    function canonical(name, c) {
        c = name
        sub(/^chr/, "", c)
        return c ~ /^([1-9]|1[0-9]|2[012]|X|Y|M|MT)$/ ? (c == "M" ? "MT" : c) : ""
    }
    function failed(message) {
        print message > "/dev/stderr"
        exit 1
    }
    FILENAME == ARGV[1] {
        if (canonical($1) != "") lengths[$1] = $2
        next
    }
    $1 == "@SQ" {
        name = ""; len = 0
        for (i = 2; i <= NF; ++i) {
            if ($i ~ /^SN:/) name = substr($i, 4)
            if ($i ~ /^LN:/) len = substr($i, 4) + 0
        }
        chrom = canonical(name)
        if (chrom == "") next
        if (seen[chrom]++) failed("Multiple alignment contigs correspond to chromosome " chrom)
        if (!(name in lengths) || len <= 0 || len != lengths[name]) {
            failed("Alignment/reference contig name or length mismatch for " name " (alignment length " len ")")
        }
        # MT can have tens of thousands of reads per base. Sample one centered window.
        if (mode == "whole_acgt") {
            printf "%s\t0\t%d\t%d\n", name, len, len
        } else if (chrom == "MT" && len > 1000) {
            start = int((len - 1000) / 2)
            printf "%s\t%d\t%d\t%d\n", name, start, start + 1000, len
        } else if (len <= 32000) {
            printf "%s\t0\t%d\t%d\n", name, len, len
        } else {
            for (j = 0; j < 32; ++j) {
                start = int(len * (2 * j + 1) / 64) - 500
                printf "%s\t%d\t%d\t%d\n", name, start, start + 1000, len
            }
        }
    }
' "$fai" "$tmp/header.sam" > "$tmp/windows.bed"
if [[ ! -s "$tmp/windows.bed" ]]; then
    echo "No canonical human chromosome in the alignment header of $bam" >&2
    exit 1
fi
# The indexed multi-region iterator emits each overlapping read once. Restrict
# depth to the intervals, omit deletions/skips, and count overlapping mates.
alignment_depth() {
    samtools view -u -M -L "$tmp/windows.bed" -q 20 -F 0xF04 -T "$reference" -X "$bam" "$index" |
    samtools depth -q 0 -b "$tmp/windows.bed" -
}

reducer="$(dirname "$0")/chromosome_acgt_depth.awk"
if [[ "$mode" == legacy ]]; then
    alignment_depth | awk -v mode="$mode" -f "$reducer" "$tmp/windows.bed" - > "$tmp/report"
else
    # Bound the FASTA memory used by faidx as well as the reducer. A batch of
    # consecutive 64 KiB regions avoids loading an entire chromosome at once.
    chunk=65536
    awk -v chunk="$chunk" '{
        for (start = $2; start < $3; start += chunk) {
            end = start + chunk
            if (end > $3) end = $3
            printf "%s:%.0f-%.0f\n", $1, start + 1, end
        }
    }' "$tmp/windows.bed" > "$tmp/reference.regions"
    exec {ref_fd}< <(samtools faidx --fai-idx "$fai" -n "$chunk" -r "$tmp/reference.regions" "$reference")
    ref_pid=$!
    result=0
    alignment_depth | awk -v mode="$mode" -v ref="/dev/fd/$ref_fd" -v chunk="$chunk" \
        -f "$reducer" "$tmp/windows.bed" - > "$tmp/report" || result=$?
    exec {ref_fd}<&-
    wait "$ref_pid" || exit 1
    if (( result != 0 )); then exit "$result"; fi
fi
mv "$tmp/report" "$output"
