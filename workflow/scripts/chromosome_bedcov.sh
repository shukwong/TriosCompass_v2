#!/usr/bin/env bash
# Produce window depths with the explicitly supplied BAM/CRAM index.
set -euo pipefail
if [[ $# != 5 ]]; then
    echo "Usage: bash chromosome_bedcov.sh alignment index reference reference.fai output.tsv" >&2
    exit 2
fi
bam=$1
index=$2
reference=$3
fai=$4
output=$5
tmp=$(mktemp -d "$(dirname "$output")/.bedcov.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT

samtools quickcheck "$bam"
samtools view -H --reference "$reference" "$bam" > "$tmp/header.sam"
# Match both spelling and length to the supplied reference. Ignore decoys and
# retain missing canonical chromosomes as missing in the downstream report.
awk -F '\t' '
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
        if (chrom == "MT" && len > 1000) {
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
# 0x704 are excluded by bedcov by default. Also exclude supplementary
# alignments (0x800), use MAPQ >=20, and skip deleted/skipped reference bases.
samtools bedcov -j -d 1 -Q 20 -G 0x800 -X --reference "$reference" \
    "$tmp/windows.bed" "$bam" "$index" > "$tmp/counts"
cut -f1-4 "$tmp/counts" > "$tmp/observed.bed"
cmp "$tmp/windows.bed" "$tmp/observed.bed"
{
    printf 'reference_contig\tstart0\tend0\tlength_bp\tsum_depth\tcovered_bases\n'
    cat "$tmp/counts"
} > "$tmp/report"
mv "$tmp/report" "$output"
