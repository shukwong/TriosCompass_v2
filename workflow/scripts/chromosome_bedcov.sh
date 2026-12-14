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
# Fetch overlapping reads once with the supplied index. Clip their depth to
# the sampled intervals; depth omits deletions/skips and counts both mates.
samtools view -u -M -L "$tmp/windows.bed" -q 20 -F 0xF04 -T "$reference" -X "$bam" "$index" |
samtools depth -q 0 -b "$tmp/windows.bed" - |
awk '
    BEGIN {
        FS = OFS = "\t"
        window = 1
        print "reference_contig", "start0", "end0", "length_bp", "sum_depth", "covered_bases", "median_depth", "mode_depth", "depth_histogram"
    }
    NR == FNR {
        ++n
        bed[n] = $0; contig[n] = $1; start[n] = $2; end[n] = $3
        next
    }
    function emit(    width, lower, upper, lo, hi, mode, d, cumulative, histogram) {
        width = end[window] - start[window]
        # depth can omit uncovered positions, including entire windows.
        count[0] = width - covered
        lower = int((width + 1) / 2)
        upper = int(width / 2) + 1
        # Ascending depths choose the smaller mode when frequencies tie.
        mode = 0
        for (d = 0; d <= max_depth; ++d) {
            if (!(d in count)) continue
            if (count[d] > count[mode]) mode = d
            if (cumulative < lower) lo = d
            if (cumulative < upper) hi = d
            cumulative += count[d]
            if (count[d] > 0)
                histogram = histogram (histogram ? "," : "") sprintf("%d:%d", d, count[d])
        }
        printf "%s\t%.0f\t%d\t%.1f\t%d\t%s\n", bed[window], total, covered, (lo + hi) / 2, mode, histogram
        for (d in count) delete count[d]
        total = covered = max_depth = 0
        ++window
    }
    {
        while (window <= n && ($1 != contig[window] || $2 > end[window])) emit()
        if (window > n || $2 <= start[window]) {
            print "Unexpected depth position " $1 ":" $2 > "/dev/stderr"
            exit 1
        }
        if ($3 > 0) {
            ++count[$3]; ++covered; total += $3
            if ($3 > max_depth) max_depth = $3
        }
    }
    END { while (window <= n) emit() }
' "$tmp/windows.bed" - > "$tmp/report"
mv "$tmp/report" "$output"
