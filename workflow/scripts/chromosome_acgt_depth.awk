# First input: four-column interval BED in BAM header order. Second input:
# sorted samtools depth records clipped to the BED. The optional FASTA stream
# supplies one header and sequence line per bounded reference slice.
BEGIN {
    FS = OFS = "\t"
    window = 1
    acgt = (mode != "legacy")
    measurement = (mode == "whole_acgt" ? "whole_chromosome_acgt" : "bedcov_windows_acgt")
    if (acgt)
        print "reference_contig", "start0", "end0", "length_bp", "measurement", "eligible_bases", "depth_histogram"
    else
        print "reference_contig", "start0", "end0", "length_bp", "sum_depth", "covered_bases", "median_depth", "mode_depth", "depth_histogram"
}
NR == FNR {
    ++n
    bed[n] = $0; contig[n] = $1; start[n] = $2; end[n] = $3
    next
}
function fail(message) {
    print message > "/dev/stderr"
    failed = 1
    exit 1
}
function advance_reference(position,    expected, header, acgt_only) {
    if (!block_end) block_end = start[window]
    while (block_end < position) {
        block_start = block_end
        block_end += chunk
        if (block_end > end[window]) block_end = end[window]
        expected = sprintf(">%s:%.0f-%.0f", contig[window], block_start + 1, block_end)
        if ((getline header < ref) != 1 || header != expected ||
                (getline sequence < ref) != 1 || length(sequence) != block_end - block_start)
            fail("Missing or incomplete reference slice " expected)
        acgt_only = sequence
        gsub(/[^ACGTacgt]+/, "", acgt_only)
        eligible += length(acgt_only)
    }
}
function emit(    lower, upper, lo, hi, mode_depth, d, cumulative, histogram) {
    if (acgt)
        advance_reference(end[window])
    else
        eligible = end[window] - start[window]
    # Positions not returned by samtools depth are zero-depth if eligible.
    count[0] = eligible - covered
    lower = int((eligible + 1) / 2)
    upper = int(eligible / 2) + 1
    mode_depth = 0
    for (d = 0; d <= max_depth; ++d) {
        if (!(d in count) || !count[d]) continue
        # Ascending depths choose the smaller mode when frequencies tie.
        if (count[d] > count[mode_depth]) mode_depth = d
        if (cumulative < lower) lo = d
        if (cumulative < upper) hi = d
        cumulative += count[d]
        histogram = histogram (histogram ? "," : "") sprintf("%d:%.0f", d, count[d])
    }
    if (acgt)
        printf "%s\t%s\t%.0f\t%s\n", bed[window], measurement, eligible, histogram
    else
        printf "%s\t%.0f\t%d\t%.1f\t%d\t%s\n", bed[window], total, covered, (lo + hi) / 2, mode_depth, histogram
    for (d in count) delete count[d]
    block_end = eligible = total = covered = max_depth = 0
    ++window
}
{
    while (window <= n && ($1 != contig[window] || $2 > end[window])) emit()
    if (window > n || $2 <= start[window]) fail("Unexpected depth position " $1 ":" $2)
    if ($3 == 0) next
    if (acgt) {
        if ($2 > block_end) advance_reference($2)
        if (substr(sequence, $2 - block_start, 1) !~ /^[ACGTacgt]$/) next
    }
    ++count[$3]; ++covered; total += $3
    if ($3 > max_depth) max_depth = $3
}
END {
    if (failed) exit 1
    while (window <= n) emit()
    if (acgt && (getline trailing < ref) != 0) fail("Unexpected trailing reference sequence")
}
