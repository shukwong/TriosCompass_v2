# Input is samtools depth for three samples, sorted by coordinate within a core.
BEGIN { OFS = "\t" }
NF != 5 { print "Expected three columns of sample depth" > "/dev/stderr"; failed=1; exit 1 }
$3 >= 20 && $3 <= 200 && $4 >= 20 && $4 <= 200 && $5 >= 20 && $5 <= 200 {
    if (chrom != $1 || prev + 1 != $2) {
        if (chrom != "") print chrom, first - 1, prev
        chrom = $1
        first = $2
    }
    prev = $2
}
END { if (!failed && chrom != "") print chrom, first - 1, prev }
