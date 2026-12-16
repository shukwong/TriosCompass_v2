"""Report requested contigs missing from a DeepVariant gVCF's tabix index."""

import subprocess
import sys


def check_contigs(gvcf, bed_or_fai, requested):
    # A scattered BED already contains just this job's contigs. An unsplit
    # call uses the explicit subset, or the whole FASTA index by default.
    if not requested:
        with open(bed_or_fai) as source:
            requested = [line.split("\t", 1)[0] for line in source]

    # The gVCF index includes reference blocks, unlike a variant-only VCF.
    # A sequence in the VCF header alone does not imply it was called.
    indexed = subprocess.check_output(["tabix", "-l", gvcf], text=True)
    observed = set(indexed.splitlines())
    missing = [name for name in requested if name not in observed]
    if missing:
        examples = ", ".join(missing[:5])
        if len(missing) > 5:
            examples += ", ..."
        print(
            f"WARNING: {gvcf} has no DeepVariant gVCF records for {len(missing)} "
            f"of {len(requested)} requested contigs ({examples}). "
            "DeepVariant excludes some reference sequences internally. "
            "Two-caller DNMs cannot be reported on these contigs.",
            file=sys.stderr,
        )


if __name__ == "__main__":
    check_contigs(sys.argv[1], sys.argv[2], sys.argv[3:])
