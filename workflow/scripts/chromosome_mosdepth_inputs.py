"""Prepare canonical A/C/G/T regions and run native mosdepth using an explicit index."""

import argparse
import csv
import gzip
import os
import re
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path


CANONICAL = re.compile(r"(?:chr)?([1-9]|1[0-9]|2[012]|X|Y|M|MT)$")
AMBIGUOUS = re.compile(rb"[^ACGTacgt]+")
NATIVE_SUFFIXES = (".mosdepth.summary.txt", ".mosdepth.region.dist.txt", ".mosdepth.global.dist.txt",
                   ".regions.bed.gz", ".regions.bed.gz.csi")


def write_reference_runs(fasta, name, length, offset, line_bases, line_width, bed):
    """Use FAI geometry for bounded FASTA reads. Join runs that cross buffer boundaries."""
    if length <= 0 or line_bases <= 0 or line_width < line_bases or offset < 0:
        raise ValueError(f"Invalid FASTA index entry for {name}")
    fasta.seek(offset)
    blocks, tail = divmod(length - 1, line_bases)
    remaining = blocks * line_width + tail + 1
    start = position = eligible = 0
    while remaining:
        raw = fasta.read(min(4 << 20, remaining))
        if not raw or b">" in raw:
            raise ValueError(f"FASTA sequence and index disagree for {name}")
        remaining -= len(raw)
        seq = raw.translate(None, b"\r\n")
        for gap in AMBIGUOUS.finditer(seq):
            end = position + gap.start()
            if start < end:
                bed.write(f"{name}\t{start}\t{end}\n".encode())
                eligible += end - start
            start = position + gap.end()
        position += len(seq)
    if position != length:
        raise ValueError(f"FASTA sequence length disagrees with the index for {name}")
    if start < position:
        bed.write(f"{name}\t{start}\t{position}\n".encode())
        eligible += position - start
    return eligible


def prepare_reference(args):
    with args.reference.open("rb") as probe:
        compressed = probe.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    with (opener(args.reference, "rb")) as fasta, args.fai.open() as fai, args.bed.open("wb") as bed, \
            args.territory.open("w") as metadata:
        metadata.write("reference_contig\tlength_bp\teligible_bases\tbed_offset\n")
        names = set()
        for row in csv.reader(fai, delimiter="\t"):
            name = row[0]
            if not CANONICAL.fullmatch(name):
                continue
            if name in names:
                raise ValueError(f"Duplicate reference contig {name}")
            names.add(name)
            length, offset, line_bases, line_width = map(int, row[1:5])
            bed_offset = bed.tell()
            eligible = write_reference_runs(fasta, name, length, offset, line_bases, line_width, bed)
            print(name, length, eligible, bed_offset, sep="\t", file=metadata)
        if not names:
            raise ValueError("No canonical human chromosome in the reference FASTA")


def prepare_sample(args):
    with args.reference_territory.open() as f:
        reference = {r["reference_contig"]: r for r in csv.DictReader(f, delimiter="\t")}
    with args.header.open() as header, args.reference_bed.open("rb") as intervals, \
            args.bed.open("wb") as bed, args.territory.open("w") as territory:
        territory.write("reference_contig\tlength_bp\teligible_bases\n")
        seen = set()
        for line in header:
            if not line.startswith("@SQ\t"):
                continue
            tags = dict(field.split(":", 1) for field in line.rstrip().split("\t")[1:])
            name = tags["SN"]
            matched = CANONICAL.fullmatch(name)
            if not matched:
                continue
            canonical = matched.group(1)
            canonical = "MT" if canonical == "M" else canonical
            if canonical in seen:
                raise ValueError(f"Multiple alignment contigs correspond to chromosome {canonical}")
            seen.add(canonical)
            length = int(tags["LN"])
            if name not in reference or length != int(reference[name]["length_bp"]):
                raise ValueError(f"Alignment/reference contig name or length mismatch for {name}")
            row = reference[name]
            eligible = int(row["eligible_bases"])
            print(name, length, eligible, sep="\t", file=territory)
            # Emit BED in the alignment's header order, even when the reference uses another order.
            if eligible:
                intervals.seek(int(row["bed_offset"]))
                prefix = (name + "\t").encode()
                for interval in intervals:
                    if not interval.startswith(prefix):
                        break
                    bed.write(interval)
        if not seen:
            raise ValueError("No canonical human chromosome in the alignment header")


@contextmanager
def indexed_alignment(alignment, index):
    """mosdepth discovers a sidecar by name. Isolate the exact index Snakemake selected."""
    cram = alignment.suffix.lower() == ".cram"
    if cram:
        extension = ".crai"
    else:
        with index.open("rb") as f:
            extension = ".bai" if f.read(4) == b"BAI\x01" else ".csi"
    with tempfile.TemporaryDirectory(prefix="mosdepth-index-") as work:
        staged = Path(work) / ("alignment.cram" if cram else "alignment.bam")
        staged.symlink_to(alignment.resolve())
        Path(str(staged) + extension).symlink_to(index.resolve())
        yield staged


def run_native(args):
    with tempfile.TemporaryDirectory(dir=args.prefix.parent, prefix=".mosdepth-") as tmp, \
            indexed_alignment(args.alignment, args.index) as alignment:
        prefix = Path(tmp) / "depth"
        subprocess.run(["mosdepth", "-n", "-Q", "20", "-F", "3844", "-t", str(args.threads),
                        "-f", args.reference, "--by", args.bed, prefix, alignment],
                       env=dict(os.environ, MOSDEPTH_PRECISION="12"), check=True)
        files = [Path(str(prefix) + suffix) for suffix in NATIVE_SUFFIXES]
        if not all(f.is_file() for f in files):
            raise ValueError("mosdepth did not produce all expected native outputs")
        for f, suffix in zip(files, NATIVE_SUFFIXES):
            f.replace(str(args.prefix) + suffix)


def run_indexed(args):
    with indexed_alignment(args.alignment, args.index) as alignment:
        subprocess.run([*args.command, alignment], env=dict(os.environ, MOSDEPTH_PRECISION="12"), check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    for action, handler, paths in (
            ("reference", prepare_reference, ("reference", "fai", "bed", "territory")),
            ("sample", prepare_sample, ("header", "reference_bed", "reference_territory", "bed", "territory")),
            ("measure", run_native, ("alignment", "index", "reference", "bed", "prefix")),
            ("with-index", run_indexed, ("alignment", "index"))):
        command = sub.add_parser(action)
        command.set_defaults(handler=handler)
        for path in paths:
            command.add_argument(path, type=Path)
        if action == "measure":
            command.add_argument("threads", type=int)
        elif action == "with-index":
            command.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    args.handler(args)


if __name__ == "__main__":
    main()
