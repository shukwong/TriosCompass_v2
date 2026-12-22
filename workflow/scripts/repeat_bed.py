"""Prepare a BED mask and select normalized VCF POS anchors with bcftools."""

import argparse
import gzip
import io
from pathlib import Path
from tempfile import TemporaryDirectory


def optional_repeat_bed(value):
    """Return the configured BED path, or None when exclusion is disabled."""
    if value is None:
        return None
    if not isinstance(value, (str, Path)) or not str(value).strip():
        raise ValueError("exclude_regions_bed must be a nonempty BED file path")
    return Path(value)


def prepare_repeat_bed(source, destination):
    """Validate BED3+ and stream canonical intervals to a plain .bed for bcftools."""
    source, destination = Path(source), Path(destination)
    # The .bed suffix selects BED coordinates in htslib, including for files
    # whose original name did not end in .bed. Never publish a partial mask.
    if destination.suffix != ".bed":
        raise ValueError("Prepared repeat BED destination must end in .bed")
    with TemporaryDirectory(dir=destination.parent) as temp:
        result = Path(temp) / "mask.bed"
        with source.open("rb") as raw, result.open("w", encoding="utf-8") as out:
            binary = gzip.GzipFile(fileobj=raw) if raw.peek(2)[:2] == b"\x1f\x8b" else raw
            with io.TextIOWrapper(binary, encoding="utf-8-sig") as lines:
                for number, line in enumerate(lines, 1):
                    line = line.rstrip("\r\n")
                    header = line.lstrip()
                    if not header or header.startswith(("#", "track ", "browser ")) or header in ("track", "browser"):
                        continue
                    fields = line.split("\t", 3)
                    if (len(fields) < 3 or not fields[0] or any(c.isspace() for c in fields[0]) or
                            not all(x.isascii() and x.isdecimal() for x in fields[1:3])):
                        raise ValueError(f"{source}:{number}: expected tab-separated BED chromosome, start, end")
                    chrom, start, end = fields[0], int(fields[1]), int(fields[2])
                    if end < start:
                        raise ValueError(f"{source}:{number}: BED end precedes start")
                    if start != end:
                        out.write(f"{chrom}\t{start}\t{end}\n")
        result.replace(destination)


def repeat_target_args(prepared_path, *, exclude=True):
    """Return bcftools POS-target arguments for a nonempty canonical BED."""
    if prepared_path is None or not Path(prepared_path).stat().st_size:
        return []
    target = str(prepared_path)
    return ["--targets-overlap", "0", "-T", "^" + target if exclude else target]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    try:
        prepare_repeat_bed(args.source, args.destination)
    except (OSError, EOFError, ValueError) as error:
        parser.exit(1, f"Repeat BED preparation failed: {error}\n")
