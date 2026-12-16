"""Screen raw human WGS FASTQs with the ONYX hg38 k=33 preset."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from contextlib import contextmanager
from pathlib import Path

PRESET = "human_hg38_k33_v1"
ARCHIVE_URL = f"https://github.com/omics-tools/onyx/releases/download/v1.0-db/{PRESET}.tar.gz"
ARCHIVE_SHA256 = "ef5581237e220a94c5fa5cbd6023190ec3b1fc247d909af63eb60cfa64d5fe5b"
X_DB, Y_DB = "kmc/k33/hom_kmers", "kmc/k33/het_kmers"
DB_FILES = ["build_info.json"] + [prefix + ext for prefix in (X_DB, Y_DB)
                                  for ext in (".kmc_pre", ".kmc_suf")]
FIELDS = ("sample", "pairs", "lanes", "x_markers_hit", "y_markers_hit", "KR_hom",
          "KR_het", "threshold", "inferred_pattern")
# The published ONYX human subsampling study starts at 1,000 pairs. Require an
# absolute X signal too, because the score alone cannot distinguish sparse evidence.
MIN_PAIRS = 1000
MIN_X_MARKERS = 1000


def check_database(directory):
    for name in DB_FILES:
        path = directory / name
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"Missing or empty ONYX preset file: {path}")
    info = json.loads((directory / "build_info.json").read_text())
    meta = info.get("kmer_metadata", {}).get("33", {})
    if (info.get("hom_name"), info.get("het_name"), info.get("k_values"),
        meta.get("hom_db"), meta.get("het_db"), meta.get("hom_total_kmers"),
        meta.get("het_total_kmers"), meta.get("threshold")) != (
            "chrX", "chrY", [33], X_DB, Y_DB, 49992831, 4164507, 0.26):
        raise ValueError(f"Expected the {PRESET} ONYX database in {directory}")
    return meta


def prepare_database(output):
    if output.exists():
        check_database(output)
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        work = Path(temp)
        archive = work / "preset.tar.gz"
        digest = hashlib.sha256()
        with urllib.request.urlopen(ARCHIVE_URL, timeout=120) as source, archive.open("wb") as dest:
            for chunk in iter(lambda: source.read(1024 * 1024), b""):
                digest.update(chunk)
                dest.write(chunk)
        if digest.hexdigest() != ARCHIVE_SHA256:
            raise ValueError("ONYX preset archive SHA-256 does not match the published human preset")
        # Only materialize the regular files used by this workflow.
        staged = work / PRESET
        with tarfile.open(archive, "r|gz") as source:
            for member in source:
                member_path = Path(member.name)
                if member_path.parent == Path(".") or not member.isreg():
                    continue
                if member_path not in (Path(PRESET) / name for name in DB_FILES):
                    continue
                dest = work / member_path
                dest.parent.mkdir(parents=True, exist_ok=True)
                with source.extractfile(member) as src, dest.open("xb") as out:
                    shutil.copyfileobj(src, out)
        check_database(staged)
        try:
            staged.rename(output)
        except OSError:
            # Another invocation may have finished installing the same database.
            if not output.is_dir():
                raise
            check_database(output)


@contextmanager
def open_fastq(path):
    with Path(path).open("rb") as source:
        if source.peek(2)[:2] == b"\x1f\x8b":
            with gzip.GzipFile(fileobj=source) as uncompressed:
                yield uncompressed
        else:
            yield source


def read_record(handle, path, mate):
    header = handle.readline()
    if not header:
        return None
    seq, plus, qual = (handle.readline().rstrip(b"\r\n") for _ in range(3))
    fields = header[1:].split()
    if not (header.startswith(b"@") and fields and seq and plus.startswith(b"+") and len(seq) == len(qual)):
        raise ValueError(f"Malformed or truncated four-line FASTQ record in {path}")
    name = fields[0]
    expected = str(mate).encode()
    if name.endswith((b"/1", b"/2")):
        if name[-1:] != expected:
            raise ValueError(f"Incorrect FASTQ mate designation in {path}: {name!r}")
        name = name[:-2]
    if len(fields) > 1 and fields[1].startswith((b"1:", b"2:")) and fields[1][:1] != expected:
        raise ValueError(f"Incorrect FASTQ mate designation in {path}: {header.strip()!r}")
    return name, b"".join((header.rstrip(b"\r\n"), b"\n", seq, b"\n+\n", qual, b"\n"))


def read_lane(first, second, limit, dest, offsets=None):
    with open_fastq(first) as a, open_fastq(second) as b:
        if offsets is not None:
            a.seek(offsets[0])
            b.seek(offsets[1])
        for count in range(limit):
            one, two = read_record(a, first, 1), read_record(b, second, 2)
            if one is None and two is None:
                return count, None
            if one is None or two is None or one[0] != two[0]:
                raise ValueError(f"FASTQ mates out of sync: {first} / {second}")
            dest.write(one[1])
            dest.write(two[1])
        return limit, (a.tell(), b.tell())


def sample_fastqs(r1, r2, budget, output):
    if len(r1) != len(r2) or not r1:
        raise ValueError("Each FASTQ input requires both mates in matching lane order")
    if budget < 1:
        raise ValueError("FASTQ sampling budget must be positive")
    if len({Path(p).resolve() for p in (*r1, *r2)}) != len(r1) + len(r2):
        raise ValueError("Duplicate FASTQ paths in paired lane inputs")
    taken = lanes = 0
    available = []
    with output.open("wb") as dest:
        for i, (first, second) in enumerate(zip(r1, r2)):
            remaining_lanes = len(r1) - i
            quota = (budget - taken + remaining_lanes - 1) // remaining_lanes
            if not quota:
                break
            count, offsets = read_lane(first, second, quota, dest)
            taken += count
            lanes += bool(count)
            if offsets is not None:
                available.append((first, second, offsets))
        # A short final lane may leave unused reads in earlier lanes. Resume
        # each at most once; gzip seeks replay only their already sampled prefixes.
        for first, second, offsets in available:
            if taken == budget:
                break
            count, _ = read_lane(first, second, budget - taken, dest, offsets)
            taken += count
    return taken, lanes


def measure_markers(onyx, args, reads, work):
    # Retain the two intersections used internally by ONYX but omitted from its TSV.
    query = work / "reads"
    subprocess.run(["kmc", "-k33", "-ci1", "-fq", "-sm", "-n64", f"-m{args.memory_gb}",
                    f"-t{args.threads}", str(reads), str(query), str(work)], check=True)
    total = onyx.get_total_kmers(query)
    if total == 0:
        return 0, 0
    if total < MIN_X_MARKERS:
        # The X evidence floor is unattainable. KMC may crash intersecting very small databases.
        return None, None
    counts = []
    for database in (X_DB, Y_DB):
        hits = work / Path(database).name
        subprocess.run(["kmc_tools", f"-t{args.threads}", "-hp", "simple", str(query),
                        str(args.database / database), "intersect", str(hits)], check=True)
        counts.append(onyx.get_total_kmers(hits))
    return counts


def classify(args):
    import onyx  # Distributed by Bioconda with the ONYX CLI.
    meta = check_database(args.database)
    if args.threads < 1 or args.memory_gb < 2:
        raise ValueError("ONYX requires at least one thread and 2 GB for KMC")
    with tempfile.TemporaryDirectory(prefix="onyx-fastq-") as temp:
        work = Path(temp)
        reads = work / "sample.fq"
        pairs, lanes = sample_fastqs(args.r1, args.r2, args.pairs, reads)
        x_hits, y_hits = measure_markers(onyx, args, reads, work) if pairs else (0, 0)

    threshold = meta["threshold"]
    pattern = "INDETERMINATE"
    if x_hits is None:
        x_hits = y_hits = x_ratio = y_ratio = "NA"
    else:
        x_ratio, y_ratio = onyx.norm_ratios(onyx.calc_ratio(x_hits, meta["hom_total_kmers"]),
                                            onyx.calc_ratio(y_hits, meta["het_total_kmers"]))
        if pairs >= MIN_PAIRS and x_hits >= MIN_X_MARKERS:
            call = onyx.classify_sex(y_ratio, threshold)
            pattern = onyx.format_sex(call, "XY") + "-like"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as temp:
        result = Path(temp) / "result.tsv"
        with result.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(FIELDS)
            writer.writerow((args.sample, pairs, lanes, x_hits, y_hits, x_ratio, y_ratio, threshold, pattern))
        os.replace(result, args.output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    db = sub.add_parser("prepare-db", help="Download and verify the published human preset")
    db.add_argument("--output", required=True, type=Path)
    screen = sub.add_parser("classify", help="Measure X/Y marker support across paired FASTQs")
    screen.add_argument("--sample", required=True)
    screen.add_argument("--r1", required=True, nargs="+")
    screen.add_argument("--r2", required=True, nargs="+")
    screen.add_argument("--database", required=True, type=Path)
    screen.add_argument("--output", required=True, type=Path)
    screen.add_argument("--pairs", type=int, default=50000)
    screen.add_argument("--threads", type=int, default=1)
    screen.add_argument("--memory-gb", type=int, default=2)
    args = parser.parse_args()
    if args.command == "prepare-db":
        prepare_database(args.output)
    else:
        classify(args)


if __name__ == "__main__":
    main()
