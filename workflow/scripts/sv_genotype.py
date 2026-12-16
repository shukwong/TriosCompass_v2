#!/usr/bin/env python3
"""Genotype one trio against all candidate alleles in each GraphTyper2 region."""
import argparse
import gzip
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
from alignment_indexes import current_index


REGION = re.compile(r"((?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y))(?::([1-9][0-9]*)-([1-9][0-9]*))?")
COLUMNS = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split()


def plan_regions(sites, lengths, requested):
    """Tabix uses half-open intervals. GraphTyper2 accepts 1-based inclusive regions."""
    index = Path(str(sites) + ".tbi")
    if not index.is_file() or index.stat().st_mtime_ns < sites.stat().st_mtime_ns:
        raise ValueError(f"Missing or stale catalog index: {index}")
    with pysam.TabixFile(str(sites), index=str(index)) as catalog:
        present = set(catalog.contigs)
        # A replaced index can be newer than its VCF. Check the chromosome
        # inventory independently before omitting any chromosome as empty.
        with gzip.open(sites, "rt") as stream:
            observed = {line.split("\t", 1)[0] for line in stream if not line.startswith("#")}
        if present != observed:
            raise ValueError(f"Catalog index does not match the site chromosomes: {index}")
        if not requested:
            requested = [c for c in present if re.fullmatch(r"(?:chr)?(?:[1-9]|1[0-9]|2[0-2])", c)]
        order = {c: i for i, c in enumerate(lengths)}
        regions = []
        for region in requested:
            match = REGION.fullmatch(region)
            if not match or match[1] not in lengths:
                raise ValueError(f"Unknown or invalid SV region: {region}")
            chrom = match[1]
            start, end = int(match[2] or 1), int(match[3] or lengths[chrom])
            if not start <= end <= lengths[chrom]:
                raise ValueError(f"SV region outside the reference: {region}")
            regions.append((order[chrom], start, end, chrom, region))
        previous = None
        for _, start, end, chrom, region in sorted(regions):
            if previous and previous[0] == chrom and start <= previous[1]:
                raise ValueError(f"Overlapping SV regions: {previous[2]} and {region}")
            previous = chrom, end, region
            if chrom in present and (":" not in region or any(
                    start <= int(line.split("\t", 2)[1]) <= end
                    for line in catalog.fetch(chrom, start - 1, end))):
                yield chrom, start, end, region


def reference_md5(reference, chrom, length):
    digest = hashlib.md5()
    block = 4 * 1024 * 1024
    for start in range(0, length, block):
        digest.update(reference.fetch(chrom, start, min(start + block, length)).upper().encode("ascii"))
    return digest.hexdigest()


def stage_trio(work, args, reference, regions):
    """Pin the same sidecars used for validation and make each BAM path unambiguous."""
    if len(set(args.samples)) != 3 or any(not s or re.search(r"\s", s) for s in args.samples):
        raise ValueError("Expected three distinct nonempty sample IDs without whitespace")
    indexes = []
    staged = []
    digests = {}
    contigs = {r[0] for r in regions}
    for i, (path, sample) in enumerate(zip(args.bams, args.samples)):
        index = current_index(path, args.indexes[i] if args.indexes else None)
        if index is None:
            raise ValueError(f"Missing, empty or stale BAM index for {path}")
        with pysam.AlignmentFile(str(path), "rb", index_filename=index, require_index=True) as bam:
            header = bam.header.to_dict()
            groups = header.get("RG", [])
            if not bam.is_bam or not groups or any(rg.get("SM") != sample for rg in groups):
                raise ValueError(f"BAM sample mismatch for {path}, expected {sample}")
            sequences = {sq["SN"]: sq for sq in header.get("SQ", [])}
            for chrom in contigs:
                length = reference.get_reference_length(chrom)
                if chrom not in sequences or sequences[chrom]["LN"] != length:
                    raise ValueError(f"Reference mismatch for {sample} on {chrom}")
                if "M5" in sequences[chrom]:
                    if chrom not in digests:
                        digests[chrom] = reference_md5(reference, chrom, length)
                    if sequences[chrom]["M5"].lower() != digests[chrom]:
                        raise ValueError(f"Reference M5 mismatch for {sample} on {chrom}")
        alias = work / f"sample{i}.bam"
        alias.symlink_to(path.resolve())
        Path(str(alias) + Path(index).suffix).symlink_to(Path(index).resolve())
        indexes.append(Path(index))
        staged.append(alias.name)
    (work / "trio.txt").write_text("\n".join(staged) + "\n")
    return indexes


def combine_shards(shards, chrom, start, end, samples, out, wrote_header):
    """Keep text and all models intact. Buffer at most one region for coordinate sorting."""
    rows = []
    for shard in shards:
        with gzip.open(shard, "rt") as src:
            for line in src:
                if not line.startswith("##"):
                    break
                if not wrote_header:
                    out.write(line.encode())
            else:
                raise ValueError(f"Missing VCF header in {shard}")
            header = line.rstrip("\r\n").split("\t")
            if header[:9] != COLUMNS or sorted(header[9:]) != sorted(samples):
                raise ValueError(f"GraphTyper2 sample mismatch in {shard}")
            order = [header.index(sample, 9) for sample in samples]
            if not wrote_header:
                out.write(("\t".join(COLUMNS + samples) + "\n").encode())
                wrote_header = True
            for line in src:
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != len(header) or fields[0] != chrom:
                    raise ValueError(f"Unexpected GraphTyper2 record in {shard}")
                pos = int(fields[1])
                if start <= pos <= end:
                    rows.append((pos, "\t".join(fields[:9] + [fields[i] for i in order])))
    rows.sort(key=lambda row: row[0])
    for _, line in rows:
        out.write((line + "\n").encode())


def run(args):
    if args.threads < 1 or not args.output.name.endswith(".vcf.gz"):
        raise ValueError("Expected positive thread count and an output ending in .vcf.gz")
    fai = Path(str(args.reference) + ".fai")
    if not fai.is_file() or not fai.stat().st_size:
        raise ValueError(f"Missing or empty FASTA index: {fai}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".sv-genotype-", dir=args.output.parent) as tmp:
        work = Path(tmp).absolute()
        with pysam.FastaFile(str(args.reference)) as ref:
            lengths = dict(zip(ref.references, ref.lengths))
            regions = list(plan_regions(args.sites, lengths, args.regions))
            indexes = stage_trio(work, args, ref, regions)
        protected = [args.reference, fai, args.sites, Path(str(args.sites) + ".tbi"), *args.bams, *indexes]
        dest_index = Path(str(args.output) + ".tbi")
        for dest in (args.output, dest_index):
            if any(dest.resolve() == p.resolve() or (dest.exists() and dest.samefile(p)) for p in protected):
                raise ValueError(f"Output would overwrite an input: {dest}")
        staged = work / "calls.vcf.gz"
        with pysam.BGZFile(str(staged), "wb") as out:
            if not regions:
                out.write(("##fileformat=VCFv4.2\n" + "\t".join(COLUMNS + args.samples) + "\n").encode())
            for i, (chrom, start, end, region) in enumerate(regions):
                exe = shutil.which(args.graphtyper)
                if not exe:
                    raise FileNotFoundError(f"Could not find GraphTyper2: {args.graphtyper}")
                dest = work / f"run{i}"
                command = [str(Path(exe).absolute()), "genotype_sv", str(args.reference.absolute()),
                           str(args.sites.absolute()), "--sams=trio.txt", f"--threads={args.threads}",
                           f"--region={region}", f"--output={dest}"]
                subprocess.run(command, cwd=work, check=True)
                shards = sorted((dest / chrom).glob("*.vcf.gz"))
                if not shards:
                    raise ValueError(f"GraphTyper2 produced no VCF for {region}")
                combine_shards(shards, chrom, start, end, args.samples, out, i > 0)
        pysam.tabix_index(str(staged), preset="vcf")
        os.replace(staged, args.output)
        os.replace(str(staged) + ".tbi", dest_index)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--sites", type=Path, required=True)
    for option, kind in (("--bams", Path), ("--samples", str), ("--indexes", Path)):
        parser.add_argument(option, nargs=3, type=kind, metavar=("FATHER", "MOTHER", "CHILD"),
                            required=option != "--indexes")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--graphtyper", default="graphtyper")
    parser.add_argument("--regions", nargs="+", help="Experimental subset, e.g. chr22:20350000-20370000")
    try:
        run(parser.parse_args())
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"SV genotyping: {exc}\n")


if __name__ == "__main__":
    main()
