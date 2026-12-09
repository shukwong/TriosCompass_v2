"""Plan disjoint, 1-based autosomal core regions from a FASTA index."""

import argparse
import re


def shards(fai, size):
    if type(size) is not int or size < 1:
        raise ValueError("mosaic.shard_bp must be a positive integer")
    found = set()
    with open(fai) as source:
        for line in source:
            name, length = line.rstrip().split("\t")[:2]
            match = re.fullmatch(r"(?:chr)?([1-9]|1[0-9]|2[0-2])", name)
            if not match:
                continue
            number = int(match.group(1))
            if number in found or int(length) < 1:
                raise ValueError(f"Ambiguous or empty autosome {name} in {fai}")
            found.add(number)
            for start in range(1, int(length) + 1, size):
                yield f"{name}.{start}.{min(start + size - 1, int(length))}"
    if not found:
        raise ValueError(f"No canonical autosomes (1..22 or chr1..chr22) in {fai}")


def region(shard):
    chrom, start, end = shard.split(".")
    return f"{chrom}:{start}-{end}"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fai")
    parser.add_argument("size", type=int)
    args = parser.parse_args()
    print("\n".join(shards(args.fai, args.size)))
