"""Partition complete reference sequences into ordered, disjoint caller jobs."""

import gzip
import re


def chromosome_groups(fai, requested=()):
    with open(fai) as source:
        contigs = {}
        for line in source:
            name, length, *_ = line.rstrip("\n").split("\t")
            contigs[name] = int(length)
    if not contigs:
        raise ValueError(f"Empty reference index: {fai}")
    return _group_contigs(contigs, requested, fai)


def _fasta_names(source):
    """Read header names in blocks, including for unwrapped chromosomes."""
    tail = b"\n"  # Treat the first header like every subsequent header.
    empty = False
    while block := source.read(1024 * 1024):
        block = tail + block
        start = block.find(b"\n>")
        while start >= 0:
            end = block.find(b"\n", start + 2)
            if end < 0 or end + 1 == len(block):
                break  # Need the rest of the header or its first sequence byte.
            # faidx skips an internal record followed immediately by a header
            # or LF. A line containing spaces can still produce an index row.
            empty = block[end + 1] in b">\n"
            if not empty:
                fields = block[start + 2:end].split(None, 1)
                yield fields[0].decode() if fields else ""
            start = block.find(b"\n>", end)
        # Keep only a partial header or a possible delimiter across reads.
        tail = block[start:] if start >= 0 else block[-1:]
    if empty or tail.startswith(b"\n>"):
        raise ValueError("Last FASTA record has no sequence")


def fasta_group_names(fasta, requested=()):
    """Plan shards before faidx completes. Only the BED rule needs lengths."""
    with open(fasta, "rb", buffering=1024 * 1024) as raw:
        source = gzip.GzipFile(fileobj=raw) if raw.peek(2)[:2] == b"\x1f\x8b" else raw
        with source:
            names = dict.fromkeys(_fasta_names(source))
    if not names:
        raise ValueError(f"No sequence headers in reference: {fasta}")
    return tuple(_group_contigs(names, requested, fasta))


def _group_contigs(contigs, requested, reference):
    missing = set(requested).difference(contigs)
    if missing:
        raise ValueError(f"ref.calling_contigs entries absent from {reference}: {', '.join(sorted(missing))}")
    if requested:
        selected = set(requested)
        return {name: [(name, length)] for name, length in contigs.items() if name in selected}

    primary = {name for name in contigs if re.fullmatch(r"(?:chr)?(?:[0-9]+|X|Y|M|MT)", name)}
    if not primary:
        return {f"contig-{i}": [(name, length)] for i, (name, length) in enumerate(contigs.items(), 1)}

    # Keep auxiliary sequences in dictionary order and avoid submitting one
    # job per decoy or HLA allele on human whole-genome references.
    group = next(name for name in contigs if name in primary)
    groups = {}
    for name, length in contigs.items():
        if name in primary:
            group = name
        groups.setdefault(group, []).append((name, length))
    return groups


if __name__ == "__main__":
    groups = chromosome_groups(snakemake.input.fai, snakemake.params.contigs)
    with open(snakemake.output.bed, "w") as bed:
        for name, length in groups[snakemake.wildcards.chrom]:
            bed.write(f"{name}\t0\t{length}\n")
