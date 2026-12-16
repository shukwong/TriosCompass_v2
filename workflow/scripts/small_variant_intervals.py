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


def fasta_group_names(fasta, requested=()):
    """Plan shards before faidx completes. Only the BED rule needs lengths."""
    with open(fasta, "rb", buffering=1024 * 1024) as raw:
        source = gzip.GzipFile(fileobj=raw) if raw.peek(2)[:2] == b"\x1f\x8b" else raw
        with source:
            names = {line[1:].split(None, 1)[0].decode(): None
                     for line in source if line.startswith(b">")}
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
