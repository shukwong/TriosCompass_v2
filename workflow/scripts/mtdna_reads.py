#!/usr/bin/env python3
"""Indexed mitochondrial read extraction and reference helpers.

Copy-number depth uses original alignments and the same read/base filters in
chrM and sampled autosomal windows. It is a sampled estimate, not WGS coverage.
Extraction retains low original MAPQ reads for subsequent chrM realignment.
"""

import argparse
import csv
import hashlib
from itertools import groupby
import json
import math
import os
from pathlib import Path
import statistics
import tempfile

import pysam

RCRS_LENGTH = 16569
RCRS_MD5 = "c68f52674c9fb33aef52dcf399755519"
EXCLUDED_FLAGS = 4 | 256 | 512 | 1024 | 2048


def _integer(value, name, minimum=0):
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return value


def write_reference(sequence, path, name="chrM"):
    """Write a single-contig FASTA; caller creates tool-specific indices."""
    sequence = sequence.upper()
    if not sequence or set(sequence) - set("ACGTN"):
        raise ValueError("Reference must contain a nonempty A/C/G/T/N sequence")
    if not name or any(c.isspace() for c in name):
        raise ValueError("Reference name must not be empty or contain whitespace")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write(">" + name + "\n")
        for start in range(0, len(sequence), 60):
            handle.write(sequence[start:start + 60] + "\n")
    return path


def rotate_sequence(sequence, shift=8000):
    _integer(shift, "shift")
    if not sequence or shift >= len(sequence):
        raise ValueError("Rotation shift must be below sequence length")
    return sequence[shift:] + sequence[:shift]


def shifted_to_original(pos, length=RCRS_LENGTH, shift=8000):
    """Map one-based shifted coordinates back to the unshifted reference."""
    _integer(length, "length", 1)
    _integer(pos, "position", 1)
    _integer(shift, "shift")
    if pos > length or shift >= length:
        raise ValueError("Position/shift lies outside the reference")
    return ((pos - 1 + shift) % length) + 1


def validate_rcrs(sequence):
    sequence = sequence.upper()
    digest = hashlib.md5(sequence.encode("ascii")).hexdigest()
    if len(sequence) != RCRS_LENGTH or digest != RCRS_MD5:
        raise ValueError("Mitochondrial sequence is not the canonical 16569-base rCRS reference "
                         f"(observed length={len(sequence)}, MD5={digest})")
    return digest


def build_self_reference(sequence, vcf, contig="chrM", min_vaf=0.95, sample=None):
    """Apply PASS homoplasmic SNVs only; coordinate length never changes.

    Indels/MNVs are deliberately retained as calls rather than inserted into this
    reference. This avoids silently invalidating downstream rCRS coordinates.
    Returns the reference sequence and a complete applied/skipped record log.
    """
    # Use the same site, sample and allele-specific GATK filters as the caller
    # candidate path. Site PASS alone does not clear an ALT's AS_FilterStatus.
    from mtdna_pileup import _filters

    if isinstance(min_vaf, bool) or not isinstance(min_vaf, (int, float)) or not math.isfinite(min_vaf) or not 0 < min_vaf <= 1:
        raise ValueError("min_vaf must lie in (0, 1]")
    original = sequence.upper()
    if not original or set(original) - set("ACGTN"):
        raise ValueError("Self-reference input must contain only A/C/G/T/N")
    changed = list(original)
    applied = {}
    skipped = []
    with pysam.VariantFile(str(vcf)) as variants:
        samples = list(variants.header.samples)
        if sample is None:
            if len(samples) != 1:
                raise ValueError("A self-reference VCF must have exactly one sample unless sample is specified")
            sample = samples[0]
        if sample not in samples:
            raise ValueError("Requested sample is absent from self-reference VCF")
        for record in variants:
            if record.contig != contig:
                raise ValueError("Self-reference VCF contains an unexpected contig")
            item = dict(pos=record.pos, ref=record.ref, alts=list(record.alts or []))
            if record.pos < 1 or record.stop > len(original) or original[record.start:record.stop] != record.ref:
                raise ValueError("Self-reference VCF REF does not match input reference")
            reason = None
            if set(record.filter) != {"PASS"}:
                reason = "caller_filter_not_pass"
            elif len(record.ref) != 1 or not record.alts or any(len(alt) != 1 for alt in record.alts):
                reason = "non_snv_not_applied"
            elif record.ref not in "ACGT" or any(alt not in "ACGT" for alt in record.alts):
                reason = "ambiguous_allele"
            af = record.samples[sample].get("AF")
            if reason is None:
                if af is None:
                    reason = "missing_AF"
                else:
                    af = (af,) if isinstance(af, (int, float)) else af
                    if len(af) != len(record.alts) or any(x is None or not math.isfinite(x) or not 0 <= x <= 1 for x in af):
                        raise ValueError("Invalid allele-specific AF in self-reference VCF")
                    # HTSlib exposes FORMAT Float values at float32 precision. Do
                    # not lose a declared AF=0.95 solely to its binary rounding.
                    selected = [i for i, value in enumerate(af)
                                if value >= min_vaf or math.isclose(value, min_vaf, rel_tol=0, abs_tol=6e-8)]
                    if len(selected) > 1:
                        raise ValueError("Multiple homoplasmic ALT alleles at one position")
                    if not selected:
                        reason = "below_homoplasmy_threshold"
                    else:
                        index = selected[0]
                        alt = record.alts[index]
                        allele_filters = _filters(record, record.samples[sample], index)
                        if allele_filters != ["PASS"]:
                            reason = "caller_filter_not_pass"
                            item["filters"] = allele_filters
                        else:
                            if record.pos in applied and applied[record.pos]["alt"] != alt:
                                raise ValueError("Conflicting homoplasmic SNVs at one position")
                            changed[record.start] = alt
                            applied[record.pos] = dict(pos=record.pos, ref=record.ref, alt=alt, vaf=float(af[index]))
            if reason:
                skipped.append(dict(item, reason=reason))
    result = "".join(changed)
    return result, dict(sample=sample, reference_length=len(result), min_vaf=min_vaf,
                        method="PASS homoplasmic SNV substitutions only; indels/MNVs not incorporated",
                        applied=[applied[p] for p in sorted(applied)], skipped=skipped,
                        md5=hashlib.md5(result.encode()).hexdigest())


def usable_read(read, min_mapq=0):
    return not read.flag & EXCLUDED_FLAGS and read.mapping_quality >= min_mapq


def autosomal_windows(alignment, reference, windows_per_autosome=10, window_size=1000):
    """Deterministic, nonoverlapping windows over available canonical autosomes."""
    _integer(windows_per_autosome, "windows_per_autosome", 1)
    _integer(window_size, "window_size", 1)
    windows = []
    for index in range(1, 23):
        names = [name for name in (f"chr{index}", str(index)) if name in alignment.references]
        if len(names) > 1:
            raise ValueError("Alignment contains both canonical autosomal naming conventions")
        if not names:
            continue
        name = names[0]
        length = alignment.get_reference_length(name)
        if name not in reference.references or reference.get_reference_length(name) != length:
            raise ValueError("BAM and FASTA disagree on autosomal contig " + name)
        width = min(window_size, length)
        count = min(windows_per_autosome, max(1, length // width))
        starts = [max(0, (length - width) // 2)] if count == 1 else [round(i * (length - width) / (count - 1)) for i in range(count)]
        windows.extend((name, start, start + width) for start in starts)
    if not windows:
        raise ValueError("At least one canonical autosome is required to estimate mtDNA copy number")
    return windows


def _depths(alignment, reference, contig, start, end, min_mapq, min_baseq):
    sequence = reference.fetch(contig, start, end).upper()
    coverage = alignment.count_coverage(contig, start, end, quality_threshold=min_baseq,
                                        read_callback=lambda read: usable_read(read, min_mapq))
    return [sum(base[i] for base in coverage) for i, nucleotide in enumerate(sequence) if nucleotide in "ACGT"]


def coverage_summary(alignment, reference, contig="chrM", min_mapq=20, min_baseq=30,
                     windows_per_autosome=10, window_size=1000):
    """Original-alignment depths under identical filters, including usable zeros."""
    for value, name in ((min_mapq, "min_mapq"), (min_baseq, "min_baseq")):
        _integer(value, name)
    windows = autosomal_windows(alignment, reference, windows_per_autosome, window_size)
    mt_depths = _depths(alignment, reference, contig, 0, reference.get_reference_length(contig), min_mapq, min_baseq)
    if not mt_depths:
        raise ValueError("Mitochondrial reference has no usable A/C/G/T positions")
    autosomal_depths = []
    sampled = []
    for name, start, end in windows:
        depths = _depths(alignment, reference, name, start, end, min_mapq, min_baseq)
        autosomal_depths.extend(depths)
        sampled.append(dict(contig=name, start=start, end=end, coordinate_system="0-based half-open",
                            usable_bases=len(depths), mean_depth=sum(depths) / len(depths) if depths else None))
    nuclear_median = float(statistics.median(autosomal_depths)) if autosomal_depths else None
    mt_mean = sum(mt_depths) / len(mt_depths)
    return dict(mt_mean_depth=mt_mean, mt_min_depth=min(mt_depths),
                mt_fraction_ge_500=sum(depth >= 500 for depth in mt_depths) / len(mt_depths),
                mt_usable_bases=len(mt_depths), autosomal_median_depth=nuclear_median,
                autosomal_usable_bases=len(autosomal_depths),
                mtcn=2 * mt_mean / nuclear_median if nuclear_median else None,
                depth_method="original alignments, per-read base depth; overlapping mates count separately in both compartments",
                autosomal_depth_method="median of deterministic sampled autosomal base depths; not whole-genome median",
                filters=dict(min_mapq=min_mapq, min_baseq=min_baseq, excluded_flags=EXCLUDED_FLAGS,
                             reference_bases="ACGT only; zero-coverage usable positions included"),
                autosomal_windows=sampled)


def prepare_reads(bam, reference, sample, output_dir, contig="chrM", min_mapq=20,
                  min_baseq=30, windows_per_autosome=10, window_size=1000):
    """Extract complete mtDNA pairs and nuclear-mate evidence using the index."""
    if contig not in ("chrM", "MT"):
        raise ValueError("contig must be chrM or MT")
    if not sample or any(c.isspace() for c in sample):
        raise ValueError("sample must be a nonempty identifier without whitespace")
    bam, reference, output_dir = Path(bam), Path(reference), Path(output_dir)
    outputs = ("reads_1.fastq", "reads_2.fastq", "read_names.tsv", "nuclear_mates.bam", "nuclear_mates.bam.bai", "extraction.json")
    protected = {bam.resolve(), reference.resolve()}
    if any((output_dir / name).resolve() in protected for name in outputs):
        raise ValueError("Output would overwrite an input")
    output_dir.mkdir(parents=True, exist_ok=True)
    with pysam.FastaFile(str(reference)) as fasta, pysam.AlignmentFile(str(bam), reference_filename=str(reference)) as alignments:
        if not alignments.has_index():
            raise ValueError("Indexed BAM/CRAM is required")
        if contig not in fasta.references or contig not in alignments.references:
            raise ValueError("Configured mitochondrial contig must occur in BAM and FASTA")
        sequence = fasta.fetch(contig).upper()
        reference_md5 = validate_rcrs(sequence)
        if alignments.get_reference_length(contig) != len(sequence):
            raise ValueError("BAM and FASTA mitochondrial lengths disagree")
        header = alignments.header.to_dict()
        for sq in header.get("SQ", []):
            if sq["SN"] == contig and sq.get("M5") and sq["M5"].lower() != reference_md5:
                raise ValueError("BAM mitochondrial M5 disagrees with rCRS reference")
        raw_groups = header.get("RG", [])
        groups = {group["ID"]: group for group in raw_groups}
        if len(groups) != len(raw_groups):
            raise ValueError("BAM contains duplicate read-group IDs")
        if not groups or {group.get("SM") for group in groups.values()} != {sample}:
            raise ValueError("BAM read-group sample identity does not match requested sample")
        metrics = coverage_summary(alignments, fasta, contig, min_mapq, min_baseq, windows_per_autosome, window_size)
        counters = dict(chrM_records=0, excluded_flag_records=0, nuclear_mate_records=0,
                        unpaired_records=0, unmapped_mate_records=0, pair_candidate_records=0,
                        ambiguous_pairs=0, orphan_pairs=0, missing_sequence_quality_pairs=0, emitted_pairs=0)
        # Spool candidate alignments to disk rather than retaining every mtDNA
        # pair as Python/pysam objects. Only one exact QNAME group is held after
        # the bounded-memory sort; read groups remain separate within that name.
        sort_memory = "128M"
        with tempfile.TemporaryDirectory(prefix=".mtdna-reads-", dir=output_dir) as temporary:
            work = Path(temporary)
            candidate_bam = work / "pair_candidates.bam"
            sorted_bam = work / "pair_candidates.name.bam"
            with pysam.AlignmentFile(str(work / "nuclear_mates.bam"), "wb", header=alignments.header) as nuclear, \
                    pysam.AlignmentFile(str(candidate_bam), "wb", header=alignments.header) as candidates:
                for read in alignments.fetch(contig):
                    counters["chrM_records"] += 1
                    if not usable_read(read):
                        counters["excluded_flag_records"] += 1
                        continue
                    if not read.has_tag("RG") or read.get_tag("RG") not in groups:
                        raise ValueError("A retained chrM read lacks a declared read-group identity")
                    if not read.is_paired:
                        counters["unpaired_records"] += 1
                        continue
                    if read.mate_is_unmapped or read.next_reference_id < 0:
                        counters["unmapped_mate_records"] += 1
                        continue
                    if read.next_reference_id != read.reference_id:
                        nuclear.write(read)
                        counters["nuclear_mate_records"] += 1
                        continue
                    counters["pair_candidate_records"] += 1
                    if not read.query_name:
                        raise ValueError("A retained chrM read lacks a query name")
                    candidates.write(read)
            # Natural (-n) sort can interleave distinct names such as read1 and
            # read01. Lexicographic (-N) sorting keeps exact QNAMEs contiguous.
            # -@ 0 adds no worker threads; sort spill files stay under work.
            pysam.sort("-N", "-@", "0", "-m", sort_memory, "-T", str(work / "sort"),
                       "-o", str(sorted_bam), str(candidate_bam))
            candidate_bam.unlink()
            with pysam.AlignmentFile(str(sorted_bam), "rb") as named, \
                    (work / "reads_1.fastq").open("w") as first, \
                    (work / "reads_2.fastq").open("w") as second, \
                    (work / "read_names.tsv").open("w", newline="") as names:
                writer = csv.writer(names, delimiter="\t", lineterminator="\n")
                writer.writerow(("read_name", "original_read_name", "original_read_group"))
                for query_name, records in groupby(named, key=lambda read: read.query_name):
                    pairs = {}
                    ambiguous = set()
                    for read in records:
                        group = read.get_tag("RG")
                        if group in ambiguous:
                            continue
                        if read.is_read1 == read.is_read2:
                            ambiguous.add(group)
                            pairs.pop(group, None)
                            continue
                        index = 0 if read.is_read1 else 1
                        pair = pairs.setdefault(group, [None, None])
                        if pair[index] is not None:
                            ambiguous.add(group)
                            pairs.pop(group, None)
                        else:
                            pair[index] = read
                    counters["ambiguous_pairs"] += len(ambiguous)
                    for group, pair in sorted(pairs.items()):
                        if any(read is None for read in pair):
                            counters["orphan_pairs"] += 1
                            continue
                        if any(read.query_sequence is None or read.query_qualities is None for read in pair):
                            counters["missing_sequence_quality_pairs"] += 1
                            continue
                        # Reciprocal mate coordinates prevent accidental pairing of unrelated
                        # primary records that happen to reuse a query name in one RG.
                        if any(read.next_reference_start != mate.reference_start for read, mate in (pair, pair[::-1])):
                            counters["ambiguous_pairs"] += 1
                            continue
                        counters["emitted_pairs"] += 1
                        name = f'mt{counters["emitted_pairs"]:09d}'
                        for read, stream in zip(pair, (first, second)):
                            bases = read.get_forward_sequence()
                            qualities = read.get_forward_qualities()
                            stream.write("@" + name + "\n" + bases + "\n+\n" + "".join(chr(q + 33) for q in qualities) + "\n")
                        writer.writerow((name, query_name, group))
            pysam.index(str(work / "nuclear_mates.bam"))
            manifest = dict(schema_version=1, sample=sample, contig=contig,
                            input_bam=str(bam.absolute()), input_reference=str(reference.absolute()),
                            reference_length=len(sequence), reference_md5=reference_md5,
                            extraction_filters=dict(excluded_flags=EXCLUDED_FLAGS, original_min_mapq=0,
                                                    complete_pairs_with_both_mates_on_mt=True),
                            pair_grouping=dict(method="disk-backed exact-QNAME grouping, then read group",
                                               sort_order="queryname:lexicographical", sort_memory_limit=sort_memory,
                                               sort_memory_bytes=128 * 1024 * 1024, sort_threads=1,
                                               sort_additional_threads=0, temporary_directory="inside output_dir",
                                               pysam_version=pysam.__version__, samtools_version=pysam.__samtools_version__),
                            counts=counters, qc=metrics,
                            paths={key: str((output_dir / name).absolute()) for key, name in dict(
                                r1="reads_1.fastq", r2="reads_2.fastq", read_names="read_names.tsv",
                                nuclear_mates="nuclear_mates.bam", nuclear_mates_index="nuclear_mates.bam.bai",
                                manifest="extraction.json").items()})
            (work / "extraction.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
            for name in outputs:
                os.replace(work / name, output_dir / name)
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    extraction = subparsers.add_parser("extract")
    for name in ("bam", "reference", "sample", "output-dir"):
        extraction.add_argument("--" + name, required=True)
    extraction.add_argument("--contig", default="chrM")
    extraction.add_argument("--min-mapq", type=int, default=20)
    extraction.add_argument("--min-baseq", type=int, default=30)
    extraction.add_argument("--windows-per-autosome", type=int, default=10)
    extraction.add_argument("--window-size", type=int, default=1000)
    args = parser.parse_args(argv)
    try:
        result = prepare_reads(args.bam, args.reference, args.sample, args.output_dir, args.contig,
                               args.min_mapq, args.min_baseq, args.windows_per_autosome, args.window_size)
    except (ValueError, OSError) as error:
        parser.exit(2, "mtDNA extraction: " + str(error) + "\n")
    print(json.dumps(dict(sample=result["sample"], counts=result["counts"], output_dir=args.output_dir)))


if __name__ == "__main__":
    main()
