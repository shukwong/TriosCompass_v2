#!/usr/bin/env python3
"""Normalize mtDNA caller candidates and measure explicit read evidence.

Counts are fragment counts after fixed alignment/base filters. Indel observations
are exact CIGAR-span read support, not local-assembly force-genotype likelihoods.
No NUMT, contamination, or cohort-review status is inferred from these counts.
"""

import argparse
from contextlib import ExitStack
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re


RCRS_LENGTH = 16569
CONTROL_END = 576
CONTROL_START = 16024
EXCLUDE_FLAGS = 0x4 | 0x100 | 0x200 | 0x400 | 0x800
COLUMNS = ("sample", "chrom", "pos", "ref", "alt", "depth", "ref_forward",
           "ref_reverse", "alt_forward", "alt_reverse", "filter", "numt_status",
           "recurrence_status", "source_caller_filters", "evidence_method",
           "alignment", "overlap_disagreements", "ambiguous_fragments")
_SEQUENCE = re.compile(r"[ACGTN]+\Z")


def _sequence(sequence, label):
    sequence = str(sequence).upper()
    if len(sequence) != RCRS_LENGTH or not _SEQUENCE.fullmatch(sequence):
        raise ValueError(label + " must be a 16,569-base A/C/G/T/N sequence")
    return sequence


def _shift(shift):
    if isinstance(shift, bool) or not isinstance(shift, int) or not 0 <= shift < RCRS_LENGTH:
        raise ValueError("shift must be an integer in [0, 16569)")
    return shift


def is_control_position(pos):
    return pos <= CONTROL_END or pos >= CONTROL_START


def normalize_allele(pos, ref, alt, reference):
    """Trim and left-align a sequence allele against a linear rCRS reference.

    Left alignment never wraps the artificial reference origin. Such spanning
    variants must be retained separately for circular-aware review upstream.
    """
    if not 1 <= pos <= len(reference) or not _SEQUENCE.fullmatch(ref) or not _SEQUENCE.fullmatch(alt):
        raise ValueError("invalid sequence allele")
    if pos + len(ref) - 1 > len(reference) or reference[pos - 1:pos - 1 + len(ref)] != ref:
        raise ValueError("allele REF does not match original reference")
    if ref == alt:
        return None
    # Preserve a VCF anchor while reducing the allele representation.
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        pos, ref, alt = pos + 1, ref[1:], alt[1:]
    if len(ref) != len(alt):
        while pos > 1 and ref[-1] == alt[-1]:
            previous = reference[pos - 2]
            ref, alt, pos = previous + ref[:-1], previous + alt[:-1], pos - 1
        while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
        while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
            pos, ref, alt = pos + 1, ref[1:], alt[1:]
    if reference[pos - 1:pos - 1 + len(ref)] != ref:
        raise ValueError("normalization changed the reference haplotype")
    return pos, ref, alt


def _allele_filters(record, allele_index):
    """Decode GATK 4.3 AS_FilterStatus (ALT groups '|', filters ',').

    SITE delegates to the site FILTER; it is not itself a failure. Pysam splits
    INFO strings at commas irrespective of GATK's nested encoding, so reconstruct
    that string before selecting an ALT. Malformed/ambiguous cardinality stays
    unreviewed instead of inheriting a potentially permissive site PASS.

    Source: GATK 4.3.0.0 Mutect2FilteringEngine.applyFiltersAndAccumulateOutputStats
    and AnnotationUtils.encodeAnyASListWithRawDelim.
    """
    if 'AS_FilterStatus' not in record.info:
        return [], None
    value = record.info['AS_FilterStatus']
    raw = ','.join('.' if item is None else str(item) for item in value) if isinstance(value, tuple) else str(value or '.')
    groups = raw.split('|')
    if len(groups) != len(record.alts or ()):
        return ['UNKNOWN_AS_FILTER'], raw
    entries = groups[allele_index].split(',')
    if any(not re.fullmatch(r'[A-Za-z0-9_.:-]+', entry) or entry == '.' for entry in entries):
        return ['UNKNOWN_AS_FILTER'], raw
    return [entry for entry in entries if entry not in ('SITE', 'PASS')], raw


def _filters(record, sample_data, allele_index):
    filters = list(record.filter.keys()) or ["UNKNOWN"]
    if "PASS" in filters and len(filters) > 1:
        raise ValueError("PASS cannot be combined with failing VCF filters")
    if sample_data is not None and "FT" in sample_data:
        value = sample_data["FT"]
        if isinstance(value, tuple):
            value = ";".join(str(item) for item in value)
        if value not in (None, "PASS"):
            filters += [part if part != "." else "UNKNOWN" for part in str(value).split(";")]
        elif value is None:
            filters.append("UNKNOWN")
    allele_filters, _ = _allele_filters(record, allele_index)
    filters.extend(allele_filters)
    failures = sorted(set(f for f in filters if f not in ("PASS", ".")))
    return failures or (["UNKNOWN"] if "." in filters else ["PASS"])


def _af(data, allele_index):
    if data is None or "AF" not in data:
        return None
    value = data["AF"]
    if isinstance(value, tuple):
        value = value[allele_index] if allele_index < len(value) else None
    elif allele_index:
        return None
    if value is None:
        return None
    value = float(value)
    if not 0 <= value <= 1:
        raise ValueError("caller AF must be a finite fraction")
    return value


def load_candidates(vcf, original_sequence, calling_sequence, sample=None,
                    shift=0, control_only=None, contig="chrM"):
    """Return normalized candidates and explicitly skipped source records.

    ``calling_sequence`` is the exact (possibly rotated) sequence used by the
    caller. It may differ from rCRS only by length-preserving substitutions.
    ``control_only`` selects rotated/control or ordinary/non-control ownership
    using the source allele's lifted start; None accepts either region.
    """
    import pysam
    original = _sequence(original_sequence, "original_sequence")
    calling = _sequence(calling_sequence, "calling_sequence")
    shift = _shift(shift)
    if control_only not in (None, True, False):
        raise ValueError("control_only must be None, True or False")
    if contig not in ("chrM", "MT"):
        raise ValueError("contig must be chrM or MT")
    candidates, skipped = [], []
    with pysam.VariantFile(str(vcf)) as source:
        names = list(source.header.samples)
        if sample is None and len(names) == 1:
            sample = names[0]
        if sample is not None and sample not in names:
            raise ValueError("requested sample is absent from caller VCF: " + sample)
        if len(names) > 1 and sample is None:
            raise ValueError("select a sample explicitly from a multisample caller VCF")
        for record in source:
            if record.contig != contig:
                raise ValueError("caller record contig does not match requested mtDNA contig")
            start = record.pos - 1
            ref = record.ref.upper()
            if start < 0 or start + len(ref) > RCRS_LENGTH or calling[start:start + len(ref)] != ref:
                raise ValueError("caller REF does not match the supplied calling reference")
            lifted_pos = (start + shift) % RCRS_LENGTH + 1
            if control_only is not None and is_control_position(lifted_pos) != control_only:
                continue
            data = record.samples[sample] if sample is not None else None
            for index, raw_alt in enumerate(record.alts or ()):
                alt = raw_alt.upper()
                base = dict(source_vcf=str(Path(vcf).resolve()), sample=sample,
                            source_pos=record.pos, source_ref=ref, source_alt=alt,
                            shift=shift, filters=_filters(record, data, index), af=_af(data, index),
                            as_filter_status=_allele_filters(record, index)[1])
                if not _SEQUENCE.fullmatch(alt):
                    skipped.append(dict(base, reason="symbolic_or_nonsequence_allele"))
                    continue
                if lifted_pos + len(ref) - 1 > RCRS_LENGTH:
                    skipped.append(dict(base, reason="reference_span_crosses_origin"))
                    continue
                original_ref = original[lifted_pos - 1:lifted_pos - 1 + len(ref)]
                normalized = normalize_allele(lifted_pos, original_ref, alt, original)
                if normalized is None:
                    skipped.append(dict(base, reason="alternate_is_original_reference"))
                    continue
                pos, original_ref, alt = normalized
                candidates.append(dict(chrom=contig, pos=pos, ref=original_ref, alt=alt, sources=[base]))
    return merge_candidates(candidates), skipped


def merge_candidates(records):
    merged = {}
    for record in records:
        key = tuple(record[k] for k in ("chrom", "pos", "ref", "alt"))
        if key not in merged:
            merged[key] = {k: record[k] for k in ("chrom", "pos", "ref", "alt")}
            merged[key]["sources"] = []
        seen = {json.dumps(source, sort_keys=True) for source in merged[key]["sources"]}
        for source in record.get("sources", []):
            encoded = json.dumps(source, sort_keys=True)
            if encoded not in seen:
                merged[key]["sources"].append(dict(source))
                seen.add(encoded)
    return [merged[key] for key in sorted(merged)]


def write_candidates_vcf(records, path, contig="chrM"):
    """Write a normalized site-only candidate VCF; details stay in source JSON.

    Candidate IDs are stable allele hashes and can be used to reconcile external
    tools. FILTER is not promoted to PASS: candidate collection is not a callset.
    """
    with open(path, "w") as handle:
        handle.write('##fileformat=VCFv4.3\n##reference=NC_012920.1\n')
        handle.write(f'##contig=<ID={contig},length={RCRS_LENGTH}>\n')
        handle.write('##INFO=<ID=NSOURCE,Number=1,Type=Integer,Description="Caller source evidence records">\n')
        handle.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for record in merge_candidates(records):
            if record["chrom"] != contig:
                raise ValueError("candidate contig differs from VCF header")
            key = ':'.join(str(record[k]) for k in ("chrom", "pos", "ref", "alt"))
            identifier = 'mt_' + hashlib.sha256(key.encode()).hexdigest()[:16]
            handle.write('\t'.join([contig, str(record['pos']), identifier, record['ref'], record['alt'],
                                    '.', '.', 'NSOURCE=' + str(len(record['sources']))]) + '\n')


def _read_usable(read, min_mapq):
    return not (read.flag & EXCLUDE_FLAGS) and read.mapping_quality >= min_mapq \
        and read.is_paired and not read.mate_is_unmapped \
        and read.next_reference_id == read.reference_id \
        and read.is_read1 != read.is_read2 and read.query_sequence is not None \
        and read.query_qualities is not None


def _observation(read, start, end, min_baseq, indel):
    """Read haplotype over [start,end), including insertions after its anchors."""
    sequence, qualities = read.query_sequence, read.query_qualities
    ref_pos, query_pos = read.reference_start, 0
    bases, observed_qualities = [], []
    covered, anchor, right_flank = 0, False, False
    for operation, length in read.cigartuples or []:
        if operation in (0, 7, 8):
            left, right = max(ref_pos, start), min(ref_pos + length, end)
            for pos in range(left, right):
                q = query_pos + pos - ref_pos
                if qualities[q] < min_baseq or sequence[q] not in "ACGT":
                    return None
                bases.append(sequence[q]); observed_qualities.append(qualities[q]); covered += 1
                anchor |= pos == start
            if indel and ref_pos <= end < ref_pos + length:
                q = query_pos + end - ref_pos
                right_flank = qualities[q] >= min_baseq and sequence[q] in "ACGT"
            ref_pos += length; query_pos += length
        elif operation == 1:
            if start < ref_pos <= end and indel:
                inserted = sequence[query_pos:query_pos + length]
                q = qualities[query_pos:query_pos + length]
                if any(base not in "ACGT" for base in inserted) or not q or min(q) < min_baseq:
                    return None
                bases.extend(inserted); observed_qualities.extend(q)
            query_pos += length
        elif operation == 2:
            covered += max(0, min(ref_pos + length, end) - max(ref_pos, start))
            ref_pos += length
        elif operation == 3:
            if ref_pos < end and ref_pos + length > start:
                return None
            ref_pos += length
        elif operation == 4:
            query_pos += length
        elif operation not in (5, 6):
            return None
    if not anchor or covered != end - start or not observed_qualities or (indel and not right_flank):
        return None
    return ''.join(bases), min(observed_qualities), bool(read.is_reverse), 1 if read.is_read1 else 2


def _count_interval(bam, contig, pos, ref, alts, min_mapq, min_baseq):
    start, end = pos - 1, pos - 1 + len(ref)
    indel = len(ref) > 1 or any(len(alt) != len(ref) for alt in alts)
    fragments = {}
    for read in bam.fetch(contig, start, end):
        if not _read_usable(read, min_mapq):
            continue
        observation = _observation(read, start, end, min_baseq, indel)
        if observation is not None:
            key = (read.get_tag('RG') if read.has_tag('RG') else '', read.query_name)
            fragments.setdefault(key, []).append(observation)
    count = dict(depth=0, ref_forward=0, ref_reverse=0, overlap_disagreements=0, ambiguous_fragments=0)
    alternate = {alt: [0, 0] for alt in alts}
    for observations in fragments.values():
        if len({obs[3] for obs in observations}) != len(observations):
            count['ambiguous_fragments'] += 1
            continue
        if len({obs[0] for obs in observations}) != 1:
            count['overlap_disagreements'] += 1
            continue
        # Use the best-quality observation once; ties choose read1, independent
        # of BAM traversal order. Fragment strand is that representative read.
        sequence, _, reverse, _ = sorted(observations, key=lambda obs: (-obs[1], obs[3]))[0]
        count['depth'] += 1
        if sequence == ref:
            count['ref_reverse' if reverse else 'ref_forward'] += 1
        elif sequence in alternate:
            alternate[sequence][int(reverse)] += 1
    return count, alternate


def _validate_alignment(bam, sample, contig):
    if not bam.has_index():
        raise ValueError('indexed BAM/CRAM required for mtDNA evidence')
    if contig not in bam.references or bam.get_reference_length(contig) != RCRS_LENGTH:
        raise ValueError('alignment must have the requested 16,569-base mtDNA contig')
    names = {row.get('SM') for row in bam.header.to_dict().get('RG', [])}
    if names != {sample}:
        raise ValueError('alignment RG/SM does not identify exactly the requested sample')


def count_sample_candidates(sample, candidates, standard_bam, shifted_bam,
                            contig='chrM', shift=8000, min_mapq=20, min_baseq=30):
    """Measure all candidate alleles for one sample, including reference/zero rows."""
    import pysam
    shift = _shift(shift)
    for name, value in (('min_mapq', min_mapq), ('min_baseq', min_baseq)):
        if isinstance(value, bool) or not isinstance(value, int) or not 0 <= value <= 255:
            raise ValueError(name + ' must be an integer in [0,255]')
    records = merge_candidates(candidates)
    groups = {}
    for record in records:
        if record['chrom'] != contig or not 1 <= record['pos'] <= RCRS_LENGTH:
            raise ValueError('candidate coordinate/contig is invalid')
        if not _SEQUENCE.fullmatch(record['ref']) or not _SEQUENCE.fullmatch(record['alt']):
            raise ValueError('only sequence alleles can be counted')
        if record['pos'] + len(record['ref']) - 1 > RCRS_LENGTH:
            raise ValueError('candidate spans circular origin and requires separate review')
        shifted = is_control_position(record['pos'])
        target_pos = (record['pos'] - 1 - shift) % RCRS_LENGTH + 1 if shifted else record['pos']
        if target_pos + len(record['ref']) - 1 > RCRS_LENGTH:
            raise ValueError('candidate span crosses the chosen alignment origin')
        mode = 'snv' if len(record['ref']) == len(record['alt']) == 1 else 'span'
        groups.setdefault((shifted, target_pos, record['ref'], mode), []).append(record)
    result = []
    with ExitStack() as stack:
        ordinary = stack.enter_context(pysam.AlignmentFile(str(standard_bam), 'rb'))
        rotated = stack.enter_context(pysam.AlignmentFile(str(shifted_bam), 'rb'))
        _validate_alignment(ordinary, sample, contig); _validate_alignment(rotated, sample, contig)
        for (shifted, pos, ref, _mode), group in sorted(groups.items()):
            counts, alternates = _count_interval(rotated if shifted else ordinary, contig, pos, ref,
                                                  [row['alt'] for row in group], min_mapq, min_baseq)
            for row in group:
                own = [source for source in row.get('sources', []) if source.get('sample') == sample]
                final_sources = [source for source in own if source.get('stage') == 'self']
                if final_sources:
                    own = final_sources
                filters = sorted({name for source in own for name in source.get('filters', ['UNKNOWN'])})
                failed = [name for name in filters if name != 'PASS']
                filt = ';'.join(failed) if failed else 'PASS'
                result.append(dict(sample=sample, chrom=contig, pos=row['pos'], ref=ref, alt=row['alt'],
                                   **counts, alt_forward=alternates[row['alt']][0], alt_reverse=alternates[row['alt']][1],
                                   filter=filt, source_caller_filters=';'.join(filters) if own else 'NO_SINGLETON_CALL',
                                   numt_status='UNKNOWN', recurrence_status='UNKNOWN',
                                   evidence_method='fragment_snv' if len(ref) == len(row['alt']) == 1 else 'cigar_span_exploratory',
                                   alignment='shifted' if shifted else 'standard'))
    return sorted(result, key=lambda row: tuple(row[k] for k in ('chrom', 'pos', 'ref', 'alt')))


def write_counts(rows, path):
    with open(path, 'w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--candidates-json', required=True)
    parser.add_argument('--standard-bam', required=True)
    parser.add_argument('--shifted-bam', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--contig', default='chrM', choices=('chrM', 'MT'))
    parser.add_argument('--shift', type=int, default=8000)
    parser.add_argument('--min-mapq', type=int, default=20)
    parser.add_argument('--min-baseq', type=int, default=30)
    args = parser.parse_args(argv)
    with open(args.candidates_json) as handle:
        candidates = json.load(handle)
    rows = count_sample_candidates(args.sample, candidates, args.standard_bam, args.shifted_bam,
                                    args.contig, args.shift, args.min_mapq, args.min_baseq)
    write_counts(rows, args.output)


if __name__ == '__main__':
    main()
