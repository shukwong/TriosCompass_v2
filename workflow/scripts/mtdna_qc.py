#!/usr/bin/env python3
"""Measure mtDNA read and fragment QC without changing calls or promoting QC gates.

Coverage combines the owned regions of the final standard/shifted alignments.
Overlapping mates count once when their eligible bases agree; disagreements and
multiple observations of the same mate are excluded, matching mtdna_pileup SNVs.
Depth-based binomial support is a theoretical diagnostic, not validated callability.
"""
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import hashlib
import heapq
import json
import math
from pathlib import Path
import time

import numpy as np
import pysam
from scipy.stats import binom, fisher_exact

from mtdna_pileup import (RCRS_LENGTH, CONTROL_START, CONTROL_END, EXCLUDE_FLAGS,
    _read_usable, _observation, _validate_alignment, is_control_position, merge_candidates)
from mtdna_reads import validate_rcrs

EXTERNAL_ASSESSMENTS = ('contamination_mt', 'contamination_nuclear', 'identity',
                        'numt_review', 'background_model', 'recurrence_review',
                        'replicate_reproducibility', 'empirical_callability')
COVERAGE_COLUMNS = ('pos', 'ref', 'alignment', 'usable_base', 'fragment_depth', 'read_depth')
QUALITY_COMPARISON_COLUMNS = ('min_baseq', 'comparison_min_baseq', 'comparison_depth',
    'comparison_ref_forward', 'comparison_ref_reverse', 'comparison_alt_forward',
    'comparison_alt_reverse', 'comparison_vaf', 'comparison_overlap_disagreements',
    'comparison_ambiguous_fragments', 'alt_support_ratio', 'ref_support_ratio',
    'alt_forward_support_ratio', 'alt_reverse_support_ratio',
    'ref_forward_support_ratio', 'ref_reverse_support_ratio', 'vaf_delta')
VARIANT_COLUMNS = ('sample', 'chrom', 'pos', 'ref', 'alt', 'alignment', 'evidence_method',
    'depth', 'ref_forward', 'ref_reverse', 'alt_forward', 'alt_reverse', 'vaf',
    'overlap_disagreements', 'ambiguous_fragments', 'strand_fisher_pvalue',
    'ref_mean_mapq', 'alt_mean_mapq', 'ref_mean_baseq', 'alt_mean_baseq',
    'ref_mean_read_position', 'alt_mean_read_position', 'ref_mean_distance_to_read_end',
    'alt_mean_distance_to_read_end', 'ref_soft_clipped_fraction', 'alt_soft_clipped_fraction',
    'alt_f1r2', 'alt_f2r1', 'source_caller_filters', 'numt_status') + QUALITY_COMPARISON_COLUMNS


def snapshot(path, full=False):
    p = Path(path).resolve()
    stat = p.stat()
    result = dict(path=str(p), size=stat.st_size, mtime_ns=stat.st_mtime_ns)
    if full:
        result['sha256'] = hashlib.sha256(p.read_bytes()).hexdigest()
    return result


def _mean(total, count):
    return total / count if count else None


def _json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def _table(path, rows, columns):
    temporary = Path(str(path) + '.tmp')
    with temporary.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({key: 'NA' if row.get(key) is None else row[key] for key in columns})
    temporary.replace(path)


def aligned_bases(read, start, end, min_baseq):
    """Eligible aligned A/C/G/T positions as compact arrays (no per-base objects)."""
    sequence = read.query_sequence
    qualities = read.query_qualities
    if sequence is None or qualities is None:
        return np.empty(0, dtype=np.int32), np.empty(0, dtype=np.uint8)
    bases = np.frombuffer(sequence.encode('ascii'), dtype=np.uint8)
    quals = np.frombuffer(qualities, dtype=np.uint8)
    positions, values = [], []
    r, q = read.reference_start, 0
    for op, length in read.cigartuples or []:
        if op in (0, 7, 8):
            left, right = max(r, start), min(r + length, end)
            if right > left:
                a, b = q + left - r, q + right - r
                selected = bases[a:b]
                valid = (quals[a:b] >= min_baseq) & np.isin(selected, (65, 67, 71, 84))
                positions.append(np.arange(left, right, dtype=np.int32)[valid])
                values.append(selected[valid])
            r += length; q += length
        elif op in (1, 4):
            q += length
        elif op in (2, 3):
            r += length
        elif op not in (5, 6):
            raise ValueError('Unsupported CIGAR operation')
    if not positions:
        return np.empty(0, dtype=np.int32), np.empty(0, dtype=np.uint8)
    return np.concatenate(positions), np.concatenate(values)


def fragment_coverage(bam, contig, start, end, min_mapq=20, min_baseq=30):
    """C-backed read depths plus a bounded coordinate-sweep overlap correction.

    Only alignments still overlapping the current coordinate are held in memory.
    The sweep adjusts the count at each newly observed base from the previous
    template state to the new template state; this handles >2 primary records
    without double-subtracting already rejected observations.
    """
    if not 0 <= start < end <= bam.get_reference_length(contig):
        raise ValueError('Invalid coverage interval')
    counts = bam.count_coverage(contig, start, end, quality_threshold=min_baseq,
                               read_callback=lambda read: _read_usable(read, min_mapq))
    read_depth = np.sum(np.asarray(counts, dtype=np.int64), axis=0)
    depth = read_depth.copy()
    active, heap = {}, []
    serial, previous_start = 0, -1
    diagnostics = Counter()
    for read in bam.fetch(contig, start, end):
        if read.reference_start < previous_start:
            raise ValueError('Final alignment is not coordinate sorted')
        previous_start = read.reference_start
        while heap and heap[0][0] <= read.reference_start:
            _, token, key = heapq.heappop(heap)
            active[key].pop(token)
            if not active[key]:
                del active[key]
        if not _read_usable(read, min_mapq):
            continue
        key = (read.get_tag('RG') if read.has_tag('RG') else '', read.query_name)
        records = active.setdefault(key, {})
        item = [read, None]
        if records:
            positions, bases = aligned_bases(read, start, end, min_baseq)
            item[1] = (positions, bases)
            role1 = np.zeros(len(positions), dtype=np.int16)
            role2 = np.zeros(len(positions), dtype=np.int16)
            low = np.full(len(positions), 255, dtype=np.uint8)
            high = np.zeros(len(positions), dtype=np.uint8)
            for other, decoded in records.values():
                if decoded is None:
                    decoded = aligned_bases(other, start, end, min_baseq)
                    # Cache only reads actually involved in an overlap.
                    for stored in records.values():
                        if stored[0] is other:
                            stored[1] = decoded
                            break
                other_pos, other_bases = decoded
                if not len(other_pos):
                    continue
                lookup = np.searchsorted(other_pos, positions)
                matched = lookup < len(other_pos)
                matched[matched] &= other_pos[lookup[matched]] == positions[matched]
                (role1 if other.is_read1 else role2)[matched] += 1
                low[matched] = np.minimum(low[matched], other_bases[lookup[matched]])
                high[matched] = np.maximum(high[matched], other_bases[lookup[matched]])
            n = role1 + role2
            old = (n > 0) & (role1 <= 1) & (role2 <= 1) & (low == high)
            diagnostics['overlapping_base_observation_events'] += int(np.count_nonzero(n))
            diagnostics['discordant_base_observation_events'] += int(np.count_nonzero((n > 0) & ((low != bases) | (high != bases))))
            (role1 if read.is_read1 else role2)[:] += 1
            low = np.minimum(low, bases); high = np.maximum(high, bases)
            new = (role1 <= 1) & (role2 <= 1) & (low == high)
            depth[positions - start] += new.astype(np.int64) - old.astype(np.int64) - 1
        records[serial] = item
        heapq.heappush(heap, (read.reference_end, serial, key))
        serial += 1
        diagnostics['maximum_simultaneously_active_alignments'] = max(
            diagnostics['maximum_simultaneously_active_alignments'], len(heap))
    if np.any(depth < 0) or np.any(depth > read_depth):
        raise AssertionError('Fragment depth correction violates read-depth bounds')
    diagnostics['usable_alignment_records'] = serial
    return depth, read_depth, dict(diagnostics)


def coverage_summary(fragment_depth, original_reference):
    usable = np.array([base in 'ACGT' for base in original_reference], dtype=bool)
    depths = np.asarray(fragment_depth, dtype=np.int64)
    if len(depths) != len(usable) or not np.any(usable) or np.any(depths < 0):
        raise ValueError('Coverage needs nonnegative depths and usable reference bases')
    values = depths[usable]
    mean = float(np.mean(values)); median = float(np.median(values))
    positions = np.arange(1, len(depths) + 1)
    control = (positions <= CONTROL_END) | (positions >= CONTROL_START)
    junction = (positions <= 100) | (positions > len(depths) - 100)
    control_mean = float(np.mean(depths[usable & control])) if np.any(usable & control) else None
    noncontrol_mean = float(np.mean(depths[usable & ~control])) if np.any(usable & ~control) else None
    junction_mean = float(np.mean(depths[usable & junction])) if np.any(usable & junction) else None
    result = dict(usable_bases=int(np.count_nonzero(usable)), mean_depth=mean,
        median_depth=median, minimum_depth=int(np.min(values)),
        p10_depth=float(np.percentile(values, 10)), p90_depth=float(np.percentile(values, 90)),
        depth_cv=float(np.std(values)) / mean if mean else None,
        breadth={str(threshold): float(np.mean(values >= threshold)) for threshold in (100, 500, 1000, 3000)},
        control_mean_depth=control_mean, noncontrol_mean_depth=noncontrol_mean,
        control_to_noncontrol_depth_ratio=control_mean / noncontrol_mean if noncontrol_mean else None,
        junction_mean_depth=junction_mean,
        junction_to_genome_depth_ratio=junction_mean / mean if mean and junction_mean is not None else None,
        junction_definition='rCRS 1-100 and 16470-16569; final shifted alignment',
        depth_unit='eligible fragments per aligned A/C/G/T base',
        reference_mask='original rCRS A/C/G/T bases only; zero-depth bases included',
        empirical_callability_status='UNKNOWN', nominal_binomial_support=[])
    for vaf in (0.005, 0.01, 0.03):
        for min_alt in (3, 5):
            power = binom.sf(min_alt - 1, values, vaf)
            result['nominal_binomial_support'].append(dict(vaf=vaf, min_alt_fragments=min_alt,
                mean_probability=float(np.mean(power)),
                fraction_bases_probability_ge_95=float(np.mean(power >= 0.95))))
    result['nominal_support_assumptions'] = ('Independent fragments, fixed true allele fraction and no sequencing/mapping errors; '
        'does not model strand balance, caller filtering, NUMTs or contamination. Not a validated detection limit or callable mask.')
    return result


def original_read_qc(path, reference, sample, contig):
    """Indexed original chrM scan; no nuclear whole-genome scan or read sampling."""
    flags, mapq, inserts = Counter(), Counter(), Counter()
    total_bases = total_qualities = quality_bases = 0
    soft_clipped = soft_clipped_bases = primary_count = 0
    with pysam.AlignmentFile(str(path), reference_filename=str(reference) if reference else None) as bam:
        _validate_alignment(bam, sample, contig)
        for read in bam.fetch(contig):
            flags['chrM_records'] += 1
            for name, bit in (('duplicate', 0x400), ('secondary', 0x100), ('supplementary', 0x800),
                              ('qcfail', 0x200), ('unmapped', 0x4), ('mate_unmapped', 0x8)):
                if read.flag & bit:
                    flags[name] += 1
            if read.is_paired and not read.mate_is_unmapped and read.next_reference_id != read.reference_id:
                flags['nuclear_mate_records'] += 1
            if read.flag & (0x4 | 0x100 | 0x800):
                continue
            primary_count += 1
            mapq[read.mapping_quality] += 1
            clipped = sum(n for op, n in read.cigartuples or [] if op == 4)
            soft_clipped += bool(clipped); soft_clipped_bases += clipped
            total_bases += read.query_length or 0
            qualities = read.query_qualities
            if qualities is not None:
                total_qualities += sum(qualities); quality_bases += len(qualities)
            if read.is_read1 and read.is_proper_pair and read.next_reference_id == read.reference_id and read.template_length:
                inserts[abs(read.template_length)] += 1
    insert_n = sum(inserts.values())
    insert_median = None
    if insert_n:
        ranks = ((insert_n - 1) // 2, insert_n // 2)
        found, cumulative = [], 0
        for length, count in sorted(inserts.items()):
            found.extend(length for rank in ranks if cumulative <= rank < cumulative + count)
            cumulative += count
        insert_median = sum(found) / 2
    n = flags['chrM_records']
    return dict(status='complete', original_chrM_records=n,
        flags={name: flags[name] for name in ('duplicate', 'secondary', 'supplementary', 'qcfail', 'unmapped', 'mate_unmapped', 'nuclear_mate_records')},
        primary_mapped_records=primary_count, duplicate_fraction=flags['duplicate'] / n if n else None,
        nuclear_mate_fraction=flags['nuclear_mate_records'] / n if n else None,
        mapq_histogram=dict(sorted(mapq.items())), mean_mapq=_mean(sum(k*v for k,v in mapq.items()), primary_count),
        mean_baseq=_mean(total_qualities, quality_bases), soft_clipped_fraction=_mean(soft_clipped, primary_count),
        soft_clipped_base_fraction=_mean(soft_clipped_bases, total_bases), median_insert_size=insert_median,
        proper_pair_read1_insert_size_count=insert_n,
        method='Original indexed chrM records; nonexclusive flag counts. MQ/BQ/clipping use primary mapped reads including duplicates; insert size uses proper read1 records.')


def _query_position(read, pos):
    r, q = read.reference_start, 0
    for op, length in read.cigartuples or []:
        if op in (0, 7, 8):
            if r <= pos < r + length:
                return q + pos - r
            r += length; q += length
        elif op in (1, 4):
            q += length
        elif op in (2, 3):
            r += length
    return None


def variant_metrics(bam, record, sample, rotation, min_mapq, min_baseq):
    pos = (record['pos'] - 1 - rotation) % RCRS_LENGTH + 1
    ref, alt = record['ref'], record['alt']
    indel = len(ref) > 1 or len(alt) != len(ref)
    if pos + len(ref) - 1 > RCRS_LENGTH:
        raise ValueError('Candidate crosses alignment origin')
    comparison_min_baseq = min(20, min_baseq)
    fragments, comparison_fragments = {}, {}
    for read in bam.fetch(record['chrom'], pos - 1, pos - 1 + len(ref)):
        if not _read_usable(read, min_mapq):
            continue
        obs = _observation(read, pos - 1, pos - 1 + len(ref), min_baseq, indel)
        # Final-eligible observations also satisfy the comparator. For rejected
        # observations, re-evaluate the complete allele including indel flanks.
        # Resolve mates independently: fragment sets need not be nested when a
        # lower-quality disagreeing mate is admitted at the comparator cutoff.
        comparison_obs = obs
        if obs is None and comparison_min_baseq != min_baseq:
            comparison_obs = _observation(read, pos - 1, pos - 1 + len(ref), comparison_min_baseq, indel)
        key = (read.get_tag('RG') if read.has_tag('RG') else '', read.query_name)
        if comparison_obs is not None:
            comparison_fragments.setdefault(key, []).append(comparison_obs)
        if obs is None:
            continue
        q = _query_position(read, pos - 1)
        length = read.query_length
        distance = min(q, length - 1 - q) if q is not None and length else None
        normalized = q / (length - 1) if q is not None and length and length > 1 else None
        # Relative read position is measured in original sequencer orientation.
        if normalized is not None and read.is_reverse:
            normalized = 1 - normalized
        clipped = any(op == 4 for op, _ in read.cigartuples or [])
        orientation = 'f1r2' if read.is_read1 != read.is_reverse else 'f2r1'
        metadata = dict(mapq=read.mapping_quality, baseq=obs[1], read_position=normalized,
                        distance_to_read_end=distance, soft_clipped_fraction=int(clipped), orientation=orientation)
        fragments.setdefault(key, []).append((obs, metadata))
    out = dict(sample=sample, chrom=record['chrom'], pos=record['pos'], ref=ref, alt=alt,
        alignment='shifted' if rotation else 'standard', evidence_method='cigar_span_exploratory' if indel else 'fragment_snv',
        depth=0, ref_forward=0, ref_reverse=0, alt_forward=0, alt_reverse=0,
        overlap_disagreements=0, ambiguous_fragments=0, alt_f1r2=0, alt_f2r1=0, numt_status='UNKNOWN')
    stats = {allele: [] for allele in ('ref', 'alt')}
    for entries in fragments.values():
        if len({e[0][3] for e in entries}) != len(entries):
            out['ambiguous_fragments'] += 1
            continue
        if len({e[0][0] for e in entries}) != 1:
            out['overlap_disagreements'] += 1
            continue
        obs, metadata = min(entries, key=lambda e: (-e[0][1], e[0][3]))
        out['depth'] += 1
        allele = 'ref' if obs[0] == ref else ('alt' if obs[0] == alt else None)
        if allele:
            out[allele + ('_reverse' if obs[2] else '_forward')] += 1
            stats[allele].append(metadata)
            if allele == 'alt':
                out['alt_' + metadata['orientation']] += 1
    alt_count = out['alt_forward'] + out['alt_reverse']
    ref_count = out['ref_forward'] + out['ref_reverse']
    out['vaf'] = alt_count / out['depth'] if out['depth'] else None
    out['strand_fisher_pvalue'] = float(fisher_exact([[out['ref_forward'], out['ref_reverse']],
        [out['alt_forward'], out['alt_reverse']]])[1]) if ref_count and alt_count else None
    for allele, entries in stats.items():
        for name in ('mapq', 'baseq', 'read_position', 'distance_to_read_end', 'soft_clipped_fraction'):
            values = [e[name] for e in entries if e[name] is not None]
            label = allele + ('_' if name == 'soft_clipped_fraction' else '_mean_') + name
            out[label] = float(np.mean(values)) if values else None
    own = [source for source in record.get('sources', []) if source.get('sample') == sample]
    final = [source for source in own if source.get('stage') == 'self']
    own = final or own
    out['source_caller_filters'] = ';'.join(sorted({f for source in own for f in source.get('filters', ['UNKNOWN'])})) if own else 'NO_SINGLETON_CALL'
    comparison = dict(depth=0, ref_forward=0, ref_reverse=0, alt_forward=0, alt_reverse=0,
                      overlap_disagreements=0, ambiguous_fragments=0)
    for observations in comparison_fragments.values():
        if len({obs[3] for obs in observations}) != len(observations):
            comparison['ambiguous_fragments'] += 1
            continue
        if len({obs[0] for obs in observations}) != 1:
            comparison['overlap_disagreements'] += 1
            continue
        obs = min(observations, key=lambda obs: (-obs[1], obs[3]))
        comparison['depth'] += 1
        allele = 'ref' if obs[0] == ref else ('alt' if obs[0] == alt else None)
        if allele:
            comparison[allele + ('_reverse' if obs[2] else '_forward')] += 1
    comparison_alt = comparison['alt_forward'] + comparison['alt_reverse']
    comparison_ref = comparison['ref_forward'] + comparison['ref_reverse']
    comparison['vaf'] = _mean(comparison_alt, comparison['depth'])
    out.update({'comparison_' + key: value for key, value in comparison.items()})
    out.update(min_baseq=min_baseq, comparison_min_baseq=comparison_min_baseq,
               alt_support_ratio=_mean(alt_count, comparison_alt),
               ref_support_ratio=_mean(ref_count, comparison_ref),
               vaf_delta=out['vaf'] - comparison['vaf'] if out['vaf'] is not None and comparison['vaf'] is not None else None)
    for key in ('alt_forward', 'alt_reverse', 'ref_forward', 'ref_reverse'):
        out[key + '_support_ratio'] = _mean(out[key], comparison[key])
    return out


def compute_qc(manifest, output_prefix, candidates_json=None):
    started = time.monotonic()
    manifest = Path(manifest).resolve()
    record = json.loads(manifest.read_text())
    if record.get('status') != 'complete':
        raise ValueError('QC requires a completed call manifest')
    sample = record['sample']; settings = record['settings']
    contig, shift = settings.get('contig', 'chrM'), settings.get('shift', 8000)
    min_mapq, min_baseq = settings.get('min_mapq', 20), settings.get('min_baseq', 30)
    if contig not in ('chrM', 'MT') or shift != 8000:
        raise ValueError('QC requires chrM/MT and shift=8000')
    for name, value, maximum in (('min_mapq', min_mapq, 255), ('min_baseq', min_baseq, 93)):
        if isinstance(value, bool) or not isinstance(value, int) or not 0 <= value <= maximum:
            raise ValueError('Invalid ' + name)
    prefix = Path(output_prefix).absolute()
    outputs = {key: Path(str(prefix) + suffix) for key, suffix in
               (('json', '.json'), ('coverage', '.coverage.tsv'), ('variants', '.variants.tsv'))}
    if any(p.exists() for p in outputs.values()):
        raise FileExistsError('QC outputs already exist; use a new output prefix to preserve prior evidence')
    prefix.parent.mkdir(parents=True, exist_ok=True)
    final = record['final_alignments']
    candidate_path = Path(candidates_json or record['candidates']).resolve()
    inputs = [manifest, Path(record['reference']).resolve(), candidate_path]
    inputs += [Path(final[name]['bam']).resolve() for name in ('standard', 'shifted')]
    inputs += [Path(final[name]['reference']).resolve() for name in ('standard', 'shifted')]
    originals = record.get('input_bam', {}).get('path')
    original_ref = record.get('input_reference', {}).get('path')
    original_available = bool(originals and Path(originals).is_file())
    if original_available:
        inputs.append(Path(originals).resolve())
        if original_ref:
            inputs.append(Path(original_ref).resolve())
    provenance = [snapshot(p, full=p.suffix not in ('.bam', '.cram') and p.stat().st_size < 16 * 1024 * 1024) for p in inputs]
    with pysam.FastaFile(record['reference']) as ref:
        original = ref.fetch(contig).upper()
    validate_rcrs(original)
    candidates = merge_candidates(json.loads(candidate_path.read_text()))
    depths = np.zeros(RCRS_LENGTH, dtype=np.int64)
    read_depths = np.zeros(RCRS_LENGTH, dtype=np.int64)
    overlap = Counter(); per_alignment = {}; variants = []
    for name, rotation, start, end in (('standard', 0, CONTROL_END, CONTROL_START - 1),
                                      ('shifted', shift, CONTROL_START - shift - 1, RCRS_LENGTH + CONTROL_END - shift)):
        product = final[name]
        if product.get('rotation') != rotation:
            raise ValueError('Unexpected final reference rotation')
        with pysam.FastaFile(product['reference']) as fasta:
            sequence = fasta.fetch(contig).upper()
        if len(sequence) != RCRS_LENGTH:
            raise ValueError('Final reference is not coordinate preserving')
        with pysam.AlignmentFile(product['bam'], reference_filename=product['reference']) as bam:
            _validate_alignment(bam, sample, contig)
            for sq in bam.header.to_dict().get('SQ', []):
                if sq['SN'] == contig and sq.get('M5') and sq['M5'].lower() != hashlib.md5(sequence.encode()).hexdigest():
                    raise ValueError('Final BAM M5 does not match its reference')
            values, raw, diag = fragment_coverage(bam, contig, start, end, min_mapq, min_baseq)
            positions = (np.arange(start, end) + rotation) % RCRS_LENGTH
            depths[positions], read_depths[positions] = values, raw
            per_alignment[name] = dict(rotation=rotation, interval=[start + 1, end], **diag)
            for key in ('overlapping_base_observation_events', 'discordant_base_observation_events'):
                overlap[key] += diag.get(key, 0)
            for candidate in candidates:
                if candidate['chrom'] != contig or not 1 <= candidate['pos'] <= RCRS_LENGTH:
                    raise ValueError('Candidate contig or position differs from reference')
                if original[candidate['pos']-1:candidate['pos']-1+len(candidate['ref'])] != candidate['ref']:
                    raise ValueError('Candidate REF does not match rCRS')
                if is_control_position(candidate['pos']) == bool(rotation):
                    variants.append(variant_metrics(bam, candidate, sample, rotation, min_mapq, min_baseq))
    summary = coverage_summary(depths, original)
    original_qc = original_read_qc(originals, original_ref, sample, contig) if original_available else dict(status='UNKNOWN', reason='Original indexed alignment is unavailable')
    extraction = record.get('extraction', {})
    counts = extraction.get('counts', {})
    historical = extraction.get('qc', {})
    retained_fraction = 2 * counts['emitted_pairs'] / counts['chrM_records'] if counts.get('chrM_records') else None
    metrics = dict(original_read_mean_depth=historical.get('mt_mean_depth'),
        original_autosomal_median_depth=historical.get('autosomal_median_depth'),
        final_fragment_mean_depth=summary['mean_depth'], final_fragment_median_depth=summary['median_depth'],
        final_fragment_min_depth=summary['minimum_depth'], final_fragment_depth_cv=summary['depth_cv'],
        control_to_noncontrol_depth_ratio=summary['control_to_noncontrol_depth_ratio'],
        junction_to_genome_depth_ratio=summary['junction_to_genome_depth_ratio'],
        usable_bases=summary['usable_bases'], mtcn=historical.get('mtcn'), retained_pair_fraction=retained_fraction,
        overlapping_disagreement_fraction=overlap['discordant_base_observation_events'] / overlap['overlapping_base_observation_events'] if overlap['overlapping_base_observation_events'] else None)
    for key in ('duplicate_fraction', 'nuclear_mate_fraction', 'mean_mapq', 'mean_baseq', 'soft_clipped_fraction', 'median_insert_size'):
        metrics[key] = original_qc.get(key)
    metrics.update({'breadth_ge_' + key: value for key, value in summary['breadth'].items()})
    for row in variants:
        if row['evidence_method'] == 'fragment_snv' and row['depth'] != int(depths[row['pos']-1]):
            raise AssertionError('Candidate fragment depth differs from the genome-wide QC calculation')
    result = dict(schema_version=1, status='complete', sample=sample,
        created_utc=datetime.now(timezone.utc).isoformat(), metrics=metrics, coverage=summary,
        read_qc=dict(original=original_qc, extraction_counts=counts, final_alignments=per_alignment,
                     overlap=dict(overlap), retained_pair_fraction_denominator='2 * emitted_pairs / original chrM alignment records',
                     overlap_fraction_denominator='Overlapping eligible base-observation incorporation events; duplicated primary records can contribute multiple events'),
        variant_qc=dict(rows=len(variants), path=str(outputs['variants']),
                        method='Representative fragment observation: highest minimum BQ, tie read1; strand and quality summaries are descriptive, not calibrated filters',
                        quality_comparison=dict(min_baseq=min_baseq, comparison_min_baseq=min(20, min_baseq),
                            method='Same alignments, MQ, flags, allele coordinates and mate rules; independent fragment resolution at each BQ threshold. Final counts and caller filters are unchanged.',
                            support_ratio='Final / comparison fragment counts; null for zero denominator. Fragment sets are not nested because mate disagreements and duplicate-mate ambiguity can resolve at higher BQ; ratios may exceed one.',
                            vaf_delta='Final VAF minus comparison VAF, in fraction units; null if either depth is zero.',
                            interpretation='Descriptive quality sensitivity of observed support; not an artifact filter, validated callability or proof of biological origin.')),
        external_assessments={name: 'UNKNOWN' for name in EXTERNAL_ASSESSMENTS},
        provenance=dict(inputs=provenance, script=snapshot(__file__, True), min_mapq=min_mapq, min_baseq=min_baseq,
                        comparison_min_baseq=min(20, min_baseq),
                        elapsed_seconds=round(time.monotonic() - started, 3)),
        outputs={key: str(path) for key, path in outputs.items()},
        limitations=['Technical QC metrics do not mark sample/allele biological assessments PASS.',
                     'Original read-based coverage/mtCN and final fragment-based coverage use different counting units.',
                     'Depth-only binomial support is not validated callability or a measured limit of detection.',
                     'Cell-line mtCN above a blood-cohort threshold is not itself a technical sequencing failure.',
                     'Quality-comparison fragment sets are not nested; support ratios may exceed one and do not establish variant validity.',
                     'Indel evidence is exploratory CIGAR-span support, not assembly-based genotype confidence.'])
    for before in provenance:
        after = snapshot(before['path'], 'sha256' in before)
        if before != after:
            raise RuntimeError('Input changed during QC: ' + before['path'])
    rows = (dict(pos=i+1, ref=base, alignment='shifted' if is_control_position(i+1) else 'standard',
                 usable_base=int(base in 'ACGT'), fragment_depth=int(depths[i]), read_depth=int(read_depths[i]))
            for i, base in enumerate(original))
    _table(outputs['coverage'], rows, COVERAGE_COLUMNS)
    _table(outputs['variants'], sorted(variants, key=lambda r: (r['pos'], r['ref'], r['alt'])), VARIANT_COLUMNS)
    _json(outputs['json'], result)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', required=True)
    parser.add_argument('--output-prefix', required=True)
    parser.add_argument('--candidates-json', help='Optional normalized family/benchmark candidate union; otherwise sample candidates')
    args = parser.parse_args(argv)
    result = compute_qc(args.manifest, args.output_prefix, args.candidates_json)
    print(json.dumps(dict(sample=result['sample'], status=result['status'], outputs=result['outputs'])))


if __name__ == '__main__':
    main()
