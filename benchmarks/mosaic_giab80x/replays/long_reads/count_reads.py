"""Collect primary molecule observations at the eight GIAB loci and verify their counts offline."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
OBS = ['dataset', 'sample', 'chrom', 'pos', 'molecule', 'base', 'bq', 'mapq', 'strand', 'haplotype']
SAMPLE_NAMES = {
    'HG002': {'HG002', 'NA24385', 'GM24385'},
    'HG003': {'HG003', 'NA24149', 'GM24149'},
    'HG004': {'HG004', 'NA24143', 'GM24143'},
}
FIELDS = ['ref_reads', 'alt_reads', 'other_reads', 'dp', 'alt_forward', 'alt_reverse',
          'ref_hp1', 'ref_hp2', 'ref_untagged', 'alt_hp1', 'alt_hp2', 'alt_untagged',
          'high_bq_low_mapq_ref', 'high_bq_low_mapq_alt',
          'relaxed_ref', 'relaxed_alt', 'del_or_skip', 'unusable_or_conflict']


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def counts(sites, sources, observations):
    groups = {(s['dataset'], s['sample'], site['chrom'], site['pos']): (site, Counter())
              for s in sources for site in sites}
    seen = set()
    for row in observations:
        key = tuple(row[f] for f in OBS[:4])
        site, group = groups[key]
        mol = (*key, row['molecule'])
        if mol in seen:
            raise ValueError(f'Duplicate molecule at {key}')
        seen.add(mol)
        base, mq, bq = row['base'], int(row['mapq']), int(row['bq'])
        if base not in 'ACGT':
            group['del_or_skip' if base == '-' else 'unusable_or_conflict'] += 1
            continue
        allele = 'ref' if base == site['ref'] else 'alt' if base == site['alt'] else 'other'
        if bq >= 10 and allele != 'other':
            group['relaxed_' + allele] += 1
        if bq < 20:
            continue
        if mq < 30 or mq == 255:
            if allele != 'other':
                group['high_bq_low_mapq_' + allele] += 1
            continue
        group['dp'] += 1
        group[allele + '_reads'] += 1
        if allele == 'alt':
            group['alt_forward' if row['strand'] == '+' else 'alt_reverse'] += 1
        if allele in ('ref', 'alt'):
            hp = row['haplotype']
            group[allele + ('_hp' + hp if hp in ('1', '2') else '_untagged')] += 1
    table = io.StringIO()
    writer = csv.writer(table, delimiter='\t', lineterminator='\n')
    writer.writerow(['dataset', 'sample', 'group', 'chrom', 'pos', 'ref', 'alt', 'carrier', *FIELDS])
    for (dataset, sample, chrom, pos), (site, group) in groups.items():
        writer.writerow([dataset, sample, site['group'], chrom, pos, site['ref'], site['alt'],
                         site['carrier'], *(group[f] for f in FIELDS)])
    return table.getvalue()


def fisher_exact(a, b, c, d):
    """Two-sided Fisher exact probability conditional on the observed margins."""
    parent, child, alt = a + b, c + d, a + c
    observed = comb(parent, a) * comb(child, c)
    weights = (comb(parent, x) * comb(child, alt - x)
               for x in range(max(0, alt - child), min(parent, alt) + 1))
    return sum(w for w in weights if w <= observed) / comb(parent + child, alt)


def compare_haplotypes(count_table):
    """Compare ALT-bearing haplotypes; select tags independently within sample and dataset."""
    rows = list(csv.DictReader(io.StringIO(count_table), delimiter='\t'))
    by_key = {(r['dataset'], r['sample'], r['chrom'], r['pos']): r for r in rows}
    table = io.StringIO()
    writer = csv.writer(table, delimiter='\t', lineterminator='\n')
    fields = ['hp', 'alt', 'ref', 'other_hp_alt', 'other_hp_ref']
    writer.writerow(['chrom', 'pos', 'carrier', 'dataset',
                     *('carrier_' + f for f in fields), *('child_' + f for f in fields),
                     'fisher_two_sided_p'])
    for r in rows:
        if r['sample'] != r['carrier'] or r['group'] != 'depth_mapq_survivor':
            continue
        child = by_key[r['dataset'], 'HG002', r['chrom'], r['pos']]
        if not any(int(s['ref_hp1']) + int(s['ref_hp2']) for s in (r, child)):
            continue
        sample_counts = []
        for sample in (r, child):
            alt = [int(sample['alt_hp1']), int(sample['alt_hp2'])]
            ref = [int(sample['ref_hp1']), int(sample['ref_hp2'])]
            if alt[0] == alt[1]:
                sample_counts.append(['.'] * len(fields))
            else:
                h = int(alt[1] > alt[0])
                sample_counts.append([h + 1, alt[h], ref[h], alt[1 - h], ref[1 - h]])
        carrier_counts, child_counts = sample_counts
        p = '.'
        if carrier_counts[0] != '.' and child_counts[0] != '.':
            p = format(fisher_exact(*carrier_counts[1:3], *child_counts[1:3]), '.8g')
        writer.writerow([r['chrom'], r['pos'], r['carrier'], r['dataset'],
                         *carrier_counts, *child_counts, p])
    return table.getvalue()


def observe(read, site_pos):
    # CIGAR walk avoids expanding ultralong reads to lists of aligned pairs.
    ref_pos, query_pos = read.reference_start, 0
    for op, length in read.cigartuples:
        if op in (0, 7, 8):
            if ref_pos <= site_pos < ref_pos + length:
                i = query_pos + site_pos - ref_pos
                q = read.query_qualities
                base = read.query_sequence[i] if read.query_sequence else 'N'
                return base, q[i] if q is not None else -1
            ref_pos += length
            query_pos += length
        elif op in (2, 3):
            if ref_pos <= site_pos < ref_pos + length:
                return '-', -1
            ref_pos += length
        elif op in (1, 4):
            query_pos += length
    raise ValueError(f'Position {site_pos + 1} outside alignment {read.query_name}')


def collect(bam_dir, reference, target, sites, sources):
    import pysam
    paths = {}
    rows = []
    with pysam.FastaFile(str(reference)) as fasta:
        for source in sources:
            dataset, sample = source['dataset'], source['sample']
            name = f'{dataset}.{sample}'
            bam = bam_dir / (name + '.bam')
            with pysam.AlignmentFile(str(bam), 'rb') as alignments:
                sample_tags = {g.get('SM') for g in alignments.header.to_dict().get('RG', [])}
                if not sample_tags or not sample_tags <= SAMPLE_NAMES[sample]:
                    raise ValueError(f'{name}: unexpected sample tag {sample_tags}')
                paths[name] = dict(sample_tags=sorted(sample_tags), slice_sha256=sha(bam),
                                   source_bai_sha256=sha(bam_dir / (name + '.source.bai')))
                for site in sites:
                    chrom, pos = site['chrom'], int(site['pos']) - 1
                    if (fasta.fetch(chrom, pos, pos + 1).upper() != site['ref'] or
                            fasta.get_reference_length(chrom) != alignments.get_reference_length(chrom)):
                        raise ValueError(f'{name}: reference mismatch at {chrom}:{pos + 1}')
                    molecules = {}
                    for read in alignments.fetch(chrom, pos, pos + 1):
                        if read.flag & (4 | 256 | 512 | 1024 | 2048):
                            continue
                        base, bq = observe(read, pos)
                        molecule = hashlib.sha256(read.query_name.encode()).hexdigest()[:20]
                        obs = (base, bq, read.mapping_quality, '-' if read.is_reverse else '+',
                               str(read.get_tag('HP')) if read.has_tag('HP') else '.')
                        if molecule in molecules and molecules[molecule] != obs:
                            obs = ('?', -1, 0, '.', '.')
                        molecules[molecule] = obs
                    for mol, obs in sorted(molecules.items()):
                        rows.append(dict(zip(OBS, [dataset, sample, chrom, site['pos'], mol, *obs])))
    target.mkdir(parents=True, exist_ok=True)
    data = io.StringIO()
    writer = csv.DictWriter(data, fieldnames=OBS, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    (target / 'observations.tsv.gz').write_bytes(gzip.compress(data.getvalue().encode(), mtime=0))
    count_table = counts(sites, sources, rows)
    (target / 'counts.tsv').write_text(count_table)
    (target / 'haplotype_comparison.tsv').write_text(compare_haplotypes(count_table))
    manifest = dict(alignments=paths, pysam=pysam.__version__,
                    sha256={n:sha(target / n) for n in ('observations.tsv.gz', 'counts.tsv', 'haplotype_comparison.tsv')},
                    inputs={n:sha(HERE / n) for n in ('sites.tsv', 'sources.tsv')})
    (target / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bam-dir', type=Path, help='Local slices and original BAIs made by fetch_windows.sh')
    parser.add_argument('--reference', type=Path, help='Indexed GRCh38 FASTA')
    parser.add_argument('--output', type=Path, default=HERE)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    sites, sources = (read_table(HERE / n) for n in ('sites.tsv', 'sources.tsv'))
    if args.check:
        shortlist = read_table(HERE.parent / 'context_audit/shortlist.tsv')
        expected = {(r['chrom'], r['pos'], r['ref'], r['alt'], 'HG003' if r['parent']=='father' else 'HG004')
                    for r in shortlist if r['relative_depth_flag'] == r['mapq_flag'] == '0'}
        tested = {(r['chrom'], r['pos'], r['ref'], r['alt'], r['carrier']) for r in sites
                  if r['group'] == 'depth_mapq_survivor'}
        if expected != tested or len(tested) != 5:
            raise ValueError('Five survivor sites must match the context audit by allele and assigned parent')
        manifest = json.loads((args.output / 'manifest.json').read_text())
        for group, directory in (('inputs', HERE), ('sha256', args.output)):
            for name, expected in manifest[group].items():
                if sha(directory / name) != expected:
                    raise ValueError(f'Checksum mismatch: {name}')
        with gzip.open(args.output / 'observations.tsv.gz', 'rt') as stream:
            result = counts(sites, sources, csv.DictReader(stream, delimiter='\t'))
        if result != (args.output / 'counts.tsv').read_text():
            raise ValueError('Long-read counts differ from the deposited per-molecule observations')
        if compare_haplotypes(result) != (args.output / 'haplotype_comparison.tsv').read_text():
            raise ValueError('Carrier/child haplotype comparisons differ from molecule counts')
        rows = csv.DictReader(io.StringIO(result), delimiter='\t')
        alt = {(r['chrom'], r['pos'], r['dataset'], r['sample']): int(r['alt_reads']) for r in rows}
        datasets = {s['dataset'] for s in sources}
        supported = 0
        for chrom, pos, _, _, carrier in tested:
            other = 'HG003' if carrier == 'HG004' else 'HG004'
            observations = sum(alt[chrom, pos, d, carrier] >= 2 and alt[chrom, pos, d, 'HG002'] > 0 and
                               alt[chrom, pos, d, other] == 0 for d in datasets)
            supported += observations >= 2
        if supported != len(tested):
            raise ValueError('Published cross-platform support differs from read counts')
        print(f'Verified {len(sites)} loci across {len(sources)} public trio alignments.')
    elif args.bam_dir and args.reference:
        collect(args.bam_dir, args.reference, args.output, sites, sources)
    else:
        parser.error('Supply --check or both --bam-dir and --reference')


if __name__ == '__main__':
    main()
