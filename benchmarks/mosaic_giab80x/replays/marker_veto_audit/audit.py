"""Audit the spike-in marker changes and remeasure mapping quality on the parental shortlist."""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import gzip
import io
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REPLAYS = HERE.parent
REGIONS = REPLAYS / 'regions'
sys.path.insert(0, str(REPLAYS))
from check_parent_z5 import CALLER, CLASS, SAMPLES, key, sha

KEY = ('chrom', 'pos', 'ref', 'alt')
EXTRA = [role + '_' + name for role in SAMPLES for name in ('marker_vetoes', 'ref_mapq')]
GENOME = REPLAYS / 'genome/marker_veto_z5/evidence.tsv.gz'
TRUTH = REPLAYS.parent / 'parental/truth.tsv'


def rows(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def by_site(path):
    table = rows(path)
    sites = {key(row): row for row in table}
    if len(sites) != len(table):
        raise ValueError(f'Duplicate alleles in {path}')
    return sites


def write(path, data):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, list(data[0]), delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(data)
    raw = buf.getvalue().encode()
    path.write_bytes(gzip.compress(raw, mtime=0) if path.suffix == '.gz' else raw)


def regional_annotations(regional_run, current):
    rerun = by_site(regional_run / 'evidence.tsv.gz')
    if rerun.keys() != current.keys():
        raise ValueError('New annotations changed regional nomination')
    result = []
    for site, measured in rerun.items():
        if any(measured[field] != value for field, value in current[site].items()):
            raise ValueError(f'New annotations changed existing evidence at {site}')
        result.append({field: measured[field] for field in (*KEY, *EXTRA)})
    return result


def changes(current, annotations):
    previous = by_site(REGIONS / 'followup_default/evidence.tsv.gz')
    counts = Counter()
    changed = []
    for site, design in by_site(TRUTH).items():
        if not design['scenario'].startswith('transmitted_'):
            continue
        vaf, role = design['target_vaf'], design['source_parent']
        counts[vaf, 'designed'] += 1
        if site not in previous or site not in current:
            continue
        old, new = previous[site], current[site]
        marker = role + '_marker_pos'
        if old[marker] == '.':
            continue
        counts[vaf, 'previously_marked'] += 1
        if old[marker] == new[marker]:
            continue
        counts[vaf, 'marker_changed'] += 1
        vetoes = annotations[site][role + '_marker_vetoes']
        vetoes = dict(entry.split('=') for entry in vetoes.split('|') if entry != '.')
        reasons = vetoes[old[marker]]
        if old['classification'] == CLASS[role] and old['tier'] == 'PASS' and new['tier'] == 'REVIEW':
            counts[vaf, 'pass_to_review'] += 1
        changed.append({**dict(zip(KEY, site)), 'carrier': role, 'target_vaf': vaf,
                        'old_marker': old[marker], 'new_marker': new[marker], 'old_marker_veto': reasons,
                        'old_phase': old[role + '_phase'], 'new_phase': new[role + '_phase'],
                        'old_class': old['classification'], 'old_tier': old['tier'],
                        'new_class': new['classification'], 'new_tier': new['tier']})
    bins = [{'target_vaf': vaf, **{k: counts[vaf, k] for k in
             ('designed', 'previously_marked', 'marker_changed', 'pass_to_review')}}
            for vaf in sorted({v for v, k in counts}, key=float)]
    return changed, bins


def measure_shortlist(bam_dir):
    import pysam
    sys.path.insert(0, str(CALLER.parent))
    import mosaic_snv as model
    inputs = json.loads((REPLAYS / 'genome/followup_default/manifest.json').read_text())['inputs']['bams']
    result = []
    with ExitStack() as stack:
        bams = {}
        for item in inputs:
            path = bam_dir / item['name']
            if path.stat().st_size != item['bytes'] or sha(Path(str(path) + '.bai')) != item['index_sha256']:
                raise ValueError(f'BAM size or index mismatch for {path.name}')
            bams[item['sample']] = stack.enter_context(pysam.AlignmentFile(str(path), 'rb'))
        for site, old in by_site(GENOME).items():
            if old['tier'] != 'PASS' or old['classification'] not in CLASS.values():
                continue
            chrom, pos, ref, alt = site
            carrier = next(r for r in CLASS if CLASS[r] == old['classification'])
            row = {**dict(zip(KEY, site)), 'carrier': carrier,
                   'carrier_ref': old[carrier + '_ref'], 'carrier_alt': old[carrier + '_alt']}
            for role, sample in SAMPLES.items():
                obs = model.evidence_at_sites(bams[sample], chrom, [pos-1], {pos-1: None})[pos-1]
                measured = model.measurements(obs, ref, alt, None)
                for field in ('dp', 'ref', 'alt', 'other', 'alt_mapq'):
                    if measured[field] != float(old[role + '_' + field]):
                        raise ValueError(f'Fragment evidence changed at {site} for {role} {field}')
                if role == carrier:
                    row['carrier_alt_at_mapq50'] = sum(v[0] == alt and 50 <= v[4] < 255 for v in obs.values())
                    row['carrier_ref_mapq'] = measured['ref_mapq']
                    row['carrier_alt_mapq'] = measured['alt_mapq']
                row[role + '_ref_mapq'] = measured['ref_mapq']
                row[role + '_alt_mapq'] = measured['alt_mapq'] if measured['alt'] else '.'
            result.append(row)
    return result


def vcf_votes(inputs, changes):
    import pysam
    result = []
    with ExitStack() as stack:
        sources = {s: stack.enter_context(pysam.VariantFile(str(inputs / f'family.{s.lower()}.vcf.gz')))
                   for s in ('DV', 'HC')}
        for change in changes:
            pos = int(change['old_marker'])
            for source, vcf in sources.items():
                for rec in vcf.fetch(change['chrom'], pos - 1, pos):
                    sample = rec.samples[SAMPLES[change['carrier']]]
                    result.append({'chrom': change['chrom'], 'candidate_pos': change['pos'],
                                   'marker': pos, 'carrier': change['carrier'], 'source': source,
                                   'record_pos': rec.pos, 'ref': rec.ref, 'alts': ','.join(rec.alts or ()),
                                   'gt': '/'.join('.' if i is None else str(i) for i in sample['GT']),
                                   'ad': ','.join('.' if i is None else str(i) for i in (sample.get('AD') or ())),
                                   'gq': sample.get('GQ') if sample.get('GQ') is not None else '.'})
    return result


def check_votes(path, altered):
    # All 19 displaced markers in these eight blocks have one biallelic 0/1
    # record from each source. Reconstruct their quality failures from GT/AD/GQ.
    votes = defaultdict(dict)
    for row in rows(path):
        marker = row['chrom'], row['candidate_pos'], row['marker'], row['carrier']
        source = row['source']
        if row['record_pos'] != row['marker'] or row['gt'] not in ('0/1', '1/0') or source in votes[marker]:
            raise ValueError(f'Unexpected overlapping genotype at {marker}')
        ref, alt = map(int, row['ad'].split(','))
        failures = set()
        if ref + alt < 20:
            failures.add(source + '.low_depth')
        if not 0.35 <= alt / (ref + alt) <= 0.65:
            failures.add(source + '.allele_balance')
        if row['gq'] != '.' and int(row['gq']) < 20:
            failures.add(source + '.low_gq')
        votes[marker][source] = failures
    if len(votes) != len(altered):
        raise ValueError('Missing or extra displaced marker genotypes')
    for row in altered:
        marker = row['chrom'], str(row['pos']), row['old_marker'], row['carrier']
        by_source = votes[marker]
        if set(by_source) != {'HC', 'DV'} or set.union(*by_source.values()) != set(row['old_marker_veto'].split(',')):
            raise ValueError(f'Raw genotype qualities disagree with recorded vetoes at {marker}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--regional-run', type=Path, help='Completed run_marker_regions.py default output')
    parser.add_argument('--inputs', type=Path, help='Edited regional joint VCFs and indices')
    parser.add_argument('--bam-dir', type=Path, help='Original unedited trio BAM directory')
    parser.add_argument('--output', type=Path, default=HERE)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    out = args.output
    current = by_site(REGIONS / 'marker_veto_default/evidence.tsv.gz')
    annotations_file = out / 'regional_annotations.tsv.gz'
    if not args.check:
        if any(p is None for p in (args.inputs, args.bam_dir, args.regional_run)):
            parser.error('Supply --inputs, --bam-dir and --regional-run to regenerate the audit')
        archived = json.loads((REGIONS / 'marker_veto_default/manifest.json').read_text())
        run = json.loads((args.regional_run / 'manifest.json').read_text())
        if run['profile'] != 'default' or run['classifier_overrides']:
            raise ValueError('Expected a default regional run')
        for field in ('input_sha256', 'reference_sha256', 'reference_fai_sha256', 'sample_ids'):
            if archived[field] != run[field]:
                raise ValueError(f'Regional inputs differ from 6a171b8: {field}')
        if sha(CALLER) != run['classifier_sha256'] or sha(args.regional_run / 'evidence.tsv.gz') != run['result_sha256']['evidence.tsv.gz']:
            raise ValueError('Regional caller or evidence checksum mismatch')
        for name in ('family.dv.vcf.gz', 'family.hc.vcf.gz'):
            for suffix in ('', '.tbi'):
                if sha(args.inputs / (name + suffix)) != run['input_sha256'][name + suffix]:
                    raise ValueError(f'Unexpected input for marker votes: {name}{suffix}')
        out.mkdir(parents=True, exist_ok=True)
        write(annotations_file, regional_annotations(args.regional_run, current))
    annotations = by_site(annotations_file)
    if annotations.keys() != current.keys():
        raise ValueError('Missing or extra annotated regional alleles')
    altered, bins = changes(current, annotations)
    if args.check:
        manifest = json.loads((out / 'manifest.json').read_text())
        for filename, expected in manifest['files_sha256'].items():
            if sha(out / filename) != expected:
                raise ValueError(f'Unexpected checksum for {filename}')
        for path, table in [('carrier_marker_changes.tsv', altered), ('by_target_vaf.tsv', bins)]:
            if rows(out / path) != [{k: str(v) for k, v in r.items()} for r in table]:
                raise ValueError(f'{path} differs from regional truth and marker annotations')
        check_votes(out / 'marker_genotypes.tsv', altered)
        passing = {s: r for s, r in by_site(GENOME).items() if r['tier'] == 'PASS' and r['classification'] in CLASS.values()}
        measured = by_site(out / 'shortlist_mapq.tsv')
        if passing.keys() != measured.keys():
            raise ValueError('Unexpected shortlist alleles')
        for site, row in measured.items():
            role = row['carrier']
            archive = passing[site]
            if (archive['classification'] != CLASS[role] or row['carrier_ref'] != archive[role + '_ref']
                    or row['carrier_alt'] != archive[role + '_alt']
                    or float(row['carrier_alt_mapq']) != float(archive[role + '_alt_mapq'])
                    or not 0 <= int(row['carrier_alt_at_mapq50']) <= int(row['carrier_alt'])):
                raise ValueError(f'Unexpected carrier fragment evidence at {site}')
    else:
        write(out / 'carrier_marker_changes.tsv', altered)
        write(out / 'by_target_vaf.tsv', bins)
        write(out / 'marker_genotypes.tsv', vcf_votes(args.inputs, altered))
        write(out / 'shortlist_mapq.tsv', measure_shortlist(args.bam_dir))
        files = ('regional_annotations.tsv.gz', 'carrier_marker_changes.tsv', 'by_target_vaf.tsv',
                 'marker_genotypes.tsv', 'shortlist_mapq.tsv')
        manifest = {'caller_sha256': sha(CALLER), 'regional_run_evidence_sha256': run['result_sha256']['evidence.tsv.gz'],
                    'files_sha256': {f: sha(out / f) for f in files}}
        (out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(f'{len(annotations)} regional alleles, {len(altered)} transmitted alleles with changed markers, '
          f'{sum(row["pass_to_review"] for row in bins)} correct-parent PASS to REVIEW.')

if __name__ == '__main__':
    main()
