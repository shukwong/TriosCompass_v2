"""Verify genome VCF overlaps, PASS transitions and phase changes from complete trio evidence."""
import argparse
import csv
import gzip
import io
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / 'audit'))
from audit import pass_calls
from compare_evidence import compare


def role_calls(vcf):
    calls = {'child': set(), 'father': set(), 'mother': set()}
    labels = {'child_mosaic': 'child', 'paternal_mosaic': 'father', 'maternal_mosaic': 'mother'}
    for allele, label, _ in pass_calls(vcf):
        sites = calls[labels[label]]
        if allele in sites:
            raise ValueError(f'Duplicate {label} PASS allele {allele}')
        sites.add(allele)
    return calls


def overlap(before, after):
    return {'before': len(before), 'after': len(after), 'kept': len(before & after),
            'gained': len(after - before), 'lost': len(before - after)}


def chr15(sites):
    return {s for s in sites if s[0] == 'chr15' and 20_000_000 <= int(s[1]) - 1 < 24_000_000}


def check_json(path, data, check):
    if check:
        if json.loads(path.read_text()) != data:
            raise ValueError(f'{path.name} disagrees with the source evidence')
    else:
        path.write_text(json.dumps(data, indent=2) + '\n')


def check_table(path, table, check):
    data = table.getvalue().encode('utf-8')
    if check:
        with gzip.open(path, 'rb') as handle:
            if handle.read() != data:
                raise ValueError(f'{path.name} disagrees with the source evidence')
    else:
        path.write_bytes(gzip.compress(data, mtime=0))


def detailed_comparisons(destination, check):
    genome = HERE / 'genome'
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(['bash', str(genome / 'history/restore.sh'), tmp], check=True)
        reviewed = Path(tmp) / 'fda649c.tsv'
        comparisons = [
            ('original', '74c5a93', Path(tmp) / '74c5a93.tsv', 'fda649c', reviewed),
            ('fda649c', 'fda649c', reviewed, 'followup_default', genome / 'followup_default/GIAB.evidence.tsv.gz')
        ]
        for suffix, old_label, before, new_label, after in comparisons:
            folder = destination / new_label
            if not check:
                folder.mkdir(parents=True, exist_ok=True)
            pass_data, phase_data = io.StringIO(), io.StringIO()
            writers = [csv.writer(buf, delimiter='\t', lineterminator='\n') for buf in (pass_data, phase_data)]
            summary = compare(before, after, old_label, new_label, *writers)
            check_table(folder / f'changed_pass_from_{suffix}.tsv.gz', pass_data, check)
            check_table(folder / f'changed_phase_from_{suffix}.tsv.gz', phase_data, check)
            check_json(folder / f'comparison_from_{suffix}.json', summary, check)
            n = summary['totals']['shared_rows_with_any_phase_change']
            print(f'{old_label} to {new_label}: {n:,} alleles changed phase.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--check', action='store_true', help='Verify all packaged genome comparisons')
    mode.add_argument('--output', type=Path, help='Regenerate comparisons in this directory')
    args = parser.parse_args()
    paths = [('74c5a93', BENCH / 'callset/GIAB.vcf.gz'),
             ('fda649c', HERE / 'genome/fda649c/GIAB.vcf.gz'),
             ('followup_default', HERE / 'genome/followup_default/GIAB.vcf.gz')]
    calls = {version: role_calls(path) for version, path in paths}
    comparisons = []
    for old_name, new_name in [('74c5a93', 'fda649c'), ('fda649c', 'followup_default'), ('74c5a93', 'followup_default')]:
        old, new = calls[old_name], calls[new_name]
        comparisons.append({'before': old_name, 'after': new_name,
                            'autosomes': {r: overlap(old[r],new[r]) for r in old},
                            'chr15_20_24Mb': {r: overlap(chr15(old[r]),chr15(new[r])) for r in old}})
    if args.check or args.output:
        destination = HERE / 'genome' if args.check else args.output
        if args.output:
            destination.mkdir(parents=True, exist_ok=True)
        check_json(destination / 'pairwise.json', comparisons, args.check)
        detailed_comparisons(destination, args.check)
        if args.check:
            print('Verified paired PASS, detailed allele transitions and genome-wide phase changes.')
    else:
        print(json.dumps(comparisons, indent=2))


if __name__ == '__main__':
    main()
