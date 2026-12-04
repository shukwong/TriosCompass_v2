"""Compare PASS calls in the three deposited genome VCFs by exact allele and assigned role."""
import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
sys.path.insert(0, str(BENCH / 'audit'))
from audit import pass_calls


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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Verify the packaged comparison')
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
    if args.check:
        if comparisons != json.loads((HERE / 'genome/pairwise.json').read_text()):
            raise ValueError('PASS overlap disagrees with the deposited VCFs')
        print('Paired PASS gains and losses verified against all three genome VCFs.')
    else:
        print(json.dumps(comparisons, indent=2))


if __name__ == '__main__':
    main()
