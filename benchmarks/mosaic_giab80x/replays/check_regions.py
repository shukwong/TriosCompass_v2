"""Reconcile the eight-region replay evidence with the 600 designed GIAB spike-in alleles."""
import csv
import gzip
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
PARENT = {'maternal_mosaic': 'mother', 'paternal_mosaic': 'father'}


def rows(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def alleles(data):
    keyed = {(r['chrom'], r['pos'], r['ref'], r['alt']): r for r in data}
    if len(keyed) != len(data):
        raise ValueError('Duplicate allele in regional evidence or scoring table')
    return keyed


def check_run(directory, truth):
    evidence = alleles(rows(directory / 'evidence.tsv.gz'))
    scored = alleles(rows(directory / 'per_site.tsv.gz'))
    if truth.keys() != scored.keys():
        raise ValueError(f'{directory.name}: scored sites do not match the spike-in design')
    positives = Counter()
    correct = Counter()
    for site, design in truth.items():
        call = evidence.get(site, {'classification': 'not_discovered', 'tier': 'NONE'})
        measured = scored[site]
        if (call['classification'], call['tier']) != (measured['classification'], measured['tier']):
            raise ValueError(f'{directory.name}: evidence and scoring disagree at {site}')
        if design['scenario'].startswith('transmitted_'):
            group = (design['source_parent'], float(design['target_vaf']))
            positives[group] += 1
            if PARENT.get(call['classification']) == group[0]:
                correct[group, call['tier']] += 1
    summary = rows(directory / 'by_target_vaf.tsv')
    if len(summary) != len(positives) or {(s['source_parent'], float(s['target_vaf'])) for s in summary} != positives.keys():
        raise ValueError('Missing or extra parent-by-VAF groups')
    for row in summary:
        group = (row['source_parent'], float(row['target_vaf']))
        wanted = (positives[group], correct[group, 'PASS'], correct[group, 'REVIEW'])
        if tuple(int(row[k]) for k in ('n', 'correct_pass', 'correct_review')) != wanted:
            raise ValueError(f'{directory.name}: VAF table and raw calls disagree at {group}')
    off_design = {(site, r['classification'], r['tier']) for site, r in evidence.items()
                  if site not in truth and r['classification'] in PARENT and r['tier'] in ('PASS', 'REVIEW')}
    background = Counter(x[2] for x in off_design)
    print(f'{directory.name}: {len(evidence)} candidates, {len(scored)} designed alleles, '
          f'{sum(correct[g,"PASS"] for g in positives)}/{sum(positives.values())} correct parental PASS. '
          f'Off-design parental calls: {background["PASS"]} PASS and {background["REVIEW"]} REVIEW.')
    return {k: (r['classification'], r['tier']) for k, r in scored.items()}, off_design


def main():
    truth = alleles(rows(BENCH / 'parental/truth.tsv'))
    base = HERE / 'regions'
    # The original allele-level scores and the per-VAF table already live in parental/.
    original = alleles(rows(BENCH / 'parental/per_site.tsv'))
    raw = alleles(rows(base / 'original.evidence.tsv.gz'))
    original_scores = {k:(r['classification'],r['tier']) for k,r in original.items()}
    for k in truth:
        expected = (raw[k]['classification'],raw[k]['tier']) if k in raw else ('not_discovered','NONE')
        if original_scores[k] != expected:
            raise ValueError(f'Original spike evidence and outcome disagree at {k}')
    background = {(k,r['classification'],r['tier']) for k,r in raw.items() if k not in truth and r['classification'] in PARENT and r['tier'] in ('PASS','REVIEW')}
    if Counter(tier for _,_,tier in background) != {'PASS': 2, 'REVIEW': 49}:
        raise ValueError('Original off-design parental calls disagree with the benchmark')
    reviewed_scores, reviewed_background = check_run(base / 'fda649c', truth)
    if reviewed_scores != original_scores or reviewed_background != background:
        raise ValueError('The fda649c replay changed designed outcomes or off-design parental alleles')
    for name, expected in [('followup_default', (279, 2, 50)), ('followup_strict', (50, 0, 52))]:
        scored, off_design = check_run(base / name, truth)
        parental = Counter()
        for site, (label, tier) in scored.items():
            design = truth[site]
            if design['scenario'].startswith('transmitted_'):
                if PARENT.get(label) == design['source_parent']:
                    parental[tier] += 1
            elif label in PARENT and tier in ('PASS', 'REVIEW'):
                raise ValueError(f'{name}: parental {tier} at designed control {site}')
        off_tiers = Counter(tier for _, _, tier in off_design)
        if (parental['PASS'], off_tiers['PASS'], off_tiers['REVIEW']) != expected or parental['PASS'] + parental['REVIEW'] != 412:
            raise ValueError(f'{name}: observed operating point differs from the reported result')


if __name__ == '__main__':
    main()
