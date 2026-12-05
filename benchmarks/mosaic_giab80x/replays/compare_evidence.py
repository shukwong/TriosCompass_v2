"""Compare sorted autosomal candidate evidence, including alleles omitted from the VCF."""
import csv
import gzip
from collections import Counter
from contextlib import ExitStack


ROLES = ('child', 'father', 'mother')
PARENTS = {'paternal_mosaic': 'father', 'maternal_mosaic': 'mother'}
LOC = ('chrom', 'pos', 'ref', 'alt')
PHASE = tuple(f'{role}_phase' for role in ROLES)
METRICS = tuple(
    f'{role}_{field}' for role in ROLES
    for field in ('dp', 'ref', 'alt', 'other', 'vaf', 'alt_forward', 'alt_reverse',
                  'alt_end', 'alt_mapq', 'alt_bq', 'alt_noisy')
)


def open_text(path):
    return gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()


def ordered_rows(handle):
    previous = None
    for row in csv.DictReader(handle, delimiter='\t'):
        key = (int(row['chrom'].removeprefix('chr')), int(row['pos']), row['ref'], row['alt'])
        if previous is not None and key <= previous:
            raise ValueError(f'Duplicate or unordered autosomal allele {key}')
        previous = key
        yield key, row


def joined(before, after):
    streams = [iter(before), iter(after)]
    items = [next(stream, None) for stream in streams]
    while any(items):
        key = min(item[0] for item in items if item is not None)
        pair = [item[1] if item and item[0] == key else None for item in items]
        for i, row in enumerate(pair):
            if row is not None:
                items[i] = next(streams[i], None)
        yield key, pair[0], pair[1]


def fields(old, new, names):
    return [row[name] if row is not None else '.' for name in names for row in (old, new)]


def compare(before_path, after_path, old_label, new_label, changed_pass, changed_phase):
    counts, totals, transitions, phases, parental = (Counter() for _ in range(5))
    changed_pass.writerow([*LOC, 'old_class', 'old_tier', 'new_class', 'new_tier',
                           'old_reason', 'new_reason',
                           *(f'{tag}_{k}' for k in PHASE for tag in ('old', 'new')),
                           'all_nonphase_metrics_equal'])
    changed_phase.writerow([*LOC, *(f'{tag}_{k}' for k in PHASE for tag in ('old', 'new'))])
    with ExitStack() as stack:
        before, after = [ordered_rows(stack.enter_context(open_text(p))) for p in (before_path, after_path)]
        for key, old, new in joined(before, after):
            locus = tuple((old or new)[k] for k in LOC)
            if old and new:
                counts['shared'] += 1
                changed = [role for role in ROLES if old[f'{role}_phase'] != new[f'{role}_phase']]
                totals['shared_rows_with_any_phase_change'] += bool(changed)
                if changed:
                    changed_phase.writerow([*locus, *fields(old, new, PHASE)])
                    for role in changed:
                        col = f'{role}_phase'
                        phases[f'{role}/{old[col]}/{new[col]}'] += 1
            else:
                counts['only_before' if old else 'only_after'] += 1

            p1, p2 = [r['classification'] if r and r['tier'] == 'PASS' else None for r in (old, new)]
            if not (p1 or p2):
                continue
            region = 'chr15_20_24Mb' if key[0] == 15 and 20_000_000 <= key[1] - 1 < 24_000_000 else 'elsewhere'
            for version, label in [('before', p1), ('after', p2)]:
                if label:
                    totals[f'all_PASS.{version}.{label}'] += 1
            if p1 == p2:
                transitions[f'retained.{p1}.{region}'] += 1
                continue
            equal = all(old[k] == new[k] for k in METRICS) if old and new else None
            old_class = [old[k] if old else '.' for k in ('classification', 'tier')]
            new_class = [new[k] if new else '.' for k in ('classification', 'tier')]
            changed_pass.writerow([*locus, *old_class, *new_class, *fields(old, new, ('reason', *PHASE)),
                                   '.' if equal is None else int(equal)])
            for change, label, other in [('lost', p1, new), ('gained', p2, old)]:
                if label is None:
                    continue
                other_call = f"{other['classification']}/{other['tier']}" if other else 'not_nominated'
                transitions[f'{change}.{label}.{region}'] += 1
                transitions[f'{change}.{label}.other={other_call}'] += 1
                if label in PARENTS and old and new:
                    col = f'{PARENTS[label]}_phase'
                    parental[change, label, old[col], new[col], equal] += 1
    return {
        'from': old_label, 'to': new_label, 'candidate_overlap': dict(counts), 'totals': dict(totals),
        'pass_transitions': dict(sorted(transitions.items())),
        'phase_changes_on_shared_alleles': dict(sorted(phases.items())),
        'assigning_parent_phase_on_changed_parental_PASS': [
            dict(change=change, classification=label, old=old, new=new, all_nonphase_metrics_equal=equal, n=n)
            for (change, label, old, new, equal), n in sorted(parental.items())
        ]
    }
