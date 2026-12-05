"""Summarize the optional mosaic PASS profile from default-tier trio evidence (one run)."""
import argparse
import csv
import gzip
import json
import math
from collections import Counter
from pathlib import Path


ROLES = ('child', 'father', 'mother')
CARRIER = {'child_mosaic': 'child', 'paternal_mosaic': 'father', 'maternal_mosaic': 'mother'}
CHILD_RULES = ('default_pass', 'five_alt', 'zero_parent_alt', 'profile_pass')
PARENT_RULES = ('default_pass', 'phase', 'depth', 'z', 'phase_and_depth', 'profile_pass', 'depth_and_z5')
PARENT_PROFILES = ('default_pass', 'profile_pass', 'depth_and_z5')
# GRCh38 primary assembly, NCBI Gene IGK/IGH/IGL, 1-based inclusive.
IG_LOCI = {'IGK': ('2', 88857361, 90235368), 'IGH': ('14', 105586437, 106879844),
           'IGL': ('22', 22026076, 22922913)}
HERE = Path(__file__).resolve().parent


def rows(paths):
    for path in paths:
        opener = gzip.open if path.suffix == '.gz' else open
        with opener(path, 'rt', newline='') as stream:
            yield from csv.DictReader(stream, delimiter='\t')


def key(row):
    return tuple(row[field] for field in ('chrom', 'pos', 'ref', 'alt'))


def pass_rules(row, role, limits, rho):
    if role == 'child':
        five = int(row['child_alt']) >= 5
        zero_parent = int(row['father_alt']) == 0 and int(row['mother_alt']) == 0
        return dict(default_pass=True, five_alt=five, zero_parent_alt=zero_parent, profile_pass=five and zero_parent)
    depth, alt = int(row[role + '_dp']), int(row[role + '_alt'])
    z = (depth / 2 - alt) / math.sqrt(depth / 4 * (1 + (depth - 1) * rho))
    phase = row[role + '_phase'] == 'partial_haplotype'
    depth_ok = depth <= limits[role]
    return dict(default_pass=True, phase=phase, depth=depth_ok, z=z >= 3,
                phase_and_depth=phase and depth_ok, profile_pass=phase and depth_ok and z >= 3,
                depth_and_z5=depth_ok and z >= 5)


def add_phase(counts, row, role):
    counts['alleles'] += 1
    phase = row[role + '_phase']
    if phase not in ('partial_haplotype', 'complete_haplotype', 'uninformative'):
        raise ValueError(f'Unknown phase value {phase} at {key(row)}')
    counts[phase] += 1
    marker = row.get(role + '_marker_pos')
    if marker is not None:
        counts['marker_recorded'] += 1
        if marker != '.':
            if not marker.isdecimal() or int(marker) < 1:
                raise ValueError(f'Invalid marker position at {key(row)}')
            counts['has_marker'] += 1


def phase_summary(counts):
    n = counts['alleles']
    known = n == counts['marker_recorded']
    informative = counts['partial_haplotype'] + counts['complete_haplotype']
    return dict(alleles=n, eligible_marker=counts['has_marker'] if known else None,
                eligible_marker_fraction=counts['has_marker']/n if known and n else None,
                phase_informative=informative, phase_informative_fraction=informative/n if n else None,
                partial=counts['partial_haplotype'], complete=counts['complete_haplotype'])


def median_depth(histogram):
    # Each allele contributes one observation, including zero usable fragments.
    size = sum(histogram.values())
    middle = [(size - 1) // 2, size // 2]
    values = []
    cumulative = 0
    for depth, count in sorted(histogram.items()):
        cumulative += count
        while len(values) < 2 and middle[len(values)] < cumulative:
            values.append(depth)
        if len(values) == 2:
            return sum(values) / 2
    raise ValueError('No candidate depths')


def ig_locus(chrom, pos):
    for name, (contig, start, end) in IG_LOCI.items():
        if chrom.removeprefix('chr') == contig and start <= pos <= end:
            return name
    return None


def parental_context(calls):
    # Compare alleles across both parents within this profile, including different ALTs at the same position.
    ordered = sorted(calls)
    nearby = set()
    locus_counts = Counter()
    informative = 0
    for i, (chrom, pos, ref, alt, phase) in enumerate(ordered):
        if i and ordered[i - 1][0] == chrom and pos - ordered[i - 1][1] <= 150:
            nearby.update([i - 1, i])
        locus = ig_locus(chrom, pos)
        if locus:
            locus_counts[locus] += 1
        informative += phase != 'uninformative'
    return dict(parental_pass=len(calls), nearby_parental_pass_150bp=len(nearby),
                informative_carrier_phase=informative, ig_loci={locus:locus_counts[locus] for locus in IG_LOCI})


def child_calibration(directory, default_pass, strict_pass):
    truth_bins = {key(r): r['bin_orthogonal'] for r in rows([directory/'child_per_truth.tsv'])}
    truth = set(truth_bins)
    queries = {key(r): r for r in rows([directory/'child_queries.tsv.gz']) if r['tier'] == 'PASS'}
    if queries.keys() != default_pass:
        raise ValueError('Child scoring inputs and default evidence disagree on the PASS allele set')
    scored = {k for k, r in queries.items() if r['giab_region'] == r['coverage_callable'] == '1'
              and 5 * int(r['child_dp']) <= 100 * int(r['child_alt']) <= 30 * int(r['child_dp'])}
    results = {}
    for label, passed in (('default', default_pass), ('profile', strict_pass)):
        matched = len(scored & passed & truth)
        n = len(scored & passed)
        results[label] = dict(scored_calls=n, scored_matches=matched, scored_unmatched=n-matched,
                              precision=matched/n if n else None, truth_alleles=len(truth),
                              recovered_truth=len(passed & truth), recall=len(passed & truth)/len(truth) if truth else None)
        recall_bins = {}
        for vaf_bin in ('<5%', '5-<10%', '10-<20%', '20-30%', '>30%'):
            group = {site for site, band in truth_bins.items() if band == vaf_bin}
            hits = len(passed & group)
            recall_bins[vaf_bin] = dict(recovered_truth=hits, truth_alleles=len(group),
                                       recall=hits/len(group) if group else None)
        precision_bins = {}
        for vaf_bin in ('5-<10%', '10-<20%', '20-30%'):
            group = {site for site in scored & passed if queries[site]['observed_bin'] == vaf_bin}
            hits = len(truth & group)
            precision_bins[vaf_bin] = dict(scored_matches=hits, scored_calls=len(group),
                                          scored_unmatched=len(group)-hits, precision=hits/len(group) if group else None)
        if sum(r['truth_alleles'] for r in recall_bins.values()) != len(truth) or sum(
                r['scored_calls'] for r in precision_bins.values()) != n:
            raise ValueError('Unexpected reference or observed child VAF bin')
        results[label]['recall_by_orthogonal_vaf'] = recall_bins
        results[label]['precision_by_observed_vaf'] = precision_bins
    return results


def spike_calibration(truth, correct, background, controls):
    denominators = Counter((r['source_parent'], r['target_vaf']) for r in truth.values()
                           if r['scenario'].startswith('transmitted_'))
    groups = []
    for (role, target), n in sorted(denominators.items(), key=lambda item: (item[0][0], float(item[0][1]))):
        counts = correct[role, target]
        groups.append(dict(source_parent=role, target_vaf=float(target), n=n,
                           **{rule: counts[rule] for rule in PARENT_RULES},
                           pass_or_review=counts['pass_or_review']))
    return dict(correct_parent_by_target=groups,
                controls=sum(not r['scenario'].startswith('transmitted_') for r in truth.values()),
                controls_parental_pass=dict(controls), off_design_parental_pass=dict(background))


def summarize(args):
    medians = {'father': args.father_median, 'mother': args.mother_median}
    if not all(math.isfinite(d) and d > 0 for d in medians.values()) or not 0 <= args.rho < 1:
        raise ValueError('Expected positive finite parental depth medians and 0 <= rho < 1')
    limits = {role: depth * 1.5 for role, depth in medians.items()}
    counts = {scope: {r: Counter() for r in ROLES} for scope in ('all', 'chr15_20_24Mb')}
    phases = {scope: {r: Counter() for r in roles} for scope, roles in (
        ('all_candidates', ROLES), ('all_parental_pass', ROLES), ('assigned_parent_pass', ('father','mother')))}
    spike_truth = {key(r):r for r in rows([args.spike_truth])} if args.spike_truth else {}
    correct = { (r['source_parent'], r['target_vaf']):Counter() for r in spike_truth.values()
                if r['scenario'].startswith('transmitted_')}
    controls = Counter({rule:0 for rule in PARENT_RULES})
    background = controls.copy()
    actual = iter(rows(args.profile_evidence)) if args.profile_evidence else None
    matched_calls = 0
    child_default, child_strict = set(), set()
    parent_pass_sites = {rule: [] for rule in PARENT_PROFILES}
    child_ig = Counter()
    depth_hist = {r: Counter() for r in medians}
    total = 0
    for row in rows(args.evidence):
        total += 1
        role, tier = CARRIER.get(row['classification']), row['tier']
        for r in ROLES:
            add_phase(phases['all_candidates'][r], row, r)
        for r in medians:
            depth_hist[r][int(row[r + '_dp'])] += 1
        site = key(row)
        design = spike_truth.get(site)
        parental = role in ('father','mother')
        true_parent = design is not None and design['scenario'].startswith('transmitted_') and design['source_parent'] == role
        if true_parent and tier in ('PASS', 'REVIEW'):
            correct[role, design['target_vaf']]['pass_or_review'] += 1
        if tier == 'PASS':
            if role is None:
                raise ValueError(f'Unexpected PASS class at {site}')
            rules = pass_rules(row, role, limits, args.rho)
            counts['all'][role].update(rules)
            if row['chrom'].removeprefix('chr') == '15' and 20_000_000 < int(row['pos']) <= 24_000_000:
                counts['chr15_20_24Mb'][role].update(rules)
            if role == 'child':
                locus = ig_locus(row['chrom'], int(row['pos']))
                if locus:
                    child_ig[locus] += 1
            if parental:
                for rule in PARENT_PROFILES:
                    if rules[rule]:
                        parent_pass_sites[rule].append((row['chrom'], int(row['pos']), row['ref'], row['alt'],
                                                        row[role + '_phase']))
                for r in ROLES:
                    add_phase(phases['all_parental_pass'][r], row, r)
                add_phase(phases['assigned_parent_pass'][role], row, role)
                if args.spike_truth:
                    if true_parent:
                        correct[role, design['target_vaf']].update(rules)
                    elif design is None:
                        background.update(rules)
                    elif not design['scenario'].startswith('transmitted_'):
                        controls.update(rules)
            if role == 'child' and args.child_score:
                child_default.add(site)
                if rules['profile_pass']:
                    child_strict.add(site)
            if not rules['profile_pass']:
                tier = 'REVIEW'
        if actual is not None:
            other = next(actual, None)
            if other is None or key(other) != site or other['classification'] != row['classification'] or other['tier'] != tier:
                raise ValueError(f'Actual profile evidence disagrees in allele, class, tier or order at {site}')
            matched_calls += 1
    if not total or (actual is not None and next(actual, None) is not None):
        raise ValueError('Empty default evidence or unmatched profile rows')
    result = dict(label=args.label, candidates=total,
                  settings=dict(min_child_alt=5, max_parental_alt=0, require_parent_phase=True,
                                het_rho=args.rho, min_parent_balance_z=3, max_parent_depth_ratio=1.5,
                                parent_median_depth=medians, parent_max_depth=limits),
                  pass_by_role={scope:{r:{rule:c[rule] for rule in (CHILD_RULES if r=='child' else PARENT_RULES)}
                                       for r,c in summary.items()} for scope,summary in counts.items()},
                  phase_coverage={scope:{r:phase_summary(c) for r,c in summary.items()} for scope,summary in phases.items()},
                  verified_against_actual_profile=matched_calls if actual is not None else None)
    result['depth_and_z5_settings'] = dict(require_parent_phase=False, min_parent_balance_z=5,
                                           max_parent_depth_ratio=1.5, het_rho=args.rho)
    result['parental_pass_context'] = {rule: parental_context(sites) for rule, sites in parent_pass_sites.items()}
    result['default_child_pass_ig_loci'] = {locus: child_ig[locus] for locus in IG_LOCI}
    result['candidate_parental_depth'] = {}
    for r, histogram in depth_hist.items():
        fragment_median = median_depth(histogram)
        result['candidate_parental_depth'][r] = dict(usable_fragment_median=fragment_median,
            coverage_qc_read_median=medians[r], max_usable_fragments=math.floor(limits[r]),
            max_to_usable_median=limits[r] / fragment_median if fragment_median else None)
    if args.child_score:
        result['child_calibration'] = child_calibration(args.child_score, child_default, child_strict)
    if args.spike_truth:
        result['spike_calibration'] = spike_calibration(spike_truth, correct, background, controls)
    return result


def check_packaged():
    genome = HERE / 'genome/followup_default'
    regions = HERE / 'regions'
    settings = dict(father_median=77.187672, mother_median=76.582828, rho=0.005)
    for directory, inputs in (
        (genome, dict(label='followup_genome', evidence=[genome/'GIAB.evidence.tsv.gz'],
                      child_score=genome/'child', spike_truth=None, profile_evidence=None)),
        (regions, dict(label='followup_regional', evidence=[regions/'followup_default/evidence.tsv.gz'],
                       child_score=None, spike_truth=HERE.parent/'parental/truth.tsv',
                       profile_evidence=[regions/'followup_strict/evidence.tsv.gz'])),
    ):
        expected = json.loads((directory / 'profile.json').read_text())
        if summarize(argparse.Namespace(**settings, **inputs)) != expected:
            raise ValueError(f'{directory.name}/profile.json differs from the archived evidence')
    print('Reproduced genome and regional profiles, including parental PASS by target VAF.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check-packaged', action='store_true', help='Recompute and check both packaged profile JSON files')
    mode.add_argument('--evidence', type=Path, nargs='+', help='Default evidence TSVs, optionally gzip-compressed')
    parser.add_argument('--label')
    parser.add_argument('--father-median', type=float, help='Autosomal median read depth from sample QC')
    parser.add_argument('--mother-median', type=float, help='Autosomal median read depth from sample QC')
    parser.add_argument('--rho', type=float, default=0.005)
    parser.add_argument('--child-score', type=Path, help='Genome-wide score_child.py output for this run')
    parser.add_argument('--spike-truth', type=Path, help='Regional truth.tsv with targets and controls')
    parser.add_argument('--profile-evidence', type=Path, nargs='+', help='Actual strict-profile evidence TSVs, in the same order as --evidence')
    parser.add_argument('--output', type=Path, help='Write JSON to this file (defaults to stdout)')
    args = parser.parse_args()
    if args.check_packaged:
        check_packaged()
        return
    if args.label is None or args.father_median is None or args.mother_median is None:
        parser.error('--evidence requires --label, --father-median and --mother-median')
    text = json.dumps(summarize(args), indent=2, allow_nan=False) + '\n'
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end='')


if __name__ == '__main__':
    main()
