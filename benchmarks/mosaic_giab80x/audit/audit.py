"""Retrospective filters on the published 80× callset, using only packaged inputs."""
import argparse
import csv
import gzip
import json
import math
import sys
from collections import Counter
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
PARENTS = {"paternal_mosaic": "father", "maternal_mosaic": "mother"}
SAMPLES = ["HG002_NA24385_son", "HG003_NA24149_father", "HG004_NA24143_mother"]


def table(relative):
    path = BENCH / relative
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def key(row):
    return tuple(row[col] for col in ("chrom", "pos", "ref", "alt"))


def balance_z(depth, alt):
    # Historical classifier's beta-binomial variance at a heterozygote with rho=0.005.
    return (depth / 2 - alt) / math.sqrt(depth * 0.25 * (1 + (depth - 1) * 0.005))


def pass_calls():
    """The archived VCF is biallelic. Use integer fragment counts to avoid rounded AF."""
    with gzip.open(BENCH / "callset/GIAB.vcf.gz", "rt") as stream:
        for line in stream:
            if line.startswith("#CHROM"):
                if line.rstrip().split("\t")[9:] != SAMPLES:
                    raise ValueError("Unexpected VCF sample order")
                break
        for line in stream:
            chrom, pos, _, ref, alt, _, tier, info, fmt, *samples = line.rstrip().split("\t")
            if tier != "PASS":
                continue
            classification = dict(x.split("=", 1) for x in info.split(";"))["CLASS"]
            counts = []
            for sample in samples:
                fields = dict(zip(fmt.split(":"), sample.split(":")))
                _, alt_count = fields["AD"].split(",")
                counts.append((int(fields["DP"]), int(alt_count)))
            yield (chrom, pos, ref, alt), classification, counts


def audit_child(children):
    truth = {key(row) for row in table("child/child_per_truth.tsv")}
    queries = {key(row): row for row in table("child/child_queries.tsv.gz") if row["tier"] == "PASS"}
    if queries.keys() != children.keys():
        raise ValueError("Exact child PASS allele keys differ between VCF and scored queries")
    scored = set()
    inside = set()
    for site, row in queries.items():
        counts = children[site][0]
        if counts != (int(row["child_dp"]), int(row["child_alt"])):
            raise ValueError(f"Child VCF counts differ from scored table at {site}")
        if row["giab_region"] == "1":
            inside.add(site)
            dp, alt = counts
            if row["coverage_callable"] == "1" and 5 * dp <= 100 * alt <= 30 * dp:
                scored.add(site)
    rules = [(4, False), (5, False), (4, True), (5, True), (6, True)]
    thresholds = []
    for min_alt, zero_parental_alt in rules:
        kept = {site for site, (child, father, mother) in children.items()
                if child[1] >= min_alt and (not zero_parental_alt or father[1] + mother[1] == 0)}
        evaluated = kept & scored
        thresholds.append(dict(min_child_alt=min_alt, require_zero_parental_alt=zero_parental_alt,
                               scored_matches=len(evaluated & truth), scored_unmatched=len(evaluated - truth),
                               pass_truth=len(kept & truth), all_truth=len(truth), genome_wide_pass=len(kept)))
    low = {s for s in inside if 100 * children[s][0][1] < 5 * children[s][0][0]}
    one_parent = {s for s, (_, f, m) in children.items() if f[1] + m[1] == 1}
    # In this callset a child PASS inside either region mask is inside both.
    callable_sites = {s for s, row in queries.items() if row['coverage_callable'] == '1'}
    summary = json.loads((BENCH / 'child/child_score_summary.json').read_text())
    bp_inside = summary['GIAB_callable_intersection_bp']
    bp_outside = summary['coverage_callable_bp'] - bp_inside
    density_ratio = (len(callable_sites - inside) / bp_outside) / (len(callable_sites & inside) / bp_inside)
    support_inside = {}
    for n in (4, 5):
        equal = {s for s in inside if children[s][0][1] == n}
        support_inside[str(n)] = dict(truth=len(equal & truth), unmatched=len(equal - truth))
    return dict(genome_wide_pass=len(children), inside_giab=len(inside), outside_giab=len(children)-len(inside),
                inside_giab_below_5pct=len(low), below_5pct_exactly_four_alt=sum(children[s][0][1] == 4 for s in low),
                genome_wide_exactly_four_alt=sum(c[0][1] == 4 for c in children.values()),
                inside_giab_by_exact_child_alt=support_inside,
                callable_bp_inside_giab=bp_inside, callable_bp_outside_giab=bp_outside,
                callable_pass_density_outside_over_inside=round(density_ratio, 2),
                one_parent_alt_scored_matches=len(one_parent & scored & truth),
                one_parent_alt_scored_unmatched=len((one_parent & scored) - truth), thresholds=thresholds)


def audit_parents(parents):
    bins = {name: [] for name in ('z_lt3', 'z_3_to_lt4', 'z_ge4')}
    vafs = []
    roles = Counter()
    for (chrom, pos, _, _), role, depth, alt in parents:
        z = balance_z(depth, alt)
        name = 'z_lt3' if z < 3 else ('z_3_to_lt4' if z < 4 else 'z_ge4')
        bins[name].append((depth, alt/depth, chrom == 'chr15' and 20000000 <= int(pos) - 1 < 24000000))
        roles[role] += 1
        vafs.append(alt/depth)
    inside = sum(int(row['count']) for row in table('child/genome_wide_burdens.tsv')
                 if row['scope'] == 'GIAB_BED' and row['tier'] == 'PASS' and row['classification'] in PARENTS)
    bands = {name: dict(n=len(calls), median_parent_depth=median(x[0] for x in calls),
                        median_parent_vaf=round(median(x[1] for x in calls), 4),
                        parent_depth_above_115=sum(x[0] > 115 for x in calls),
                        chr15_20_to_24_Mb=sum(x[2] for x in calls)) for name, calls in bins.items()}
    return dict(genome_wide_pass=len(parents), by_parent=roles, inside_giab=inside,
                outside_giab=len(parents)-inside, median_parent_vaf=round(median(vafs), 4),
                parent_vaf_below_10pct=sum(v < 0.1 for v in vafs), balance_groups=bands)


def extract_phase(directory):
    """Export the archived carrier phase for every correctly assigned spike-in PASS."""
    positives = {key(r): r['source_parent'] for r in table('parental/per_site.tsv') if r['outcome'] == 'correct_pass'}
    phases = {}
    for path in directory.glob('*.tsv.gz'):
        with gzip.open(path, 'rt') as stream:
            for r in csv.DictReader(stream, delimiter='\t'):
                site = key(r)
                if site in positives:
                    role = positives[site]
                    if site in phases or r['tier'] != 'PASS' or PARENTS.get(r['classification']) != role:
                        raise ValueError(f'Inconsistent spike-in evidence at {site}')
                    phases[site] = r[role + '_phase']
    if phases.keys() != positives.keys():
        raise ValueError('Spike-in classification evidence is incomplete for the archived PASS set')
    writer = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    writer.writerow(['chrom', 'pos', 'ref', 'alt', 'carrier_phase'])
    for site in positives:
        writer.writerow([*site, phases[site]])


def audit_spikes():
    rows = list(table('parental/per_site.tsv'))
    phases = {key(r): r['carrier_phase'] for r in table('audit/spike_pass_phase.tsv')}
    if phases.keys() != {key(r) for r in rows if r['outcome'] == 'correct_pass'}:
        raise ValueError('Phase table and spike-in PASS outcomes disagree')
    groups = []
    for target in (0.02, 0.05, 0.1, 0.2, 0.35):
        sites = [r for r in rows if r['scenario'].startswith('transmitted_') and float(r['target_vaf']) == target]
        passed = [r for r in sites if r['outcome'] == 'correct_pass']
        zs = [balance_z(int(r[r['source_parent']+'_dp']), int(r[r['source_parent']+'_alt'])) for r in passed]
        partial = [phases[key(r)] == 'partial_haplotype' for r in passed]
        if any(z < 3 and not ph for z, ph in zip(zs, partial)):
            raise ValueError('Archived parental PASS below z=3 requires partial haplotype evidence')
        groups.append(dict(target=target, positives=len(sites), correct_pass=len(passed),
                           partial_phase=sum(partial),
                           correct_pass_z_ge4_or_phase=sum(z >= 4 or ph for z, ph in zip(zs, partial)),
                           correct_pass_z_ge5_or_phase=sum(z >= 5 or ph for z, ph in zip(zs, partial)),
                           absent_from_candidates=sum(r['outcome'] == 'not_discovered' for r in sites),
                           correct_pass_z_lt3=sum(z < 3 for z in zs), correct_pass_z_ge4=sum(z >= 4 for z in zs),
                           correct_pass_z_ge5=sum(z >= 5 for z in zs)))
    parent_rows = [r for r in rows if r['classification'] in PARENTS]
    off_design = {}
    region_calls = list(table('parental/all_region_calls.tsv'))
    for tier in ('PASS', 'REVIEW'):
        total = sum(int(r['n']) for r in region_calls if r['classification'] in PARENTS and r['tier'] == tier)
        off_design[tier] = total - sum(r['tier'] == tier for r in parent_rows)
    ordinary = [r for r in rows if r['scenario'] == 'ordinary_inherited']
    return dict(by_target_vaf=groups, ordinary_inherited_controls=len(ordinary),
                ordinary_inherited_not_discovered=sum(r['outcome']=='not_discovered' for r in ordinary),
                original_phase_preserved_lower_bound_z_ge4=sum(g['correct_pass_z_lt3'] + g['correct_pass_z_ge4'] for g in groups),
                original_phase_preserved_lower_bound_z_ge5=sum(g['correct_pass_z_lt3'] + g['correct_pass_z_ge5'] for g in groups),
                off_design_parental_calls=off_design)


def audit_external():
    submissions = {r['submission'] for r in table('external/comparison.tsv')}
    included = submissions - {'ITER_Mutect2', 'CMKC_DRAGEN'}
    unmatched = [r for r in table('external/allele_overlap.tsv') if r['GIAB_truth']=='0']
    corroborated = [r for r in unmatched if any(r[s]=='1' for s in included)]
    return dict(submissions=len(included), unmatched=len(unmatched), recovered_elsewhere=len(corroborated),
                known_germline_among_recovered=sum(r['known_HG002_germline_nontruth']=='1' for r in corroborated))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Compare fresh results to the published audit')
    parser.add_argument('--extract-spike-phase', type=Path, metavar='CLASSIFIED_DIR',
                        help='Instead export the supplemental phase TSV from original regional evidence')
    args = parser.parse_args()
    if args.extract_spike_phase:
        extract_phase(args.extract_spike_phase)
        return
    children = {}
    parents = []
    for site, cls, counts in pass_calls():
        if cls == 'child_mosaic':
            if site in children:
                raise ValueError(f'Duplicate child PASS at {site}')
            children[site] = counts
        elif cls in PARENTS:
            dp, alt = counts[1 if cls == 'paternal_mosaic' else 2]
            parents.append((site, PARENTS[cls], dp, alt))
    results = dict(child=audit_child(children), parental=audit_parents(parents),
                   spike_in=audit_spikes(), external=audit_external())
    if args.check:
        if results != json.loads((HERE/'results.json').read_text()):
            raise SystemExit('Retrospective counts differ from the packaged audit')
        print('Verified retrospective counts using the archived callset and benchmark tables.')
    else:
        print(json.dumps(results, indent=2))


if __name__ == '__main__':
    main()
