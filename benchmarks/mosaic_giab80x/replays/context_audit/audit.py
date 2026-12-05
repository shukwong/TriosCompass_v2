"""Reproduce parental depth/MAPQ diagnostics from the pinned GIAB calls and local remeasurements."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import io
import json
from pathlib import Path
from statistics import median
import sys

from measure import ARCHIVE, PACKAGE, SAMPLES, WINDOWS, histogram_median, sha

ROOT = Path(__file__).resolve().parent
REGIONS = ROOT.parent / 'regions'
ROLE = {'paternal_mosaic': 'father', 'maternal_mosaic': 'mother'}


def rows(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', newline='') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def allele(r):
    return r['chrom'], int(r['pos']), r['ref'], r['alt']


def tsv(records):
    out = io.StringIO()
    writer = csv.DictWriter(out, next(iter(records)), delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(records)
    return out.getvalue()


def coverage(r, parent):
    other = 'father' if parent == 'mother' else 'mother'
    dp, child_dp, other_dp = [int(r[k+'_dp']) for k in (parent, 'child', other)]
    ratio = 2 * dp / (child_dp + other_dp)
    return dict(carrier_dp=dp, child_dp=child_dp, other_parent_dp=other_dp,
                carrier_to_relatives=round(ratio, 5), carrier_to_child=round(dp/child_dp, 5),
                carrier_to_other_parent=round(dp/other_dp, 5), alt_mapq=float(r[parent+'_alt_mapq']),
                relative_depth_flag=int(not 7*(child_dp+other_dp) <= 20*dp <= 14*(child_dp+other_dp)),
                mapq_flag=int(float(r[parent+'_alt_mapq']) < 50))


def count(counts, metrics):
    depth, mapq = metrics['relative_depth_flag'], metrics['mapq_flag']
    counts.update(dict(parental_pass=1, relative_depth=depth, low_alt_mapq=mapq,
                       overlap=int(depth and mapq), either=int(depth or mapq), retained=int(not (depth or mapq))))


def annotate_genome():
    counts = {p:Counter() for p in ('2610686_default','2610686_default_chr15_20_24Mb','6a171b8_z5')}
    fragment_depth = {role:Counter() for role in ('father','mother')}
    igl_calls = []
    chr15_ratios = []
    for r in rows(ARCHIVE/'GIAB.evidence.tsv.gz'):
        for role, hist in fragment_depth.items():
            hist[int(r[role+'_dp'])] += 1
        role = ROLE.get(r['classification'])
        if role == 'mother' and r['tier'] in ('PASS','REVIEW') and r['chrom'] == 'chr22' and 22_380_000 < int(r['pos']) <= 22_890_000:
            igl_calls.append(r)
        if role and r['tier'] == 'PASS':
            m = coverage(r, role)
            count(counts['2610686_default'], m)
            if r['chrom']=='chr15' and 20_000_000 < int(r['pos']) <= 24_000_000:
                count(counts['2610686_default_chr15_20_24Mb'], m)
                if role=='father':
                    chr15_ratios.append(m['carrier_to_relatives'])
    medians = {r:histogram_median(h) for r,h in fragment_depth.items()}
    neighborhood = {allele(r):r for r in rows(ROOT/'reads/neighborhoods.tsv')}
    shortlist = []
    for r in rows(PACKAGE/'evidence.tsv.gz'):
        role = ROLE.get(r['classification'])
        if not role or r['tier'] != 'PASS':
            continue
        k = allele(r)
        if neighborhood[k] != r:
            raise ValueError(f'Independent neighborhood and point remeasurement differ at {k}')
        neighbors = [(site,row) for site,row in neighborhood.items() if site != k and site[0] == k[0]
                     and abs(k[1]-site[1]) <= 150 and row['classification'] in ROLE and row['tier'] in ('PASS','REVIEW')]
        m = coverage(r, role)
        count(counts['6a171b8_z5'], m)
        shortlist.append(dict(chrom=k[0],pos=k[1],ref=k[2],alt=k[3], parent=role,carrier_alt=int(r[role+'_alt']),
                              **m, nearby_pass=int(any(n['tier']=='PASS' for _,n in neighbors)),
                              nearby_pass_or_review=int(bool(neighbors)),
                              nearby_same_parent=int(any(ROLE[n['classification']]==role for _,n in neighbors)),
                              parental_neighbors=','.join(f"{site[1]}:{site[2]}>{site[3]}:{ROLE[n['classification']]}:{n['tier']}"
                                                         for site,n in neighbors) or '.',
                              fragment_scale_pass=int(m['carrier_dp'] <= 1.5*medians[role])))
    if len(shortlist) != len({allele(r) for r in shortlist}):
        raise ValueError('Duplicate shortlist allele')
    return counts, medians, shortlist, igl_calls, chr15_ratios


def region_summary(medians):
    spikes = list(rows(ROOT.parents[1]/'parental/truth.tsv'))
    output, totals = [], {}
    for name in ('default','z5'):
        run = REGIONS/('marker_veto_'+name)
        calls = {allele(r):r for r in rows(run/'evidence.tsv.gz')}
        observed = {allele(r):r for r in rows(run/'per_site.tsv.gz')}
        if observed.keys() != {allele(r) for r in spikes}:
            raise ValueError('Regional scoring does not cover all designed alleles')
        total, bins = Counter(), defaultdict(Counter)
        for design in spikes:
            if not design['scenario'].startswith('transmitted_'):
                continue
            role = design['source_parent']
            bucket = bins[role, design['target_vaf']]
            bucket['designed'] += 1
            k = allele(design)
            r = calls.get(k)
            passed = r and r['tier'] == 'PASS' and ROLE.get(r['classification']) == role
            if bool(passed) != (observed[k]['outcome']=='correct_pass'):
                raise ValueError(f'Regional score and evidence disagree at {k}')
            if passed:
                m = coverage(r, role)
                count(total, m)
                count(bucket, m)
                bucket['fragment_scale_pass'] += int(m['carrier_dp'] <= 1.5 * medians[role])
        for (role, vaf), c in sorted(bins.items(), key=lambda x:(x[0][0],float(x[0][1]))):
            output.append(dict(profile=name,parent=role,target_vaf=vaf,designed=c['designed'],
                               correct_parent_pass=c['parental_pass'], depth_flag=c['relative_depth'],
                               mapq_flag=c['low_alt_mapq'], overlap=c['overlap'], either=c['either'],
                               retained=c['retained'], fragment_scale_pass=c['fragment_scale_pass']))
        totals['6a171b8_spike_'+name] = total
    return totals, output


def summarize():
    manifest = json.loads((ROOT/'reads/manifest.json').read_text())
    for name, digest in manifest['outputs'].items():
        if sha(ROOT/'reads'/name) != digest:
            raise ValueError(f'Measured read product differs from manifest: {name}')
    counts, medians, shortlist, igl, chr15_ratios = annotate_genome()
    regional, by_vaf = region_summary(medians)
    counts.update(regional)
    depth = [r for r in rows(ROOT/'reads/bam_depth.tsv') if r['scale']=='interval']
    proxy = list(rows(ROOT/'igl_transmission_proxies.tsv'))
    segments = []
    for label, chrom, start, stop in WINDOWS:
        d, = [r for r in depth if r['window']==label]
        if (d['chrom'],int(d['bed_start']),int(d['bed_end'])) != (chrom,start,stop):
            raise ValueError('Unexpected depth window')
        item = dict(window=label, chrom=chrom, bed_start=start, bed_end=stop,
                    median_read_depth={role:float(d[role+'_median']) for role in SAMPLES})
        if label.startswith('IGL'):
            group = [r for r in proxy if r['window']==label]
            if len({allele(r) for r in group}) != len(group) or any(not start < int(r['pos']) <= stop or r['chrom']!=chrom for r in group):
                raise ValueError('Unexpected informative site')
            item['child_het_father_ref_sites'] = len(group)
            item['pooled_fragments'] = {}
            for role in SAMPLES:
                alt = sum(int(r[role+'_alt']) for r in group)
                dp = sum(int(r[role+'_dp']) for r in group)
                item['pooled_fragments'][role] = dict(alt=alt, dp=dp, vaf=round(alt/dp,6) if dp else None)
            if label == 'IGL_block':
                bands = defaultdict(list)
                for row in group:
                    alt, dp = int(row['mother_alt']), int(row['mother_dp'])
                    if not dp:
                        band = 'no_depth'
                    elif 4 * alt < dp:
                        band = 'below_25pct'
                    elif 4 * alt > 3 * dp:
                        band = 'above_75pct'
                    else:
                        band = '25_to_75pct'
                    bands[band].append((alt, dp))
                item['maternal_alt_bands'] = {}
                for band in ('below_25pct','25_to_75pct','above_75pct','no_depth'):
                    observations = bands[band]
                    alts = sum(alt for alt, dp in observations)
                    total = sum(dp for alt, dp in observations)
                    item['maternal_alt_bands'][band] = dict(sites=len(observations), alt=alts, dp=total,
                                                            vaf=round(alts/total,6) if total else None)
        segments.append(item)
    low = [r for r in by_vaf if r['profile']=='z5' and float(r['target_vaf'])<=0.1]
    true_depths, pass_depths = defaultdict(list), defaultdict(list)
    for r in rows(REGIONS/'marker_veto_z5/per_site.tsv.gz'):
        if r['scenario'].startswith('transmitted_'):
            role = r['source_parent']
            true_depths[role].append(int(r[role+'_dp']))
            if r['outcome'] == 'correct_pass':
                pass_depths[role].append(int(r[role+'_dp']))
    summary = dict(reference='GRCh38', diagnostic_counts=counts,
                   chr15_paternal_pass_median_relative_depth=median(chr15_ratios),
                   clustered_shortlist_pass=sum(r['nearby_pass'] for r in shortlist),
                   clustered_shortlist_pass_or_review=sum(r['nearby_pass_or_review'] for r in shortlist),
                   same_parent_clustered_shortlist=sum(r['nearby_same_parent'] for r in shortlist),
                   surviving_pairwise_and_mapq=sum(not r['mapq_flag'] and
                                                 all(7*r[k] <= 10*r['carrier_dp'] <= 14*r[k] for k in ('child_dp','other_parent_dp'))
                                                 for r in shortlist),
                   surviving_either_and_cluster=sum(not (r['relative_depth_flag'] or r['mapq_flag'] or r['nearby_pass_or_review']) for r in shortlist),
                   depth_calibration=dict(candidate_fragment_medians=medians,
                                          all_480_spike_carrier_fragment_medians={p:median(d) for p,d in true_depths.items()},
                                          z5_correct_spike_carrier_fragment_medians={p:median(d) for p,d in pass_depths.items()},
                                          z5_genome_fragment_cap=sum(r['fragment_scale_pass'] for r in shortlist),
                                          z5_low_vaf_read_cap=sum(r['correct_parent_pass'] for r in low),
                                          z5_low_vaf_fragment_cap=sum(r['fragment_scale_pass'] for r in low)),
                   genomic_windows=segments, igl_block_maternal_tiers=Counter(r['tier'] for r in igl),
                   igl_maternal_calls_vaf_range={role: [min(float(r[role+'_vaf']) for r in igl),
                                                            max(float(r[role+'_vaf']) for r in igl)] for role in ('mother','child')})
    return {'summary.json':json.dumps(summary,indent=2)+'\n', 'shortlist.tsv':tsv(shortlist),
            'spike_by_vaf.tsv':tsv(by_vaf)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Verify the deposited results')
    parser.add_argument('--output', type=Path, default=ROOT, help='Directory for regenerated tables')
    args = parser.parse_args()
    outputs = summarize()
    if args.check:
        for name, data in outputs.items():
            if (args.output/name).read_text() != data:
                raise ValueError(f'Context audit differs: {name}')
    else:
        args.output.mkdir(parents=True, exist_ok=True)
        for name,data in outputs.items():
            (args.output/name).write_text(data)
    print('Verified context summaries.' if args.check else 'Wrote context summaries.')


if __name__=='__main__':
    main()
