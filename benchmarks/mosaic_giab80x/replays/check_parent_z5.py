"""Remeasure a phase-independent superset of every possible parental z >= 5 PASS in the GIAB trio."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / 'genome/followup_default'
PACKAGE = HERE / 'genome/marker_veto_z5'
DEPTH = HERE / 'regions/parent_qc_depth.tsv'
CORES = HERE.parent / 'rebenchmark/shards.tsv'
CALLER = HERE.parents[2] / 'workflow/scripts/mosaic_snv.py'
SAMPLES = {'child': 'HG002_NA24385_son', 'father': 'HG003_NA24149_father', 'mother': 'HG004_NA24143_mother'}
CLASS = {'father': 'paternal_mosaic', 'mother': 'maternal_mosaic'}


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def key(row):
    return row['chrom'], int(row['pos']), row['ref'], row['alt']


def screen():
    with DEPTH.open() as stream:
        refs = {r['sample']: float(r['autosomal_median_depth']) for r in csv.DictReader(stream, delimiter='\t')}
    limits = {role: 1.5 * refs[SAMPLES[role]] for role in CLASS}
    total = 0
    selected = {}
    with gzip.open(ARCHIVE / 'GIAB.evidence.tsv.gz', 'rt') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            total += 1
            child_dp, child_alt = int(row['child_dp']), int(row['child_alt'])
            if not child_dp or not child_dp <= 4 * child_alt <= 3 * child_dp:
                continue
            for role, other in (('father', 'mother'), ('mother', 'father')):
                alt, dp = int(row[role + '_alt']), int(row[role + '_dp'])
                if alt < 4 or dp > limits[role] or int(row[other + '_alt']) > 1:
                    continue
                z = (dp / 2 - alt) / math.sqrt(dp / 4 * (1 + (dp - 1) * 0.005))
                if z >= 5:
                    site = key(row)
                    if site in selected:
                        raise ValueError(f'Duplicate screened allele {site}')
                    selected[site] = (role, row)
    return total, selected


def compare(total, selected, path):
    with gzip.open(path, 'rt') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        measured = {}
        for row in reader:
            site = key(row)
            if site in measured:
                raise ValueError(f'Duplicate measured allele {site}')
            measured[site] = row
    if measured.keys() != selected.keys():
        raise ValueError('The measured alleles differ from the complete phase-independent screen')
    # Nomination, read counts and all nonphase metrics must reproduce for every family member.
    changes_allowed = {'classification', 'tier', 'reason'}
    changes_allowed.update(role + suffix for role in SAMPLES for suffix in ('_phase', '_marker_pos'))
    archive_pass, measured_pass = set(), set()
    with_marker_change = with_phase_change = 0
    for site, (role, old) in selected.items():
        current = measured[site]
        # A new run can include annotations absent from the historical snapshot.
        added = {r + suffix for r in SAMPLES for suffix in ("_ref_mapq", "_marker_vetoes")}
        if not old.keys() <= current.keys() or current.keys() - old.keys() - added:
            raise ValueError('Archived and measured evidence columns differ')
        changed_fields = [k for k in old if k not in changes_allowed and old[k] != current[k]]
        if changed_fields:
            raise ValueError(f'{site}: changed nomination or nonphase fragment metrics: {changed_fields}')
        if old['classification'] == CLASS[role] and old['tier'] == 'PASS':
            archive_pass.add(site)
        if current['classification'] in CLASS.values() and current['tier'] == 'PASS':
            if current['classification'] != CLASS[role]:
                raise ValueError(f'{site}: carrier disagrees with the phase-independent screen')
            measured_pass.add(site)
        with_marker_change += any(old[r + '_marker_pos'] != current[r + '_marker_pos'] for r in SAMPLES)
        with_phase_change += any(old[r + '_phase'] != current[r + '_phase'] for r in SAMPLES)
    return dict(archived_alleles_screened=total, alleles_remeasured=len(selected),
                screened_by_parent={r: sum(role == r for role, _ in selected.values()) for r in CLASS},
                changed_marker_position=with_marker_change, changed_phase=with_phase_change,
                archived_projection=len(archive_pass), parental_pass=len(measured_pass),
                pass_by_parent={r: sum(selected[s][0] == r for s in measured_pass) for r in CLASS},
                gained_from_projection=[list(k) for k in sorted(measured_pass - archive_pass)],
                lost_from_projection=[list(k) for k in sorted(archive_pass - measured_pass)])


def verify_mutect(directory, inputs):
    shard_names = sorted(line.split()[0] + '.vcf.gz' for line in CORES.read_text().splitlines())
    hashed = {name: sha(directory / name) for name in shard_names}
    identity = hashlib.sha256()
    for name, digest in hashed.items():
        identity.update(f'{digest}  {name}\n'.encode())
    if len(hashed) != inputs['mutect_files'] or identity.hexdigest() != inputs['mutect_checksum_list_sha256']:
        raise ValueError('Original child Mutect2 shard checksums do not match the archived genome benchmark')
    return hashed


def remeasure(args, total, selected):
    sys.path.insert(0, str(CALLER.parent))
    import mosaic_snv as mosaic
    import pysam
    # Use the same primary Mutect2 shard that nominated this allele in the 300-core benchmark.
    cores = {}
    for line in CORES.read_text().splitlines():
        name, interval = line.split()
        chrom, bounds = interval.split(':')
        lo, hi = map(int, bounds.split('-'))
        cores.setdefault(chrom, []).append((lo, hi, name))
    bams = {role: args.bam_dir / (sample + '_80X.bam') for role, sample in SAMPLES.items()}
    source = json.loads((ARCHIVE / 'manifest.json').read_text())
    for item in source['inputs']['bams']:
        bam = args.bam_dir / item['name']
        if bam.stat().st_size != item['bytes'] or sha(Path(str(bam) + '.bai')) != item['index_sha256']:
            raise ValueError(f'BAM or index does not match archived input identity: {bam.name}')
    for vcf in (args.dv, args.hc):
        if sha(vcf) != source['inputs']['joint_vcf_sha256'][vcf.name]:
            raise ValueError(f'Joint VCF differs from original input: {vcf.name}')
    if sha(Path(str(args.reference) + '.fai')) != source['inputs']['reference_fai_sha256']:
        raise ValueError('Reference index differs from the archived input')
    options = dict(reference=str(args.reference), dv=str(args.dv), hc=str(args.hc),
                   parent_depth_table=str(DEPTH), max_parent_depth_ratio=1.5, min_parent_balance_z=5)
    for role in SAMPLES:
        options[role + '_id'] = SAMPLES[role]
        options[role + '_bam'] = str(bams[role])
        options[role + '_index'] = None
    discovery_hashes = verify_mutect(args.mutect_dir, source['inputs'])
    m2_hashes = {}
    classifier_hash = sha(CALLER)
    destination = args.output
    if destination.exists():
        raise FileExistsError(f'Choose a new output directory: {destination}')
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as temp:
        published = Path(temp) / 'result'
        published.mkdir()
        evidence = published / 'evidence.tsv.gz'
        with gzip.GzipFile(evidence, 'wb', mtime=0) as zipped, io.TextIOWrapper(zipped, newline='') as out:
            writer = csv.DictWriter(out, fieldnames=mosaic.HEADER, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for i, site in enumerate(selected, 1):
                chrom, pos, ref, alt = site
                (core,) = (name for lo, hi, name in cores[chrom] if lo <= pos <= hi)
                m2 = args.mutect_dir / (core + '.vcf.gz')
                m2_hashes[m2.name] = discovery_hashes[m2.name]
                # A one-base output interval keeps all overlapping nominations and the
                # production +/-180 bp joint-VCF fetch for +/-150 bp phase markers.
                # The BAM reader also fetches the selected marker for mate linkage.
                with io.StringIO() as raw:
                    mosaic.run(argparse.Namespace(**options, mutect=str(m2), region=f'{chrom}:{pos}-{pos}', handle=raw))
                    raw.seek(0)
                    (call,) = (r for r in csv.DictReader(raw, delimiter='\t') if key(r) == site)
                    writer.writerow(call)
                if i % 50 == 0:
                    print(f'Remeasured {i}/{len(selected)}', flush=True)
        if sha(CALLER) != classifier_hash:
            raise ValueError('Classifier changed during remeasurement')
        summary = compare(total, selected, evidence)
        manifest = dict(classifier_sha256=classifier_hash, python=sys.version.split()[0], pysam=pysam.__version__,
                        settings=dict(min_parent_balance_z=5, max_parent_depth_ratio=1.5, require_parent_phase=False,
                                      het_rho=0.005, error_rate=0.001),
                        archive_evidence_sha256=source['sha256']['GIAB.evidence.tsv.gz'],
                        depth_table_sha256=sha(DEPTH), cores_sha256=sha(CORES),
                        mutect_core_sha256=dict(sorted(m2_hashes.items())), result_sha256=sha(evidence), results=summary)
        (published / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
        published.rename(destination)
    return summary


def list_pass(path):
    writer = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    writer.writerow(['chrom', 'pos', 'ref', 'alt', 'parent', 'carrier_alt', 'carrier_dp', 'carrier_phase'])
    role_for_class = {label: role for role, label in CLASS.items()}
    with gzip.open(path, 'rt') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            role = role_for_class.get(row['classification'])
            if role and row['tier'] == 'PASS':
                writer.writerow([*key(row), role, row[role + '_alt'], row[role + '_dp'], row[role + '_phase']])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    report = parser.add_mutually_exclusive_group()
    report.add_argument('--list-pass', action='store_true', help='List measured parental PASS alleles and carrier evidence')
    report.add_argument('--check', action='store_true', help='Verify deposited evidence against the exhaustive screen')
    parser.add_argument('--reference', type=Path, help='Original GRCh38 FASTA')
    parser.add_argument('--bam-dir', type=Path, help='Directory of original indexed SAMPLE_80X.bam files')
    parser.add_argument('--mutect-dir', type=Path, help='Directory of indexed CORE.vcf.gz discovery shards')
    parser.add_argument('--dv', type=Path, help='Original indexed joint DeepVariant VCF')
    parser.add_argument('--hc', type=Path, help='Original indexed joint HaplotypeCaller VCF')
    parser.add_argument('--output', type=Path, default=PACKAGE, help='Destination directory for a new remeasurement')
    args = parser.parse_args()
    if args.list_pass:
        list_pass(args.output / 'evidence.tsv.gz')
        return
    if not args.check and not all((args.bam_dir, args.reference, args.mutect_dir, args.dv, args.hc)):
        parser.error('Remeasurement requires --reference, --bam-dir, --mutect-dir, --dv and --hc')
    total, selected = screen()
    print(f'Screened all {total} archived candidate alleles; {len(selected)} can reach parental PASS.', flush=True)
    if args.check:
        manifest = json.loads((args.output / 'manifest.json').read_text())
        evidence = args.output / 'evidence.tsv.gz'
        if (sha(evidence) != manifest['result_sha256'] or sha(DEPTH) != manifest['depth_table_sha256']
                or sha(CORES) != manifest['cores_sha256']
                or sha(ARCHIVE / 'GIAB.evidence.tsv.gz') != manifest['archive_evidence_sha256']):
            raise ValueError('Packaged evidence, depth references or shard definitions differ from the manifest')
        summary = compare(total, selected, evidence)
        if summary != manifest['results']:
            raise ValueError('The deposited parental outcomes differ from the exhaustive remeasurement summary')
    else:
        summary = remeasure(args, total, selected)
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
