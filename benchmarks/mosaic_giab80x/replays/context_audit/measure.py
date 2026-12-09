"""Remeasure shortlist neighborhoods and immunoglobulin interval coverage from the GIAB source reads."""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check_parent_z5 import ARCHIVE, CLASS, CORES, DEPTH, PACKAGE, SAMPLES, key, sha


# GRCh38 primary assembly; half-open windows in reference order.
WINDOWS = [
    ('IGK_left', 'chr2', 88_750_000, 88_850_000),
    ('IGK_block', 'chr2', 88_850_000, 89_150_000),
    ('IGK_right', 'chr2', 89_150_000, 89_250_000),
    ('IGL_left', 'chr22', 22_280_000, 22_380_000),
    ('IGL_block', 'chr22', 22_380_000, 22_890_000),
    ('IGL_right', 'chr22', 22_890_000, 22_990_000),
]


def neighborhood_ranges():
    with gzip.open(PACKAGE / 'evidence.tsv.gz', 'rt') as f:
        targets = [key(row) for row in csv.DictReader(f, delimiter='\t')
                   if row['classification'] in CLASS.values() and row['tier'] == 'PASS']
    shards = [line.split() for line in CORES.read_text().splitlines()]
    for name, interval in shards:
        chrom, bounds = interval.split(':')
        lo, hi = map(int, bounds.split('-'))
        spans = sorted((max(lo, pos - 150), min(hi, pos + 150))
                       for contig, pos, _, _ in targets if contig == chrom and pos + 150 >= lo and pos - 150 <= hi)
        current = None
        for a, b in spans:
            if current is not None and a <= current[1] + 1:
                current = current[0], max(current[1], b)
            else:
                if current is not None:
                    yield name, chrom, *current
                current = a, b
        if current is not None:
            yield name, chrom, *current


def measure_neighbors(args, run, bams):
    common = [sys.executable, args.classifier, '--reference', args.reference,
              '--dv', args.dv, '--hc', args.hc, '--min-parent-balance-z', '5',
              '--max-parent-depth-ratio', '1.5', '--parent-depth-table', DEPTH]
    for (role, sample), bam in zip(SAMPLES.items(), bams):
        common.extend(['--'+role+'-id', sample, '--'+role+'-bam', bam])
    hashes = json.loads((PACKAGE / 'manifest.json').read_text())['mutect_core_sha256']
    with (run / 'neighborhoods.tsv').open('w', newline='') as out:
        writer = None
        for core, chrom, start, stop in neighborhood_ranges():
            path = args.mutect_dir / (core+'.vcf.gz')
            if sha(path) != hashes[path.name]:
                raise ValueError(f'Mutect2 core changed: {core}')
            tmp = run / 'core.tsv'
            subprocess.run([*common, '--region', f'{chrom}:{start}-{stop}', '--mutect', path,
                            '--output', tmp], check=True)
            with tmp.open() as f:
                rows = csv.DictReader(f, delimiter='\t')
                if writer is None:
                    writer = csv.DictWriter(out, rows.fieldnames, delimiter='\t', lineterminator='\n')
                    writer.writeheader()
                writer.writerows(rows)
            tmp.unlink()


def histogram_median(hist):
    n = sum(hist.values())
    left, right = (n - 1) // 2, n // 2
    seen = 0
    for value, count in sorted(hist.items()):
        if seen <= left < seen + count:
            lower = value
        seen += count
        if seen > right:
            return (lower + value) / 2
    raise ValueError('Empty depth window')


def measure_windows(args, run, bams):
    with (run / 'bam_depth.tsv').open('w', newline='') as out:
        table = csv.writer(out, delimiter='\t', lineterminator='\n')
        table.writerow(['window', 'chrom', 'bed_start', 'bed_end', 'scale', *[r+'_median' for r in SAMPLES]])
        for label, chrom, start, stop in WINDOWS:
            region = f'{chrom}:{start + 1}-{stop}'
            cmd = [args.samtools, 'depth', '-aa', '-s', '-q', '20', '-Q', '30', '-G', '0x800',
                   '-r', region, *bams]
            total = [Counter() for _ in bams]
            block = [Counter() for _ in bams]
            n = 0
            with subprocess.Popen(cmd, text=True, stdout=subprocess.PIPE) as process:
                for n, line in enumerate(process.stdout, 1):
                    contig, pos, *depths = line.split()
                    if contig != chrom or int(pos) != start + n or len(depths) != len(bams):
                        raise ValueError(f'Missing position or sample at {region}, offset {n}')
                    for hist, depth in zip(block, depths):
                        hist[int(depth)] += 1
                    if n % 10_000 == 0:
                        table.writerow([label, chrom, start+n-10_000, start+n, '10kb',
                                        *map(histogram_median, block)])
                        for whole, chunk in zip(total, block):
                            whole.update(chunk)
                            chunk.clear()
            if process.returncode != 0 or n != stop - start or n % 10_000:
                raise ValueError(f'Incomplete samtools depth at {region}')
            table.writerow([label, chrom, start, stop, 'interval', *map(histogram_median, total)])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('bam-dir','classifier','mutect-dir','dv','hc','reference','output'):
        p.add_argument('--'+name, required=True, type=Path)
    p.add_argument('--samtools', default='samtools')
    args = p.parse_args()
    if args.output.exists():
        p.error('Use a new output directory')
    known = json.loads((ARCHIVE / 'manifest.json').read_text())['inputs']
    frozen = json.loads((PACKAGE / 'manifest.json').read_text())
    if sha(args.classifier) != frozen['classifier_sha256']:
        raise ValueError('Use the 6a171b8 version of mosaic_snv.py')
    if sha(Path(str(args.reference)+'.fai')) != known['reference_fai_sha256']:
        raise ValueError('Reference index differs from the 80x benchmark')
    for vcf in (args.dv, args.hc):
        if sha(vcf) != known['joint_vcf_sha256'][vcf.name]:
            raise ValueError(f'Joint VCF changed: {vcf.name}')
    bams = [args.bam_dir / (sample+'_80X.bam') for sample in SAMPLES.values()]
    for bam, entry in zip(bams, known['bams']):
        if bam.name != entry['name'] or bam.stat().st_size != entry['bytes'] or sha(Path(str(bam)+'.bai')) != entry['index_sha256']:
            raise ValueError(f'Unexpected BAM or index: {bam.name}')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as temporary:
        run = Path(temporary) / 'reads'
        run.mkdir()
        measure_neighbors(args, run, bams)
        measure_windows(args, run, bams)
        samtools_version = subprocess.check_output([args.samtools, '--version-only'], text=True).strip()
        receipt = dict(caller_sha256=sha(args.classifier), samtools=samtools_version,
                       source_manifest_sha256=sha(ARCHIVE / 'manifest.json'),
                       shortlist_manifest_sha256=sha(PACKAGE / 'manifest.json'),
                       samples=SAMPLES, outputs={f.name: sha(f) for f in sorted(run.iterdir())})
        (run / 'manifest.json').write_text(json.dumps(receipt, indent=2)+'\n')
        run.rename(args.output)


if __name__ == '__main__':
    main()
