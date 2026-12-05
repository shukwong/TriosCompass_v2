"""Count fragments in the IGL block and flanks at child-het, father-reference SNVs."""
import argparse
from contextlib import ExitStack
import csv
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import sys

import pysam
from measure import ARCHIVE, PACKAGE, SAMPLES, WINDOWS, sha


def informative(record):
    alleles = record.alleles
    if len(alleles) != 2 or any(base not in ('A', 'C', 'G', 'T') for base in alleles):
        return False
    child = record.samples[SAMPLES['child']]
    father = record.samples[SAMPLES['father']]
    for call in (child, father):
        ad = call.get('AD') or ()
        if len(ad) != 2 or None in ad or sum(ad) < 20 or (call.get('GQ') or 0) < 20:
            return False
    return (child['GT'] in ((0,1), (1,0)) and 0.35 <= child['AD'][1]/sum(child['AD']) <= 0.65
            and father['GT'] == (0,0) and father['AD'][1] <= 1)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('bam-dir', 'classifier', 'dv'):
        p.add_argument('--'+name, type=Path, required=True)
    args = p.parse_args()
    original = json.loads((ARCHIVE / 'manifest.json').read_text())['inputs']
    if sha(args.dv) != original['joint_vcf_sha256'][args.dv.name]:
        raise ValueError('Unexpected joint VCF')
    if sha(args.classifier) != json.loads((PACKAGE / 'manifest.json').read_text())['classifier_sha256']:
        raise ValueError('Use the 6a171b8 version of mosaic_snv.py')
    spec = spec_from_file_location('frozen_mosaic', args.classifier)
    caller = module_from_spec(spec)
    sys.modules[spec.name] = caller
    spec.loader.exec_module(caller)
    writer = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    writer.writerow(['window','chrom','pos','ref','alt',*[r+'_'+f for r in SAMPLES for f in ('alt','dp')]])
    with ExitStack() as stack:
        bams = []
        for sample, entry in zip(SAMPLES.values(), original['bams']):
            path = args.bam_dir / (sample+'_80X.bam')
            if path.name != entry['name'] or path.stat().st_size != entry['bytes'] or sha(Path(str(path)+'.bai')) != entry['index_sha256']:
                raise ValueError(f'Unexpected BAM for {sample}')
            bams.append(stack.enter_context(pysam.AlignmentFile(str(path))))
        joint = stack.enter_context(pysam.VariantFile(str(args.dv)))
        for label, chrom, start, stop in WINDOWS:
            if not label.startswith('IGL_'):
                continue
            # Exclude positions with multiple joint records to avoid counting the same locus twice.
            records = {}
            for rec in joint.fetch(chrom, start, stop):
                if start <= rec.start < stop:
                    records[rec.start] = rec if rec.start not in records else None
            sites = [(pos, *rec.alleles) for pos, rec in records.items() if rec and informative(rec)]
            for i in range(0, len(sites), caller.EVIDENCE_BATCH):
                batch = sites[i:i+caller.EVIDENCE_BATCH]
                positions = [pos for pos, _, _ in batch]
                markers = dict.fromkeys(positions)
                observations = [caller.evidence_at_sites(bam, chrom, positions, markers) for bam in bams]
                for pos, ref, alt in batch:
                    people = [caller.measurements(person[pos], ref, alt, None) for person in observations]
                    writer.writerow([label, chrom, pos+1, ref, alt,
                                     *[p[f] for p in people for f in ('alt','dp')]])


if __name__ == '__main__':
    main()
