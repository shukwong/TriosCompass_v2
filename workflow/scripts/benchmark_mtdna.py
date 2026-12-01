#!/usr/bin/env python3
"""Score normalized mtDNA caller alleles against a matching sample/mixture truth.

This evaluates discovery and caller-filter tiers, not trio biological endpoints.
Truth is never injected into discovery; it is force-counted only for diagnostics.
Indels use exact normalized alleles, not haplotype-equivalent event matching.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys

import pysam
from scipy.stats import beta
from mtdna_reads import validate_rcrs
from mtdna_pileup import count_sample_candidates, write_counts

KEYS = ('chrom', 'pos', 'ref', 'alt')
HL_BINS = ((0,.005),(.005,.01),(.01,.03),(.03,.05),(.05,.1),(.1,.95),(.95,1.000001))

TIERS = ('discovered', 'caller_pass', 'pass_vaf_0.005', 'pass_vaf_0.01',
         'pass_vaf_0.03', 'pass_vaf_0.05', 'pass_vaf_0.1')


def key(row):
    return tuple(row[k] for k in KEYS)


def variant_type(k):
    return 'SNV' if len(k[2]) == len(k[3]) == 1 else ('INDEL' if len(k[2]) != len(k[3]) else 'MNV')


def interval(successes, total):
    if not total:
        return None
    return [0.0 if successes == 0 else float(beta.ppf(.025, successes, total-successes+1)),
            1.0 if successes == total else float(beta.ppf(.975, successes+1, total-successes))]


def score(truth, query):
    tp = len(truth & query)
    return dict(tp=tp, fp=len(query-truth), fn=len(truth-query), truth_alleles=len(truth), query_alleles=len(query),
                precision=tp/len(query) if query else None, recall=tp/len(truth) if truth else None,
                f1=2*tp/(len(truth)+len(query)) if truth or query else None,
                precision_binomial95=interval(tp, len(query)), recall_binomial95=interval(tp, len(truth)))


def caller_pass(candidate, sample):
    own = [s for s in candidate.get('sources', []) if s.get('sample') == sample]
    final = [s for s in own if s.get('stage') == 'self']
    sources = final or own
    return bool(sources) and all(s.get('filters') == ['PASS'] for s in sources)


def selected_tiers(candidate, sample, count):
    # A truth-only allele may have measured ALT support; it is still not discovered.
    if candidate is None:
        return []
    tiers = ['discovered']
    if not caller_pass(candidate, sample):
        return tiers
    tiers.append('caller_pass')
    if count['depth']:
        af = (count['alt_forward'] + count['alt_reverse']) / count['depth']
        tiers.extend(t for t in TIERS[2:] if af >= float(t.removeprefix('pass_vaf_')))
    return tiers


def nominal_hl_bin(value):
    # VCF Float values pass through HTSlib float32. Keep exact nominal tiers
    # at their intended boundaries instead of moving 0.005 just below 0.5%.
    for boundary in (0.005,0.01,0.03,0.05,0.1,0.95,1.0):
        if math.isclose(value,boundary,rel_tol=0,abs_tol=2e-8):
            value=boundary
            break
    return next((low,high) for low,high in HL_BINS if low <= value < high)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def fingerprint(path):
    path = Path(path).resolve()
    return dict(path=str(path), bytes=path.stat().st_size, sha256=sha(path))


def dump(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def normalize(vcf, reference, output, bcftools, log):
    command = [bcftools, 'norm', '-m', '-any', '--check-ref', 'e', '-f', str(reference),
               '-Ov', '-o', str(output), str(vcf)]
    with Path(log).open('w') as stream:
        stream.write('argv='+json.dumps(command)+'\n'); stream.flush()
        result = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=False)
    if result.returncode:
        raise ValueError('Independent bcftools normalization/reference validation failed: '+str(log))
    return dict(command=command, returncode=result.returncode, log=str(log))


def read_truth(vcf, sequence, sample, field):
    truth, skipped = {}, []
    with pysam.VariantFile(str(vcf)) as handle:
        if sample not in handle.header.samples:
            raise ValueError('Requested truth sample absent from VCF: '+sample)
        if field not in handle.header.formats or str(handle.header.formats[field].number) != 'A':
            raise ValueError('Truth heteroplasmy field must be FORMAT Number=A: '+field)
        for row in handle:
            if row.contig != 'chrM':
                raise ValueError('Expected a chrM-only truth file')
            if len(row.alts or ()) != 1:
                raise ValueError('Truth must be split by bcftools first')
            if list(row.filter) not in ([], ['PASS']):
                raise ValueError('Truth contains filtered records; define benchmark scope explicitly')
            k = (row.contig, row.pos, row.ref.upper(), row.alts[0].upper())
            if not all(re.fullmatch('[ACGT]+', a) for a in k[2:]):
                skipped.append(dict(zip(KEYS,k), reason='non_ACGT_sequence_allele')); continue
            if row.pos < 1 or row.pos+len(k[2])-1 > len(sequence) or sequence[row.pos-1:row.pos-1+len(k[2])] != k[2]:
                raise ValueError('Truth REF mismatch or span outside rCRS')
            values = row.samples[sample].get(field)
            value = values[0] if isinstance(values, tuple) and len(values) == 1 else None
            if value is None or not math.isfinite(value) or not 0 < value <= 1:
                raise ValueError('Missing/invalid positive truth heteroplasmy at '+str(k))
            if k in truth and not math.isclose(truth[k]['expected_hl'], value, abs_tol=1e-7):
                raise ValueError('Conflicting duplicate truth allele')
            truth[k] = dict(zip(KEYS,k), expected_hl=float(value))
    if not truth:
        raise ValueError('No evaluable truth alleles')
    return truth, skipped


def prepare_truth(args, root):
    with pysam.FastaFile(args.reference) as ref:
        sequence = ref.fetch('chrM').upper()
    md5 = validate_rcrs(sequence)
    normalized = root/'truth.normalized.vcf'
    operation = normalize(args.truth_vcf, args.reference, normalized, args.bcftools, root/'truth.normalize.log')
    truth, skipped = read_truth(normalized, sequence, args.truth_sample, args.truth_hl_field)
    return truth, dict(truth=fingerprint(args.truth_vcf), normalized_truth=fingerprint(normalized),
                      reference=str(Path(args.reference).resolve()), rcrs_md5=md5,
                      truth_sample=args.truth_sample, truth_hl_field=args.truth_hl_field,
                      normalization=operation, evaluable_alleles=len(truth),
                      by_type={t:sum(variant_type(k)==t for k in truth) for t in ('SNV','INDEL','MNV')},
                      skipped_truth_alleles=skipped,
                      expected_hl_interpretation='Published nominal mixture estimate, not independently measured molecular heteroplasmy.')


def load_query(manifest, root, bcftools):
    raw = json.loads(Path(manifest['candidates']).read_text())
    original = {f'Q{i}': row for i,row in enumerate(raw)}
    vcf = root/'query.before_normalization.vcf'
    with vcf.open('w') as f:
        f.write('##fileformat=VCFv4.3\n##contig=<ID=chrM,length=16569>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for name,row in original.items():
            if row['chrom'] != 'chrM':
                raise ValueError('Benchmark currently requires chrM naming')
            f.write('\t'.join(map(str,('chrM',row['pos'],name,row['ref'],row['alt'],'.','.','.')))+'\n')
    normalized = root/'query.normalized.vcf'
    operation = normalize(vcf, manifest['reference'], normalized, bcftools, root/'query.normalize.log')
    query, skipped = {}, []
    with pysam.VariantFile(str(normalized)) as handle:
        for row in handle:
            k = (row.contig,row.pos,row.ref,row.alts[0])
            if not all(re.fullmatch('[ACGT]+', a) for a in k[2:]):
                skipped.append(dict(zip(KEYS,k), reason='non_ACGT_sequence_allele')); continue
            target = query.setdefault(k, dict(zip(KEYS,k), sources=[]))
            target['sources'].extend(original[row.id].get('sources', []))
    return query, operation, skipped


def evaluate(args, root, truth, audit):
    manifest = json.loads(Path(args.call_manifest).read_text())
    if manifest.get('status') != 'complete':
        raise ValueError('Cannot benchmark an incomplete caller run')
    if manifest['reference_md5'] != audit['rcrs_md5']:
        raise ValueError('Call/truth references differ')
    provenance = json.loads(Path(args.input_provenance).read_text())
    if provenance.get('benchmark_sample') != 'SMaHT_HapMap6_mixture':
        raise ValueError('Input provenance must explicitly identify the SMaHT six-line mixture')
    if provenance.get('analysis_sample') != manifest['sample']:
        raise ValueError('Input provenance and caller sample differ')
    source_path = Path(provenance['analysis_bam']).resolve()
    if source_path != Path(manifest['input_bam']['path']).resolve():
        raise ValueError('Input provenance does not describe the evaluated BAM')
    source_stat = source_path.stat()
    if source_stat.st_size != manifest['input_bam']['size'] or source_stat.st_mtime_ns != manifest['input_bam']['mtime_ns']:
        raise ValueError('Caller input BAM changed after analysis')
    if not provenance.get('source_accession') or not provenance.get('source_url'):
        raise ValueError('Input provenance needs source accession and source URL')
    query, operation, skipped_query = load_query(manifest, root, args.bcftools)
    union = [query.get(k,dict(zip(KEYS,k),sources=[])) for k in sorted(set(truth)|set(query))]
    cfg, final = manifest['settings'],manifest['final_alignments']
    counts = count_sample_candidates(manifest['sample'], union, final['standard']['bam'], final['shifted']['bam'],
                                    contig='chrM',shift=cfg['shift'],min_mapq=cfg['min_mapq'],min_baseq=cfg['min_baseq'])
    write_counts(counts,root/'force_counts.tsv')
    rows, selections = [], {t:set() for t in TIERS}
    for count in counts:
        k = key(count)
        tiers = selected_tiers(query.get(k),manifest['sample'],count)
        for t in tiers:
            selections[t].add(k)
        dp = count['depth']; af = (count['alt_forward']+count['alt_reverse'])/dp if dp else None
        expected = truth[k]['expected_hl'] if k in truth else None
        rows.append(dict(zip(KEYS,k), variant_type=variant_type(k),in_truth=k in truth,discovered=k in query,
                         caller_pass='caller_pass' in tiers,depth=dp,alt_count=count['alt_forward']+count['alt_reverse'],
                         observed_vaf=af,expected_nominal_hl=expected,
                         vaf_minus_nominal_hl=af-expected if af is not None and expected is not None else None,
                         source_caller_filters=count['source_caller_filters'],tiers=';'.join(tiers)))
    with (root/'alleles.tsv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');writer.writeheader()
        writer.writerows({k:'NA' if v is None else v for k,v in row.items()} for row in rows)
    classes = dict(all=set(truth)|set(query),SNV={k for k in set(truth)|set(query) if variant_type(k)=='SNV'},
                   INDEL={k for k in set(truth)|set(query) if variant_type(k)=='INDEL'},
                   MNV={k for k in set(truth)|set(query) if variant_type(k)=='MNV'})
    metrics = {name:{tier:score(set(truth)&keys,selected&keys) for tier,selected in selections.items()} for name,keys in classes.items()}
    strata=[]
    for low,high in HL_BINS:
        keys={k for k,v in truth.items() if nominal_hl_bin(v['expected_hl']) == (low,high)}
        strata.append(dict(nominal_hl_min=low,nominal_hl_max_exclusive=high,truth_alleles=len(keys),
            recall_by_tier={t:len(keys&q)/len(keys) if keys else None for t,q in selections.items()}))
    vaf_rows=[r for r in rows if r['in_truth'] and r['observed_vaf'] is not None and r['variant_type']=='SNV']
    errors=[r['vaf_minus_nominal_hl'] for r in vaf_rows]
    return dict(status='complete',sample=manifest['sample'],truth_audit=audit,input_provenance=fingerprint(args.input_provenance),
        call_manifest=fingerprint(args.call_manifest),query_candidates=fingerprint(manifest['candidates']),
        query_normalization=operation,skipped_query_alleles=skipped_query,metrics=metrics,truth_nominal_hl_strata=strata,
        snv_vaf_vs_nominal=dict(measured_truth_alleles=len(errors),
            mean_signed_error=sum(errors)/len(errors) if errors else None,
            mean_absolute_error=sum(map(abs,errors))/len(errors) if errors else None,
            rmse=math.sqrt(sum(x*x for x in errors)/len(errors)) if errors else None),
        output_files={p.name:fingerprint(p) for p in (root/'alleles.tsv',root/'force_counts.tsv')},
        limitations=[
            'Per-sample mixture benchmark; no fabricated pedigree or child-only endpoint accuracy claim.',
            'All evaluable chrM truth alleles retained in recall denominators, including low-depth and masked biological-endpoint loci.',
            'Truth-only loci are force-counted for diagnostics and never promoted into discovery calls.',
            'SNVs are primary; INDEL/MNV scores use exact independently normalized alleles, not haplotype-equivalent matching.',
            'Nominal mixture HL may differ from molecular mtDNA fractions because of donor copy number or culture effects.',
            'Binomial confidence intervals do not model correlation among sites or truth-set uncertainty.',
            'No specificity or true-negative rate is inferred from a variant-only truth VCF.'])


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=('inspect-truth','evaluate'))
    parser.add_argument('--truth-vcf',required=True)
    parser.add_argument('--reference',required=True)
    parser.add_argument('--truth-sample',default='HapMap_Mixture')
    parser.add_argument('--truth-hl-field',default='HL')
    parser.add_argument('--bcftools',default='bcftools')
    parser.add_argument('--output-dir',required=True)
    parser.add_argument('--call-manifest')
    parser.add_argument('--input-provenance')
    args=parser.parse_args(argv)
    if args.action=='evaluate' and not (args.call_manifest and args.input_provenance):
        parser.error('evaluate requires --call-manifest and --input-provenance')
    root=Path(args.output_dir).resolve()
    if root.exists() and any(root.iterdir()):
        parser.error('Output directory must be new or empty; preserve previous benchmark evidence')
    root.mkdir(parents=True,exist_ok=True)
    record=dict(status='running',started_utc=datetime.now(timezone.utc).isoformat(),script=fingerprint(__file__),argv=sys.argv)
    try:
        truth,audit=prepare_truth(args,root)
        record.update(evaluate(args,root,truth,audit) if args.action=='evaluate' else dict(status='complete',truth_audit=audit))
    except Exception as error:
        record.update(status='failed',error=type(error).__name__+': '+str(error))
        raise
    finally:
        record['finished_utc']=datetime.now(timezone.utc).isoformat();dump(root/'benchmark.json',record)
    print(json.dumps(dict(status=record['status'],report=str(root/'benchmark.json'))))

if __name__=='__main__':
    main()
