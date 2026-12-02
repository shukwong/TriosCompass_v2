"""Caller orchestration safeguards; external caller execution is checked on GIAB."""
import copy
import csv
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

HAS_PYSAM = importlib.util.find_spec('pysam') is not None
SCRIPTS = Path(__file__).resolve().parents[1] / 'workflow/scripts'
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if HAS_PYSAM:
    import pysam
    import mtdna_call as call


def candidate(sample='S', pos=1000, ref='A', alt='G', af=1.0, filters=None):
    return dict(chrom='chrM', pos=pos, ref=ref, alt=alt,
                sources=[dict(sample=sample, af=af, filters=['PASS'] if filters is None else filters)])


@unittest.skipUnless(HAS_PYSAM, 'pysam is required')
class ConfigurationAndCommandTests(unittest.TestCase):
    def test_configuration_rejects_invalid_scientific_and_execution_settings(self):
        cases = [[], dict(unknown=True), dict(threads=True), dict(threads=0),
                 dict(java_heap_mb=511), dict(min_mapq=256), dict(min_baseq=94),
                 dict(shift=8000.0), dict(shift=True), dict(shift=1000),
                 dict(contig='chr1'), dict(self_reference='false'), dict(discovery_vaf=0),
                 dict(discovery_vaf=.95), dict(discovery_vaf=float('nan')),
                 dict(commands={'unknown': ['tool']}), dict(commands={'gatk': 'gatk'}),
                 dict(commands={'gatk': []}), dict(commands={'gatk': ['ga\ntk']}),
                 dict(commands={'gatk': ['ga\rtk']}), dict(commands={'gatk': ['ga\0tk']})]
        for settings in cases:
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                call.configuration(settings)
        cfg = call.configuration({'commands': {'gatk': ['/tools/gatk launcher', '--literal=value']}})
        self.assertEqual(cfg['commands']['gatk'], ['/tools/gatk launcher', '--literal=value'])
        self.assertEqual(cfg['commands']['bwa'], ['bwa'])
        self.assertEqual(cfg['min_mapq'], 20)
        self.assertEqual(cfg['min_baseq'], 30)

    def test_assembly_and_fragment_base_quality_settings_are_independent(self):
        cfg = call.configuration({})
        self.assertEqual(cfg['assembly_min_baseq'], 10)
        self.assertEqual(cfg['min_baseq'], 30)
        self.assertEqual(cfg['filter_min_allele_fraction'], 0.0)
        self.assertNotIn('discovery_vaf', cfg)
        cfg = call.configuration(dict(assembly_min_baseq=15, min_baseq=35,
                                      filter_min_allele_fraction=.002))
        with tempfile.TemporaryDirectory() as tmp:
            runner = call.Runner(tmp, cfg)
            commands = []
            with mock.patch.object(runner, 'run', side_effect=lambda tool,args,label,stdout=None:
                                   commands.append((tool,list(map(str,args))))):
                call.alignment_and_calls(runner, 'A'*16569, 'R1', 'R2', 'S', 'first', 60)
        mutect = [args for tool,args in commands if 'Mutect2' in args]
        filters = [args for tool,args in commands if 'FilterMutectCalls' in args]
        self.assertEqual(len(mutect), 2)
        for args in mutect:
            self.assertEqual(args[args.index('--min-base-quality-score')+1], '15')
            self.assertEqual(args[args.index('--minimum-mapping-quality')+1], '20')
        for args in filters:
            self.assertEqual(float(args[args.index('--min-allele-fraction')+1]), .002)
        self.assertEqual(cfg['min_baseq'], 35)

    def test_new_filter_and_assembly_settings_validate_ranges_and_types(self):
        cases = [dict(assembly_min_baseq=-1), dict(assembly_min_baseq=94),
                 dict(assembly_min_baseq=True), dict(assembly_min_baseq=10.5),
                 dict(filter_min_allele_fraction=-.001), dict(filter_min_allele_fraction=.95),
                 dict(filter_min_allele_fraction=True), dict(filter_min_allele_fraction='0'),
                 dict(filter_min_allele_fraction=float('nan')),
                 dict(filter_min_allele_fraction=float('inf'))]
        for settings in cases:
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                call.configuration(settings)
        for bq in [0, 93]:
            self.assertEqual(call.configuration(dict(assembly_min_baseq=bq))['assembly_min_baseq'], bq)
        for af in [0, .949]:
            self.assertEqual(call.configuration(dict(filter_min_allele_fraction=af))['filter_min_allele_fraction'], af)

    def test_legacy_filter_alias_normalizes_without_silently_overriding(self):
        cfg = call.configuration(dict(discovery_vaf=.005))
        self.assertEqual(cfg['filter_min_allele_fraction'], .005)
        self.assertNotIn('discovery_vaf', cfg)
        matching = call.configuration(dict(discovery_vaf=.005, filter_min_allele_fraction=.005))
        self.assertEqual(matching, cfg)
        for settings in [dict(discovery_vaf=.005, filter_min_allele_fraction=0),
                         dict(discovery_vaf=.005, filter_min_allele_fraction=.01),
                         dict(discovery_vaf=0, filter_min_allele_fraction=0),
                         dict(discovery_vaf=True), dict(discovery_vaf='0.005')]:
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                call.configuration(settings)

    def test_runner_preserves_argv_boundaries_and_records_failures(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = call.configuration({'commands': {'gatk': ['/path with space/gatk']}})
            with mock.patch.dict(os.environ, {'JAVA_TOOL_OPTIONS': '-Xmx99g', '_JAVA_OPTIONS': '-Xmx99g', 'JDK_JAVA_OPTIONS': '-Xmx99g'}):
                runner = call.Runner(root, cfg)
            with mock.patch.object(call.subprocess, 'run', return_value=SimpleNamespace(returncode=0)) as process:
                runner.gatk(['Mutect2', '-R', 'ref with space.fa', '-I', 'input;$(false).bam'], 'literal')
            argv = process.call_args.args[0]
            self.assertEqual(argv[0], '/path with space/gatk')
            self.assertEqual(argv[1], '--java-options')
            self.assertIn('-Xmx3000m', argv[2])
            self.assertIn('-XX:ActiveProcessorCount=2', argv[2])
            self.assertIn('ref with space.fa', argv)
            self.assertIn('input;$(false).bam', argv)
            self.assertFalse(process.call_args.kwargs.get('shell', False))
            env = process.call_args.kwargs['env']
            self.assertEqual(env['OMP_NUM_THREADS'], '1')
            self.assertFalse(any(k in env for k in ('JAVA_TOOL_OPTIONS', '_JAVA_OPTIONS', 'JDK_JAVA_OPTIONS')))
            with mock.patch.object(call.subprocess, 'run', return_value=SimpleNamespace(returncode=7)):
                with self.assertRaisesRegex(RuntimeError, 'exit 7'):
                    runner.run('gatk', ['bad'], 'failed')
            history = json.loads((root/'commands.json').read_text())
            self.assertEqual([r['returncode'] for r in history], [0, 7])
            self.assertIn('argv=', (root/'logs/failed.log').read_text())
            with mock.patch.object(call.subprocess, 'run', side_effect=FileNotFoundError('missing executable')):
                with self.assertRaises(FileNotFoundError):
                    runner.run('gatk', ['missing'], 'missing')
            self.assertIn('missing executable', json.loads((root/'commands.json').read_text())[-1]['error'])

    def test_alignment_commands_use_two_references_and_mitochondrial_filtering(self):
        with tempfile.TemporaryDirectory() as tmp:
            runner = call.Runner(tmp, call.configuration({}))
            calls = []
            def capture(tool, arguments, label, stdout=None):
                calls.append((tool, list(map(str, arguments)), label, stdout))
            with mock.patch.object(runner, 'run', side_effect=capture):
                result = call.alignment_and_calls(runner, 'A'*8000 + 'C'*8569,
                                                   'r1 with space.fastq', 'r2.fastq', 'S', 'first', 75.5)
            self.assertEqual(set(result), {'standard', 'shifted'})
            for orientation, product in result.items():
                reference = ''.join(Path(product['reference']).read_text().splitlines()[1:])
                self.assertEqual(reference[:4], 'AAAA' if orientation == 'standard' else 'CCCC')
                self.assertEqual(len(reference), 16569)
            mutects = [args for tool,args,_,_ in calls if tool == 'gatk' and 'Mutect2' in args]
            filters = [args for tool,args,_,_ in calls if tool == 'gatk' and 'FilterMutectCalls' in args]
            numts = [args for tool,args,_,_ in calls if tool == 'gatk' and 'NuMTFilterTool' in args]
            self.assertEqual(len(mutects), 2)
            self.assertEqual(len(filters), 2)
            self.assertEqual(len(numts), 2)
            for args in mutects:
                for flag, value in (('--mitochondria-mode','true'),('--minimum-mapping-quality','20'),
                                    ('--min-base-quality-score','10'),('--native-pair-hmm-threads','2'),
                                    ('--max-reads-per-alignment-start','0'),('--max-mnp-distance','0')):
                    self.assertEqual(args[args.index(flag)+1], value)
                self.assertIn('--f1r2-tar-gz', args)
            owned_positions = []
            for args, rotation in zip(mutects, (0, 8000)):
                contig, interval = args[args.index('-L') + 1].split(':')
                self.assertEqual(contig, 'chrM')
                first, last = map(int, interval.split('-'))
                self.assertTrue(1 < first <= last < 16569)
                positions = {(p - 1 + rotation) % 16569 + 1 for p in range(first, last + 1)}
                self.assertTrue(all((p <= 576 or p >= 16024) == bool(rotation) for p in positions))
                owned_positions.append(positions)
            self.assertFalse(owned_positions[0] & owned_positions[1])
            self.assertEqual(owned_positions[0] | owned_positions[1], set(range(1, 16570)))
            for args in filters:
                self.assertEqual(float(args[args.index('--min-allele-fraction')+1]), 0.0)
                self.assertIn('--ob-priors', args)
                self.assertNotIn('--autosomal-coverage', args)
            for args in numts:
                self.assertEqual(args[args.index('--autosomal-coverage')+1], '75.5')
            bwa_calls = [args for tool,args,_,_ in calls if tool=='bwa' and args[0]=='mem']
            self.assertEqual(len(bwa_calls), 2)
            self.assertTrue(all('r1 with space.fastq' in args for args in bwa_calls))
            self.assertTrue(all('@RG\\tID:S\\tSM:S\\tLB:S\\tPL:ILLUMINA' in args for args in bwa_calls))


@unittest.skipUnless(HAS_PYSAM, 'pysam is required')
class CandidateAndDiagnosticTests(unittest.TestCase):
    def test_self_reference_uses_own_pass_snvs_and_float32_boundary(self):
        sequence = 'A' * 16569
        records = [candidate(pos=1000, af=.949999988079071),
                   candidate(sample='OTHER', pos=1001),
                   candidate(pos=1002, af=.5),
                   candidate(pos=1003, filters=['strand_bias']),
                   candidate(pos=1004, alt='AT'),
                   candidate(pos=1005, filters=[])]
        result, metadata = call.self_sequence(sequence, records, 'S')
        self.assertEqual(result[999], 'G')
        self.assertTrue(all(result[p-1] == 'A' for p in (1001,1002,1003,1004,1005)))
        self.assertEqual(metadata['applied_snvs'], [dict(pos=1000,ref='A',alt='G')])
        self.assertEqual(metadata['excluded_homoplasmic_non_snvs'], [dict(pos=1004,ref='A',alt='AT')])
        self.assertEqual(len(result), len(sequence))
        with self.assertRaisesRegex(ValueError, 'Conflicting'):
            call.self_sequence(sequence, [candidate(alt='G'),candidate(alt='C')], 'S')
        with self.assertRaisesRegex(ValueError, 'REF disagrees'):
            call.self_sequence(sequence, [candidate(ref='C')], 'S')

    def test_stage_candidates_preserves_mt_alias_and_standard_rotated_ownership(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            products={}
            for orientation, shift in (('standard',0),('shifted',8000)):
                fasta=root/(orientation+'.fa')
                fasta.write_text('>MT\n'+'A'*16569+'\n')
                pysam.faidx(str(fasta))
                vcf=root/(orientation+'.vcf')
                # Position 1000 on unshifted; shifted position 8669 is original 100.
                pos=1000 if shift==0 else 8669
                vcf.write_text('##fileformat=VCFv4.3\n##contig=<ID=MT,length=16569>\n'
                               '##FORMAT=<ID=AF,Number=A,Type=Float,Description="AF">\n'
                               '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
                               f'MT\t{pos}\t.\tA\tG\t.\tPASS\t.\tAF\t1\n')
                products[orientation]=dict(reference=str(fasta),vcf=str(vcf),rotation=shift)
            found, skipped=call.stage_candidates(products,'A'*16569,'S','first')
            self.assertEqual({r['pos'] for r in found},{100,1000})
            self.assertEqual({r['chrom'] for r in found},{'MT'})
            self.assertTrue(all(s['stage']=='first' for r in found for s in r['sources']))
            self.assertEqual(skipped,[])

    def test_family_diagnostics_remain_descriptive_and_zero_depth_is_unknown(self):
        people=dict(father='D',mother='M',child='C')
        rows=[]
        for sample,alt,depth in [('D',1000,1000),('M',0,1000),('C',2,1000)]:
            rows.append(dict(sample=sample,chrom='chrM',pos=1000,ref='A',alt='G',depth=depth,
                             alt_forward=alt//2,alt_reverse=alt-alt//2))
        result=call.family_diagnostics(rows,people,100)
        self.assertEqual(result['observed_vaf_patterns'],{'father':1})
        pooled=result['paternal_diagnostic_alleles']['child']
        self.assertEqual(pooled['raw_diagnostic_allele_fraction'],.002)
        self.assertEqual(pooled['diagnostic_site_count'],1)
        self.assertIn('not calibrated',result['interpretation'])
        rows[2]['depth']=0
        rows[2]['alt_forward']=rows[2]['alt_reverse']=0
        result=call.family_diagnostics(rows,people,100)
        self.assertEqual(result['observed_vaf_patterns'],{})
        self.assertIsNone(result['paternal_diagnostic_alleles']['child']['raw_diagnostic_allele_fraction'])
        self.assertEqual(result['paternal_diagnostic_alleles']['child']['diagnostic_site_count'],0)


@unittest.skipUnless(HAS_PYSAM, 'pysam is required')
class LifecycleAndFamilyTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.ref=self.root/'reference.fa'
        self.ref.write_text('>chrM\n'+'A'*16569+'\n')
        pysam.faidx(str(self.ref))
        self.bam=self.root/'input.bam'
        self.bam.write_text('synthetic placeholder: no read processing in mocked lifecycle test')
        self.output=self.root/'sample'
        self.args=SimpleNamespace(bam=str(self.bam),reference=str(self.ref),sample='S',
                                  output_dir=str(self.output),settings_json='{}')

    def test_failed_extraction_is_recorded_and_never_complete(self):
        with mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                mock.patch.object(call,'prepare_reads',side_effect=ValueError('wrong sample identity')):
            with self.assertRaisesRegex(ValueError,'wrong sample identity'):
                call.call_sample(self.args)
        manifest=json.loads((self.output/'call.json').read_text())
        self.assertEqual(manifest['status'],'failed')
        self.assertIn('wrong sample identity',manifest['error'])
        self.assertFalse((self.output/'candidates.json').exists())

    def test_missing_input_on_rerun_cannot_leave_old_complete_manifest(self):
        self.output.mkdir()
        (self.output/'call.json').write_text(json.dumps(dict(status='complete',sample='S')))
        self.args.bam=str(self.root/'missing.bam')
        with self.assertRaises(OSError):
            call.call_sample(self.args)
        manifest=json.loads((self.output/'call.json').read_text())
        self.assertEqual(manifest['status'],'failed')
        self.assertIn('missing.bam',manifest['error'])

    def test_successful_mocked_lifecycle_records_both_stages_and_sources(self):
        extraction=dict(qc=dict(autosomal_median_depth=60,mt_mean_depth=3000),paths=dict(r1='R1',r2='R2'))
        products={orientation:dict(reference='ref',bam='bam',vcf='vcf',rotation=shift)
                  for orientation,shift in [('standard',0),('shifted',8000)]}
        with mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                mock.patch.object(call,'prepare_reads',return_value=extraction), \
                mock.patch.object(call,'alignment_and_calls',return_value=products) as alignment, \
                mock.patch.object(call,'stage_candidates',return_value=([candidate()],[])), \
                mock.patch.object(call.Runner,'run'):
            result=call.call_sample(self.args)
        self.assertEqual(result['status'],'complete')
        self.assertEqual(alignment.call_count,2)
        self.assertEqual(alignment.call_args_list[0].args[5],'first')
        self.assertEqual(alignment.call_args_list[1].args[5],'self')
        self.assertEqual(alignment.call_args_list[1].args[1][999],'G')
        self.assertEqual(result['candidate_count'],1)
        self.assertEqual(set(result['source']),{'mtdna_call.py','mtdna_reads.py','mtdna_pileup.py'})
        self.assertTrue(all('sha256' in v for v in result['source'].values()))
        self.assertTrue(result['self_reference']['enabled'])
        self.assertIn('indel coordinate edits',result['limitations'][0])
        self.assertEqual(json.loads((self.output/'call.json').read_text())['status'],'complete')

    def test_lifecycle_keeps_original_depth_filter_separate_from_assembly(self):
        self.args.settings_json = json.dumps(dict(assembly_min_baseq=10, min_baseq=35))
        extraction = dict(qc=dict(autosomal_median_depth=60,mt_mean_depth=3000),paths=dict(r1='R1',r2='R2'))
        products = {o:dict(reference='ref',bam='bam',vcf='vcf',rotation=shift)
                    for o,shift in [('standard',0),('shifted',8000)]}
        with mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                mock.patch.object(call,'prepare_reads',return_value=extraction) as prepare, \
                mock.patch.object(call,'alignment_and_calls',return_value=products) as align, \
                mock.patch.object(call,'stage_candidates',return_value=([candidate()],[])), \
                mock.patch.object(call.Runner,'run'):
            result = call.call_sample(self.args)
        self.assertEqual(prepare.call_args.kwargs['min_baseq'], 35)
        self.assertEqual(align.call_args.args[0].settings['assembly_min_baseq'], 10)
        self.assertEqual(result['settings']['min_baseq'], 35)
        self.assertEqual(result['settings']['assembly_min_baseq'], 10)
        self.assertEqual(result['settings']['filter_min_allele_fraction'], 0.0)

    def family_fixture(self):
        ped=self.root/'F.ped'
        ped.write_text('F C D M 1 2\nF D 0 0 1 1\nF M 0 0 2 1\n')
        directories=[]
        for sample in ('C','M','D'):
            directory=self.root/sample
            directory.mkdir()
            candidates=directory/'candidates.json'
            candidates.write_text(json.dumps([candidate(sample=sample)]))
            record=dict(schema_version=1,status='complete',sample=sample,settings=call.configuration({}),
                        reference=str(self.ref),candidates=str(candidates),
                        final_alignments=dict(standard=dict(bam='std.'+sample),shifted=dict(bam='shift.'+sample)),
                        extraction=dict(qc=dict(mt_mean_depth=3000,autosomal_median_depth=30)))
            (directory/'call.json').write_text(json.dumps(record))
            directories.append(str(directory))
        return SimpleNamespace(ped=str(ped),family='F',sample_dirs=directories,output_prefix=str(self.root/'family/F'),settings_json='{}')

    def fake_counts(self,sample,candidates,*args,**kwargs):
        return [dict(sample=sample,chrom='chrM',pos=r['pos'],ref=r['ref'],alt=r['alt'],depth=1000,
                     ref_forward=500,ref_reverse=500,alt_forward=0,alt_reverse=0,filter='PASS',
                     numt_status='UNKNOWN',recurrence_status='UNKNOWN',source_caller_filters='NO_SINGLETON_CALL',
                     evidence_method='fragment_snv',alignment='standard',overlap_disagreements=2,ambiguous_fragments=1)
                for r in candidates]

    def test_family_generation_preserves_raw_evidence_and_unknown_qc(self):
        args=self.family_fixture()
        with mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                mock.patch.object(call,'count_sample_candidates',side_effect=self.fake_counts):
            result=call.prepare_family(args)
        self.assertEqual(result['candidate_alleles'],1)
        self.assertEqual(result['evidence_rows'],3)
        self.assertFalse(result['cohort_background_available'])
        with open(args.output_prefix+'.sample_qc.tsv') as handle:
            qc=list(csv.DictReader(handle,delimiter='\t'))
        self.assertEqual([r['sample'] for r in qc],['D','M','C'])
        self.assertTrue(all(r['contamination_mt']=='NA' and r['identity_status']=='UNKNOWN' for r in qc))
        with open(args.output_prefix+'.counts.tsv') as handle:
            counts=list(csv.DictReader(handle,delimiter='\t'))
        self.assertEqual(counts[0]['evidence_method'],'fragment_snv')
        self.assertEqual(counts[0]['source_caller_filters'],'NO_SINGLETON_CALL')
        self.assertEqual(counts[0]['overlap_disagreements'],'2')
        self.assertTrue(all(r['numt_status']=='UNKNOWN' and r['recurrence_status']=='UNKNOWN' for r in counts))
        with pysam.VariantFile(args.output_prefix+'.union.vcf') as variants:
            records=list(variants)
        self.assertEqual(len(records),1)
        self.assertEqual(set(records[0].filter),set())

    def make_family_legacy(self, args):
        for directory in args.sample_dirs:
            path = Path(directory)/'call.json'
            record = json.loads(path.read_text())
            record['settings'].pop('assembly_min_baseq', None)
            record['settings'].pop('filter_min_allele_fraction', None)
            record['settings']['discovery_vaf'] = .005
            path.write_text(json.dumps(record))

    def test_legacy_family_inherits_historical_assembly_and_filter_settings(self):
        args = self.family_fixture()
        self.make_family_legacy(args)
        with mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                mock.patch.object(call,'count_sample_candidates',side_effect=self.fake_counts) as counts:
            result = call.prepare_family(args)
        self.assertEqual(result['settings']['assembly_min_baseq'], 30)
        self.assertEqual(result['settings']['filter_min_allele_fraction'], .005)
        self.assertEqual(result['settings']['min_baseq'], 30)
        self.assertNotIn('discovery_vaf', result['settings'])
        self.assertEqual(counts.call_count, 3)
        self.assertTrue(all(c.kwargs['min_baseq'] == 30 for c in counts.call_args_list))

    def test_legacy_and_explicit_equivalent_family_settings_can_mix(self):
        args = self.family_fixture()
        self.make_family_legacy(args)
        path = Path(args.sample_dirs[1])/'call.json'
        record = json.loads(path.read_text())
        record['settings'] = call.configuration(dict(assembly_min_baseq=30,filter_min_allele_fraction=.005))
        path.write_text(json.dumps(record))
        args.settings_json = json.dumps(dict(assembly_min_baseq=30,filter_min_allele_fraction=.005))
        with mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                mock.patch.object(call,'count_sample_candidates',side_effect=self.fake_counts):
            result = call.prepare_family(args)
        self.assertEqual(result['evidence_rows'], 3)
        self.assertEqual(result['settings']['assembly_min_baseq'], 30)

    def test_family_rejects_mixed_historical_and_new_scientific_settings(self):
        args = self.family_fixture()
        self.make_family_legacy(args)
        path = Path(args.sample_dirs[1])/'call.json'
        original = json.loads(path.read_text())
        for field,value in [('assembly_min_baseq',10),('filter_min_allele_fraction',0)]:
            record = copy.deepcopy(original)
            record['settings'] = call.configuration(dict(assembly_min_baseq=30,filter_min_allele_fraction=.005))
            record['settings'][field] = value
            path.write_text(json.dumps(record))
            with self.subTest(field=field), \
                    mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                    mock.patch.object(call,'count_sample_candidates') as counts:
                with self.assertRaisesRegex(ValueError,'settings disagree'):
                    call.prepare_family(args)
                counts.assert_not_called()
        self.assertFalse(Path(args.output_prefix+'.counts.tsv').exists())

    def test_explicit_family_settings_cannot_reinterpret_legacy_calls(self):
        args = self.family_fixture()
        self.make_family_legacy(args)
        for settings in [dict(assembly_min_baseq=10),dict(filter_min_allele_fraction=0)]:
            args.settings_json = json.dumps(settings)
            with self.subTest(settings=settings), \
                    mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                    mock.patch.object(call,'count_sample_candidates') as counts:
                with self.assertRaisesRegex(ValueError,'settings disagree'):
                    call.prepare_family(args)
                counts.assert_not_called()

    def test_family_rejects_each_missing_saved_scientific_setting(self):
        args = self.family_fixture()
        required = ['contig', 'shift', 'min_mapq', 'min_baseq',
                    'autosomal_windows', 'autosomal_window_size', 'self_reference']
        # Check both the first manifest (which supplies historical defaults) and
        # a later member; neither may silently acquire a missing scientific value.
        for directory in args.sample_dirs[:2]:
            path = Path(directory)/'call.json'
            original = json.loads(path.read_text())
            for field in required:
                record = copy.deepcopy(original)
                record['settings'].pop(field)
                path.write_text(json.dumps(record))
                with self.subTest(sample=record['sample'],missing=field), \
                        mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                        mock.patch.object(call,'count_sample_candidates') as counts:
                    with self.assertRaisesRegex(ValueError,'missing scientific settings'):
                        call.prepare_family(args)
                    counts.assert_not_called()
            path.write_text(json.dumps(original))
        self.assertFalse(Path(args.output_prefix+'.counts.tsv').exists())

    def test_family_rejects_manifest_without_either_allele_fraction_setting(self):
        args = self.family_fixture()
        for directory in args.sample_dirs[:2]:
            path = Path(directory)/'call.json'
            original = json.loads(path.read_text())
            record = copy.deepcopy(original)
            record['settings'].pop('filter_min_allele_fraction',None)
            record['settings'].pop('discovery_vaf',None)
            path.write_text(json.dumps(record))
            with self.subTest(sample=record['sample']), \
                    mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                    mock.patch.object(call,'count_sample_candidates') as counts:
                with self.assertRaisesRegex(ValueError,'missing its allele-fraction filter setting'):
                    call.prepare_family(args)
                counts.assert_not_called()
            path.write_text(json.dumps(original))
        self.assertFalse(Path(args.output_prefix+'.counts.tsv').exists())

    def test_family_evidence_uses_evidence_quality_not_assembly_quality(self):
        args = self.family_fixture()
        for directory in args.sample_dirs:
            path = Path(directory)/'call.json'
            record = json.loads(path.read_text());record['settings']['min_baseq']=35
            path.write_text(json.dumps(record))
        args.settings_json=json.dumps(dict(min_baseq=35))
        with mock.patch.object(call,'validate_rcrs',return_value='synthetic'), \
                mock.patch.object(call,'count_sample_candidates',side_effect=self.fake_counts) as counts:
            result=call.prepare_family(args)
        self.assertEqual(result['settings']['assembly_min_baseq'],10)
        self.assertTrue(all(c.kwargs['min_baseq']==35 for c in counts.call_args_list))

    def test_family_rejects_incomplete_duplicate_and_inconsistent_samples(self):
        args=self.family_fixture()
        original=copy.deepcopy(args)
        with mock.patch.object(call,'validate_rcrs',return_value='synthetic'):
            args.sample_dirs=args.sample_dirs[:2]
            with self.assertRaisesRegex(ValueError,'Missing trio'):
                call.prepare_family(args)
            args=copy.deepcopy(original)
            args.sample_dirs[1]=args.sample_dirs[0]
            with self.assertRaisesRegex(ValueError,'exactly once'):
                call.prepare_family(args)
            args=copy.deepcopy(original)
            path=Path(args.sample_dirs[0])/'call.json'
            record=json.loads(path.read_text())
            record['status']='failed';path.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError,'incomplete'):
                call.prepare_family(args)
            record['status']='complete';record['settings']['min_mapq']=10;path.write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError,'settings disagree'):
                call.prepare_family(args)
        self.assertFalse(Path(args.output_prefix+'.counts.tsv').exists())


if __name__=='__main__':
    unittest.main()
