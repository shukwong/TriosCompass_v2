"""QC reporting preserves unavailable evidence, identities and measured values."""
import csv
import hashlib
import importlib.util
import json
from html.parser import HTMLParser
import subprocess
import sys
from pathlib import Path
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'workflow/scripts/mtdna_qc_report.py'
spec = importlib.util.spec_from_file_location('mtdna_qc_report', SCRIPT)
REPORT = importlib.util.module_from_spec(spec)
spec.loader.exec_module(REPORT)


class QcReportTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='mtdna-report-')
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def qc(self, sample='mixture', **metrics):
        path = self.root / ('sample' + str(len(list(self.root.glob('sample*.json')))) + '.json')
        path.write_text(json.dumps(dict(schema_version=1, status='complete', sample=sample,
            metrics=dict(final_fragment_mean_depth=1000, final_fragment_median_depth=1000,
                         original_read_mean_depth=1800, **metrics),
            external_assessments={'contamination': 'UNKNOWN'}, limitations=[])))
        return path

    def family(self, sample='mixture', family='FAM', **values):
        path = self.root / ('family' + str(len(list(self.root.glob('family*.json')))) + '.json')
        row = dict(sample=sample, mt_mean_depth=1800, autosomal_median_depth=50, mtcn=72,
                   qc_pass=False, qc_reasons='identity_status_unknown', contamination_status='UNKNOWN', identity_status='UNKNOWN')
        row.update(values)
        path.write_text(json.dumps(dict(family=family, sample_qc=[row])))
        return path


    def comparison(self, sample='mixture', **updates):
        artifact = self.root / 'comparison evidence.tsv'
        artifact.write_text('allele\tstatus\n73A>G\tconcordant\n')
        data = dict(schema_version=1, status='complete', comparison_type='external_reference_comparison',
                    sample=sample, title='HG002 HPRC comparison',
                    description=['Comparison of preserved calls with published reference evidence.'],
                    summary=[dict(metric='Compared sites', value=1)],
                    tables=[dict(title='Published sites', columns=[dict(key='allele', label='Allele'),
                                dict(key='vaf', label='Measured VAF')],
                                 rows=[dict(allele='73A>G', vaf='99.9876%')])],
                    limitations=['Sample material may differ.'],
                    sources=[dict(label='Publication', url='https://example.org/paper')],
                    artifacts=[dict(label='Allele evidence', path=artifact.name)])
        data.update(updates)
        path = self.root / 'comparison.json'
        path.write_text(json.dumps(data))
        return path

    def test_standalone_mixture_keeps_zero_distinct_from_unknown(self):
        qc = self.qc(duplicate_fraction=0, breadth_ge_500=1)
        prefix = self.root / 'report' / 'mixture'
        result = REPORT.build_report([qc], [], prefix)
        self.assertEqual(result['status'], 'complete')
        data = json.loads(Path(str(prefix) + '_mqc.json').read_text())['data']['mixture']
        self.assertEqual(data['duplicate_fraction'], 0)
        self.assertIsNone(data['contamination_mt'])
        self.assertEqual(data['family_eligibility'], 'NOT_ASSESSED')
        self.assertEqual(data['empirical_callability_status'], 'UNKNOWN')
        self.assertEqual(data['haplogroup_status'], 'UNKNOWN')
        with Path(str(prefix) + '.tsv').open() as stream:
            row = next(csv.DictReader(stream, delimiter='\t'))
        self.assertEqual(row['duplicate_fraction'], '0')
        self.assertEqual(row['contamination_mt'], 'NA')
        self.assertEqual(row['breadth_ge_500'], '1')
        self.assertEqual(row['haplogroup_status'], 'UNKNOWN')
        self.assertIn('100%', Path(str(prefix) + '.html').read_text())
        self.assertIn('single haplogroup interpretation is unsuitable for the six-donor SMaHT mixture',
                      Path(str(prefix) + '.html').read_text())
        for item in result['outputs'].values():
            self.assertEqual(hashlib.sha256(Path(item['path']).read_bytes()).hexdigest(), item['sha256'])

    def test_imported_evidence_never_invents_fragment_metrics(self):
        family = self.family(contamination_mt=0.001, contamination_status='PASS', identity_status='PASS', qc_pass=True, qc_reasons='')
        rows, _, _ = REPORT.read_inputs([], [family])
        row = rows['FAM:mixture']
        self.assertEqual(row['original_read_mean_depth'], 1800)
        self.assertIsNone(row['final_fragment_mean_depth'])
        self.assertEqual(row['measurement_status'], 'NOT_MEASURED')
        self.assertEqual(row['family_eligibility'], 'QUALIFIED')
        self.assertEqual(row['contamination_status'], 'PASS')
        self.assertEqual(row['numt_status'], 'UNKNOWN')
        self.assertEqual(row['haplogroup_status'], 'UNKNOWN')

    def test_biological_eligibility_does_not_change_measured_qc(self):
        qc = self.qc(mtcn=800)
        family = self.family(mtcn=800, qc_reasons='mtcn_out_of_range')
        rows, _, _ = REPORT.read_inputs([qc], [family])
        row = rows['FAM:mixture']
        self.assertEqual(row['mtcn'], 800)
        self.assertEqual(row['measurement_status'], 'METRICS_COMPUTED')
        self.assertEqual(row['family_eligibility'], 'NOT_QUALIFIED')
        self.assertEqual(row['final_fragment_mean_depth'], 1000)
        # Independently supplied assessment status is retained through both
        # supported spellings, without changing family eligibility or metrics.
        for key, value, expected in [('haplogroup', {'status': 'PASS'}, 'PASS'),
                                     ('haplogroup_status', 'FAIL', 'FAIL'),
                                     ('haplogroup', 'H1', 'UNKNOWN')]:
            with self.subTest(key=key, value=value):
                data = json.loads(qc.read_text())
                data['external_assessments'] = {key: value}
                qc.write_text(json.dumps(data))
                result, _, _ = REPORT.read_inputs([qc], [family])
                self.assertEqual(result['FAM:mixture']['haplogroup_status'], expected)
                self.assertEqual(result['FAM:mixture']['family_eligibility'], 'NOT_QUALIFIED')
                self.assertEqual(result['FAM:mixture']['final_fragment_mean_depth'], 1000)

    def test_duplicate_samples_and_family_rows_are_rejected(self):
        a, b = self.qc(), self.qc()
        with self.assertRaisesRegex(ValueError, 'duplicate sample'):
            REPORT.read_inputs([a, b], [])
        family = self.family()
        with self.assertRaisesRegex(ValueError, 'Duplicate family/sample'):
            REPORT.read_inputs([], [family, family])

    def test_repeated_sample_across_families_has_distinct_rows(self):
        qc = self.qc()
        a, b = self.family(family='A'), self.family(family='B')
        rows, _, _ = REPORT.read_inputs([qc], [a, b])
        self.assertEqual(set(rows), {'A:mixture', 'B:mixture'})

    def test_invalid_numeric_metrics_and_incomplete_results_fail_closed(self):
        for value in (-1, float('nan'), float('inf'), True, '100'):
            with self.subTest(value=value), self.assertRaises(ValueError):
                REPORT.numeric_metrics({'final_fragment_mean_depth': value})
        with self.assertRaisesRegex(ValueError, 'exceeds one'):
            REPORT.numeric_metrics({'duplicate_fraction': 1.1})
        qc = self.qc()
        data = json.loads(qc.read_text()); data['status'] = 'running'; qc.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, 'complete'):
            REPORT.read_inputs([qc], [])

    def test_report_escapes_untrusted_labels_and_qc_reasons(self):
        sample = '<script>alert("bad")</script>'
        qc = self.qc(sample=sample)
        family = self.family(sample=sample, qc_reasons='<img src=x onerror=alert(1)>')
        prefix = self.root / 'escaped'
        REPORT.build_report([qc], [family], prefix)
        text = prefix.with_suffix('.html').read_text()
        self.assertNotIn('<script>', text)
        self.assertNotIn('<img src=x', text)
        self.assertIn('&lt;script&gt;', text)
        self.assertIn('&lt;img', text)

    def test_benchmark_failure_does_not_appear_as_accuracy_validation(self):
        benchmark = {'status': 'failed', 'error': '<script>missing reads</script>', 'truth_audit': {'evaluable_alleles': 120}}
        text = REPORT.benchmark_html(benchmark)
        self.assertIn('No completed read benchmark is available', text)
        self.assertNotIn('<script>', text)
        self.assertNotIn('<th>Precision</th>', text)

    def test_complete_benchmark_displays_denominator_and_scope(self):
        benchmark = {'status': 'complete', 'sample': 'SMaHT', 'truth_audit': {'evaluable_alleles': 120},
                     'metrics': {'SNV': {'caller_pass': {'truth_alleles': 112, 'query_alleles': 101,
                     'tp': 100, 'fp': 1, 'fn': 12, 'precision': 100 / 101, 'recall': 100 / 112, 'f1': 200 / 213}}},
                     'snv_vaf_vs_nominal': {'measured_truth_alleles': 112, 'rmse': 0.01}}
        text = REPORT.benchmark_html(benchmark)
        self.assertIn('112', text)
        self.assertIn('caller_pass', text)
        self.assertIn('does not measure trio', text)
        self.assertIn('not haplotype-equivalent', text)

    def test_coverage_uses_usable_bases_and_rejects_unsorted_positions(self):
        qc = self.qc()
        track = qc.with_suffix('.coverage.tsv')
        track.write_text('pos\tfragment_depth\tusable_base\n1\t100\t1\n2\t0\t0\n3\t100\t1\n')
        plot = REPORT.coverage_svg(track)
        self.assertIn('100×', plot)
        # The unusable N base does not create a zero minimum in the 100-bp bin.
        self.assertNotIn(',180.00', plot)
        track.write_text('pos\tfragment_depth\n2\t1\n1\t1\n')
        with self.assertRaisesRegex(ValueError, 'unordered'):
            REPORT.build_report([qc], [], self.root / 'invalid')
        self.assertFalse((self.root / 'invalid.html').exists())

    def test_quality_comparison_reports_denominator_bias_without_relabeling(self):
        qc = self.qc()
        path = qc.with_suffix('.variants.tsv')
        row = dict(pos=12406, ref='G', alt='A', evidence_method='fragment_snv',
                   source_caller_filters='NO_SINGLETON_CALL', min_baseq=30,
                   comparison_min_baseq=20, depth=100, comparison_depth=1000,
                   ref_forward=1, ref_reverse=89, alt_forward=5, alt_reverse=5,
                   comparison_ref_forward=490, comparison_ref_reverse=490,
                   comparison_alt_forward=10, comparison_alt_reverse=10)
        with path.open('w') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(row), delimiter='\t')
            writer.writeheader(); writer.writerow(row)
        text = REPORT.quality_sensitivity_html(path)
        self.assertIn('2.000% → 10.000%', text)
        self.assertIn('NO_SINGLETON_CALL', text)
        self.assertIn('20 → 30', text)
        self.assertIn('Caller filters and reporting thresholds are unchanged', text)
        self.assertIn('Support ratios in the download may therefore exceed one', text)
        self.assertNotIn('PASS', text)
        # Reject corrupt diagnostic input before producing a completed report.
        row['comparison_depth'] = float('nan')
        with path.open('w') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(row), delimiter='\t')
            writer.writeheader(); writer.writerow(row)
        with self.assertRaisesRegex(ValueError, 'Invalid base-quality comparison'):
            REPORT.build_report([qc], [], self.root / 'corrupt_quality')
        self.assertFalse((self.root / 'corrupt_quality.html').exists())

    def test_historical_quality_comparison_is_unmeasured(self):
        path = self.root / 'old.variants.tsv'
        path.write_text('pos\tref\talt\n73\tA\tG\n')
        self.assertIn('not measured', REPORT.quality_sensitivity_html(path))


    def test_external_comparison_preserves_qc_and_records_local_artifacts(self):
        qc = self.qc(mtcn=800)
        family = self.family(mtcn=800, qc_reasons='mtcn_out_of_range')
        comparison = self.comparison()
        before, after = self.root / 'before', self.root / 'report' / 'after'
        REPORT.build_report([qc], [family], before)
        receipt = REPORT.build_report([qc], [family], after, external_comparison_json=comparison)
        for suffix in ('.tsv', '_mqc.json'):
            self.assertEqual(Path(str(before) + suffix).read_bytes(), Path(str(after) + suffix).read_bytes())
        rendered = after.with_suffix('.html').read_text()
        self.assertIn('External reference comparison', rendered)
        self.assertIn('99.9876%', rendered)
        self.assertIn('a complete mtDNA truth set', rendered)
        self.assertIn('clinical detection limit or trio accuracy', rendered)
        self.assertIn('../comparison%20evidence.tsv', rendered)
        fingerprints = {item['path']: item['sha256'] for item in receipt['inputs']}
        for path in (comparison, self.root / 'comparison evidence.tsv'):
            self.assertEqual(fingerprints[str(path.resolve())], hashlib.sha256(path.read_bytes()).hexdigest())
        self.assertIn('UNKNOWN', Path(str(after) + '_mqc.json').read_text())

    def test_external_comparison_uses_exact_samples_in_family_only_inputs(self):
        family = self.family(sample='colon:sample', family='FAM')
        comparison = self.comparison(sample='colon:sample')
        REPORT.build_report([], [family], self.root / 'family_report', external_comparison_json=comparison)
        comparison = self.comparison(sample='sample')
        with self.assertRaisesRegex(ValueError, 'sample is absent'):
            REPORT.build_report([], [family], self.root / 'wrong_family_report', external_comparison_json=comparison)
        self.assertFalse((self.root / 'wrong_family_report.html').exists())

    def test_external_comparison_rejects_incomplete_or_malformed_receipts(self):
        qc = self.qc()
        malformed = [dict(status='running'), dict(schema_version=True),
                     dict(sample='different'), dict(comparison_type='truth_benchmark'),
                     dict(description='not a list'), dict(summary=[dict(metric='VAF', value=float('inf'))]),
                     dict(summary=[dict(metric='VAF', value={'nested': 1})]),
                     dict(tables=[dict(title='sites', columns=[dict(key='vaf', label='VAF')], rows=[dict(typo=1)])]),
                     dict(tables=[dict(title='sites', columns=[dict(key='a', label='A'), dict(key='a', label='B')], rows=[])])]
        for index, change in enumerate(malformed):
            with self.subTest(change=change):
                comparison = self.comparison(**change)
                prefix = self.root / ('malformed' + str(index))
                with self.assertRaises(ValueError):
                    REPORT.build_report([qc], [], prefix, external_comparison_json=comparison)
                self.assertFalse(prefix.with_suffix('.html').exists())

    def test_external_comparison_escapes_text_and_rejects_unsafe_source_urls(self):
        qc = self.qc()
        comparison = self.comparison(title='<script>bad</script>',
            description=['<img src=x onerror=alert(1)>'],
            summary=[dict(metric='<b>metric</b>', value='<script>value</script>')],
            tables=[dict(title='<i>table</i>', columns=[dict(key='allele', label='<u>column</u>')],
                         rows=[dict(allele='<script>allele</script>')])],
            limitations=['<script>limit</script>'],
            sources=[dict(label='<img>source', url='https://example.org/?a=1&b=2')])
        prefix = self.root / 'escaped_comparison'
        REPORT.build_report([qc], [], prefix, external_comparison_json=comparison)
        rendered = prefix.with_suffix('.html').read_text()
        self.assertNotIn('<script>', rendered)
        self.assertNotIn('<img', rendered)
        self.assertIn('&lt;script&gt;bad&lt;/script&gt;', rendered)
        self.assertIn('https://example.org/?a=1&amp;b=2', rendered)
        for url in ('javascript:alert(1)', '//example.org/paper', 'ftp://example.org/paper',
                    'https://name:password@example.org/paper', 'https://example.org/\npaper'):
            comparison = self.comparison(sources=[dict(label='Publication', url=url)])
            with self.subTest(url=url), self.assertRaisesRegex(ValueError, 'source URL'):
                REPORT.build_report([qc], [], self.root / 'invalid_source', external_comparison_json=comparison)
        self.assertFalse((self.root / 'invalid_source.html').exists())

    def test_external_comparison_requires_existing_local_artifact_files(self):
        qc = self.qc()
        for path in ('missing.tsv', str(self.root), 'https://example.org/data.tsv'):
            comparison = self.comparison(artifacts=[dict(label='Evidence', path=path)])
            with self.subTest(path=path), self.assertRaisesRegex(ValueError, 'artifact'):
                REPORT.build_report([qc], [], self.root / 'invalid_artifact', external_comparison_json=comparison)
        self.assertFalse((self.root / 'invalid_artifact.html').exists())


    def test_multiple_external_comparisons_preserve_seven_sample_qc_and_distinct_sections(self):
        samples = ['HG002', 'HG003', 'HG004', 'mixture', 'NA12878', 'NA12891', 'NA12892']
        qcs = [self.qc(sample=sample, mtcn=100 + index) for index, sample in enumerate(samples)]
        comparisons = []
        evidence_labels = ['Preserved HG002 consensus', 'NA12878 MitoRS', 'NA12878 Sanger']
        for index, (sample, label) in enumerate(zip(['HG002', 'NA12878', 'NA12878'], evidence_labels)):
            path = self.comparison(sample=sample, title='External evidence',
                                   summary=[dict(metric='Evidence source', value=label)])
            target = self.root / ('comparison_' + str(index) + '.json')
            path.rename(target)
            comparisons.append(target)
        before, after = self.root / 'seven_before', self.root / 'seven_after'
        REPORT.build_report(qcs, [], before)
        receipt = REPORT.build_report(qcs, [], after, external_comparison_json=comparisons)
        for suffix in ('.tsv', '_mqc.json'):
            self.assertEqual(Path(str(before) + suffix).read_bytes(), Path(str(after) + suffix).read_bytes())
        self.assertEqual(len(receipt['samples']), 7)

        class Sections(HTMLParser):
            def __init__(self):
                super().__init__()
                self.sections = []
                self.current = None

            def handle_starttag(self, tag, attrs):
                if tag == 'section':
                    self.current = dict(attrs)
                    self.current['text'] = []
                    self.sections.append(self.current)

            def handle_endtag(self, tag):
                if tag == 'section':
                    self.current = None

            def handle_data(self, text):
                if self.current is not None:
                    self.current['text'].append(text)

        parsed = Sections()
        parsed.feed(after.with_suffix('.html').read_text())
        self.assertEqual([item['id'] for item in parsed.sections],
                         ['external-reference-comparison', 'external-reference-comparison-2', 'external-reference-comparison-3'])
        self.assertEqual([item['data-comparison-sample'] for item in parsed.sections], ['HG002', 'NA12878', 'NA12878'])
        for section, expected in zip(parsed.sections, evidence_labels):
            self.assertIn(expected, section['text'])
            for other in set(evidence_labels) - {expected}:
                self.assertNotIn(other, section['text'])
        recorded_inputs = {item['path']: item['sha256'] for item in receipt['inputs']}
        for path in comparisons:
            self.assertEqual(recorded_inputs[str(path.resolve())], hashlib.sha256(path.read_bytes()).hexdigest())

    def test_single_external_comparison_path_and_list_are_equivalent(self):
        qc, comparison = self.qc(), self.comparison()
        a, b = self.root / 'single_path', self.root / 'single_list'
        REPORT.build_report([qc], [], a, external_comparison_json=comparison)
        REPORT.build_report([qc], [], b, external_comparison_json=[comparison])
        for suffix in ('.html', '.tsv', '_mqc.json'):
            self.assertEqual(Path(str(a) + suffix).read_bytes(), Path(str(b) + suffix).read_bytes())

    def test_multiple_external_comparisons_fail_before_writing_on_invalid_later_input(self):
        qc = self.qc(sample='NA12878')
        valid = self.comparison(sample='NA12878')
        first = self.root / 'first.json'
        valid.rename(first)
        invalid = self.comparison(sample='NA12878_extra')
        for paths, message in [([first, invalid], 'sample is absent'),
                               ([first, str(first)], 'Duplicate external comparison'),
                               ([first, None], 'only paths')]:
            with self.subTest(paths=paths), self.assertRaisesRegex(ValueError, message):
                REPORT.build_report([qc], [], self.root / 'invalid_multiple', external_comparison_json=paths)
            self.assertFalse((self.root / 'invalid_multiple.html').exists())

    def test_cli_accepts_multiple_external_comparison_paths(self):
        qc1, qc2 = self.qc(sample='HG002'), self.qc(sample='NA12878')
        first = self.comparison(sample='HG002')
        saved = self.root / 'hg002.json'
        first.rename(saved)
        second = self.comparison(sample='NA12878')
        prefix = self.root / 'cli_multiple'
        result = subprocess.run([sys.executable, str(SCRIPT), '--qc-jsons', str(qc1), str(qc2),
                                 '--output-prefix', str(prefix), '--external-comparison-json', str(saved), str(second)],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        rendered = prefix.with_suffix('.html').read_text()
        self.assertEqual(rendered.count('<section id="external-reference-comparison"'), 1)
        self.assertEqual(rendered.count('<section id="external-reference-comparison-2"'), 1)
        self.assertEqual(json.loads(result.stdout)['samples'], ['HG002', 'NA12878'])


if __name__ == '__main__':
    unittest.main()
