"""Independent small-BAM expectations for fragment coverage and descriptive QC."""
import csv
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import pysam

SCRIPTS = Path(__file__).resolve().parents[1] / 'workflow/scripts'
sys.path.insert(0, str(SCRIPTS))
import mtdna_qc as QC
import mtdna_pileup as PILEUP


class FragmentQCTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='mtdna-qc-')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.header = {'HD': {'VN': '1.6', 'SO': 'coordinate'},
                       'SQ': [{'SN': 'chrM', 'LN': 16569}],
                       'RG': [{'ID': 'rg', 'SM': 'S'}, {'ID': 'rg2', 'SM': 'S'}]}

    def read(self, name, start=990, seq='A' * 30, read2=False, reverse=False,
             quality=40, mapq=60, flags=0, cigar=None, rg='rg'):
        read = pysam.AlignedSegment()
        read.query_name = name
        read.query_sequence = seq
        read.query_qualities = pysam.qualitystring_to_array(chr(quality + 33) * len(seq))
        read.flag = 1 | (128 if read2 else 64) | (16 if reverse else 0) | flags
        read.reference_id = 0
        read.reference_start = start
        read.mapping_quality = mapq
        read.cigarstring = cigar or str(len(seq)) + 'M'
        read.next_reference_id = 0
        read.next_reference_start = start
        read.set_tag('RG', rg)
        return read

    def bam(self, reads, name='reads.bam'):
        p = self.root / name
        with pysam.AlignmentFile(str(p), 'wb', header=self.header) as stream:
            for read in sorted(reads, key=lambda r: (r.reference_start, r.query_name, r.flag)):
                stream.write(read)
        pysam.index(str(p))
        return p

    def coverage(self, reads, start=980, end=1040):
        with pysam.AlignmentFile(str(self.bam(reads)), 'rb') as bam:
            return QC.fragment_coverage(bam, 'chrM', start, end)

    def test_overlapping_mates_count_once_and_disagreement_counts_neither(self):
        a = self.read('agree')
        b = self.read('agree', read2=True, reverse=True)
        c = self.read('disagree')
        d = self.read('disagree', seq='A' * 9 + 'G' + 'A' * 20, read2=True)
        depth, raw, diagnostic = self.coverage([a, b, c, d])
        self.assertEqual(raw[19], 4)
        self.assertEqual(depth[19], 1)
        self.assertEqual(depth[20], 2)
        self.assertEqual(depth[9], 0)
        self.assertEqual(diagnostic['discordant_base_observation_events'], 1)
        self.assertEqual(diagnostic['overlapping_base_observation_events'], 60)

    def test_quality_filtered_mate_does_not_erase_good_observation(self):
        good = self.read('pair')
        low = self.read('pair', seq='G' * 30, read2=True, quality=29)
        depth, raw, _ = self.coverage([good, low])
        self.assertEqual(list(depth), list(raw))
        self.assertEqual(depth[19], 1)

    def test_three_primary_observations_do_not_over_subtract(self):
        reads = [self.read('ambiguous'), self.read('ambiguous', read2=True),
                 self.read('ambiguous', start=1000, seq='A' * 10)]
        depth, raw, _ = self.coverage(reads)
        self.assertEqual((raw[19], depth[19]), (2, 1))
        self.assertEqual((raw[20], depth[20]), (3, 0))
        self.assertEqual((raw[30], depth[30]), (2, 1))
        self.assertGreaterEqual(int(np.min(depth)), 0)

    def test_nonoverlapping_mates_and_read_groups_are_separate(self):
        reads = [self.read('pair', seq='A' * 10), self.read('pair', start=1010, seq='A' * 10, read2=True),
                 self.read('same', seq='A' * 10, rg='rg'), self.read('same', seq='A' * 10, rg='rg2')]
        depth, _, _ = self.coverage(reads)
        self.assertEqual(depth[19], 3)
        self.assertEqual(depth[25], 0)
        self.assertEqual(depth[35], 1)

    def test_high_quality_ambiguous_base_is_excluded_from_both_depth_definitions(self):
        reads = [self.read('pair', seq='A' * 9 + 'N' + 'A' * 20),
                 self.read('pair', seq='G' * 30, read2=True)]
        path = self.bam(reads)
        with pysam.AlignmentFile(str(path), 'rb') as bam:
            depth, raw, _ = QC.fragment_coverage(bam, 'chrM', 980, 1040)
            counts, _ = PILEUP._count_interval(bam, 'chrM', 1000, 'A', ['G'], 20, 30)
        self.assertEqual((raw[19], depth[19], counts['depth']), (1, 1, 1))
        self.assertEqual(depth[20], 0)  # two eligible disagreeing bases

    def test_read_flags_mapping_quality_and_mate_requirements(self):
        reads = [self.read('good'), self.read('mapq', mapq=19),
                 *[self.read(str(bit), flags=bit) for bit in (256, 512, 1024, 2048, 8)]]
        nuclear = self.read('nuclear'); nuclear.next_reference_id = -1
        depth, _, _ = self.coverage(reads + [nuclear])
        self.assertEqual(depth[19], 1)

    def test_cigar_deletion_skip_and_insertion_base_coordinates(self):
        reads = [self.read('deletion', seq='A' * 20, cigar='10M1D10M'),
                 self.read('insertion', seq='A' * 10 + 'G' + 'A' * 10, cigar='10M1I10M'),
                 self.read('skip', seq='A' * 20, cigar='10M1N10M')]
        depth, _, _ = self.coverage(reads)
        self.assertEqual(depth[19], 3)
        self.assertEqual(depth[20], 1)
        self.assertEqual(depth[21], 3)

    def test_every_site_matches_independent_existing_snv_counter(self):
        reads = [self.read('pair'), self.read('pair', seq='A' * 9 + 'G' + 'A' * 20, read2=True),
                 self.read('quality', seq='C' * 30, quality=35), self.read('ambiguous'),
                 self.read('ambiguous', start=995), self.read('indel', seq='A' * 20, cigar='10M2D10M')]
        path = self.bam(reads)
        with pysam.AlignmentFile(str(path), 'rb') as bam:
            depth, _, _ = QC.fragment_coverage(bam, 'chrM', 980, 1040)
            for i, observed in enumerate(depth):
                expected, _ = PILEUP._count_interval(bam, 'chrM', 981 + i, 'A', ['G'], 20, 30)
                self.assertEqual(observed, expected['depth'], 'position ' + str(981 + i))

    def test_variant_representative_observation_and_bias_fields(self):
        reads = [self.read('alt', seq='G' * 30, quality=35),
                 self.read('alt', seq='G' * 30, read2=True, reverse=True, quality=40),
                 self.read('ref', quality=32, mapq=45)]
        with pysam.AlignmentFile(str(self.bam(reads)), 'rb') as bam:
            row = QC.variant_metrics(bam, dict(chrom='chrM', pos=1000, ref='A', alt='G'), 'S', 0, 20, 30)
        self.assertEqual((row['depth'], row['alt_reverse'], row['ref_forward']), (2, 1, 1))
        self.assertEqual(row['alt_mean_baseq'], 40)
        self.assertEqual(row['ref_mean_mapq'], 45)
        self.assertEqual(row['vaf'], .5)
        self.assertEqual(row['alt_mean_distance_to_read_end'], 9)
        self.assertAlmostEqual(row['alt_mean_read_position'], 20 / 29)
        self.assertEqual(row['alt_f1r2'], 1)
        self.assertEqual(row['numt_status'], 'UNKNOWN')

    def test_original_read_qc_flags_histograms_and_insert_median(self):
        a = self.read('proper1', flags=2); a.template_length = 250
        b = self.read('proper2', flags=2); b.template_length = 400
        clipped = self.read('clipped', cigar='5S25M', flags=1024, mapq=30)
        secondary = self.read('secondary', flags=256)
        data = QC.original_read_qc(self.bam([a, b, clipped, secondary]), None, 'S', 'chrM')
        self.assertEqual(data['flags']['duplicate'], 1)
        self.assertEqual(data['flags']['secondary'], 1)
        self.assertEqual(data['duplicate_fraction'], .25)
        self.assertEqual(data['mean_mapq'], 50)
        self.assertEqual(data['mean_baseq'], 40)
        self.assertEqual(data['soft_clipped_fraction'], 1 / 3)
        self.assertEqual(data['median_insert_size'], 325)

    def test_zero_depth_and_masked_reference_are_not_missing_or_callable(self):
        ref = 'A' * 16568 + 'N'
        d = np.zeros(16569, dtype=int); d[-1] = 1000
        summary = QC.coverage_summary(d, ref)
        self.assertEqual(summary['usable_bases'], 16568)
        self.assertEqual(summary['mean_depth'], 0)
        self.assertIsNone(summary['depth_cv'])
        self.assertEqual(summary['breadth']['100'], 0)
        self.assertTrue(all(r['fraction_bases_probability_ge_95'] == 0 for r in summary['nominal_binomial_support']))
        self.assertEqual(summary['empirical_callability_status'], 'UNKNOWN')

    def test_invalid_interval_and_negative_depth_rejected(self):
        with pysam.AlignmentFile(str(self.bam([])), 'rb') as bam:
            with self.assertRaises(ValueError):
                QC.fragment_coverage(bam, 'chrM', 100, 100)
        with self.assertRaises(ValueError):
            QC.coverage_summary(np.full(16569, -1), 'A' * 16569)

    def test_complete_manifest_circular_ownership_and_unknown_statuses(self):
        standard = self.bam([self.read('standard', start=990), self.read('unowned', start=0)], 'standard.bam')
        shifted = self.bam([self.read('origin', start=8569, seq='G' * 30)], 'shifted.bam')
        ref = self.root / 'reference.fa'
        ref.write_text('>chrM\n' + 'A' * 16569 + '\n'); pysam.faidx(str(ref))
        candidates = self.root / 'candidates.json'
        candidates.write_text(json.dumps([dict(chrom='chrM', pos=1, ref='A', alt='G'),
                                           dict(chrom='chrM', pos=1000, ref='A', alt='G')]))
        manifest = self.root / 'call.json'
        manifest.write_text(json.dumps(dict(status='complete', sample='S', settings=dict(contig='chrM', shift=8000),
            reference=str(ref), candidates=str(candidates), final_alignments={
                'standard': dict(bam=str(standard), reference=str(ref), rotation=0),
                'shifted': dict(bam=str(shifted), reference=str(ref), rotation=8000)})))
        prefix = self.root / 'qc'
        with mock.patch.object(QC, 'validate_rcrs', return_value=None):
            result = QC.compute_qc(manifest, prefix)
        self.assertEqual(result['status'], 'complete')
        self.assertEqual(result['coverage']['usable_bases'], 16569)
        self.assertTrue(all(v == 'UNKNOWN' for v in result['external_assessments'].values()))
        self.assertIsNone(result['metrics']['duplicate_fraction'])
        with Path(str(prefix) + '.coverage.tsv').open() as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual((rows[0]['alignment'], rows[0]['fragment_depth'], rows[0]['read_depth']), ('shifted', '1', '1'))
        self.assertEqual(rows[999]['fragment_depth'], '1')
        with Path(str(prefix) + '.variants.tsv').open() as handle:
            variants = list(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual(variants[0]['alt_forward'], '1')
        self.assertEqual(variants[1]['vaf'], '0.0')
        with self.assertRaises(FileExistsError):
            QC.compute_qc(manifest, prefix)
        manifest.write_text(json.dumps(dict(status='failed')))
        with self.assertRaisesRegex(ValueError, 'completed'):
            QC.compute_qc(manifest, self.root / 'other')


if __name__ == '__main__':
    unittest.main()
