"""Mitochondrial candidate translation and fragment-count evidence regressions."""

import importlib.util
from pathlib import Path
import tempfile
import unittest

import pysam

SCRIPT = Path(__file__).resolve().parents[1] / 'workflow/scripts/mtdna_pileup.py'
SPEC = importlib.util.spec_from_file_location('mtdna_pileup', SCRIPT)
PILEUP = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PILEUP)


class CandidateTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='mtdna-candidate-')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.reference = 'A' * 16569

    def vcf(self, rows, name='calls.vcf'):
        path = self.root / name
        path.write_text('##fileformat=VCFv4.3\n##contig=<ID=chrM,length=16569>\n'
                        '##FILTER=<ID=strand_bias,Description="Synthetic">\n'
                        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Frequency">\n'
                        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n' +
                        ''.join('\t'.join(['chrM', str(pos), '.', ref, alt, '.', filt, '.', 'AF', af]) + '\n'
                                for pos, ref, alt, filt, af in rows))
        return path

    def test_shifted_reference_coordinates_and_owner_regions(self):
        vcf = self.vcf([(8570, 'A', 'G', 'PASS', '.9'), (9569, 'A', 'T', 'PASS', '.1')])
        records, skipped = PILEUP.load_candidates(vcf, self.reference, self.reference, shift=8000, control_only=True)
        self.assertEqual([(r['pos'], r['alt']) for r in records], [(1, 'G')])
        self.assertEqual(skipped, [])
        records, _ = PILEUP.load_candidates(vcf, self.reference, self.reference, shift=8000, control_only=False)
        self.assertEqual(records[0]['pos'], 1000)

    def test_self_reference_snv_translation_and_reversion(self):
        calling = self.reference[:999] + 'C' + self.reference[1000:]
        vcf = self.vcf([(1000, 'C', 'T,A', 'PASS', '.1,.2')])
        records, skipped = PILEUP.load_candidates(vcf, self.reference, calling, sample='S')
        self.assertEqual([(r['pos'], r['ref'], r['alt']) for r in records], [(1000, 'A', 'T')])
        self.assertEqual(skipped[0]['reason'], 'alternate_is_original_reference')
        self.assertAlmostEqual(records[0]['sources'][0]['af'], .1)
        self.assertEqual(records[0]['sources'][0]['source_ref'], 'C')

    def test_multiallelic_sources_and_indel_normalization(self):
        vcf = self.vcf([(1000, 'A', 'G,T', 'strand_bias', '.2,.3')])
        records, _ = PILEUP.load_candidates(vcf, self.reference, self.reference)
        self.assertEqual([r['alt'] for r in records], ['G', 'T'])
        self.assertEqual(records[0]['sources'][0]['filters'], ['strand_bias'])
        self.assertAlmostEqual(records[1]['sources'][0]['af'], .3)
        ref = 'G' + 'A' * 16568
        self.assertEqual(PILEUP.normalize_allele(4, 'AA', 'A', ref), (1, 'GA', 'G'))
        self.assertEqual(PILEUP.normalize_allele(4, 'A', 'AA', ref), (1, 'G', 'GA'))

    def test_cross_origin_calls_are_explicitly_retained_as_skipped(self):
        vcf = self.vcf([(8569, 'AA', 'A', 'PASS', '.2')])
        records, skipped = PILEUP.load_candidates(vcf, self.reference, self.reference, shift=8000)
        self.assertEqual(records, [])
        self.assertEqual(skipped[0]['reason'], 'reference_span_crosses_origin')
        self.assertEqual(skipped[0]['source_pos'], 8569)

    def test_inconsistent_reference_sample_and_symbolic_alleles(self):
        vcf = self.vcf([(1000, 'C', 'T', 'PASS', '.2')])
        with self.assertRaisesRegex(ValueError, 'REF'):
            PILEUP.load_candidates(vcf, self.reference, self.reference)
        with self.assertRaisesRegex(ValueError, 'sample'):
            PILEUP.load_candidates(vcf, self.reference, self.reference, sample='other')
        symbolic = self.vcf([(1000, 'A', '<DEL>', 'PASS', '.2')], name='symbolic.vcf')
        records, skipped = PILEUP.load_candidates(symbolic, self.reference, self.reference)
        self.assertEqual(records, [])
        self.assertEqual(skipped[0]['reason'], 'symbolic_or_nonsequence_allele')

    def test_gatk_allele_filters_are_not_promoted_by_site_pass(self):
        path = self.vcf([(1000, 'A', 'G,T', 'PASS', '.96,.04')])
        text = path.read_text().replace('##FORMAT=<ID=AF',
            '##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description="GATK allele filters">\n##FORMAT=<ID=AF')
        text = text.replace('PASS\t.\tAF', 'PASS\tAS_FilterStatus=strand_bias,possible_numt|SITE\tAF')
        path.write_text(text)
        records, _ = PILEUP.load_candidates(path, self.reference, self.reference)
        self.assertEqual(records[0]['sources'][0]['filters'], ['possible_numt', 'strand_bias'])
        self.assertEqual(records[1]['sources'][0]['filters'], ['PASS'])
        self.assertEqual(records[0]['sources'][0]['as_filter_status'], 'strand_bias,possible_numt|SITE')

    def test_gatk_site_filter_and_unknown_allele_metadata_fail_closed(self):
        path = self.vcf([(1000, 'A', 'G,T', 'strand_bias', '.96,.04')])
        text = path.read_text().replace('##FORMAT=<ID=AF',
            '##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description="GATK allele filters">\n##FORMAT=<ID=AF')
        text = text.replace('strand_bias\t.\tAF', 'strand_bias\tAS_FilterStatus=SITE|SITE\tAF')
        path.write_text(text)
        records, _ = PILEUP.load_candidates(path, self.reference, self.reference)
        self.assertTrue(all(row['sources'][0]['filters'] == ['strand_bias'] for row in records))
        for malformed in ('SITE', 'PASS,strand_bias', 'SITE|.', 'SITE|SITE|SITE'):
            with self.subTest(value=malformed):
                path.write_text(text.replace('SITE|SITE', malformed))
                records, _ = PILEUP.load_candidates(path, self.reference, self.reference)
                # Per-allele missing value affects only that allele; cardinality
                # mismatches invalidate both rather than guessing an encoding.
                if malformed == 'SITE|.':
                    self.assertIn('UNKNOWN_AS_FILTER', records[1]['sources'][0]['filters'])
                else:
                    self.assertTrue(all('UNKNOWN_AS_FILTER' in row['sources'][0]['filters'] for row in records))

    def test_merge_sources_and_roundtrip_candidate_vcf(self):
        vcf = self.vcf([(1000, 'A', 'T', 'PASS', '.2')])
        records, _ = PILEUP.load_candidates(vcf, self.reference, self.reference)
        merged = PILEUP.merge_candidates(records + records)
        self.assertEqual(len(merged), 1)
        self.assertEqual(len(merged[0]['sources']), 1)
        out = self.root / 'candidates.vcf'
        PILEUP.write_candidates_vcf(merged, out)
        with pysam.VariantFile(out) as reader:
            read = list(reader)
            self.assertEqual(len(read), 1)
            self.assertEqual(read[0].pos, 1000)
            self.assertEqual(tuple(read[0].filter), ())
            self.assertEqual(read[0].info['NSOURCE'], 1)


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='mtdna-pileup-')
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.header = pysam.AlignmentHeader.from_dict({'HD': {'VN': '1.6', 'SO': 'coordinate'},
            'SQ': [{'SN': 'chrM', 'LN': 16569}], 'RG': [{'ID': 'rg', 'SM': 'S'}]})
        self.standard = self.root / 'standard.bam'
        self.shifted = self.root / 'shifted.bam'
        self.bam(self.standard, [])
        self.bam(self.shifted, [])

    def read(self, name, start=990, seq=None, cigar=None, reverse=False, read2=False, quality=40,
             mapq=60, extra_flags=0, mate_contig=0):
        read = pysam.AlignedSegment(self.header)
        read.query_name = name
        read.flag = 1 | (128 if read2 else 64) | (16 if reverse else 0) | extra_flags
        read.reference_id = 0; read.reference_start = start
        read.mapping_quality = mapq
        read.query_sequence = seq or 'A' * 30
        read.query_qualities = [quality] * len(read.query_sequence)
        read.cigarstring = cigar or str(len(read.query_sequence)) + 'M'
        read.next_reference_id = mate_contig; read.next_reference_start = start
        read.set_tag('RG', 'rg')
        return read

    def at(self, name, base='G', pos=1000, **kwargs):
        start = kwargs.pop('start', pos - 10)
        seq = list('A' * 30); seq[pos - 1 - start] = base
        return self.read(name, start=start, seq=''.join(seq), **kwargs)

    def bam(self, path, reads):
        with pysam.AlignmentFile(path, 'wb', header=self.header) as handle:
            for read in sorted(reads, key=lambda read: (read.reference_start, read.query_name, read.flag)):
                handle.write(read)
        pysam.index(str(path))

    def candidate(self, pos=1000, ref='A', alt='G', sources=None):
        return dict(chrom='chrM', pos=pos, ref=ref, alt=alt, sources=sources or [])

    def count(self, candidates=None):
        return PILEUP.count_sample_candidates('S', candidates or [self.candidate()], self.standard, self.shifted)

    def test_reference_alt_other_and_zero_counts_are_explicit(self):
        self.bam(self.standard, [self.at('ref', 'A'), self.at('alt', 'G', reverse=True), self.at('other', 'T')])
        rows = self.count([self.candidate(), self.candidate(pos=1100)])
        self.assertEqual((rows[0]['depth'], rows[0]['ref_forward'], rows[0]['alt_reverse']), (3, 1, 1))
        self.assertEqual(rows[1]['depth'], 0)
        self.assertEqual(rows[1]['alt_forward'], 0)
        self.assertEqual(rows[0]['numt_status'], 'UNKNOWN')
        self.assertEqual(rows[0]['source_caller_filters'], 'NO_SINGLETON_CALL')

    def test_overlapping_mates_count_once_using_best_support(self):
        self.bam(self.standard, [self.at('pair', 'G', quality=35), self.at('pair', 'G', read2=True, reverse=True, quality=40)])
        row = self.count()[0]
        self.assertEqual(row['depth'], 1)
        self.assertEqual(row['alt_reverse'], 1)
        self.assertEqual(row['alt_forward'], 0)

    def test_overlap_disagreement_and_duplicate_primary_mate_are_excluded(self):
        self.bam(self.standard, [self.at('disagree', 'G'), self.at('disagree', 'A', read2=True),
                                 self.at('ambiguous', 'G'), self.at('ambiguous', 'G', reverse=True)])
        row = self.count()[0]
        self.assertEqual(row['depth'], 0)
        self.assertEqual(row['overlap_disagreements'], 1)
        self.assertEqual(row['ambiguous_fragments'], 1)

    def test_flag_quality_and_mate_filters(self):
        reads = [self.at('ok', 'G'), self.at('lowbase', 'G', quality=29), self.at('lowmap', 'G', mapq=19),
                 self.at('duplicate', 'G', extra_flags=1024), self.at('secondary', 'G', extra_flags=256),
                 self.at('supplementary', 'G', extra_flags=2048), self.at('qcfail', 'G', extra_flags=512),
                 self.at('nomate', 'G', extra_flags=8), self.at('differentmate', 'G', mate_contig=-1)]
        self.bam(self.standard, reads)
        self.assertEqual(self.count()[0]['depth'], 1)

    def test_multiallelic_snv_rows_share_total_depth_and_reference_counts(self):
        self.bam(self.standard, [self.at('ref', 'A'), self.at('g', 'G'), self.at('t', 'T')])
        rows = self.count([self.candidate(), self.candidate(alt='T')])
        self.assertEqual([row['depth'] for row in rows], [3, 3])
        self.assertEqual([row['ref_forward'] for row in rows], [1, 1])
        self.assertEqual([row['alt_forward'] for row in rows], [1, 1])

    def test_circular_origin_uses_shifted_alignment(self):
        shift_pos = (1 - 1 - 8000) % 16569 + 1
        self.bam(self.shifted, [self.at('shift', 'G', pos=shift_pos)])
        self.bam(self.standard, [self.at('wrong_alignment', 'T', pos=1, start=0)])
        row = self.count([self.candidate(pos=1)])[0]
        self.assertEqual(row['alignment'], 'shifted')
        self.assertEqual((row['depth'], row['alt_forward']), (1, 1))

    def test_insertions_require_spanning_read_and_include_inserted_quality(self):
        # The 10th aligned base is the anchor at one-based position 1000.
        reads = [self.read('alt', seq='A' * 10 + 'T' + 'A' * 20, cigar='10M1I20M'),
                 self.read('ref'), self.read('stop_at_anchor', seq='A' * 10, cigar='10M')]
        low = self.read('low_insert', seq='A' * 10 + 'T' + 'A' * 20, cigar='10M1I20M')
        q = list(low.query_qualities); q[10] = 20; low.query_qualities = q
        self.bam(self.standard, reads + [low])
        row = self.count([self.candidate(alt='AT')])[0]
        self.assertEqual((row['depth'], row['ref_forward'], row['alt_forward']), (2, 1, 1))
        self.assertEqual(row['evidence_method'], 'cigar_span_exploratory')

    def test_deletion_and_ambiguous_reference_skip(self):
        reads = [self.read('alt', seq='A' * 30, cigar='10M1D20M'),
                 self.read('ref', seq='A' * 10 + 'C' + 'A' * 19),
                 self.read('skip', seq='A' * 30, cigar='10M1N20M')]
        self.bam(self.standard, reads)
        row = self.count([self.candidate(ref='AC', alt='A')])[0]
        self.assertEqual((row['depth'], row['ref_forward'], row['alt_forward']), (2, 1, 1))

    def test_caller_status_and_self_reference_stage_precedence(self):
        self.bam(self.standard, [self.at('ref', 'A')])
        first = dict(sample='S', filters=['strand_bias'], stage='first')
        second = dict(sample='S', filters=['PASS'], stage='self')
        row = self.count([self.candidate(sources=[first, second])])[0]
        self.assertEqual(row['filter'], 'PASS')
        self.assertEqual(row['numt_status'], 'UNKNOWN')
        row = self.count([self.candidate(sources=[first])])[0]
        self.assertEqual(row['filter'], 'strand_bias')

    def test_alignment_sample_and_coordinate_validation(self):
        with self.assertRaisesRegex(ValueError, 'sample'):
            PILEUP.count_sample_candidates('other', [self.candidate()], self.standard, self.shifted)
        with self.assertRaisesRegex(ValueError, 'origin'):
            self.count([self.candidate(pos=16569, ref='AA', alt='A')])
        with self.assertRaisesRegex(ValueError, 'min_mapq'):
            PILEUP.count_sample_candidates('S', [], self.standard, self.shifted, min_mapq=-1)


if __name__ == '__main__':
    unittest.main()
