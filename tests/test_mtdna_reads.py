"""Small indexed alignment fixtures for mtDNA extraction and coverage contracts."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

HAS_PYSAM = importlib.util.find_spec("pysam") is not None
if HAS_PYSAM:
    import pysam
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
    import mtdna_reads as reads


@unittest.skipUnless(HAS_PYSAM, "pysam is required")
class ReferenceTests(unittest.TestCase):
    def test_rotation_roundtrip_and_boundary_positions(self):
        sequence = "ACGTAGC"
        self.assertEqual(reads.rotate_sequence(sequence, 3), "TAGCACG")
        for shifted, base in enumerate(reads.rotate_sequence(sequence, 3), 1):
            original = reads.shifted_to_original(shifted, len(sequence), 3)
            self.assertEqual(sequence[original - 1], base)
        self.assertEqual(reads.shifted_to_original(1), 8001)
        self.assertEqual(reads.shifted_to_original(8570), 1)
        self.assertEqual(reads.shifted_to_original(16569), 8000)
        for args in ((0,), (16570,), (True,), (1, 0), (1, 16569, 16569)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                reads.shifted_to_original(*args)

    def test_reference_identity_and_fasta_writer(self):
        with self.assertRaisesRegex(ValueError, "canonical"):
            reads.validate_rcrs("A" * 16569)
        with tempfile.TemporaryDirectory() as tmp:
            p = reads.write_reference("ACGTN" * 31, Path(tmp) / "ref.fa")
            self.assertEqual(p.read_text().splitlines()[0], ">chrM")
            self.assertEqual("".join(p.read_text().splitlines()[1:]), "ACGTN" * 31)
            with self.assertRaises(ValueError):
                reads.write_reference("ACGT*", p)

    def test_self_reference_uses_only_passing_homoplasmic_snvs(self):
        with tempfile.TemporaryDirectory() as tmp:
            vcf = Path(tmp) / "self.vcf"
            header = ('##fileformat=VCFv4.3\n##contig=<ID=chrM,length=10>\n'
                      '##FILTER=<ID=bad,Description="bad">\n'
                      '##FORMAT=<ID=AF,Number=A,Type=Float,Description="AF">\n'
                      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n')
            vcf.write_text(header +
                'chrM\t1\t.\tA\tC\t.\tPASS\t.\tAF\t0.95\n'
                'chrM\t2\t.\tA\tG\t.\tPASS\t.\tAF\t0.2\n'
                'chrM\t3\t.\tA\tT\t.\tbad\t.\tAF\t1\n'
                'chrM\t4\t.\tA\tAT\t.\tPASS\t.\tAF\t1\n'
                'chrM\t5\t.\tA\tC,G\t.\tPASS\t.\tAF\t0.01,0.99\n')
            result, metadata = reads.build_self_reference("A" * 10, vcf)
            self.assertEqual(result, "CAAAGAAAAA")
            self.assertEqual([r['pos'] for r in metadata['applied']], [1, 5])
            self.assertEqual(len(metadata['skipped']), 3)
            self.assertEqual(len(result), 10)
            vcf.write_text(header + 'chrM\t1\t.\tC\tG\t.\tPASS\t.\tAF\t1\n')
            with self.assertRaisesRegex(ValueError, "REF does not match"):
                reads.build_self_reference("A" * 10, vcf)
            vcf.write_text(header + 'chrM\t1\t.\tA\tC,G\t.\tPASS\t.\tAF\t1,1\n')
            with self.assertRaisesRegex(ValueError, "Multiple homoplasmic"):
                reads.build_self_reference("A" * 10, vcf)

    def test_self_reference_honors_selected_allele_as_filter_and_sample_filter(self):
        with tempfile.TemporaryDirectory() as tmp:
            vcf = Path(tmp) / "self.vcf"
            header = ('##fileformat=VCFv4.3\n##contig=<ID=chrM,length=10>\n'
                      '##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description="Allele filter">\n'
                      '##FORMAT=<ID=AF,Number=A,Type=Float,Description="AF">\n'
                      '##FORMAT=<ID=FT,Number=1,Type=String,Description="Sample filter">\n'
                      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n')
            vcf.write_text(header +
                'chrM\t1\t.\tA\tG\t.\tPASS\tAS_FilterStatus=possible_numt\tAF:FT\t0.96:PASS\n'
                'chrM\t2\t.\tA\tC,G\t.\tPASS\tAS_FilterStatus=possible_numt|SITE\tAF:FT\t0.01,0.96:PASS\n'
                'chrM\t3\t.\tA\tC,G\t.\tPASS\tAS_FilterStatus=SITE|possible_numt\tAF:FT\t0.01,0.96:PASS\n'
                'chrM\t4\t.\tA\tC,G\t.\tPASS\tAS_FilterStatus=SITE\tAF:FT\t0.01,0.96:PASS\n'
                'chrM\t5\t.\tA\tG\t.\tPASS\tAS_FilterStatus=SITE\tAF:FT\t0.96:bad_sample\n')
            result, metadata = reads.build_self_reference("A" * 10, vcf)
            self.assertEqual(result, "AGAAAAAAAA")
            self.assertEqual([entry['pos'] for entry in metadata['applied']], [2])
            skipped = {entry['pos']: entry for entry in metadata['skipped']}
            self.assertEqual(set(skipped), {1, 3, 4, 5})
            self.assertEqual(skipped[1]['filters'], ['possible_numt'])
            self.assertEqual(skipped[3]['filters'], ['possible_numt'])
            self.assertEqual(skipped[4]['filters'], ['UNKNOWN_AS_FILTER'])
            self.assertEqual(skipped[5]['filters'], ['bad_sample'])


@unittest.skipUnless(HAS_PYSAM, "pysam is required")
class ExtractionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.reference = self.root / "ref.fa"
        self.mt = "A" * 3106 + "N" + "A" * (16569 - 3107)
        self.reference.write_text(">chrM\n" + self.mt + "\n>chr1\n" + "A" * 40 + "\n")
        pysam.faidx(str(self.reference))
        self.header = dict(HD=dict(VN="1.6", SO="coordinate"),
                           SQ=[dict(SN="chrM", LN=16569), dict(SN="chr1", LN=40)],
                           RG=[dict(ID="rg1", SM="S"), dict(ID="rg2", SM="S")])
        # Arbitrary synthetic bases test mechanics without being mistaken for rCRS.
        self.patch = mock.patch.object(reads, "RCRS_MD5", hashlib.md5(self.mt.encode()).hexdigest())
        self.patch.start()
        self.addCleanup(self.patch.stop)

    def read(self, name, start, *, mate_start=200, first=True, reverse=False,
             group="rg1", chrom=0, mate_chrom=0, mapq=60, quality=40,
             sequence="AAAAA", extra_flags=0):
        read = pysam.AlignedSegment()
        read.query_name = name
        read.query_sequence = sequence
        read.query_qualities = [quality] * len(sequence)
        read.flag = 1 | (64 if first else 128) | (16 if reverse else 0) | extra_flags
        read.reference_id = chrom
        read.reference_start = start
        read.mapping_quality = mapq
        read.cigarstring = str(len(sequence)) + "M"
        read.next_reference_id = mate_chrom
        read.next_reference_start = mate_start
        read.set_tag("RG", group)
        return read

    def bam(self, records, header=None):
        path = self.root / "input.bam"
        with pysam.AlignmentFile(str(path), "wb", header=header or self.header) as stream:
            for read in sorted(records, key=lambda r: (r.reference_id, r.reference_start)):
                stream.write(read)
        pysam.index(str(path))
        return path

    def prepare(self, records, **kwargs):
        return reads.prepare_reads(self.bam(records), self.reference, "S", self.root / "out",
                                   windows_per_autosome=1, window_size=40, **kwargs)

    def test_complete_pairs_orientation_rg_separation_and_nuclear_evidence(self):
        records = [self.read("same", 100, mate_start=200),
                   self.read("same", 200, mate_start=100, first=False, reverse=True, sequence="CGGTT"),
                   self.read("same", 110, mate_start=210, group="rg2", mapq=0),
                   self.read("same", 210, mate_start=110, first=False, group="rg2", mapq=0),
                   self.read("nuclear", 300, mate_start=10, mate_chrom=1),
                   self.read("orphan", 400, mate_start=500),
                   self.read("duplicate", 600, extra_flags=1024),
                   self.read("supplementary", 650, extra_flags=2048)]
        result = self.prepare(records)
        self.assertEqual(result['counts']['emitted_pairs'], 2)
        self.assertEqual(result['counts']['orphan_pairs'], 1)
        self.assertEqual(result['counts']['nuclear_mate_records'], 1)
        self.assertEqual(result['counts']['excluded_flag_records'], 2)
        paths = result['paths']
        r1 = Path(paths['r1']).read_text().splitlines()
        r2 = Path(paths['r2']).read_text().splitlines()
        self.assertEqual(r1[0], r2[0])
        self.assertEqual(r1[4], r2[4])
        self.assertNotEqual(r1[0], r1[4])
        self.assertEqual(r2[1], 'AACCG')
        with pysam.AlignmentFile(paths['nuclear_mates']) as alignment:
            self.assertEqual([r.query_name for r in alignment.fetch('chrM')], ['nuclear'])
        with open(paths['read_names']) as h:
            rows = list(csv.DictReader(h, delimiter='\t'))
        self.assertEqual({r['original_read_group'] for r in rows}, {'rg1', 'rg2'})
        self.assertEqual(json.loads(Path(paths['manifest']).read_text())['sample'], 'S')

    def test_ambiguous_and_inconsistent_mates_are_not_emitted(self):
        records = [self.read('triple', 100, mate_start=200), self.read('triple', 100, mate_start=200),
                   self.read('triple', 200, mate_start=100, first=False),
                   self.read('badmate', 300, mate_start=401), self.read('badmate', 400, mate_start=300, first=False)]
        result = self.prepare(records)
        self.assertEqual(result['counts']['ambiguous_pairs'], 2)
        self.assertEqual(result['counts']['emitted_pairs'], 0)
        self.assertEqual(Path(result['paths']['r1']).read_text(), '')

    def test_disk_grouping_keeps_exact_names_and_read_group_ambiguity_separate(self):
        records = []
        for index, name in enumerate(('read1', 'read01', 'read2')):
            start = 10 + index * 10
            records.extend([self.read(name, start, mate_start=start + 100),
                            self.read(name, start + 100, mate_start=start, first=False)])
        # Multiple duplicate first ends invalidate only rg1's shared QNAME.
        records.extend([self.read('shared', 300, mate_start=400) for _ in range(3)])
        records.extend([self.read('shared', 400, mate_start=300, first=False),
                        self.read('shared', 310, mate_start=410, group='rg2'),
                        self.read('shared', 410, mate_start=310, group='rg2', first=False,
                                  reverse=True, sequence='CGGTT'),
                        self.read('orphan', 500, mate_start=600, group='rg1'),
                        self.read('orphan', 600, mate_start=500, group='rg2', first=False),
                        self.read('missing', 700, mate_start=800),
                        self.read('missing', 800, mate_start=700, first=False),
                        self.read('invalid', 900, mate_start=1000, extra_flags=128),
                        self.read('invalid', 1000, mate_start=900, first=False)])
        for record in records:
            if record.query_name == 'shared' and record.get_tag('RG') == 'rg2' and record.is_read2:
                record.query_qualities = [10, 20, 30, 40, 50]
            if record.query_name == 'missing' and record.is_read2:
                record.query_qualities = None
        with mock.patch.object(reads.pysam, 'sort', wraps=pysam.sort) as sort:
            result = self.prepare(records)
        self.assertEqual(result['counts'], dict(chrM_records=len(records), excluded_flag_records=0,
                         nuclear_mate_records=0, unpaired_records=0, unmapped_mate_records=0,
                         pair_candidate_records=len(records), ambiguous_pairs=2, orphan_pairs=2,
                         missing_sequence_quality_pairs=1, emitted_pairs=4))
        with open(result['paths']['read_names']) as stream:
            names = list(csv.DictReader(stream, delimiter='\t'))
        self.assertEqual([(row['original_read_name'], row['original_read_group']) for row in names],
                         [('read01', 'rg1'), ('read1', 'rg1'), ('read2', 'rg1'), ('shared', 'rg2')])
        first = Path(result['paths']['r1']).read_text().splitlines()
        second = Path(result['paths']['r2']).read_text().splitlines()
        self.assertEqual(first[::4], second[::4])
        self.assertEqual(first[::4], ['@' + row['read_name'] for row in names])
        self.assertEqual(second[-3], 'AACCG')
        self.assertEqual(second[-1], ''.join(chr(q + 33) for q in (50, 40, 30, 20, 10)))
        arguments = sort.call_args.args
        self.assertIn('-N', arguments)
        self.assertEqual(arguments[arguments.index('-@') + 1], '0')
        self.assertEqual(arguments[arguments.index('-m') + 1], '128M')
        self.assertEqual(Path(arguments[arguments.index('-T') + 1]).parent.parent, self.root / 'out')
        self.assertEqual(result['pair_grouping']['sort_memory_bytes'], 128 * 1024 * 1024)
        self.assertEqual(result['pair_grouping']['sort_threads'], 1)
        self.assertEqual(result['pair_grouping']['sort_order'], 'queryname:lexicographical')
        self.assertFalse(list((self.root / 'out').glob('.mtdna-reads-*')))

    def test_sort_failure_cleans_temporary_files_and_preserves_input(self):
        bam = self.bam([self.read('pair', 100, mate_start=200),
                        self.read('pair', 200, mate_start=100, first=False)])
        before = bam.read_bytes()
        with mock.patch.object(reads.pysam, 'sort', side_effect=RuntimeError('sort failed')):
            with self.assertRaisesRegex(RuntimeError, 'sort failed'):
                reads.prepare_reads(bam, self.reference, 'S', self.root / 'out',
                                    windows_per_autosome=1, window_size=40)
        self.assertEqual(bam.read_bytes(), before)
        self.assertEqual(list((self.root / 'out').iterdir()), [])

    def test_coverage_filters_are_identical_and_zero_positions_are_included(self):
        records = [self.read('mt-good', 0), self.read('mt-lowmapq', 5, mapq=19),
                   self.read('mt-lowbaseq', 10, quality=29), self.read('mt-duplicate', 15, extra_flags=1024),
                   self.read('auto-good', 0, chrom=1, mate_chrom=1, sequence='A' * 40),
                   self.read('auto-lowmapq', 0, chrom=1, mate_chrom=1, mapq=19, sequence='A' * 40),
                   self.read('auto-lowbaseq', 0, chrom=1, mate_chrom=1, quality=29, sequence='A' * 40),
                   self.read('auto-duplicate', 0, chrom=1, mate_chrom=1, extra_flags=1024, sequence='A' * 40)]
        result = self.prepare(records)
        qc = result['qc']
        self.assertEqual(qc['mt_usable_bases'], 16568)
        self.assertAlmostEqual(qc['mt_mean_depth'], 5 / 16568)
        self.assertEqual(qc['mt_min_depth'], 0)
        self.assertEqual(qc['mt_fraction_ge_500'], 0)
        self.assertEqual(qc['autosomal_median_depth'], 1)
        self.assertAlmostEqual(qc['mtcn'], 10 / 16568)
        self.assertEqual(qc['autosomal_usable_bases'], 40)
        self.assertEqual(qc['autosomal_windows'][0]['start'], 0)
        self.assertEqual(qc['autosomal_windows'][0]['end'], 40)

    def test_read_group_identity_and_mitochondrial_reference_are_required(self):
        records = [self.read('r', 100)]
        bam = self.bam(records)
        with self.assertRaisesRegex(ValueError, 'sample identity'):
            reads.prepare_reads(bam, self.reference, 'wrong', self.root / 'out')
        with mock.patch.object(reads, 'RCRS_MD5', 'wrong'), self.assertRaisesRegex(ValueError, 'canonical'):
            reads.prepare_reads(bam, self.reference, 'S', self.root / 'out')
        records[0].set_tag('RG', None)
        bam = self.bam(records)
        with self.assertRaisesRegex(ValueError, 'read-group identity'):
            reads.prepare_reads(bam, self.reference, 'S', self.root / 'out')
        self.assertFalse((self.root / 'out/extraction.json').exists())

    def test_depth_sampling_is_nonoverlapping_and_recorded(self):
        bam = self.bam([])
        with pysam.AlignmentFile(str(bam)) as alignment, pysam.FastaFile(str(self.reference)) as fasta:
            windows = reads.autosomal_windows(alignment, fasta, 3, 7)
        self.assertEqual(windows, [('chr1', 0, 7), ('chr1', 16, 23), ('chr1', 33, 40)])
        self.assertTrue(all(a[2] <= b[1] for a, b in zip(windows, windows[1:])))
        result = reads.prepare_reads(bam, self.reference, 'S', self.root / 'out', windows_per_autosome=3, window_size=7)
        self.assertEqual(result['qc']['autosomal_usable_bases'], 21)
        self.assertEqual(result['qc']['autosomal_median_depth'], 0)
        self.assertIsNone(result['qc']['mtcn'])


if __name__ == '__main__':
    unittest.main()
