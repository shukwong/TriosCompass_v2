"""Exact statistics, native edge cases and integrity checks for the mosdepth reducer."""

import csv
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import chromosome_mosdepth as reducer


def native_distribution(hist):
    """Encode a histogram with v0.3.3's binning, upper-tail suppression and precision."""
    n = sum(hist.values())
    bins = Counter()
    for d, count in hist.items():
        bins[399990 if d > 400000 else d] += count
    cumulative = 0
    rows = []
    for depth in sorted(set(range(301)) | set(bins), reverse=True):
        cumulative += bins[depth]
        if cumulative / n >= 8e-5:
            rows.append((depth, f"{cumulative / n:.12f}"))
    return rows


def from_hist(hist):
    return reducer.distribution_stats(native_distribution(hist), sum(hist.values()),
                                      sum(d * count for d, count in hist.items()), max(hist))


class MosdepthReducerTests(unittest.TestCase):
    def test_large_fallback_uses_allocated_or_designated_storage(self):
        shared = Path("/data/project/output")
        with patch.dict(os.environ, {"SLURM_JOB_ID": "123", "TMPDIR": "/data/project/scratch"}), \
                patch.object(Path, "is_dir", return_value=True), patch.object(os, "access") as access:
            access.return_value = True
            self.assertEqual(reducer.exact_workdir(shared), Path("/lscratch/123"))
            access.side_effect = lambda path, mode: path != Path("/lscratch/123")
            self.assertEqual(reducer.exact_workdir(shared), Path("/data/project/scratch").resolve())
            for system_dir in ("/tmp", "/tmp/job", "/var/tmp/job"):
                with patch.dict(os.environ, {"TMPDIR": system_dir}):
                    self.assertEqual(reducer.exact_workdir(shared), shared)

    def test_zero_in_median_and_lowest_positive_mode(self):
        self.assertEqual(from_hist({0: 3, 2: 1}), (0, 2, 3, 0))
        self.assertEqual(from_hist({0: 2, 2: 2, 5: 2, 20: 2}), (3.5, 2, 2, 2))
        self.assertEqual(from_hist({0: 23}), (0, None, 23, 0))

    def test_modes_certified_across_sparse_and_clipped_tail(self):
        hist = {0: 10_000, 50: 10_000, 80: 20_000, 399990: 5, 399997: 20, 1_000_000: 101}
        self.assertEqual(from_hist(hist), (80, 80, 10_000, 30_126))
        hist = {0: 3_000, 77: 60_000, 79: 55_000, 1150: 8, 800_500: 1}
        self.assertEqual(from_hist(hist), (77, 77, 3_000, 115_009))
        with self.assertRaises(reducer.UnresolvedTail):
            from_hist({0: 5, 1: 4, 800_000: 6, 1_000_000: 7})

    def test_native_precision_and_missing_positive_tail(self):
        with self.assertRaisesRegex(ValueError, "PRECISION"):
            reducer.distribution_stats([(0, "1.00")], 100, 0, 0)
        with self.assertRaisesRegex(ValueError, "integer base count"):
            reducer.distribution_stats([(0, "0.999900000001")], 5000, 0, 0)
        with self.assertRaises(reducer.UnresolvedTail):
            from_hist({0: 99996, 1: 3, 2: 2})

    def test_zero_evidence_must_cover_exact_mask(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"regions.bed.gz"
            with gzip.open(path, "wt") as fp:
                fp.write("chrY\t0\t10\t0.000000000000\n")
            reducer.verify_zero_regions(path, "chrY", [(0, 10)])
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                reducer.verify_zero_regions(path, "chrY", [(0, 11)])

    def test_per_base_input_must_cover_entire_contig(self):
        with tempfile.TemporaryDirectory() as tmp:
            runs = Path(tmp)/"per-base.bed.gz"
            with gzip.open(runs, "wt") as fp:
                fp.write("chr1\t0\t4\t4\nchr1\t5\t9\t4\n")
            with self.assertRaisesRegex(ValueError, "discontinuous"):
                reducer.masked_histogram(runs, "chr1", 9, [(0, 4), (6, 9)])

    @unittest.skipUnless(shutil.which("mosdepth") and shutil.which("samtools"), "native tools required")
    def test_native_censored_pos_mode_no_reads_and_empty_territory(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            # The five covered eligible bases on chr1 fall below native C(1)
            # output precision/censoring. Two aligned bases in the gap do not
            # belong to the result. chr2 has no alignments, chr3 no eligible
            # territory, and chr4 has alignments only outside the eligible BED.
            sam = ("@HD\tVN:1.6\tSO:coordinate\n"
                   "@SQ\tSN:chr1\tLN:100006\n@SQ\tSN:chr2\tLN:20\n"
                   "@SQ\tSN:chr3\tLN:8\n@SQ\tSN:chr4\tLN:10\n"
                   "r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\n"
                   "r2\t0\tchr1\t3\t60\t3M\t*\t0\t0\tAAA\tIII\n"
                   "gap\t0\tchr1\t7\t60\t2M\t*\t0\t0\tAA\tII\n"
                   "gap4\t0\tchr4\t1\t60\t3M\t*\t0\t0\tAAA\tIII\n")
            bam = work/"input.bam"
            subprocess.run(["samtools", "view", "-b", "-o", str(bam), "-"], input=sam, text=True, check=True)
            subprocess.run(["samtools", "index", str(bam)], check=True)
            bed, territory = work/"mask.bed", work/"territory.tsv"
            bed.write_text("chr1\t0\t5\nchr1\t10\t100006\nchr2\t0\t20\nchr4\t5\t10\n")
            territory.write_text("reference_contig\tlength_bp\teligible_bases\n"
                                 "chr1\t100006\t100001\nchr2\t20\t20\nchr3\t8\t0\nchr4\t10\t5\n")
            prefix = str(work/"primary")
            env = dict(os.environ, MOSDEPTH_PRECISION="12")
            subprocess.run(["mosdepth", "-n", "-Q", "20", "-F", "3844", "--by", str(bed), prefix, str(bam)],
                           check=True, env=env)
            args = SimpleNamespace(summary=Path(prefix+".mosdepth.summary.txt"),
                                   distribution=Path(prefix+".mosdepth.region.dist.txt"),
                                   regions=Path(prefix+".regions.bed.gz"), territory=territory,
                                   bed=bed, alignment=bam, fasta=None, threads=0, output=work/"result.tsv")
            reducer.reduce_sample(args)
            with args.output.open() as fp:
                rows = {r["reference_contig"]:r for r in csv.DictReader(fp, delimiter="\t")}
            self.assertEqual(set(rows), {"chr1", "chr2", "chr3", "chr4"})
            r = rows["chr1"]
            self.assertEqual((r["acgt_median_x"], r["acgt_positive_mode_x"], r["acgt_uncovered_bases"]),
                             ("0", "1", "99996"))
            self.assertAlmostEqual(float(r["acgt_mean_x"]), 7/100001)
            for chrom, n in (("chr2", "20"), ("chr4", "5")):
                self.assertEqual((rows[chrom]["acgt_mean_x"], rows[chrom]["acgt_uncovered_bases"],
                                  rows[chrom]["acgt_positive_mode_x"], rows[chrom]["acgt_pct_uncovered"]),
                                 ("0", n, "NA", "100"))
            self.assertEqual((rows["chr3"]["eligible_acgt_bases"], rows["chr3"]["acgt_mean_x"],
                              rows["chr3"]["acgt_pct_ge20x"]), ("0", "NA", "NA"))
