"""Check missing-contig reports without scanning whole-genome gVCFs."""

import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from deepvariant_contigs import check_contigs


class DeepVariantContigTests(unittest.TestCase):
    def report(self, intervals, indexed, requested=()):
        with tempfile.TemporaryDirectory() as directory:
            expected = Path(directory) / "intervals"
            expected.write_text(intervals)
            stderr = io.StringIO()
            with patch("subprocess.check_output", return_value=indexed) as tabix, contextlib.redirect_stderr(stderr):
                check_contigs("sample.g.vcf.gz", expected, requested)
            tabix.assert_called_once_with(["tabix", "-l", "sample.g.vcf.gz"], text=True)
            return stderr.getvalue()

    def test_unsplit_explicit_subset_ignores_other_reference_contigs(self):
        fai = "chr1\t10\t6\t10\t11\nchr2\t10\t23\t10\t11\n"
        self.assertEqual(self.report(fai, "chr2\n", ["chr2"]), "")
        self.assertIn("1 of 2 requested contigs (chr1)", self.report(fai, "chr2\n"))

    def test_empty_shard_warns_and_allows_gather(self):
        warning = self.report("chrEBV\t0\t100\n", "")
        self.assertIn("sample.g.vcf.gz", warning)
        self.assertIn("1 of 1 requested contigs (chrEBV)", warning)

    def test_auxiliary_contigs_are_summarized(self):
        bed = "chr1\t0\t100\n" + "".join(f"aux{i}\t0\t100\n" for i in range(100))
        warning = self.report(bed, "chr1\n")
        self.assertIn("100 of 101 requested contigs", warning)
        self.assertIn("aux0", warning)
        self.assertNotIn("aux99", warning)
