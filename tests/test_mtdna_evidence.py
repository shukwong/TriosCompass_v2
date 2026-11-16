"""Scientific evidence invariants for mitochondrial VCF count import."""

import csv
import gzip
import importlib.util
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/mtdna_evidence.py"
SPEC = importlib.util.spec_from_file_location("mtdna_evidence", SCRIPT)
EVIDENCE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(EVIDENCE)


class StatisticsTests(unittest.TestCase):
    def test_zero_and_full_count_exact_bounds(self):
        self.assertIsNone(EVIDENCE.binomial_upper_bound(0, 0))
        self.assertEqual(EVIDENCE.binomial_upper_bound(10, 10), 1)
        self.assertAlmostEqual(EVIDENCE.binomial_upper_bound(0, 1000), 1 - 0.05 ** 0.001, places=14)
        self.assertLess(EVIDENCE.binomial_upper_bound(0, 1000), 0.003)
        self.assertGreater(EVIDENCE.binomial_upper_bound(0, 900), 0.003)

    def test_exact_bound_general_case(self):
        from scipy.stats import beta
        self.assertAlmostEqual(EVIDENCE.binomial_upper_bound(7, 1200), beta.ppf(.95, 8, 1193))
        self.assertAlmostEqual(EVIDENCE.binomial_upper_bound(2, 50, .99), beta.ppf(.99, 3, 48))

    def test_background_distributions_and_inclusive_tail(self):
        from scipy.stats import binom, betabinom
        self.assertAlmostEqual(EVIDENCE.background_pvalue(5, 1000, .001, 0), binom.sf(4, 1000, .001))
        self.assertAlmostEqual(EVIDENCE.background_pvalue(5, 1000, .001, .01), betabinom.sf(4, 1000, .099, 98.901))
        self.assertEqual(EVIDENCE.background_pvalue(0, 0, .001, 0), 1)
        self.assertEqual(EVIDENCE.background_pvalue(0, 50, 0, .01), 1)
        self.assertEqual(EVIDENCE.background_pvalue(1, 50, 0, .01), 0)
        self.assertEqual(EVIDENCE.background_pvalue(50, 50, 1, .01), 1)

    def test_invalid_counts_and_parameters(self):
        for alt, depth in [(-1, 10), (11, 10), (0, -1), (1.0, 10), (True, 10), (0, math.inf)]:
            with self.subTest(alt=alt, depth=depth):
                with self.assertRaises(ValueError): EVIDENCE.binomial_upper_bound(alt, depth)
                with self.assertRaises(ValueError): EVIDENCE.background_pvalue(alt, depth, .01, 0)
        for value in [0, 1, -1, math.nan, math.inf, True, "0.95"]:
            with self.subTest(confidence=value), self.assertRaises(ValueError):
                EVIDENCE.binomial_upper_bound(0, 10, value)
        for value in [-.01, 1.1, math.nan, math.inf, True, "0.01"]:
            with self.subTest(error_rate=value), self.assertRaises(ValueError):
                EVIDENCE.background_pvalue(0, 0, value, 0)
        for value in [-.01, 1, math.nan, math.inf, True, "0.01"]:
            with self.subTest(rho=value), self.assertRaises(ValueError):
                EVIDENCE.background_pvalue(0, 0, .01, value)


class ImportTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="mtdna-evidence-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.output = self.root / "evidence.tsv"

    def vcf(self, records=(), samples=("child",), name="input.vcf", metadata=()):
        path = self.root / name
        text = "##fileformat=VCFv4.2\n" + "".join(line + "\n" for line in metadata) + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n"
        text += "".join(record + "\n" for record in records)
        if name.endswith(".gz"):
            with gzip.open(path, "wt") as stream: stream.write(text)
        else:
            path.write_text(text)
        return path

    def record(self, sample="0/1:100:90,10:45,6:45,4", fmt="GT:DP:AD:ADF:ADR", alt="G", ref="A", chrom="chrM", pos="100", filt="PASS"):
        return "\t".join([chrom, str(pos), ".", ref, alt, ".", filt, ".", fmt, sample])

    def rows(self, paths):
        stats = EVIDENCE.import_vcfs(paths, self.output)
        with self.output.open() as stream: rows = list(csv.DictReader(stream, delimiter="\t"))
        return rows, stats

    def test_multiallelic_counts_keep_dp_and_allele_strands(self):
        source = self.vcf([self.record(sample="./.:100:70,10,15:30,4,8:40,6,7", alt="G,T")])
        rows, stats = self.rows([source])
        self.assertEqual(stats["rows"], 2)
        self.assertEqual([r["alt"] for r in rows], ["G", "T"])
        self.assertEqual([r["depth"] for r in rows], ["100", "100"])
        self.assertEqual([r["alt_forward"] for r in rows], ["4", "8"])
        self.assertEqual([r["alt_reverse"] for r in rows], ["6", "7"])
        self.assertTrue(all(r["ref_forward"] == "30" and r["ref_reverse"] == "40" for r in rows))
        self.assertTrue(all(r["numt_status"] == r["recurrence_status"] == "UNKNOWN" for r in rows))

    def test_sample_order_and_missing_gt_do_not_change_counts(self):
        source = self.vcf([self.record(sample="./.:100:90,10:45,6:45,4\t0/0:200:200,0:100,0:100,0")], samples=("child", "mother"))
        rows, _ = self.rows([source])
        self.assertEqual([(r["sample"], r["depth"]) for r in rows], [("child", "100"), ("mother", "200")])
        self.assertEqual(rows[1]["alt_forward"], "0")

    def test_missing_counts_are_omitted_never_filled_as_reference(self):
        records = [
            self.record(sample="./.:.:.:.:."),
            self.record(sample="0/1:100:90,10:.:45,4", pos=101),
            self.record(sample="0/1:100:90,10:45,6:45,.", pos=102),
            self.record(sample="0/1:100:90,10", fmt="GT:DP:AD", pos=103),
            self.record(sample="0/1:100:90,10", pos=104),
        ]
        rows, stats = self.rows([self.vcf(records)])
        self.assertEqual(rows, [])
        self.assertEqual(stats["omitted_sample_records"], 5)
        self.assertEqual(self.output.read_text(), "\t".join(EVIDENCE.COLUMNS) + "\n")

    def test_zero_depth_remains_zero_measurement(self):
        rows, _ = self.rows([self.vcf([self.record(sample="./.:0:0,0:0,0:0,0")])])
        self.assertEqual(rows[0]["depth"], "0")

    def test_site_and_sample_filters_cannot_turn_unknown_into_pass(self):
        records = [
            self.record(filt=".", pos=100),
            self.record(sample="100:90,10:45,6:45,4:.", fmt="DP:AD:ADF:ADR:FT", pos=101),
            self.record(sample="100:90,10:45,6:45,4:LowGQ", fmt="DP:AD:ADF:ADR:FT", pos=102),
            self.record(sample="100:90,10:45,6:45,4:PASS", fmt="DP:AD:ADF:ADR:FT", pos=103),
            self.record(filt="strand_bias", pos=104),
        ]
        rows, _ = self.rows([self.vcf(records)])
        self.assertEqual([r["filter"] for r in rows], ["UNKNOWN", "UNKNOWN", "LowGQ", "PASS", "strand_bias"])

    def test_gzip_identical_duplicates_and_empty_input(self):
        source = self.vcf([self.record()])
        compressed = self.vcf([self.record()], name="input.vcf.gz")
        rows, stats = self.rows([source, compressed])
        self.assertEqual(len(rows), 1)
        self.assertEqual(stats["duplicate_rows"], 1)
        rows, stats = self.rows([self.vcf([], name="empty.vcf")])
        self.assertEqual(rows, [])
        self.assertEqual(stats["records"], 0)

    def test_conflicts_fail_before_overwriting_output(self):
        original = self.vcf([self.record()])
        conflicting = self.vcf([self.record(sample="0/1:100:88,12:44,6:44,6")], name="other.vcf")
        self.output.write_text("unchanged\n")
        with self.assertRaisesRegex(ValueError, "conflicting duplicate"):
            EVIDENCE.import_vcfs([original, conflicting], self.output)
        self.assertEqual(self.output.read_text(), "unchanged\n")

    def test_counts_must_be_nonnegative_consistent_and_allele_aligned(self):
        for sample in [
            "0/1:100:90,10:45,7:45,4",  # AD != ADF + ADR
            "0/1:99:90,10:45,6:45,4",  # AD sum > DP
            "0/1:100:90,10,0:45,6:45,4",  # incorrect array length
            "0/1:-1:0,0:0,0:0,0", "0/1:NaN:0,0:0,0:0,0",
            "0/1:100:90,10:45,-6:45,4", "0/1:100:90,10:45,6.0:45,4",
            "0/1:100:90,10:45,inf:45,4", "0/1:100:90,10:45,6:45,4:extra",
            "0/1:.:90,no:45,6:45,4",  # absent DP cannot conceal malformed AD
        ]:
            with self.subTest(sample=sample), self.assertRaises(ValueError):
                self.rows([self.vcf([self.record(sample=sample)])])

    def test_reference_bounds_and_unsupported_alleles_fail(self):
        for kwargs in [
            {"chrom": "chr1"}, {"pos": 0}, {"pos": 16570}, {"pos": "1.5"},
            {"pos": 16569, "ref": "AC"}, {"alt": "<DEL>"}, {"alt": "A]chr1:10]"},
            {"alt": "*"}, {"alt": "G,G"}, {"alt": "A"}, {"ref": ""},
        ]:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                self.rows([self.vcf([self.record(**kwargs)])])

    def test_incompatible_reference_metadata_fails_before_writing(self):
        for metadata in (
            ['##contig=<ID=chrM,length=16571>'],
            ['##contig=<ID="chrM",length="16571",Description="legacy, circular">'],
            ['##reference=hg19'],
            ['##reference=file:///references/UCSC_hg19.fa'],
            ['##reference=NC_001807.4'],
            ['##reference="NC_001807"'],
            ['##contig=<ID=chrM,length=16569,assembly="hg19">'],
            ['##contig=<ID=chrM,length=16569,accession="NC_001807.4">'],
        ):
            with self.subTest(metadata=metadata):
                source = self.vcf([self.record()], metadata=metadata)
                self.output.write_text("unchanged\n")
                with self.assertRaisesRegex(ValueError, "rCRS"):
                    EVIDENCE.import_vcfs([source], self.output)
                self.assertEqual(self.output.read_text(), "unchanged\n")
                self.output.unlink()
                with self.assertRaises(ValueError):
                    EVIDENCE.import_vcfs([source], self.output)
                self.assertFalse(self.output.exists())

    def test_valid_rcrs_metadata_and_unrelated_contig_lengths(self):
        metadata = [
            '##reference=NC_012920.1',
            '##contig=<ID=chr1,length=248956422>',
            '##contig=<ID="chrM",Description="rCRS, circular",length="16569",assembly="GRCh38">',
            '##contig=<ID=chrM,length=16569,assembly=GRCh38>',
        ]
        rows, _ = self.rows([self.vcf([self.record()], metadata=metadata)])
        self.assertEqual(rows[0]["chrom"], "chrM")
        for reference in ("GRCh37", "b37", "GRCh38"):
            with self.subTest(reference=reference):
                rows, _ = self.rows([self.vcf([self.record()], metadata=["##reference=" + reference])])
                self.assertEqual(len(rows), 1)

    def test_conflicting_duplicate_contig_declarations_fail(self):
        source = self.vcf([self.record()], metadata=[
            '##contig=<ID=chrM,length=16569,md5=aaaaaaaa>',
            '##contig=<ID=chrM,length=16569,md5=bbbbbbbb>',
        ])
        with self.assertRaisesRegex(ValueError, "conflicting duplicate"):
            self.rows([source])
        self.assertFalse(self.output.exists())

    def test_arbitrary_contig_cannot_be_imported_as_mtdna(self):
        source = self.vcf([self.record(chrom="chr1")])
        with self.assertRaisesRegex(ValueError, "chrM or MT"):
            EVIDENCE.import_vcfs([source], self.output, contig="chr1")
        result = subprocess.run([
            sys.executable, str(SCRIPT), "import-vcf", "--vcf", str(source),
            "--output", str(self.output), "--contig", "chr1",
        ], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("invalid choice", result.stderr)
        self.assertFalse(self.output.exists())

    def test_cli_and_explicit_contig(self):
        source = self.vcf([self.record(chrom="MT")])
        result = subprocess.run([
            sys.executable, str(SCRIPT), "import-vcf", "--vcf", str(source),
            "--output", str(self.output), "--contig", "MT",
        ], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('"rows": 1', result.stderr)
        self.assertIn("\tMT\t100\t", self.output.read_text())


if __name__ == "__main__":
    unittest.main()
