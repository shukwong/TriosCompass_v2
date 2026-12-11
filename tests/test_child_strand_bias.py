"""Regression tests for allele-specific transfer of child strand counts from a gVCF."""
import sys
import tempfile
import unittest
from pathlib import Path

try:
    import pysam
except ImportError:
    raise unittest.SkipTest("pysam required for child gVCF tests")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from child_strand_bias import ChildStrandSource, annotate_vcf, child_strand_metrics


class TestChildStrandBias(unittest.TestCase):
    def test_gatk_scores(self):
        # The published GATK example exercises the high-depth Fisher normalization
        # and the use of the unscaled observations for SOR.
        self.assertEqual(child_strand_metrics((1450, 345, 160, 212)), (48.628, 0.592, 160))
        self.assertEqual(child_strand_metrics((5, 0, 0, 6)), (26.646, 3.892, 0))
        self.assertEqual(child_strand_metrics((10, 10, 5, 5)), (0, 0.693, 5))
        for invalid in (None, (0, 0, 0, 0), (None, 1, 2, 3), (3, 2, 1), (-1, 1, 0, 1)):
            self.assertIsNone(child_strand_metrics(invalid))

    def test_reject_gvcf_without_four_integer_sb_counts(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name, definition in (
                ("absent", ""),
                ("three", '##FORMAT=<ID=SB,Number=3,Type=Integer,Description="Strand counts">\n'),
                ("float", '##FORMAT=<ID=SB,Number=4,Type=Float,Description="Strand counts">\n'),
            ):
                with self.subTest(name=name):
                    raw = root / f"{name}.vcf"
                    raw.write_text(
                        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=50>\n" + definition +
                        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\n"
                        "chr1\t5\t.\tC\tT,<NON_REF>\t.\t.\t.\tGT\t0/1\n")
                    gz = pysam.tabix_index(str(raw), preset="vcf")
                    with self.assertRaisesRegex(ValueError, "FORMAT/SB with Number=4, Type=Integer"):
                        with ChildStrandSource(gz, "child"):
                            pass

    def test_annotate_normalized_candidates(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            ref = root / "ref.fa"
            ref.write_text(">chr1\n" + "C" * 5 + "A" * 6 + "C" * 39 + "\n")
            pysam.faidx(str(ref))
            header = (
                "##fileformat=VCFv4.2\n"
                "##contig=<ID=chr1,length=50>\n"
                '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
                '##INFO=<ID=FS,Number=1,Type=Float,Description="Site FS">\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                '##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Strand counts">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            )
            raw = root / "raw.g.vcf"
            raw.write_text(header + "child\n" + "\n".join((
                "chr1\t1\t.\tC\t<NON_REF>\t.\t.\tEND=4\tGT:SB\t0/0:4,5,0,0",
                "chr1\t9\t.\tA\tAA,<NON_REF>\t.\t.\t.\tGT:SB\t0/1:5,0,0,6",
                "chr1\t12\t.\tC\tT,G,<NON_REF>\t.\t.\t.\tGT:SB\t0/1:3,4,1,5",
                "chr1\t13\t.\tC\tG,*,<NON_REF>\t.\t.\t.\tGT:SB\t0/1:3,4,1,5",
                "chr1\t14\t.\tC\tG,<NON_REF>\t.\t.\t.\tGT:SB\t0/1:0,0,0,0",
                "chr1\t15\t.\tC\tG,<NON_REF>\t.\t.\t.\tGT:SB\t0/1:10,10,5,5",
                "chr1\t15\t.\tC\tG,<NON_REF>\t.\t.\t.\tGT:SB\t0/1:10,10,6,5",
                "chr1\t17\t.\tC\tG,<NON_REF>\t.\t.\t.\tGT:SB\t0/1:10,10,5,5",
            )) + "\n")
            gz = pysam.tabix_index(str(raw), preset="vcf")
            target = root / "sites.vcf"
            target.write_text(header + "parent\tchild\n" + "".join(
                f"chr1\t{pos}\t.\tC\t{alt}\t.\tPASS\tFS=22\tGT:SB\t0/0:20,20,0,0\t0/1:1,2,3,4\n"
                for pos, alt in ((3, "G"), (5, "CA"), (12, "G"), (13, "G"), (14, "G"),
                                 (15, "G"), (17, "G"), (17, "T"), (17, "G,T"))
            ))
            out = root / "out.vcf.gz"
            annotate_vcf(target, out, gz, "child", ref)
            with pysam.VariantFile(str(out)) as vcf:
                records = list(vcf)
            self.assertEqual(len(records), 9)
            self.assertEqual(records[1].samples["child"]["SB"], (5, 0, 0, 6))
            self.assertAlmostEqual(records[1].info["CHILD_FS"], 26.646, places=3)
            self.assertEqual(records[6].info["CHILD_ALT_STRAND_MIN"], 5)
            for idx in (0, 2, 3, 4, 5, 7, 8):
                self.assertNotIn("CHILD_SOR", records[idx].info)
                self.assertFalse(any(n is not None for n in records[idx].samples["child"]["SB"]))
            for rec in records:
                self.assertEqual(rec.info["FS"], 22)
                self.assertEqual(rec.samples["parent"]["SB"], (20, 20, 0, 0))
            with self.assertRaisesRegex(ValueError, "expected only PED child"):
                with ChildStrandSource(gz, "parent"):
                    pass
            with ChildStrandSource(gz, "child") as source:
                self.assertIsNone(source.lookup("chr1", 5, "C", "CA"))
                self.assertEqual(source.lookup("chr1", 17, "C", "G"), (10, 10, 5, 5))


if __name__ == "__main__":
    unittest.main()
