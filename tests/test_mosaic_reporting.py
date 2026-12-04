"""Round-trip mosaic FILTER, INFO and FORMAT through a real VCF."""
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))


@unittest.skipUnless(importlib.util.find_spec("pysam"), "pysam is required for mosaic VCF tests")
class MosaicReportingTests(unittest.TestCase):
    def test_review_filters_and_allele_measurements(self):
        import pysam
        import mosaic_report as report

        sample_ids = ("kid", "dad", "mom")
        row = dict(chrom="chr1", pos=1, ref="A", alt="C", classification="unresolved", tier="REVIEW",
                   reason="insufficient_or_extreme_depth", sources="DV,HC", mutect_filters=".")
        for role in report.ROLES:
            for field, value in dict(dp=20, ref=20, alt=0, other=0, vaf="0", ci_low="0",
                                     ci_high="0.16", alt_forward=0, alt_reverse=0).items():
                row[f"{role}_{field}"] = value
        row.update(child_dp=0, child_ref=0)
        with tempfile.TemporaryDirectory() as tmp:
            ref = Path(tmp) / "ref.fa"
            vcf = Path(tmp) / "family.vcf"
            ref.write_text(">chr1\n" + "A" * 100 + "\n")
            pysam.faidx(str(ref))
            header = report.create_header(ref, "family", sample_ids)
            with pysam.VariantFile(str(vcf), "w", header=header) as out:
                report.write_variant(out, row, sample_ids)  # legacy shard
                report.write_variant(out, dict(row, pos=2, reason="conflicting_trio_evidence",
                                               mutect_status="above_child_af_cutoff"), sample_ids)
                report.write_variant(out, dict(row, pos=3, classification="child_mosaic",
                                               reason="single_strand,read_context", sources="M2",
                                               mutect_status="eligible", mutect_filters="weak_evidence"), sample_ids)
                report.write_variant(out, dict(row, pos=4, classification="paternal_mosaic",
                                               tier="PASS", reason="passed"), sample_ids)
            with pysam.VariantFile(str(vcf)) as calls:
                depth, conflict, child, passed = list(calls)
                self.assertEqual(set(depth.filter), {"REVIEW", "UNRESOLVED_DEPTH"})
                self.assertEqual(set(conflict.filter), {"REVIEW", "UNRESOLVED_CONFLICT"})
                self.assertEqual(list(child.filter), ["REVIEW"])
                self.assertEqual(list(passed.filter), ["PASS"])
                self.assertEqual(depth.info["SOURCE"], ("DV", "HC"))
                self.assertEqual(child.info["REASON"], ("single_strand", "read_context"))
                self.assertIsNone(depth.samples["kid"]["AF"])
                self.assertEqual(depth.samples["kid"]["CI"], (None, None))
                self.assertEqual(depth.samples["dad"]["AF"], 0.0)
                self.assertNotIn("M2STATUS", depth.info)
                self.assertEqual(conflict.info["M2STATUS"], "above_child_af_cutoff")
                self.assertNotIn("M2FILTER", conflict.info)
                self.assertEqual(child.info["M2FILTER"], ("weak_evidence",))


if __name__ == "__main__":
    unittest.main()
