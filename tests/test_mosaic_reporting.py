"""Round-trip mosaic FILTER, INFO and FORMAT through a real VCF."""
import csv
import gzip
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))


@unittest.skipUnless(importlib.util.find_spec("pysam"), "pysam is required for mosaic VCF tests")
class MosaicReportingTests(unittest.TestCase):
    def test_family_cluster_flags_span_shards(self):
        import pysam
        import mosaic_report as report

        # The first two parental PASS alleles are 150 bp apart in different
        # shards and different parents. The third is 151 bp further away.
        variants = [
            ("chr1", 10, "paternal_mosaic", "PASS"),
            ("chr1", 11, "child_mosaic", "PASS"),
            ("chr1", 30, "maternal_mosaic", "REVIEW"),
            ("chr1", 160, "maternal_mosaic", "PASS"),
            ("chr1", 311, "paternal_mosaic", "PASS"),
            ("chr2", 312, "paternal_mosaic", "PASS"),
        ]
        samples = ("kid", "dad", "mom")
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "family"
            ref = Path(tmp) / "ref.fa"
            ref.write_text("".join(">" + chrom + "\n" + "A" * 400 + "\n" for chrom in ("chr1", "chr2")))
            pysam.faidx(str(ref))
            rows = []
            for i, (chrom, pos, label, tier) in enumerate(variants):
                row = dict(chrom=chrom, pos=pos, ref="A", alt="T", classification=label,
                           tier=tier, reason="test", sources="DV")
                for role in report.ROLES:
                    depth = 20 + i if role == "father" else 25
                    for field, value in dict(dp=depth, ref=depth-4, alt=4, other=0, vaf=4/depth,
                                             ci_low=0, ci_high=1, alt_forward=2, alt_reverse=2).items():
                        row[f"{role}_{field}"] = value
                rows.append(row)
            shards = [Path(tmp) / "left.tsv", Path(tmp) / "empty.tsv", Path(tmp) / "right.tsv"]
            for shard, group in zip(shards, (rows[:3], [], rows[3:])):
                with shard.open("w") as out:
                    writer = csv.DictWriter(out, rows[0], delimiter="\t")
                    writer.writeheader()
                    writer.writerows(group)
            args = SimpleNamespace(reference=ref, family="FAM", child_id=samples[0], father_id=samples[1],
                                   mother_id=samples[2], shards=shards, provenance_json="", callable_beds=[])
            report.gather(args, prefix)
            with pysam.VariantFile(str(prefix) + ".vcf.gz") as vcf:
                self.assertEqual([(r.pos, list(r.filter)) for r in vcf if r.info.get("PARENT_CLUSTER")],
                                 [(10, ["PASS"]), (160, ["PASS"])])
            with gzip.open(str(prefix) + ".evidence.tsv.gz", "rt") as stream:
                self.assertEqual([int(row["parent_cluster"]) for row in csv.DictReader(stream, delimiter="\t")],
                                 [1, 0, 0, 1, 0, 0])
            self.assertEqual(json.loads(prefix.with_suffix(".summary.json").read_text())["clustered_parental_pass"], 2)
            with prefix.with_suffix(".parent_fragment_depth.tsv").open() as stream:
                calibration = list(csv.reader(stream, delimiter="\t"))
            self.assertEqual(calibration[1:], [["dad", "22.5", "6"], ["mom", "25.0", "6"]])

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
