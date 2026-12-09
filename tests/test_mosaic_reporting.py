"""Round-trip mosaic FILTER, INFO and FORMAT through a real VCF."""
import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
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
            ("chr2", 313, "maternal_mosaic", "REVIEW"),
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
                row.update(father_ref_mapq=60, father_alt_mapq=49 if i == 0 else 50,
                           child_alt_mapq=[49, 49.5, 255, ".", 50, 60, 60][i])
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
                calls = list(vcf)
                self.assertEqual([(r.pos, list(r.filter)) for r in calls if r.info.get("PARENT_CLUSTER")],
                                 [(10, ["PASS"]), (160, ["PASS"])])
                self.assertEqual([r.pos for r in calls if r.info.get("PARENT_NEARBY")], [10, 30, 160, 312, 313])
                self.assertEqual([r.pos for r in calls if r.info.get("PARENT_LOW_ALT_MAPQ")], [10])
                self.assertEqual([r.pos for r in calls if r.info.get("CHILD_LOW_ALT_MAPQ")], [10, 11])
                self.assertEqual([r.pos for r in calls if r.info.get("CHILD_ALT_MAPQ_UNAVAILABLE")], [30, 160])
                self.assertIsNone(calls[2].samples["kid"]["AMQ"])
                self.assertAlmostEqual(calls[0].info["PARENT_REL_DP"][0], 0.8, places=6)
                self.assertEqual(calls[0].samples["dad"]["AMQ"], 49)
                self.assertEqual(calls[0].samples["dad"]["RMQ"], 60)
                self.assertIsNone(calls[0].samples["mom"]["RMQ"])
                self.assertNotIn("PARENT_REL_DP", calls[1].info)
                self.assertLess(calls[0].info["PARENT_REL_DP_CI"][0], 0.8)
            with gzip.open(str(prefix) + ".evidence.tsv.gz", "rt") as stream:
                evidence = list(csv.DictReader(stream, delimiter="\t"))
                self.assertEqual([int(row["parent_cluster"]) for row in evidence], [1, 0, 0, 1, 0, 0, 0])
                self.assertEqual([int(row["parent_nearby"]) for row in evidence], [1, 0, 1, 1, 0, 1, 1])
                self.assertEqual(evidence[-1]["parent_low_alt_mapq"], ".")
                self.assertEqual(evidence[1]["parent_rel_dp"], ".")
                self.assertEqual(evidence[2]["child_low_alt_mapq"], ".")
            summary = json.loads(prefix.with_suffix(".summary.json").read_text())
            self.assertEqual(summary["clustered_parental_pass"], 2)
            self.assertEqual(summary["parental_pass_near_pass_or_review"], 3)
            self.assertEqual(summary["child_context_review_reasons"], {})
            with prefix.with_suffix(".parent_fragment_depth.tsv").open() as stream:
                calibration = list(csv.reader(stream, delimiter="\t"))
            self.assertEqual(calibration[1:], [["dad", "23.0", "7"], ["mom", "25.0", "7"]])

            # A partial autosomal QC table can arise in regional workflows.
            depth_table = Path(tmp) / "partial.tsv"
            args.trio_depth_table = depth_table
            for sample_rows in ("kid\tNA", "kid\t-1", "kid\t80\nkid\t81"):
                depth_table.write_text("sample\tautosomal_median_depth\n" + sample_rows + "\ndad\t30\nmom\t30\n")
                args.provenance_json = ""
                with self.assertLogs(level="WARNING") as logs:
                    report.gather(args, prefix)
                self.assertTrue(any("Normalized parental site depth unavailable" in msg for msg in logs.output))
                summary = json.loads(prefix.with_suffix(".summary.json").read_text())
                self.assertIsNone(summary["trio_autosomal_median_depth"])
                self.assertIn("kid", summary["trio_depth_unavailable_reason"])
                args.provenance_json = json.dumps({"parent_relative_depth_mode": "pairwise_ci"})
                with self.assertRaisesRegex(ValueError, "kid"):
                    report.gather(args, prefix)
            with pysam.VariantFile(str(prefix) + ".vcf.gz") as vcf:
                call = next(vcf)
                self.assertNotIn("PARENT_NORM_DP", call.info)
                self.assertIn("PARENT_REL_DP", call.info)

    def test_depth_boundaries_and_missing_measurements(self):
        import mosaic_report as report

        def annotate(carrier, child, other, alt=4, mq=None):
            row = dict(classification="maternal_mosaic", chrom="chr1", pos=100, mother_dp=carrier,
                       child_dp=child, father_dp=other, mother_alt=alt, mother_alt_mapq=mq)
            report.annotate_context(row, {})
            return row

        for n, expected in [(69, 1), (70, 0), (140, 0), (141, 1)]:
            self.assertEqual(annotate(n, 100, 100)["parent_depth_outlier"], expected)
        row = annotate(60, 80, 30)
        self.assertEqual(row["parent_to_child_dp"], 0.75)
        self.assertEqual(row["parent_to_other_parent_dp"], 2)
        self.assertAlmostEqual(row["parent_rel_dp"], 60/55)
        self.assertEqual(row["parent_depth_outlier"], 0)
        self.assertGreater(annotate(20, 20, 20)["parent_rel_dp_ci_high"], annotate(80, 80, 80)["parent_rel_dp_ci_high"])
        row = annotate(4, 0, 8, alt=0, mq=0)
        self.assertNotIn("parent_to_child_dp", row)
        self.assertNotIn("parent_low_alt_mapq", row)
        self.assertEqual(row["parent_rel_dp"], 1)
        self.assertNotIn("parent_rel_dp", annotate(4, 0, 0))
        self.assertNotIn("parent_depth_outlier", annotate(4, 0, 0))
        self.assertEqual(annotate(8, 8, 8, mq=0)["parent_low_alt_mapq"], 1)
        self.assertNotIn("parent_low_alt_mapq", annotate(8, 8, 8, mq=255))

    def test_normalized_depth_interval_and_missing_calibration(self):
        import mosaic_report as report

        original = dict(classification="maternal_mosaic", chrom="chr1", pos=100, mother_dp=30,
                        child_dp=60, father_dp=30, mother_alt=5, mother_alt_mapq=255)
        row = original.copy()
        report.annotate_context(row, {})
        self.assertNotIn("parent_norm_dp", row)
        self.assertLess(row["parent_rel_dp"], 0.7)
        self.assertEqual(row["parent_alt_mapq_unavailable"], 1)
        report.annotate_context(row, {}, (60, 30, 30))
        self.assertEqual(tuple(row[name] for name in report.NORM_DP_FIELDS), (1, 1, 1))
        self.assertEqual(row["parent_norm_depth_outlier"], 0)
        # Weighted relatives have effective count 80 and odds scale 80/30.
        expected = report.mean_ratio_interval(30, 80, 80 / 30)
        for name, endpoint in zip(report.NORM_CI_FIELDS, expected):
            self.assertAlmostEqual(row[name], endpoint)
        for names, expected in zip((report.PAIR_CI_FIELDS[:2], report.PAIR_CI_FIELDS[2:]),
                                   (report.mean_ratio_interval(30, 60, 2), report.mean_ratio_interval(30, 30, 1))):
            for name, endpoint in zip(names, expected):
                self.assertAlmostEqual(row[name], endpoint)
        report.annotate_context(row, {}, (30, 30, 30))
        for name, raw in zip(report.NORM_CI_FIELDS, report.CI_FIELDS):
            self.assertAlmostEqual(row[name], row[raw])
        self.assertEqual(row["parent_norm_depth_outlier"], 1)
        for carrier in (21, 42):
            boundary = dict(original, mother_dp=carrier)
            report.annotate_context(boundary, {}, (60, 30, 30))
            self.assertEqual(boundary["parent_norm_depth_outlier"], 0)
            self.assertEqual(boundary["parent_norm_pair_outlier"], 0)

    def test_only_verified_grch38_loci_are_annotated(self):
        import pysam
        import mosaic_report as report

        # A small fingerprint exercises the production verification on real indexed FASTAs.
        expected = ("IGL", 2, 5, 6, hashlib.sha256(b"ACGT").hexdigest())
        with tempfile.TemporaryDirectory() as tmp, patch.dict(report.GRCH38_IG, {"22": expected}):
            for i, (contig, sequence, matches) in enumerate([
                    ("chr22", "AacgtA", True), ("22", "AACGTA", True),
                    ("chr22", "AACGAA", False), ("chr22", "AACGTAA", False),
                    ("chr22_alt", "AACGTA", False)]):
                fasta = Path(tmp) / f"ref{i}.fa"
                fasta.write_text(f">{contig}\n{sequence}\n")
                pysam.faidx(str(fasta))
                status = {}
                with self.assertLogs(level="WARNING") as logs:
                    loci = report.verified_ig_loci(fasta, status)
                state = next(iter(status["IGL"].values()))
                self.assertEqual(state, ("verified", "verified", "sequence_mismatch", "length_mismatch", "contig_missing")[i])
                if not matches:
                    self.assertTrue(any("IGL" in line and state in line for line in logs.output))
                self.assertEqual(bool(loci), matches)
                for pos in (1, 2, 5, 6):
                    row = dict(chrom=contig, pos=pos, classification="child_mosaic")
                    report.annotate_context(row, loci)
                    self.assertEqual(row["ig_locus_unverified"], int(i in (2, 3) and 2 <= pos <= 5))
                    self.assertEqual(row["ig_locus"], "IGL" if matches and 2 <= pos <= 5 else ".")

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
