"""Coverage, fragment identity and two-direction allele classification regressions."""
import csv
import gzip
import io
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import mosaic_snv as mosaic


def measures(n, alt):
    observations = {
        str(i): ("T" if i < alt else "A", 35, 18, i % 2 == 0, 60, 1, "")
        for i in range(n)
    }
    return mosaic.measurements(observations, "A", "T", None)


class MosaicTests(unittest.TestCase):
    def test_parent_role_and_confidence(self):
        c, r, mosaic_parent = measures(80, 41), measures(77, 0), measures(81, 6)
        self.assertEqual(mosaic.classify([c, r, mosaic_parent])[:2], ("maternal_mosaic", "PASS"))
        self.assertEqual(mosaic.classify([c, mosaic_parent, r])[:2], ("paternal_mosaic", "PASS"))
        self.assertEqual(mosaic.classify([c, measures(75, 1), r])[:2], ("unresolved", "REVIEW"))
        self.assertEqual(mosaic.classify([c, measures(78, 3), r])[:2], ("paternal_mosaic", "REVIEW"))
        self.assertEqual(mosaic.classify([c, measures(80, 42), r])[:2], ("inherited", "REJECT"))

    def test_child_and_inadequate_parental_evidence(self):
        child = measures(80, 9)
        self.assertEqual(mosaic.classify([child, measures(80, 0), measures(80, 0)])[:2],
                         ("child_mosaic", "PASS"))
        self.assertEqual(mosaic.classify([child, measures(7, 0), measures(80, 0)])[:2],
                         ("unresolved", "REVIEW"))
        self.assertEqual(mosaic.classify([measures(80, 40), measures(80, 0), measures(80, 0)])[:2],
                         ("constitutional_de_novo", "REJECT"))
        self.assertEqual(mosaic.classify([child, measures(80, 3), measures(80, 4)])[:2],
                         ("unresolved", "REVIEW"))

    def test_orientation_and_phase(self):
        child = measures(80, 8)
        child["alt_reverse"] = 0
        self.assertIn("single_strand", mosaic.classify([child, measures(80, 0), measures(80, 0)])[2])
        # An anchor with ALT and REF on the same inherited haplotype supports an early mosaic.
        allele_pairs = [("T", "C")] * 15 + [("A", "C")] * 4 + [("A", "G")] * 21
        observations = {i: (b, 35, 15, i % 2 == 0, 60, 1, anchor)
                        for i, (b, anchor) in enumerate(allele_pairs)}
        child = mosaic.measurements(observations, "A", "T", (20, ("C", "G")))
        self.assertEqual(child["phase"], "partial_haplotype")
        self.assertEqual(mosaic.classify([child, measures(80, 0), measures(80, 0)])[:2],
                         ("child_mosaic", "PASS"))

    def test_multiallelic_ad_and_parent_genotype(self):
        def sample(gt, ad):
            return {"GT": gt, "AD": ad}
        child = sample((0, 2), (38, 0, 42))
        low_parent = sample((0, 2), (72, 0, 8))
        high_parent = sample((0, 2), (24, 0, 40))
        ref_parent = sample((0, 0), (80, 0, 0))
        self.assertEqual(mosaic.family_state([child, low_parent, ref_parent], 2), "candidate")
        self.assertEqual(mosaic.family_state([child, high_parent, ref_parent], 2), "inherited")
        self.assertEqual(mosaic.family_state([child, low_parent, ref_parent], 1), "unknown")

    def test_configurable_pass_guards_and_transmitted_child_quality(self):
        clear, background = measures(80, 0), measures(80, 1)
        low_child = measures(80, 4)
        self.assertEqual(mosaic.classify([low_child, background, clear])[1], "PASS")
        call = mosaic.classify([low_child, background, clear], min_child_alt=5, max_parental_alt=0)
        self.assertEqual(call, ("child_mosaic", "REVIEW", "weak_alt_support,parental_alt_above_limit"))
        self.assertEqual(mosaic.classify([measures(80, 5), clear, clear], min_child_alt=5, max_parental_alt=0)[1], "PASS")
        child, mom = measures(80, 40), measures(80, 8)
        self.assertEqual(mosaic.classify([child, clear, mom], max_parent_depths=(50, 80))[1], "PASS")
        call = mosaic.classify([child, clear, mom], require_parent_phase=True, max_parent_depths=(90, 79.9))
        self.assertEqual(call, ("maternal_mosaic", "REVIEW", "parent_phase_required,high_parent_depth"))
        child.update(alt_reverse=0, alt_forward=40, alt_end=40, alt_noisy=40)
        self.assertEqual(mosaic.classify([child, clear, mom]),
                         ("maternal_mosaic", "REVIEW", "child_single_strand,child_read_context"))

    def test_normalized_depth_and_alt_mapq_gate(self):
        child, father, mother = measures(60, 30), measures(30, 0), measures(30, 5)
        trio = (child, father, mother)
        for mode in ("mean", "pairwise"):
            call = mosaic.classify(trio, parent_relative_depth_mode=mode, trio_depth_medians=(60, 30, 30))
            self.assertEqual(call, ("maternal_mosaic", "PASS", "passed"))
        for mode in ("mean", "pairwise"):
            call = mosaic.classify(trio, parent_relative_depth_mode=mode, trio_depth_medians=(30, 30, 30))
            self.assertEqual(call, ("maternal_mosaic", "REVIEW", f"parent_normalized_{mode}_depth_outlier"))
        for mq, reason in [(49, "parent_alt_mapq_below_minimum"), (".", "parent_alt_mapq_unavailable"),
                           (255, "parent_alt_mapq_unavailable"), (50, "passed")]:
            mother["alt_mapq"] = mq
            call = mosaic.classify(trio, min_parent_alt_mapq=50)
            self.assertEqual(call, ("maternal_mosaic", "PASS" if mq == 50 else "REVIEW", reason))
        with self.assertRaisesRegex(ValueError, "coverage medians"):
            mosaic.classify(trio, parent_relative_depth_mode="mean")

    def test_child_alt_mapq_gate_for_each_mosaic_origin(self):
        clear, carrier = measures(80, 0), measures(80, 8)
        for label, trio in (("child_mosaic", (measures(80, 8), clear, clear)),
                            ("paternal_mosaic", (measures(80, 40), carrier, clear)),
                            ("maternal_mosaic", (measures(80, 40), clear, carrier))):
            for mq, reason in ((49.5, "child_alt_mapq_below_minimum"), (".", "child_alt_mapq_unavailable"),
                               (255, "child_alt_mapq_unavailable"), (50, "passed")):
                with self.subTest(label=label, mq=mq):
                    trio[0]["alt_mapq"] = mq
                    self.assertEqual(mosaic.classify(trio, min_parent_alt_mapq=50), (label, "PASS", "passed"))
                    self.assertEqual(mosaic.classify(trio, min_child_alt_mapq=50),
                                     (label, "PASS" if reason == "passed" else "REVIEW", reason))
        inherited = (dict(measures(80, 40), alt_mapq=40), measures(80, 40), clear)
        self.assertEqual(mosaic.classify(inherited, min_child_alt_mapq=50), mosaic.classify(inherited))
        for invalid_floor in (-1, 255, 50.5, True):
            args = SimpleNamespace(child_id="kid", father_id="dad", mother_id="mom", min_child_alt_mapq=invalid_floor)
            with self.assertRaisesRegex(ValueError, "min_child_alt_mapq between 0 and 254"):
                next(mosaic.classified_rows(args))

    def test_point_and_interval_depth_modes(self):
        # Identical observed and expected ratios at two depths; the higher
        # counts can resolve the difference from one.
        for child_dp, parent_dp, interval_tier in [(30, 20, "PASS"), (150, 100, "REVIEW")]:
            trio = (measures(child_dp, child_dp // 2), measures(child_dp, 0), measures(parent_dp, 4))
            trio[2]["phase"] = "partial_haplotype"
            for mode in ("mean", "pairwise"):
                fixed = mosaic.classify(trio, parent_relative_depth_mode=mode, trio_depth_medians=(1, 1, 1))
                ci_mode = mode + "_ci"
                ci = mosaic.classify(trio, parent_relative_depth_mode=ci_mode, trio_depth_medians=(1, 1, 1))
                self.assertEqual(fixed[1], "REVIEW")
                self.assertEqual(ci[1], interval_tier)
                if interval_tier == "REVIEW":
                    self.assertEqual(ci[2], f"parent_normalized_{ci_mode}_depth_outlier")
        # The ratio outside the window and CI excluding one must be for the same relative.
        self.assertFalse(mosaic.relative_depth_outlier((0.65, 1.3), ((0.4, 1.1), (1.05, 1.75))))
        self.assertFalse(mosaic.relative_depth_outlier((0.65,), ((0.4, 1.0),)))
        for ratio, ci, flag in [(0.69, (0.5, 0.9), True), (0.70, (0.5, 0.9), False),
                                (1.40, (1.2, 1.9), False), (1.41, (1.2, 1.9), True),
                                (1.41, (1.0, 1.9), False)]:
            self.assertEqual(mosaic.relative_depth_outlier((ratio,), (ci,)), flag)
        self.assertTrue(mosaic.relative_depth_outlier((0.65, 1.3), ((0.4, 0.99), (1.05, 1.75))))

    def test_measured_parent_depth_limits(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "coverage.tsv"
            path.write_text("sample\tautosomal_median_depth\nmom\t77\ndad\t75.5\ndad\t75.5\n")
            self.assertEqual(mosaic.parent_depth_limits(path, ["dad", "mom"], 1.5), (113.25, 115.5))
            with self.assertRaisesRegex(ValueError, "Missing.*unknown"):
                mosaic.parent_depth_limits(path, ["mom", "unknown"], 1.5)
            with path.open("a") as out:
                out.write("dad\t99\n")
            with self.assertRaisesRegex(ValueError, "Conflicting.*dad"):
                mosaic.parent_depth_limits(path, ["dad", "mom"], 1.5)
            path.write_text("sample\tautosomal_median_depth\nmom\tNA\ndad\t75.5\n")
            with self.assertRaisesRegex(ValueError, "Invalid.*mom"):
                mosaic.parent_depth_limits(path, ["dad", "mom"], 1.5)

    def test_discovery_and_collapsing_overlapping_mates(self):
        import pysam
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reference = root / "ref.fa"
            reference.write_text(">chr1\n" + "A" * 500 + "\n")
            pysam.faidx(str(reference))
            bams = {}
            sample_ids = ("kid", "dad", "mom")
            for sid, alt1, alt2 in zip(sample_ids, (9, 0, 0), (40, 6, 0)):
                path = root / (sid + ".bam")
                bams[sid] = str(path)
                header = {"HD": {"VN": "1.6", "SO": "coordinate"},
                          "SQ": [{"SN": "chr1", "LN": 500}], "RG": [{"ID": "lib", "SM": sid}]}
                with pysam.AlignmentFile(str(path), "wb", header=header) as out:
                    for offset, nalt in [(0, alt1), (165, alt2)]:
                        for i in range(80):
                            for copy in range(2):
                                a = pysam.AlignedSegment()
                                a.query_name = f"{offset}_{i}"
                                seq = ["A"] * 100
                                if i < nalt:
                                    seq[49] = "T"
                                if i == 0 and copy == 1:
                                    seq[49] = "C"  # discordant mates are excluded
                                a.query_sequence = "".join(seq)
                                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                                a.reference_id = 0
                                a.reference_start = offset
                                a.mapping_quality = 60
                                a.cigarstring = "100M"
                                a.flag = (16 if i % 2 else 0) | (64 if copy == 0 else 128)
                                a.set_tag("RG", "lib")
                                out.write(a)
                pysam.index(str(path))
            header = ('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=500>\n'
                      '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                      '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">\n'
                      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT')
            stream_paths = {}
            for key, ids, vals in (("mutect", ("kid",), "50\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/1:71,9\n"
                                     "chr1\t215\t.\tA\tT\t50\tPASS\t.\tGT:AD\t0/1:27,37"),
                                    ("dv", sample_ids, "215\t.\tA\tT\t50\tPASS\t.\tGT:AD"
                                     "\t0/1:40,40\t0/1:74,6\t0/0:80,0")):
                v = root / (key + ".vcf")
                v.write_text(header + "\t" + "\t".join(ids) + "\nchr1\t" + vals + "\n")
                stream_paths[key] = pysam.tabix_index(str(v), preset="vcf")
            handle = io.StringIO()
            args = SimpleNamespace(region="chr1:1-400", reference=str(reference), hc=None, handle=handle,
                                   **stream_paths)
            for role, sid in zip(mosaic.ROLES, sample_ids):
                setattr(args, role + "_id", sid)
                setattr(args, role + "_bam", bams[sid])
                setattr(args, role + "_index", None)
            # A direct shard needs no calibration input when its depth gate is off.
            table = root / "incomplete.tsv"
            table.write_text("sample\tautosomal_median_depth\nkid\t80\n")
            args.trio_depth_table = table
            args.parent_relative_depth_mode = "mean_ci"
            with self.assertRaisesRegex(ValueError, "Missing autosomal median"):
                mosaic.run(args)
            args.parent_relative_depth_mode = "off"
            args.handle = handle = io.StringIO()
            mosaic.run(args)
            rows = list(csv.DictReader(io.StringIO(handle.getvalue()), delimiter="\t"))
            self.assertEqual([(r["pos"], r["classification"], r["tier"]) for r in rows],
                             [("50", "child_mosaic", "PASS"), ("215", "paternal_mosaic", "PASS")])
            self.assertEqual(rows[0]["child_dp"], "79")
            self.assertEqual(rows[0]["child_alt"], "8")
            self.assertEqual((rows[1]["mutect_status"], rows[1]["mutect_filters"], rows[1]["sources"]),
                             ("above_child_af_cutoff", "PASS", "DV"))
            args.father_bam = bams["mom"]
            with self.assertRaisesRegex(ValueError, "father BAM read groups"):
                mosaic.run(args)


if __name__ == "__main__":
    unittest.main()
