"""Opt-in DAG, real indexed trio evidence, and report/coverage smoke tests."""

import csv
import gzip
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import unittest

import test_workflow_configuration as fixtures


@unittest.skipUnless(fixtures.HAS_DEPENDENCIES, "Workflow controller dependencies are required")
class MosaicWorkflowTests(unittest.TestCase):
    setUp = fixtures.WorkflowConfigurationTests.setUp
    write_pep = fixtures.WorkflowConfigurationTests.write_pep
    dryrun = fixtures.WorkflowConfigurationTests.dryrun

    def test_native_dag_and_padded_mutect(self):
        self.config["mosaic"] = {"enable": True, "shard_bp": 600, "require_parent_phase": True,
                                 "min_parent_balance_z": 3, "max_parent_depth_ratio": 1.5,
                                 "parent_relative_depth_mode": "mean_ci", "min_parent_alt_mapq": 50,
                                 "min_child_alt_mapq": 52}
        _, out = self.dryrun(targets=("mosaic_all",))
        for rule in ("mosaic_discover_child", "mosaic_callable", "mosaic_classify",
                     "mosaic_family", "mosaic_parental_igv_report", "parental_sex_gate",
                     "gatk_genotype_gvcf_pb", "glnexus_dv"):
            self.assertIn("rule " + rule + ":", out)
        for coord in ("chr1:1-600", "chr1:601-1000"):
            self.assertIn("-L " + coord, out)
        self.assertIn("--interval-padding 100", out)
        self.assertIn("--require-parent-phase", out)
        self.assertIn("--min-parent-balance-z 3", out)
        self.assertIn("--max-parent-depth-ratio 1.5", out)
        self.assertIn("--parent-depth-table output/chromosome_coverage/sex_checks.tsv", out)
        self.assertIn("--trio-depth-table output/chromosome_coverage/sex_checks.tsv", out)
        self.assertIn("--parent-relative-depth-mode mean_ci", out)
        self.assertIn("--min-parent-alt-mapq 50", out)
        self.assertIn("--min-child-alt-mapq 52", out)
        self.assertNotIn("rule dnm_vcf_summary:", out)

    def test_parental_igv_report_can_be_disabled(self):
        self.config["mosaic"] = {"enable": True, "igv_report": False}
        _, out = self.dryrun(targets=("mosaic_all",))
        self.assertIn("rule mosaic_family:", out)
        self.assertNotIn("rule mosaic_parental_igv_report:", out)
        self.assertNotIn(".transmitted_parental_mosaic.igv.html", out)
        self.assertNotIn(".transmitted_parental_mosaic.tsv", out)

    @unittest.skipUnless(importlib.util.find_spec("pysam") and shutil.which("samtools"),
                         "pysam and samtools are required for the execution test")
    def test_executes_two_cores_with_external_candidates(self):
        import pysam
        for sample in ("kid", "dad", "mom"):
            path = self.work / (sample + ".bam")
            header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}],
                      "RG": [{"ID": sample, "SM": sample}]}
            with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
                # An additional maternal ALT read with unavailable MAPQ does not count.
                for i in range(61 if sample == "mom" else 60):
                    read = pysam.AlignedSegment(bam.header)
                    read.query_name = f"{sample}{i}"
                    read.reference_id = 0
                    read.reference_start = 450
                    read.mapping_quality = 49 if sample == "mom" and i < 8 else 60
                    if sample == "kid" and i < 30:
                        read.mapping_quality = 47 if i < 8 else 51
                    if i == 60:
                        read.mapping_quality = 255
                    read.flag = 0 if i % 2 == 0 else 16
                    read.cigarstring = "100M"
                    seq = list("A" * 100)
                    if sample == "kid" and i < 8:
                        seq[50] = "C"
                    if (sample == "kid" and i < 30) or (sample == "mom" and (i < 8 or i == 60)):
                        seq[60] = "G"
                    read.query_sequence = "".join(seq)
                    read.query_qualities = pysam.qualitystring_to_array("I" * 100)
                    read.set_tag("RG", sample)
                    bam.write(read)
                # Each disjoint block would reach trio depth 20 if MAPQ 255
                # counted. Vary the affected sample to check all three inputs.
                for start, affected in ((700, "kid"), (750, "dad"), (800, "mom")):
                    for i in range(20):
                        read = pysam.AlignedSegment(bam.header)
                        read.query_name = f"{sample}_mask_{start}_{i}"
                        read.reference_id = 0
                        read.reference_start = start
                        read.mapping_quality = 255 if sample == affected else 60
                        read.cigarstring = "10M"
                        read.query_sequence = "A" * 10
                        read.query_qualities = pysam.qualitystring_to_array("I" * 10)
                        read.set_tag("RG", sample)
                        bam.write(read)
            pysam.index(str(path))
        def candidates(name, samples, emit):
            path = self.work / (name + ".vcf.gz")
            hdr = pysam.VariantHeader()
            hdr.contigs.add("chr1", length=1000)
            hdr.formats.add("AD", "R", "Integer", "Allele depths")
            hdr.formats.add("GT", 1, "String", "Genotype")
            for sample in samples:
                hdr.add_sample(sample)
            with pysam.VariantFile(str(path), "wz", header=hdr) as output:
                if emit:
                    rec = output.new_record(contig="chr1", start=500, alleles=("A", "C"))
                    rec.samples["kid"]["GT"] = (0, 1)
                    rec.samples["kid"]["AD"] = (52, 8)
                    output.write(rec)
                    rec = output.new_record(contig="chr1", start=510, alleles=("A", "G"))
                    rec.samples["kid"]["GT"] = (0, 1)
                    rec.samples["kid"]["AD"] = (30, 30)
                    output.write(rec)
            pysam.tabix_index(str(path), preset="vcf", force=True)
            return str(path)
        self.config["mosaic"] = {
            "enable": True, "shard_bp": 500, "mutect_vcf": candidates("m2", ["kid"], True),
            "dv_vcf": candidates("dv", ["kid", "dad", "mom"], False),
            "hc_vcf": candidates("hc", ["kid", "dad", "mom"], False),
        }
        table = self.work / "parent coverage.tsv"
        table.write_text("sample\tautosomal_median_depth\ndad\t70\nmom\t80\n")
        trio_table = self.work / "trio coverage.tsv"
        trio_table.write_text("sample\tautosomal_median_depth\nmom\t60\ndad\t60\nkid\t120\n")
        self.config["mosaic"].update(min_child_alt=9, max_parental_alt=0, max_parent_depth_ratio=1.5,
                                     parent_depth_table=str(table), trio_depth_table=str(trio_table),
                                     parent_relative_depth_mode="pairwise_ci", min_parent_alt_mapq=50,
                                     min_child_alt_mapq=52)
        self.config["bam_qc"]["chromosome_coverage"] = {"enable": False}
        self.config["containers"] = {}
        config = self.work / "smoke.yml"
        config.write_text(self.yaml.safe_dump(self.config))
        cmd = [sys.executable, "-m", "snakemake", "--snakefile", str(fixtures.REPO / "workflow/Snakefile"),
               "--directory", str(self.work), "--configfile", str(config), "--cores", "2",
               "--nolock", "--nocolor", "mosaic_all"]
        result = subprocess.run(cmd, env=self.env, cwd=self.work, capture_output=True, text=True, timeout=120)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        prefix = self.work / "output/mosaic/families/FAM1"
        report = prefix.with_suffix(".transmitted_parental_mosaic.igv.html").read_text()
        self.assertIn("No PASS transmitted parental mosaic SNVs", report)
        with prefix.with_suffix(".transmitted_parental_mosaic.tsv").open() as variants:
            rows = csv.DictReader(variants, delimiter="\t")
            self.assertIn("chrom", rows.fieldnames)
            self.assertEqual(list(rows), [])
        summary = json.loads(prefix.with_suffix(".summary.json").read_text())
        self.assertEqual(summary["n_shards"], 2)
        self.assertEqual(summary["coverage_callable_bp"], 100)
        self.assertEqual(summary["total_evidence"], 2)
        self.assertEqual(summary["trio_autosomal_median_depth"], {"kid": 120, "dad": 60, "mom": 60})
        self.assertEqual(summary["parent_context_review_reasons"],
                         {"parent_normalized_pairwise_ci_depth_outlier": 1, "parent_alt_mapq_below_minimum": 1})
        self.assertEqual(summary["child_context_review_reasons"], {"child_alt_mapq_below_minimum": 2})
        self.assertEqual(summary["configuration"]["min_child_alt_mapq"], 52)
        self.assertEqual(summary["configuration"]["min_child_alt"], 9)
        self.assertEqual(summary["configuration"]["max_parental_alt"], 0)
        self.assertEqual(summary["configuration"]["parent_depth_table"], str(table))
        shard_masks = self.work / "output/mosaic/depth/FAM1"
        self.assertEqual((shard_masks / "chr1.1.500.bed").read_text(), "chr1\t450\t500\n")
        self.assertEqual((shard_masks / "chr1.501.1000.bed").read_text(), "chr1\t500\t550\n")
        with gzip.open(str(prefix) + ".callable.bed.gz", "rt") as infile:
            self.assertEqual(infile.read(), "chr1\t450\t550\n")
        with gzip.open(str(prefix) + ".evidence.tsv.gz", "rt") as infile:
            row, maternal = csv.DictReader(infile, delimiter="\t")
        self.assertEqual((row["child_alt"], row["classification"]), ("8", "child_mosaic"))
        self.assertEqual(row["child_marker_pos"], ".")
        self.assertEqual((row["child_low_alt_mapq"], maternal["child_low_alt_mapq"]), ("1", "0"))
        with pysam.VariantFile(str(prefix) + ".vcf.gz") as vcf:
            parent, = vcf.fetch("chr1", 510, 511)
            self.assertEqual(parent.info["CLASS"], "maternal_mosaic")
            self.assertEqual(list(parent.filter), ["REVIEW"])
            self.assertEqual(set(parent.info["REASON"]),
                             {"parent_normalized_pairwise_ci_depth_outlier", "parent_alt_mapq_below_minimum",
                              "child_alt_mapq_below_minimum"})
            self.assertFalse(parent.info.get("CHILD_LOW_ALT_MAPQ"))
            self.assertEqual(parent.samples["kid"]["AMQ"], 51)
            child_low, child_high, opposite_low, opposite_high = parent.info["PARENT_NORM_PAIR_CI"]
            self.assertTrue(1.0 < child_low < 2.0 < child_high)
            self.assertTrue(opposite_low < 1.0 < opposite_high)
            self.assertAlmostEqual(parent.info["PARENT_NORM_DP"][0], 4/3, places=5)
            self.assertEqual(parent.info["PARENT_NORM_DP"][1:], (2., 1.))
            self.assertTrue(parent.info["PARENT_NORM_PAIR_OUTLIER"])
            self.assertFalse(parent.info.get("PARENT_NORM_DEPTH_OUTLIER"))
            self.assertTrue(parent.info["PARENT_LOW_ALT_MAPQ"])
            self.assertEqual(parent.samples["mom"]["AMQ"], 49)
            self.assertEqual(parent.samples["mom"]["AD"], (52, 8))
            self.assertEqual(maternal["parent_norm_pair_outlier"], "1")
            row, = vcf.fetch("chr1", 500, 501)
            self.assertEqual(row.samples["kid"]["AD"], (52, 8))
            self.assertEqual(row.info["CLASS"], "child_mosaic")
            self.assertEqual(list(row.filter), ["REVIEW"])
            self.assertIn("weak_alt_support", row.info["REASON"])
            self.assertIn("child_alt_mapq_below_minimum", row.info["REASON"])
            self.assertTrue(row.info["CHILD_LOW_ALT_MAPQ"])
            self.assertFalse(row.info.get("CHILD_ALT_MAPQ_UNAVAILABLE"))
