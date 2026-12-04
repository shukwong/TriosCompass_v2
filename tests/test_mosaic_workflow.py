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
                                 "min_parent_balance_z": 3, "max_parent_depth_ratio": 1.5}
        _, out = self.dryrun(targets=("mosaic_all",))
        for rule in ("mosaic_discover_child", "mosaic_callable", "mosaic_classify",
                     "mosaic_family", "parental_sex_gate", "gatk_genotype_gvcf_pb", "glnexus_dv"):
            self.assertIn("rule " + rule + ":", out)
        for coord in ("chr1:1-600", "chr1:601-1000"):
            self.assertIn("-L " + coord, out)
        self.assertIn("--interval-padding 100", out)
        self.assertIn("--require-parent-phase", out)
        self.assertIn("--min-parent-balance-z 3", out)
        self.assertIn("--max-parent-depth-ratio 1.5", out)
        self.assertIn("--parent-depth-table output/chromosome_coverage/sex_checks.tsv", out)
        self.assertNotIn("rule dnm_vcf_summary:", out)

    @unittest.skipUnless(importlib.util.find_spec("pysam") and shutil.which("samtools"),
                         "pysam and samtools are required for the execution test")
    def test_executes_two_cores_with_external_candidates(self):
        import pysam
        for sample in ("kid", "dad", "mom"):
            path = self.work / (sample + ".bam")
            header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}],
                      "RG": [{"ID": sample, "SM": sample}]}
            with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
                for i in range(60):
                    read = pysam.AlignedSegment(bam.header)
                    read.query_name = f"{sample}{i}"
                    read.reference_id = 0
                    read.reference_start = 450
                    read.mapping_quality = 60
                    read.flag = 0 if i % 2 == 0 else 16
                    read.cigarstring = "100M"
                    seq = list("A" * 100)
                    if sample == "kid" and i < 8:
                        seq[50] = "C"
                    read.query_sequence = "".join(seq)
                    read.query_qualities = pysam.qualitystring_to_array("I" * 100)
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
            pysam.tabix_index(str(path), preset="vcf", force=True)
            return str(path)
        self.config["mosaic"] = {
            "enable": True, "shard_bp": 500, "mutect_vcf": candidates("m2", ["kid"], True),
            "dv_vcf": candidates("dv", ["kid", "dad", "mom"], False),
            "hc_vcf": candidates("hc", ["kid", "dad", "mom"], False),
        }
        table = self.work / "parent coverage.tsv"
        table.write_text("sample\tautosomal_median_depth\ndad\t70\nmom\t80\n")
        self.config["mosaic"].update(min_child_alt=9, max_parental_alt=0, max_parent_depth_ratio=1.5,
                                     parent_depth_table=str(table))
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
        summary = json.loads(prefix.with_suffix(".summary.json").read_text())
        self.assertEqual(summary["n_shards"], 2)
        self.assertEqual(summary["coverage_callable_bp"], 100)
        self.assertEqual(summary["total_evidence"], 1)
        self.assertEqual(summary["configuration"]["min_child_alt"], 9)
        self.assertEqual(summary["configuration"]["max_parental_alt"], 0)
        self.assertEqual(summary["configuration"]["parent_depth_table"], str(table))
        with gzip.open(str(prefix) + ".callable.bed.gz", "rt") as infile:
            self.assertEqual(infile.read(), "chr1\t450\t550\n")
        with gzip.open(str(prefix) + ".evidence.tsv.gz", "rt") as infile:
            row, = csv.DictReader(infile, delimiter="\t")
        self.assertEqual((row["child_alt"], row["classification"]), ("8", "child_mosaic"))
        self.assertEqual(row["child_marker_pos"], ".")
        with pysam.VariantFile(str(prefix) + ".vcf.gz") as vcf:
            row, = vcf.fetch("chr1", 500, 501)
            self.assertEqual(row.samples["kid"]["AD"], (52, 8))
            self.assertEqual(row.info["CLASS"], "child_mosaic")
            self.assertEqual(list(row.filter), ["REVIEW"])
            self.assertIn("weak_alt_support", row.info["REASON"])
