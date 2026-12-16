"""Exercise per-trio reporting in the real DAG using tiny, precomputed child calls."""
import csv
import gzip
import subprocess
import sys
import unittest

import test_workflow_configuration as workflow_tests


@unittest.skipUnless(workflow_tests.HAS_DEPENDENCIES, "workflow metadata dependencies are required")
class DnmClusterWorkflowTests(unittest.TestCase):
    setUp = workflow_tests.WorkflowConfigurationTests.setUp
    write_pep = workflow_tests.WorkflowConfigurationTests.write_pep
    dryrun = workflow_tests.WorkflowConfigurationTests.dryrun

    def run_summary(self, *extra_rules):
        config = self.work / "config.yaml"
        config.write_text(self.yaml.safe_dump(self.config))
        result = subprocess.run(
            [sys.executable, "-m", "snakemake", "--snakefile", str(workflow_tests.REPO / "workflow/Snakefile"),
             "--directory", str(self.work), "--configfile", str(config), "--cores", "1", "--nolock",
             "--nocolor", "dnm_cluster_summaries", "--allowed-rules", "dnm_cluster_summaries",
             "summarize_dnm_clusters", *extra_rules],
            cwd=self.work, env=self.env, text=True, capture_output=True, timeout=90,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        report_dir = self.work / "output/dnm_vcf_summary"
        with (report_dir / "FAM1.dnm_clusters.tsv").open() as handle:
            members = list(csv.DictReader(handle, delimiter="\t"))
        with (report_dir / "FAM1.dnm_snv_summary.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        return members, rows

    def test_empty_trio_when_phasing_is_enabled(self):
        self.config["phasing"] = {"enable": True}
        calls = self.work / "output/dnm_vcf/FAM1.dnm.vcf.gz"
        calls.parent.mkdir(parents=True)
        with gzip.open(calls, "wt") as handle:
            handle.write("##fileformat=VCFv4.2\n"
                         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\n")
        members, rows = self.run_summary("scatter_dnms", "aggregate_phase")
        self.assertFalse(members)
        self.assertEqual([row["n_snvs"] for row in rows], ["0"] * 3)
        self.assertEqual([row["ts_tv"] for row in rows], ["NA"] * 3)
        origin = self.work / "output/phase_DNMs/FAM1.parental_origin.tab"
        self.assertEqual(len(origin.read_text().splitlines()), 1)

    def test_disabled_default_reports_remain_available_as_a_target(self):
        self.config["phasing"] = {"enable": False}
        self.config["call_dnm"]["cluster_reports"] = False
        _, output = self.dryrun(targets=("all",))
        self.assertNotIn("rule summarize_dnm_clusters:", output)
        self.assertNotIn("FAM1.dnm_clusters.tsv", output)
        self.assertNotIn("FAM1.dnm_snv_summary.tsv", output)
        self.assertIn("dnm_vcf_summary/DNM_summary.txt", output)

        calls = self.work / "output/dnm_vcf/FAM1.dnm.vcf.gz"
        calls.parent.mkdir(parents=True)
        with gzip.open(calls, "wt") as handle:
            handle.write("##fileformat=VCFv4.2\n"
                         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\n")
        members, rows = self.run_summary()
        self.assertEqual(members, [])
        self.assertEqual([r["group"] for r in rows], ["all", "clustered", "unclustered"])

    def test_rejects_string_for_cluster_reports(self):
        self.config["call_dnm"]["cluster_reports"] = "false"
        result, output = self.dryrun(targets=("all",), expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("call_dnm.cluster_reports must be true or false", output)

    def test_default_target_optional_phasing_and_distance_rerun(self):
        self.config["phasing"] = {"enable": False}
        _, output = self.dryrun()
        self.assertIn("output/dnm_vcf_summary/FAM1.dnm_clusters.tsv", output)
        self.assertIn("output/dnm_vcf_summary/FAM1.dnm_snv_summary.tsv", output)

        calls = self.work / "output/dnm_vcf/FAM1.dnm.vcf.gz"
        calls.parent.mkdir(parents=True)
        with gzip.open(calls, "wt") as handle:
            handle.write("##fileformat=VCFv4.2\n"
                         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\n"
                         "chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
                         "chr1\t40\t.\tG\tT\t.\tPASS\t.\tGT\t0/1\n")
        members, rows = self.run_summary()
        self.assertEqual([row["cluster_origin"] for row in members], ["undetermined"] * 2)
        self.assertEqual(rows[0]["n_undetermined_clusters"], "1")
        self.assertEqual([row["n_snvs"] for row in rows], ["2", "2", "0"])

        self.config["phasing"]["enable"] = True
        origin = self.work / "output/phase_DNMs/FAM1.parental_origin.tab"
        origin.parent.mkdir(parents=True)
        origin.write_text("VariantID\tParentalOrigin\nchr1:10:A:G\tpaternal\nchr1:40:G:T\tND\n")
        members, rows = self.run_summary()
        self.assertEqual([row["cluster_origin"] for row in members], ["paternal"] * 2)
        self.assertEqual(rows[0]["n_paternal_clusters"], "1")

        self.config["call_dnm"]["cluster_distance_bp"] = 29
        members, rows = self.run_summary()
        self.assertEqual(members, [])
        self.assertEqual([row["n_snvs"] for row in rows], ["2", "0", "2"])
        self.assertEqual(rows[0]["distance_bp"], "29")


if __name__ == "__main__":
    unittest.main()
