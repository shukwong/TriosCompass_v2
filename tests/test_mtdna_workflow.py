"""Exercise mtDNA opt-in DAG wiring without running external callers."""

from pathlib import Path
import unittest

import test_workflow_configuration as workflow_tests


@unittest.skipUnless(workflow_tests.HAS_DEPENDENCIES, "Snakemake workflow metadata dependencies are required")
class MtdnaWorkflowTests(unittest.TestCase):
    # Reuse fixture operations without inheriting/re-running the unrelated tests.
    setUp = workflow_tests.WorkflowConfigurationTests.setUp
    write_pep = workflow_tests.WorkflowConfigurationTests.write_pep
    dryrun = workflow_tests.WorkflowConfigurationTests.dryrun
    prepare_profile_runtime = workflow_tests.WorkflowConfigurationTests.prepare_profile_runtime
    configure_container_only = workflow_tests.WorkflowConfigurationTests.configure_container_only

    def enable_mtdna(self, background=True):
        # Spaces exercise Snakemake shell quoting for every imported evidence path.
        evidence = self.work / "mtDNA evidence"
        evidence.mkdir()
        counts = evidence / "force counts.tsv"
        counts.write_text("sample\tchrom\tpos\tref\talt\tdepth\tref_forward\tref_reverse\talt_forward\talt_reverse\n")
        qc = evidence / "sample qc.tsv"
        qc.write_text("sample\tmt_mean_depth\tautosomal_median_depth\n")
        model = evidence / "error models.tsv"
        model.write_text("family\tchrom\tpos\tref\talt\terror_rate\toverdispersion\tn_controls\tmodel_status\n")
        self.config["mtdna"] = {"enable": True, "counts": str(counts),
                                 "sample_qc": str(qc), "background": str(model) if background else "",
                                 "thresholds": {"denovo_vaf": 0.05}, "mem_mb": 1500,
                                 "runtime_minutes": 45}
        return counts, qc, model

    def test_disabled_module_does_not_add_jobs_or_require_inputs(self):
        self.config["mtdna"] = {"enable": False}
        _, output = self.dryrun()
        self.assertIn("rule dnm_vcf_summary:", output)
        self.assertNotIn("rule mtdna_family:", output)
        self.assertNotIn("rule mtdna_cohort:", output)

    def test_mtdna_only_target_builds_quoted_family_and_cohort_jobs(self):
        counts, qc, model = self.enable_mtdna()
        _, output = self.dryrun(targets=("mtdna_all",))
        for rule in ("mtdna_all", "mtdna_family", "mtdna_cohort"):
            self.assertIn("rule " + rule + ":", output)
        for rule in ("gatkhc_pb", "deepvariant_pb", "dnm_vcf_summary", "multiqc"):
            self.assertNotIn("rule " + rule + ":", output)
        for flag, path in (("--counts", counts), ("--sample-qc", qc), ("--background", model)):
            self.assertIn(flag + " '" + str(path) + "'", output)
        self.assertIn("--settings-json '{\"denovo_vaf\": 0.05}'", output)
        self.assertIn("mem_mb=1500", output)
        self.assertIn("runtime=45", output)
        self.assertIn("output/mtdna/families/FAM1.variants.tsv", output)
        self.assertIn("output/mtdna/mtdna_mqc.json", output)

    def test_unavailable_background_has_no_fake_input_or_cli_argument(self):
        self.enable_mtdna(background=False)
        _, output = self.dryrun(targets=("mtdna_all",))
        self.assertNotIn("--background", output)
        self.assertNotIn("error models.tsv", output)
        self.assertIn("rule mtdna_family:", output)

    def test_enabled_module_is_in_default_target_and_multiqc_dependencies(self):
        self.enable_mtdna()
        self.config["multiqc"] = {"enable": True, "output_dir": "multiqc"}
        _, output = self.dryrun()
        self.assertIn("rule all:", output)
        self.assertIn("rule dnm_vcf_summary:", output)
        self.assertIn("rule mtdna_cohort:", output)
        self.assertIn("rule multiqc:", output)
        self.assertIn("multiqc --title QC", output)
        self.assertIn("output/mtdna/mtdna_mqc.json  --force", output)

    def test_enabled_module_rejects_missing_evidence_and_unknown_options(self):
        self.enable_mtdna()
        cases = (("counts", "", "mtdna.counts must be a nonempty"),
                 ("sample_qc", None, "mtdna.sample_qc must be a nonempty"),
                 ("background", None, "mtdna.background must be a TSV"),
                 ("thresholds", {"denovo_vfa": 0.1}, "Unknown mtdna thresholds"),
                 ("mem_mb", True, "mtdna.mem_mb must be a positive integer"),
                 ("runtime_minutes", 0, "mtdna.runtime_minutes must be a positive integer"),
                 ("enabel", True, "Unknown mtdna options"))
        original = dict(self.config["mtdna"])
        for key, value, message in cases:
            with self.subTest(key=key):
                self.config["mtdna"] = dict(original, **{key: value})
                result, output = self.dryrun(targets=("mtdna_all",), expect_success=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, output)

    def test_non_boolean_enable_and_non_mapping_options_are_rejected(self):
        for value in ({"enable": "false"}, []):
            with self.subTest(value=value):
                self.config["mtdna"] = value
                result, output = self.dryrun(expect_success=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("mtdna", output)
                self.assertIn("must be", output)

    def test_container_mode_requires_mtdna_image_and_accepts_explicit_image(self):
        self.enable_mtdna()
        args = self.configure_container_only()
        result, output = self.dryrun(targets=("mtdna_all",), extra_args=args, expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires containers.mtdna", output)
        self.config["containers"]["mtdna"] = "/images/mtdna.sif"
        _, output = self.dryrun(targets=("mtdna_all",), extra_args=args)
        self.assertIn("rule mtdna_family:", output)
        self.assertIn("rule mtdna_cohort:", output)
        self.assertNotIn("Creating conda environment", output)


if __name__ == "__main__":
    unittest.main()
