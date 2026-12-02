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
    set_fastq_manifest = workflow_tests.WorkflowConfigurationTests.set_fastq_manifest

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
        for rule in ("mtdna_all", "mtdna_family", "mtdna_cohort", "mtdna_qc_report"):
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

    def test_evidence_mode_reports_missing_read_qc_without_calling_bams(self):
        self.enable_mtdna()
        _, output = self.dryrun(targets=("mtdna_qc_report",))
        self.assertIn("rule mtdna_qc_report:", output)
        self.assertIn("--family-summaries output/mtdna/families/FAM1.summary.json", output)
        self.assertNotIn("rule mtdna_sample_read_qc:", output)
        self.assertNotIn("--qc-jsons", output)
        self.assertNotIn("rule mtdna_call_sample:", output)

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
        self.assertIn("output/mtdna/mtdna_mqc.json output/mtdna/qc/mtdna_qc_mqc.json  --force", output)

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

    def enable_bam_mtdna(self, **calling):
        self.config["mtdna"] = {"enable": True, "mode": "bam", "calling": calling}

    def test_bam_target_builds_calling_and_generated_family_evidence_only(self):
        self.enable_bam_mtdna(threads=8)
        _, output = self.dryrun(targets=("mtdna_all",))
        for rule in ("mtdna_call_sample", "mtdna_prepare_family", "mtdna_sample_read_qc", "mtdna_qc_report", "mtdna_family", "mtdna_cohort", "mtdna_all"):
            self.assertIn("rule " + rule + ":", output)
        for rule in ("gatkhc_pb", "deepvariant_pb", "dnm_vcf_summary", "multiqc"):
            self.assertNotIn("rule " + rule + ":", output)
        for sample in ("dad", "mom", "kid"):
            self.assertIn("--bam " + str(self.work / (sample + ".bam")), output)
            self.assertIn("output/mtdna/calling/" + sample, output)
        self.assertIn("--counts output/mtdna/evidence/FAM1.counts.tsv", output)
        self.assertIn("--sample-qc output/mtdna/evidence/FAM1.sample_qc.tsv", output)
        self.assertIn("output/mtdna/evidence/FAM1.diagnostics.json", output)
        self.assertIn("--manifest output/mtdna/calling/kid/call.json", output)
        self.assertIn("output/mtdna/qc/samples/kid.coverage.tsv", output)
        self.assertIn("--qc-jsons output/mtdna/qc/samples/dad.json", output)
        self.assertIn('"threads": 2', output)
        self.assertNotIn('"threads": 8', output)
        self.assertIn('"assembly_min_baseq": 10', output)
        self.assertIn('"min_baseq": 30', output)
        self.assertIn('"filter_min_allele_fraction": 0', output)
        self.assertNotIn('"discovery_vaf"', output)
        self.assertIn("mem_mb=6000", output)
        self.assertIn("runtime=240", output)

    def test_bam_calling_thresholds_are_independent_of_biological_tiers(self):
        self.enable_bam_mtdna(assembly_min_baseq=7, min_baseq=31,
                              filter_min_allele_fraction=0.002)
        self.config["mtdna"]["thresholds"] = {"discovery_vaf": 0.005, "reportable_vaf": 0.01}
        _, output = self.dryrun(targets=("mtdna_all",))
        for field in ('"assembly_min_baseq": 7', '"min_baseq": 31',
                      '"filter_min_allele_fraction": 0.002'):
            self.assertIn(field, output)
        self.assertIn('--settings-json \'{"discovery_vaf": 0.005, "reportable_vaf": 0.01}\'', output)

    def test_bam_calling_preserves_explicit_legacy_af_and_normalizes_equal_aliases(self):
        for calling in ({"discovery_vaf": 0.005},
                        {"discovery_vaf": 0.005, "filter_min_allele_fraction": 0.005}):
            with self.subTest(calling=calling):
                self.enable_bam_mtdna(**calling)
                _, output = self.dryrun(targets=("mtdna_all",))
                self.assertIn('"filter_min_allele_fraction": 0.005', output)
                self.assertNotIn('"discovery_vaf"', output)
                self.assertIn('"min_baseq": 30', output)

    def test_bam_mode_honors_effective_read_group_replaced_bams(self):
        self.enable_bam_mtdna()
        self.config["bam_input"] = {"reset_RG": True}
        _, output = self.dryrun(targets=("mtdna_all",))
        self.assertIn("rule replace_rg:", output)
        for sample in ("dad", "mom", "kid"):
            self.assertIn("--bam output/fixed-rg/" + sample + ".bam", output)

    def test_bam_mode_accepts_fastq_produced_effective_bams(self):
        self.enable_bam_mtdna()
        self.set_fastq_manifest()
        _, output = self.dryrun(targets=("mtdna_all",))
        self.assertIn("rule fq2bam:", output)
        self.assertIn("rule mtdna_call_sample:", output)
        self.assertNotIn("rule deepvariant_pb:", output)
        self.assertNotIn("rule gatkhc_pb:", output)

    def test_bam_mode_rejects_ambiguous_imported_evidence_and_invalid_mode(self):
        self.enable_bam_mtdna()
        for key, value, message in (("counts", "imported.tsv", "must be omitted in bam mode"),
                                    ("sample_qc", "imported.tsv", "must be omitted in bam mode"),
                                    ("mode", "cram", "mtdna.mode must be evidence or bam")):
            with self.subTest(key=key):
                self.config["mtdna"] = {"enable": True, "mode": "bam", key: value}
                result, output = self.dryrun(targets=("mtdna_all",), expect_success=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, output)

    def test_bam_calling_configuration_fails_closed_on_invalid_values(self):
        for value, message in (
            ([], "calling must be a configuration mapping"),
            ({"unknown": 1}, "Unknown mtdna.calling options"),
            ({"contig": "chr1"}, "contig must be chrM or MT"),
            ({"threads": True}, "threads must be an integer"),
            ({"shift": 16569}, "shift must be 8000"),
            ({"java_heap_mb": 256}, "java_heap_mb must be at least 512"),
            ({"min_mapq": -1}, "min_mapq must be an integer"),
            ({"min_baseq": 94}, "quality thresholds are out of range"),
            ({"assembly_min_baseq": True}, "assembly_min_baseq must be an integer"),
            ({"assembly_min_baseq": 94}, "quality thresholds are out of range"),
            ({"self_reference": "false"}, "self_reference must be true or false"),
            ({"discovery_vaf": float("nan")}, "discovery_vaf must be a finite fraction"),
            ({"discovery_vaf": 0}, "discovery_vaf must be a finite fraction"),
            ({"filter_min_allele_fraction": -0.001}, "filter_min_allele_fraction must be a finite fraction"),
            ({"filter_min_allele_fraction": float("nan")}, "filter_min_allele_fraction must be a finite fraction"),
            ({"discovery_vaf": 0.005, "filter_min_allele_fraction": 0}, "discovery_vaf conflicts with filter_min_allele_fraction"),
            ({"java_heap_mb": 6000}, "java_heap_mb must be less than"),
            ({"commands": {"python": ["python"]}}, "commands must map supported"),
            ({"commands": {"gatk": "gatk"}}, "commands.gatk must be a nonempty argv list"),
        ):
            with self.subTest(value=value):
                self.config["mtdna"] = {"enable": True, "mode": "bam", "calling": value}
                result, output = self.dryrun(targets=("mtdna_all",), expect_success=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, output)

    def test_bam_container_mode_requires_in_image_native_commands(self):
        self.enable_bam_mtdna()
        args = self.configure_container_only()
        self.config["containers"]["mtdna"] = "/images/mtdna.sif"
        _, output = self.dryrun(targets=("mtdna_all",), extra_args=args)
        self.assertIn("rule mtdna_call_sample:", output)
        self.assertIn("rule mtdna_prepare_family:", output)
        self.config["mtdna"]["calling"] = {"commands": {"gatk": ["apptainer", "exec", "/images/gatk.sif", "gatk"]}}
        result, output = self.dryrun(targets=("mtdna_all",), extra_args=args, expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires native default tool commands", output)


if __name__ == "__main__":
    unittest.main()
