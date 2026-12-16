"""Synthetic dry runs for the opt-in, per-trio SV integration target."""
import csv
import os
from pathlib import Path
import shlex
import unittest

import test_workflow_configuration as fixtures


def command(log, helper):
    return shlex.split(next(line for line in log.splitlines()
                            if line.strip().startswith("python ") and helper + ".py " in line))


def values(args, option, count=1):
    start = args.index(option) + 1
    return args[start:start + count]


@unittest.skipUnless(fixtures.HAS_DEPENDENCIES, "requires workflow dependencies")
class SVIntegrationWorkflowTests(unittest.TestCase):
    def setUp(self):
        f = self.f = fixtures.WorkflowConfigurationTests()
        self.addCleanup(f.doCleanups)
        f.setUp()
        f.config["dnSV"] = {"enable": False, "exclude_bed": str(f.exclude)}
        f.config["sv_integration"] = {"enable": True}
        for name in ("dad", "mom", "kid"):
            (f.work / (name + ".bam.bai")).write_bytes(b"index")

    def dryrun(self, target="sv_integration_all", extra_args=(), **kwargs):
        return self.f.dryrun((target,), extra_args=("--cores", "1", *extra_args), **kwargs)

    def test_native_fastq_config_uses_bundled_pep_and_preserves_lanes(self):
        f = self.f
        f.set_fastq_manifest()
        # Use the shipped PEP to derive the sample name from the CSV.
        with f.manifest.open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        with (f.work / "example_fastq.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["SAMPLE_ID", "FLOWCELL", "INDEX", "LANE",
                                                        "LIBRARY_ID", "R1", "R2"], extrasaction="ignore")
            writer.writeheader()
            for row in rows:
                writer.writerow(dict(row, LIBRARY_ID="LIB1"))
        f.pep.write_bytes((fixtures.REPO / "config/rerf_fastq_pep.yaml").read_bytes())
        f.config.pop("pepschema")
        f.config.pop("call_dnm")
        _, log = self.dryrun(profile=True)
        self.assertIn("dad_FC1_L8", log)
        self.assertEqual(log.count("rule sv_bam_index:"), 3)
        self.assertNotIn("rule chromosome_coverage_index:", log)
        indexes = [f"output/fq2bam/{name}.bam.bai" for name in ("dad", "mom", "kid")]
        for helper in ("sv_genotype", "run_rufus"):
            self.assertEqual(values(command(log, helper), "--indexes", 3), indexes)
        self.assertEqual(log.count("rule fq2bam:"), 3)
        self.assertIn("rule sv_evidence:", log)
        self.assertNotIn("rule dnm_vcf_summary:", log)
        self.assertEqual(values(command(log, "sv_genotype"), "--bams", 3),
                         [f"output/fq2bam/{name}.bam" for name in ("dad", "mom", "kid")])

    def test_standalone_preserves_original_alleles_and_pedigree_order(self):
        f = self.f
        f.config["sv_integration"].update(max_distance=42, min_gq=17, regions=["chr1:1-100", "chr1:900-999"])
        kid = f.work / "kid reads.bam"
        (f.work / "kid.bam").rename(kid)
        header, *rows = f.manifest.read_text().replace("kid.bam", kid.name).splitlines()
        f.manifest.write_text("\n".join([header, *reversed(rows)]) + "\n")
        bams = [str(f.work / "dad.bam"), str(f.work / "mom.bam"), str(kid)]
        indexes = [bam + ".bai" for bam in bams]
        for path in indexes:
            Path(path).write_bytes(b"index")
        _, log = self.dryrun()
        for name in ("sv_integration_all", "manta_call", "smoove", "run_rufus", "sv_catalog", "sv_genotype", "sv_evidence"):
            self.assertIn("rule " + name + ":", log)
        for name in ("svimmer", "graphtyper", "rufus_summary", "dnm_vcf_summary", "dnSV_manta"):
            self.assertNotIn("rule " + name + ":", log)
        self.assertIn("output/chromosome_coverage/parental_sex.pass", log)
        catalog = command(log, "sv_catalog")
        genotype = command(log, "sv_genotype")
        evidence = command(log, "sv_evidence")
        trio = ["dad", "mom", "kid"]
        for args in (catalog, genotype, evidence):
            self.assertEqual(values(args, "--samples", 3), trio)
        self.assertEqual(values(catalog, "--manta", 3),
                         [f"output/manta/{sample}/results/variants/diploidSV.vcf.gz" for sample in trio])
        self.assertEqual(values(catalog, "--smoove"), ["output/smoove/FAM1/FAM1-smoove.genotyped.vcf.gz"])
        self.assertEqual(values(catalog, "--rufus"), ["output/rufus/FAM1.rufus.vcf"])
        self.assertEqual(values(catalog, "--max-distance"), ["42"])
        self.assertEqual(values(genotype, "--bams", 3), bams)
        self.assertEqual(values(genotype, "--indexes", 3), indexes)
        self.assertEqual(values(genotype, "--regions", 2), ["chr1:1-100", "chr1:900-999"])
        self.assertEqual(values(genotype, "--sites"), values(catalog, "--sites"))
        self.assertEqual(values(evidence, "--alleles"), values(catalog, "--output"))
        self.assertEqual(values(evidence, "--calls"), values(genotype, "--output"))
        self.assertEqual(values(evidence, "--min-gq"), ["17"])
        self.assertEqual(values(evidence, "--regions", 2), values(genotype, "--regions", 2))

    def test_all_with_legacy_workflows_shares_discovery(self):
        f = self.f
        f.config["dnSV"].update({"enable": True, "GraphTyper2+smoove": {"enable": True}})
        f.config["rufus"] = {"enable": True}
        _, log = self.dryrun("all")
        self.assertIn("rule graphtyper:", log)
        self.assertIn("rule svimmer:", log)
        self.assertIn("rule rufus_summary:", log)
        self.assertEqual(log.count("rule manta_call:"), 3)
        self.assertEqual(log.count("rule smoove:"), 1)
        self.assertEqual(log.count("rule run_rufus:"), 1)
        all_inputs = log.split("rule all:", 1)[1].split("jobid:", 1)[0]
        for name in ("report.tsv", "candidates.vcf"):
            self.assertIn("output/sv_integration/FAM1/" + name, all_inputs)
        self.assertNotIn("--regions", command(log, "sv_genotype"))

    def test_container_only_does_not_require_legacy_postprocessing_images(self):
        f = self.f
        args = f.configure_container_only()
        images = f.config["containers"]
        for name in ("vcflib", "svimmer", "graphtyper", "survivor"):
            del images[name]
        images.update(bwa="/images/bwa.sif", sv_integration="/images/sv_integration.sif")
        f.config["bam_input"] = {"reset_RG": True}
        _, log = self.dryrun(extra_args=args)
        self.assertIn("rule replace_rg:", log)
        self.assertEqual(log.count("rule sv_bam_index:"), 3)
        self.assertNotIn("rule chromosome_coverage_index:", log)
        self.assertIn("rule sv_evidence:", log)
        self.assertNotIn("Creating conda environment", log)
        self.assertIn("--indexes", command(log, "sv_genotype"))

    def test_mixed_profile_keeps_families_separate(self):
        f = self.f
        (f.ped / "FAM2.ped").write_text(
            "FAM2 father 0 0 1 1\nFAM2 mother 0 0 2 1\nFAM2 child father mother 2 2\n")
        with f.manifest.open("a") as table:
            for sample in ("child", "mother", "father"):
                bam = f.work / (sample + ".bam")
                bam.touch()
                Path(str(bam) + ".bai").write_bytes(b"index")
                table.write(f"{sample},{sample},{bam}\n")
        _, log = self.dryrun(profile=True)
        self.assertEqual(log.count("rule sv_evidence:"), 2)
        for family, trio in (("FAM1", "dad mom kid"), ("FAM2", "father mother child")):
            evidence = next(line for line in log.splitlines()
                            if "sv_evidence.py --alleles " in line and f"/{family}/report.tsv" in line)
            self.assertEqual(values(shlex.split(evidence), "--samples", 3), trio.split())
            self.assertIn(f"/{family}/candidates.vcf", evidence)

    def test_output_alias_is_rejected_before_snakemake_can_replace_inputs(self):
        dest = self.f.work / "output/sv_integration/FAM1/report.tsv"
        dest.parent.mkdir(parents=True)
        dest.symlink_to(self.f.exclude)
        result, log = self.dryrun(expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("would overwrite input", log)
        self.assertEqual(self.f.exclude.read_text(), "chr1\t500\t600\n")

    def test_region_errors_fail_before_discovery(self):
        for regions in (["chr1:80-5"], ["chr1:70-80", "chr1:10-70"], ["chr1", "chr1:4-9"]):
            with self.subTest(regions=regions):
                self.f.config["sv_integration"]["regions"] = regions
                result, log = self.dryrun(expect_success=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("sv_integration.regions", log)

    def test_only_the_selected_index_is_exposed_to_discovery(self):
        f = self.f
        bam = f.work / "dad.bam"
        alternate = f.work / "dad.bai"
        alternate.write_bytes(b"newer")
        now = Path(str(bam) + ".bai").stat().st_mtime_ns
        os.utime(alternate, ns=(now + 1, now + 1))
        _, log = self.dryrun()
        self.assertEqual(log.count("rule sv_discovery_links:"), 1)
        self.assertIn("ln -s -- " + str(alternate), log)
        alias = "output/sv_integration/.discovery/bai/dad.bam"
        self.assertIn("--bam " + alias, log)
        self.assertIn("--genotype " + alias, log)
        self.assertEqual(values(command(log, "sv_genotype"), "--indexes", 3)[0], str(alternate))

    def test_duplicate_bam_sample_ids_fail_early(self):
        f = self.f
        with f.manifest.open("a") as table:
            table.write(f"other,dad,{f.work / 'mom.bam'}\n")
        _, log = self.dryrun(expect_success=False)
        self.assertIn("one BAM per SAMPLE_ID", log)

    def test_invalid_threshold_rejected_before_discovery(self):
        self.f.config["sv_integration"]["min_gq"] = -1
        result, log = self.dryrun(expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("sv_integration.min_gq", log)


if __name__ == "__main__":
    unittest.main()
