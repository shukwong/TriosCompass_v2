"""Exercise the pre-calling gate on synthetic alignments through the workflow's real entry points."""

import csv
import os
import re
import shutil
import subprocess
import sys
import unittest

import test_workflow_configuration as workflow_tests


CONTIGS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


@unittest.skipUnless(workflow_tests.HAS_DEPENDENCIES, "workflow metadata dependencies are required")
class ChromosomeCoverageWorkflowTests(unittest.TestCase):
    setUp = workflow_tests.WorkflowConfigurationTests.setUp
    write_pep = workflow_tests.WorkflowConfigurationTests.write_pep
    dryrun = workflow_tests.WorkflowConfigurationTests.dryrun
    set_fastq_manifest = workflow_tests.WorkflowConfigurationTests.set_fastq_manifest

    def write_bam(self, sample, xy):
        sam = ["@HD\tVN:1.6\tSO:coordinate", f"@RG\tID:rg\tSM:{sample}"]
        sam.extend(f"@SQ\tSN:{contig}\tLN:60" for contig in CONTIGS)
        for contig in CONTIGS:
            depth = {"chrX": 15 if xy else 30, "chrY": 15 if xy else 0}.get(contig, 30)
            for i in range(depth):
                sam.append("\t".join([f"{sample}-{contig}-{i}", "0", contig, "1", "60", "60M", "*",
                                     "0", "0", "A" * 60, "I" * 60, "RG:Z:rg"]))
        subprocess.run(["samtools", "view", "-b", "-o", str(self.work / (sample + ".bam")), "-"],
                       input="\n".join(sam) + "\n", text=True, capture_output=True, check=True)

    def write_trio(self):
        self.ref.write_text("".join(f">{contig}\n" + "A" * 60 + "\n" for contig in CONTIGS))
        subprocess.run(["samtools", "faidx", str(self.ref)], check=True)
        self.write_bam("dad", xy=True)
        self.write_bam("mom", xy=False)
        self.write_bam("kid", xy=False)  # PED reports male. A child discrepancy is advisory.

    def checks(self):
        with (self.work / "output/chromosome_coverage/sex_checks.tsv").open() as handle:
            return {r["sample"]: r for r in csv.DictReader(handle, delimiter="\t")}

    def run_target(self, target, allowed_rules=(), cores=2):
        config = self.work / "config.yaml"
        config.write_text(self.yaml.safe_dump(self.config))
        return subprocess.run(
            [sys.executable, "-m", "snakemake", "--snakefile", str(workflow_tests.REPO / "workflow/Snakefile"),
             "--directory", str(self.work), "--configfile", str(config), "--cores", str(cores),
             "--nolock", "--nocolor", target,
             *(["--allowed-rules", *allowed_rules] if allowed_rules else [])],
            cwd=self.work, env=self.env, text=True, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, timeout=90,
        )

    def write_onyx_result(self, sample, pattern):
        # Capture the production classifier's row format. The report/gate rules run unmodified.
        samples = self.work / "output/onyx/samples"
        samples.mkdir(parents=True, exist_ok=True)
        xy = pattern == "XY-like"
        with (samples / f"{sample}.tsv").open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("sample", "pairs", "lanes", "x_markers_hit", "y_markers_hit", "KR_hom",
                             "KR_het", "threshold", "inferred_pattern"))
            writer.writerow((sample, 50000, 1, 200000, 16000 if xy else 800,
                             0.51 if xy else 0.95, 0.49 if xy else 0.05, 0.26, pattern))

    def test_fastq_parent_gate_blocks_each_parent_and_accepts_child_discrepancy(self):
        self.set_fastq_manifest()
        self.config["bam_qc"]["chromosome_coverage"] = {"enable": False}
        gate = "output/onyx/parental_sex.pass"
        probe = self.work / "parabricks_probe"
        probe.write_text('#!/bin/sh\necho "$*" >> parabricks_started\nexit 99\n')
        probe.chmod(0o700)
        self.config["parabricks"] = {"singularity_cmd": str(probe)}
        # Supply classifier and trimmed-read products at the two external tool boundaries.
        # A direct child caller target still expands both the real gate and alignment.
        allowed = ("onyx_sex_report", "onyx_parental_sex_gate", "fq2bam", "deepvariant_pb")
        trimmed = self.work / "output/fastp"
        trimmed.mkdir(parents=True)
        with self.manifest.open() as handle:
            for lane in csv.DictReader(handle):
                for mate in ("R1", "R2"):
                    (trimmed / f"{lane['sample_name']}.{mate}.fastp.fastq.gz").touch()
        self.write_onyx_result("dad", "XY-like")
        self.write_onyx_result("mom", "XX-like")
        self.write_onyx_result("kid", "XX-like")  # PED has XY.
        passed = self.run_target(gate, allowed)
        self.assertEqual(passed.returncode, 0, passed.stdout)
        self.assertTrue((self.work / gate).exists())
        with (self.work / "output/onyx/sex_checks.tsv").open() as handle:
            checks = {row["sample"]: row["status"] for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(checks, {"dad": "MATCH", "mom": "MATCH", "kid": "CHILD_MISMATCH"})

        # Refresh a passing marker after a PED edit. The missing alignment
        # still has to run, even when all the trimmed FASTQs already exist.
        pedigree = self.ped / "FAM1.ped"
        original = pedigree.read_text()
        pedigree.write_text(original.replace("kid dad mom 1", "kid dad mom 2"))
        alignment = self.run_target("output/fq2bam/kid.bam", allowed)
        self.assertNotEqual(alignment.returncode, 0, "The alignment probe should exit 99")
        started = self.work / "parabricks_started"
        self.assertIn("pbrun fq2bam", started.read_text())
        started.unlink()
        pedigree.write_text(original)

        for mismatch, dad, mom in (("dad", "XX-like", "XX-like"), ("mom", "XY-like", "XY-like")):
            with self.subTest(parent=mismatch):
                self.write_onyx_result("dad", dad)
                self.write_onyx_result("mom", mom)
                result = self.run_target("output/deepvariant_pb/kid.deepvariant.g.vcf.gz", allowed)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("ONYX parental check blocked", result.stdout)
                self.assertFalse((self.work / gate).exists())
                self.assertFalse((self.work / "parabricks_started").exists(), result.stdout)
                with (self.work / "output/onyx/sex_checks.tsv").open() as handle:
                    checks = {row["sample"]: row["status"] for row in csv.DictReader(handle, delimiter="\t")}
                self.assertEqual(checks[mismatch], "PARENT_MISMATCH")
                self.assertEqual(checks["mom" if mismatch == "dad" else "dad"], "MATCH")
                self.assertEqual(checks["kid"], "CHILD_MISMATCH")

    @unittest.skipUnless(shutil.which("samtools") and shutil.which("mosdepth"), "samtools and mosdepth are required")
    def test_gate_stops_child_caller_after_swap_and_preserves_diagnostics(self):
        self.write_trio()
        caller = self.work / "caller_probe"
        caller.write_text("#!/bin/sh\ntouch caller_started\nexit 99\n")
        caller.chmod(0o700)
        self.config["parabricks"] = {"singularity_cmd": str(caller)}
        qc = self.work / "output/chromosome_coverage"
        gate = "output/chromosome_coverage/parental_sex.pass"
        result = self.run_target(gate)
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertTrue((self.work / gate).is_file())
        statuses = {k: v["status"] for k, v in self.checks().items()}
        self.assertEqual(statuses, {"dad": "MATCH", "mom": "MATCH", "kid": "CHILD_MISMATCH"})
        # Exchange the parental BAM assignments in the PEP manifest for the same output directory.
        with self.manifest.open() as handle:
            manifest = list(csv.DictReader(handle))
        father, mother = manifest[:2]
        father["BAM"], mother["BAM"] = mother["BAM"], father["BAM"]
        with self.manifest.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(father))
            writer.writeheader()
            writer.writerows(manifest)

        result = self.run_target("output/deepvariant_pb/kid.deepvariant.g.vcf.gz")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("parental_sex_gate", result.stdout)
        self.assertFalse((self.work / "caller_started").exists())
        self.assertFalse((self.work / gate).exists(), "an old pass marker survived a parental mismatch")
        statuses = {k: v["status"] for k, v in self.checks().items()}
        self.assertEqual(statuses, {"dad": "PARENT_MISMATCH", "mom": "PARENT_MISMATCH",
                                    "kid": "CHILD_MISMATCH"})
        with (qc / "chromosomes.tsv").open() as handle:
            chr_y = {r["sample"]: float(r["mean_depth"]) for r in csv.DictReader(handle, delimiter="\t")
                     if r["chromosome"] == "Y"}
        self.assertEqual(chr_y, {"dad": 0.0, "mom": 15.0, "kid": 0.0})
        report = (qc / "coverage.html").read_text()
        self.assertIn('id="mosdepth-median-table"', report)
        self.assertIn('id="mosdepth-table"', report)
        with (qc / "chromosomes.tsv").open() as handle:
            y = next(r for r in csv.DictReader(handle, delimiter="\t")
                     if r["sample"] == "dad" and r["chromosome"] == "Y")
        self.assertEqual((y["measurement"], y["median_depth"], y["mode_depth"], y["pct_ge20x"]),
                         ("mosdepth_acgt", "0", "NA", "0"))
        prefix = qc / "mosdepth/dad/dad"
        for suffix in (".mosdepth.summary.txt", ".mosdepth.region.dist.txt", ".mosdepth.global.dist.txt",
                       ".regions.bed.gz", ".regions.bed.gz.csi"):
            self.assertGreater(os.path.getsize(str(prefix) + suffix), 0)
        self.assertNotRegex(report, r'href="[^"]*\.svg"')

    @unittest.skipUnless(shutil.which("samtools") and shutil.which("mosdepth"), "samtools and mosdepth are required")
    def test_ped_parent_role_fallback_and_conflicting_metadata(self):
        self.write_trio()
        pedigree = self.ped / "FAM1.ped"
        pedigree.write_text(pedigree.read_text().replace("dad 0 0 1", "dad 0 0 0"))
        gate = "output/chromosome_coverage/parental_sex.pass"
        result = self.run_target(gate)
        self.assertEqual(result.returncode, 0, result.stdout)
        father = self.checks()["dad"]
        self.assertEqual((father["status"], father["expectation_source"]), ("MATCH", "parent_role"))

        pedigree.write_text(pedigree.read_text().replace("mom 0 0 2", "mom 0 0 1"))
        result = self.run_target(gate)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse((self.work / gate).exists())
        self.assertEqual(self.checks()["mom"]["status"], "PARENT_PED_CONFLICT")

        # A cached joint VCF skips the BAM callers, so the de novo caller must check the gate itself.
        cached = self.work / "output/glnexus/FAM1.dv_combined.vcf.gz"
        cached.parent.mkdir(parents=True, exist_ok=True)
        cached.touch()
        cached.with_suffix(".gz.tbi").touch()
        result = self.run_target("output/slivar/DV_FAM1.dnm.vcf.gz")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("PARENT_PED_CONFLICT", result.stdout)
        self.assertNotIn("rule call_dnm_dv:", result.stdout)

        # QC reports remain directly accessible even when the calling gate is blocked.
        result = self.run_target("chromosome_coverage_qc")
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertTrue((self.work / "output/chromosome_coverage/coverage.html").is_file())

    @unittest.skipUnless(shutil.which("samtools") and shutil.which("mosdepth"), "samtools and mosdepth are required")
    def test_default_report_uses_mate_overlap_correction_on_acgt(self):
        self.write_trio()
        self.ref.write_text(self.ref.read_text().replace("A" * 60, "A" * 20 + "N" * 10 + "a" * 30, 1))
        subprocess.run(["samtools", "faidx", str(self.ref)], check=True)
        header = "".join(f"@SQ\tSN:{contig}\tLN:60\n" for contig in CONTIGS)
        reads = [("pair", 99, 1, 60, 35, "=", 21, 50),
                 ("low_mapq", 0, 1, 19, 50, "*", 0, 0),
                 ("supplementary", 2048, 1, 60, 50, "*", 0, 0),
                 ("pair", 147, 21, 60, 30, "=", 1, -50)]
        records = [f"{name}\t{flag}\tchr1\t{pos}\t{qual}\t{n}M\t{mate}\t{mpos}\t{tlen}\t"
                   + "A" * n + "\t" + "I" * n for name, flag, pos, qual, n, mate, mpos, tlen in reads]
        subprocess.run(["samtools", "view", "-bo", str(self.work / "dad.bam"), "-"],
                       input="@HD\tVN:1.6\tSO:coordinate\n" + header + "\n".join(records) + "\n",
                       text=True, check=True)
        result = self.run_target("chromosome_coverage_qc")
        self.assertEqual(result.returncode, 0, result.stdout)
        report_dir = self.work / "output/chromosome_coverage"
        example_dir = workflow_tests.REPO / "data/giab80x_chromosome_qc"
        published = {"coverage.html", "chromosomes.tsv", "sex_checks.tsv"}
        self.assertEqual({p.name for p in report_dir.iterdir() if p.is_file()}, published)
        self.assertEqual({p.name for p in example_dir.iterdir()}, published,
                         "The GIAB example must contain the current top-level QC reports.")
        with (report_dir / "chromosomes.tsv").open() as stream:
            row = next(r for r in csv.DictReader(stream, delimiter="\t") if r["sample"] == "dad" and r["chromosome"] == "1")
        # The fragment covers 40 of 50 eligible bases, including five where the mates overlap.
        self.assertEqual([row[k] for k in ("eligible_bases", "covered_bases", "mean_depth", "median_depth",
                                           "mode_depth", "uncovered_percent", "pct_ge20x")],
                         ["50", "40", "0.8", "1", "1", "20", "0"])

    @unittest.skipUnless(shutil.which("samtools"), "samtools is required")
    def test_whole_acgt_report(self):
        self.write_trio()
        # The same reads cover every reference position; only 48 bases are A/C/G/T.
        self.ref.write_text("".join(f">{contig}\n" + ("acgt" * 12) + ("NY" * 6) + "\n"
                                    for contig in CONTIGS))
        subprocess.run(["samtools", "faidx", str(self.ref)], check=True)
        self.config["bam_qc"]["chromosome_coverage"] = {"method": "whole", "reference_bases": "acgt"}
        result = self.run_target("chromosome_coverage_qc", cores=1)
        self.assertEqual(result.returncode, 0, result.stdout)
        output = self.work / "output/chromosome_coverage"
        with (output / "chromosomes.tsv").open() as f:
            rows = {(r["sample"], r["chromosome"]): r for r in csv.DictReader(f, delimiter="\t")}
        for sample in ("dad", "mom", "kid"):
            r = rows[sample, "1"]
            self.assertEqual((r["measurement"], int(r["eligible_bases"]), int(r["covered_bases"])),
                             ("whole_chromosome_acgt", 48, 48))
            self.assertEqual((float(r["median_depth"]), int(r["mode_depth"]), float(r["uncovered_percent"])),
                             (30, 30, 0))
        mother_y = rows["mom", "Y"]
        self.assertEqual((int(mother_y["uncovered_bases"]), float(mother_y["uncovered_percent"])), (48, 100))
        self.assertIn("percent uncovered", (output / "coverage.html").read_text())
        self.assertEqual(self.checks()["mom"]["status"], "MATCH")

    def test_optional_mosdepth_table_only_enters_whole_acgt_report(self):
        settings = {"method": "whole", "reference_bases": "acgt"}
        self.config["bam_qc"]["chromosome_coverage"] = settings
        target = ("chromosome_coverage_qc",)
        _, output = self.dryrun(targets=target)
        self.assertNotIn("--mosdepth-table", output)

        table = self.work / "mosdepth comparison.tsv"
        table.touch()
        settings["mosdepth_table"] = str(table)
        _, output = self.dryrun(targets=target)
        report_input = re.search(r"(?m)^rule chromosome_coverage_report:\n\s+input: ([^\n]+)", output)
        self.assertIsNotNone(report_input)
        self.assertIn(str(table), report_input.group(1))
        self.assertIn(f"--mosdepth-table '{table}'", output)
        collector_inputs = re.findall(r"(?m)^rule chromosome_coverage:\n\s+input: ([^\n]+)", output)
        self.assertEqual(len(collector_inputs), 3)
        self.assertTrue(all(str(table) not in paths for paths in collector_inputs))

        settings["method"] = "bedcov"
        result, output = self.dryrun(targets=target, expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("mosdepth_table requires method: whole and reference_bases: acgt", output)

    def test_existing_index_prefers_latest_populated_sidecar(self):
        older = self.work / "dad.bam.csi"
        older.write_bytes(b"old index")
        os.utime(older, (100, 100))
        newer = self.work / "dad.bam.bai"
        newer.write_bytes(b"newer index")
        (self.work / "mom.bam.bai").touch()  # Empty sidecar must trigger a local rebuild.
        _, output = self.dryrun(targets=("chromosome_coverage_qc",))
        inputs = re.findall(r"(?m)^rule chromosome_coverage:\n\s+input: ([^\n]+)", output)
        self.assertTrue(any(str(newer) in paths for paths in inputs), inputs)
        self.assertFalse(any(str(older) in paths for paths in inputs), inputs)
        self.assertTrue(any("output/chromosome_coverage/indexes/mom.idx" in paths for paths in inputs), inputs)

    def test_index_mtime_tolerance_requires_nonnegative_integer(self):
        for value in (-1, 1.5, True, "60", None):
            with self.subTest(value=value):
                self.config["bam_input"] = {"index_mtime_tolerance_seconds": value}
                result, output = self.dryrun(targets=("chromosome_coverage_qc",), expect_success=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("bam_input.index_mtime_tolerance_seconds", output)

    def test_coverage_selects_newest_nonempty_index_within_tolerance(self):
        self.config["bam_input"] = {"index_mtime_tolerance_seconds": 60}
        self.manifest.write_text(self.manifest.read_text().replace("mom.bam", "mom.cram"))
        stamp = 1_700_000_000_500_000_000
        for name in ("dad.bam", "mom.cram", "kid.bam"):
            (self.work / name).touch()
            os.utime(self.work / name, ns=(stamp, stamp))
        for name, age in (("dad.bam.csi", 55), ("dad.bai", 45), ("mom.cram.crai", 60)):
            index = self.work / name
            index.write_bytes(b"index")
            os.utime(index, ns=(stamp, stamp - age * 10**9))
        (self.work / "kid.bai").touch()
        _, output = self.dryrun(targets=("chromosome_coverage_qc",))
        inputs = "\n".join(re.findall(r"(?m)^rule chromosome_coverage:\n\s+input: ([^\n]+)", output))
        self.assertIn(str(self.work / "dad.bai"), inputs)
        self.assertNotIn("dad.bam.csi", inputs)
        self.assertIn(str(self.work / "mom.cram.crai"), inputs)
        self.assertIn("output/chromosome_coverage/indexes/kid.idx", inputs)

    def mq60_fixture(self, contig):
        self.config["bam_qc"]["chromosome_coverage"] = {"enable": False}
        self.config["deepvariant"] = {"mq60_only": True}
        self.ref.write_text(f">chr1\nAAAAAAAA\n>{contig}\nAAAAAAAA\n")
        subprocess.run(["samtools", "faidx", self.ref], check=True)
        original = (f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:8\n@SQ\tSN:{contig}\tLN:8\n"
                    "other\t99\tchr1\t1\t60\t4M\t=\t5\t8\tAAAA\tIIII\n"
                    "other\t147\tchr1\t5\t60\t4M\t=\t1\t-8\tTTTT\tIIII\n")
        # Proper pairing is tested on each alignment. A lower-MAPQ mate does
        # not remove its properly paired MQ60 partner.
        pairs = [(f"mq{q}", 99, 147, q, q) for q in (59, 60, 61, 255)]
        pairs.extend([("mixed", 99, 147, 60, 59), ("discordant", 97, 145, 60, 60)])
        added = "".join(f"{name}\t{first}\t{contig}\t1\t{mq1}\t4M\t=\t5\t8\tAAAA\tIIII\n"
                        for name, first, _, mq1, _ in pairs)
        added += f"unpaired\t0\t{contig}\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\n"
        added += f"orphan\t73\t{contig}\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\n"
        added += "".join(f"{name}\t{second}\t{contig}\t5\t{mq2}\t4M\t=\t1\t-8\tTTTT\tIIII\n"
                         for name, _, second, _, mq2 in pairs)
        return original, added

    def assert_mq60_bam(self, target, contig, whole=False):
        def records(*regions):
            reads = subprocess.check_output(["samtools", "view", self.work / target, *regions], text=True)
            return [(row[0], int(row[1]), row[2], int(row[4])) for row in csv.reader(reads.splitlines(), delimiter="\t")]

        expected = [("mq60", 99, contig, 60), ("mixed", 99, contig, 60), ("mq60", 147, contig, 60)]
        self.assertGreater((self.work / (target + ".bai")).stat().st_size, 0)
        self.assertCountEqual(records(contig), expected)
        if whole:
            expected.extend([("other", 99, "chr1", 60), ("other", 147, "chr1", 60)])
        self.assertCountEqual(records(), expected)

    @unittest.skipUnless(shutil.which("samtools"), "samtools is required")
    def test_whole_mq60_requires_proper_mapped_pairs_without_source_index(self):
        original, added = self.mq60_fixture("chr2")
        # Even an inconsistent PROPER_PAIR bit cannot override a missing
        # PAIRED flag or an unmapped read or mate.
        added += "".join(f"bad{flag}\t{flag}\tchr2\t5\t60\t4M\t=\t1\t-8\tAAAA\tIIII\n"
                         for flag in (2, 99 | 4, 99 | 8))
        source = self.work / "kid.bam"
        subprocess.run(["samtools", "view", "-bo", source, "-"], input=original + added, text=True, check=True)
        target = "output/mq60/proper_pairs/kid.bam"
        result = self.run_target(target, cores=1)
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertFalse((self.work / "output/chromosome_coverage/indexes/kid.idx").exists())
        self.assert_mq60_bam(target, "chr2", whole=True)

    @unittest.skipUnless(shutil.which("samtools"), "samtools is required")
    def test_regional_mq60_index_tolerance_is_inclusive_and_opt_in(self):
        original, added = self.mq60_fixture("chr5")
        self.config["ref"]["calling_contigs"] = ["chr5"]
        stamp = 1_700_000_000_500_000_000
        for sample, seconds, age_ns, rebuild in (
            ("dad", 60, 60_000_000_000, False),
            ("mom", 60, 60_000_000_001, True),
            ("kid", 0, 1, True),
        ):
            with self.subTest(sample=sample):
                self.config["bam_input"] = {"index_mtime_tolerance_seconds": seconds}
                source = self.work / (sample + ".bam")
                subprocess.run(["samtools", "view", "-bo", source, "-"], input=original + added, text=True, check=True)
                idx = self.work / (sample + ".bam.bai")
                subprocess.run(["samtools", "index", source], check=True)
                os.utime(source, ns=(stamp, stamp))
                os.utime(idx, ns=(stamp, stamp - age_ns))
                target = f"output/mq60/proper_pairs/{sample}.bam"
                result = self.run_target(target, cores=1)
                self.assertEqual(result.returncode, 0, result.stdout)
                rebuilt = self.work / f"output/chromosome_coverage/indexes/{sample}.idx"
                self.assertEqual(rebuilt.exists(), rebuild, result.stdout)
                self.assertEqual(idx.stat().st_mtime_ns, stamp - age_ns)
                self.assert_mq60_bam(target, "chr5")

    @unittest.skipUnless(shutil.which("samtools"), "samtools is required")
    def test_regional_mq60_uses_current_bam_and_cram_indexes_without_coverage_qc(self):
        original, added = self.mq60_fixture("chr2")
        self.config["ref"]["calling_contigs"] = ["chr2"]
        self.manifest.write_text(self.manifest.read_text().replace("mom.bam", "mom.cram"))
        for name in ("kid.bam", "mom.cram", "dad.bam"):
            with self.subTest(name=name):
                sample = name.split(".")[0]
                source = self.work / name
                view = ["samtools", "view", "-T", self.ref, "-o", source, "-"]
                subprocess.run(view, input=original, text=True, check=True)
                stale = self.work / (name + (".crai" if name.endswith(".cram") else ".csi"))
                subprocess.run(["samtools", "index", "-c", source, stale], check=True)
                os.utime(stale, (100, 100))
                before = stale.read_bytes()
                subprocess.run(view, input=original + added, text=True, check=True)
                if sample == "dad":
                    # The current BAI must win even with an obsolete CSI alongside it.
                    subprocess.run(["samtools", "index", source], check=True)
                target = f"output/mq60/proper_pairs/{sample}.bam"
                result = self.run_target(target, cores=1)
                self.assertEqual(result.returncode, 0, result.stdout)
                rebuilt = self.work / f"output/chromosome_coverage/indexes/{sample}.idx"
                self.assertEqual(rebuilt.exists(), sample != "dad")
                self.assertEqual(stale.read_bytes(), before)
                self.assert_mq60_bam(target, "chr2")

    @unittest.skipUnless(shutil.which("samtools") and shutil.which("mosdepth"), "samtools and mosdepth are required")
    def test_stale_index_cannot_hide_parental_mismatch(self):
        self.write_trio()
        # The original maternal BAM has no Y reads. Replace it with an XY sample
        # while leaving its older index next to the new alignment.
        bam = self.work / "mom.bam"
        subprocess.run(["samtools", "index", str(bam)], check=True)
        stale = self.work / "mom.bam.bai"
        os.utime(stale, (100, 100))
        original = stale.read_bytes()
        self.write_bam("mom", xy=True)

        result = self.run_target("chromosome_coverage_qc")
        self.assertEqual(result.returncode, 0, result.stdout)
        qc = self.work / "output/chromosome_coverage"
        self.assertTrue((qc / "indexes/mom.idx").is_file())
        self.assertEqual(stale.read_bytes(), original)
        with (qc / "chromosomes.tsv").open() as stream:
            y = next(r for r in csv.DictReader(stream, delimiter="\t")
                     if r["sample"] == "mom" and r["chromosome"] == "Y")
        self.assertEqual(float(y["mean_depth"]), 15)
        self.assertEqual(self.checks()["mom"]["status"], "PARENT_MISMATCH")

    def test_disabled_coverage_keeps_pedigree_validation(self):
        self.config["bam_qc"]["chromosome_coverage"] = {"enable": False}
        _, output = self.dryrun()
        self.assertNotIn("rule chromosome_coverage:", output)
        self.assertNotIn("parental_sex.pass", output)
        ped = self.ped / "FAM1.ped"
        ped.write_text(ped.read_text().replace("dad 0 0 1", "dad 0 0 2"))
        result, output = self.dryrun(expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("recorded parental sex conflicts", output)

    def test_fastq_coverage_follows_alignment_and_gates_all_bam_callers(self):
        self.set_fastq_manifest()
        self.config["rufus"] = {"enable": True, "threads": 2}
        self.config["dnSV"] = {"enable": True, "exclude_bed": str(self.exclude),
                               "GraphTyper2+smoove": {"enable": True}, "Manta": {"enable": True}}
        self.config["dnSTR"] = {"enable": True, "split_n": 2, "dup_reg": str(self.exclude),
                                "hipstr": {"enable": True, "ref_panel": str(self.interval)}}
        _, output = self.dryrun()
        # Inspect Snakemake's expanded job inputs, including the actual tools
        # launched from saved configuration scripts in the Manta branches.
        inputs = re.findall(r"(?m)^rule (\w+):\n\s+input: ([^\n]+)", output)
        self.assertNotIn("chromosome_bedcov.sh", output)
        self.assertIn("chromosome_mosdepth", output)
        self.assertNotIn("samtools coverage --reference", output)
        alignment_inputs = [paths for rule, paths in inputs if rule == "fq2bam"]
        self.assertTrue(alignment_inputs)
        self.assertTrue(all("output/onyx/parental_sex.pass" in paths for paths in alignment_inputs))
        for sample in ("dad", "mom", "kid"):
            self.assertTrue(any(rule == "chromosome_coverage" and
                                f"output/fq2bam/{sample}.bam" in paths for rule, paths in inputs), output)
        for rule in ("gatkhc_pb", "deepvariant_pb", "gatk_genotype_gvcf_pb", "glnexus_dv",
                     "call_dnm_dv", "call_dnm_gatk", "monstr", "dnSV_manta", "call_dnSV", "call_dnSV_gt2",
                     "hipstr", "hipstr_recall", "run_rufus",
                     "manta_call", "run_manta_joint_call", "smoove", "graphtyper"):
            with self.subTest(rule=rule):
                paths = [paths for name, paths in inputs if name == rule]
                self.assertTrue(paths, f"{rule} missing from dry run")
                for marker in ("output/onyx/parental_sex.pass", "output/chromosome_coverage/parental_sex.pass"):
                    self.assertTrue(all(marker in p for p in paths), paths)


if __name__ == "__main__":
    unittest.main()
