"""Dry-run the complete workflow using synthetic pedigree and input manifests."""

from base64 import urlsafe_b64encode
import csv
import gzip
import importlib.util
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import unittest


REPO = Path(__file__).resolve().parents[1]
REQUIRED = ("snakemake", "peds", "networkx", "peppy", "eido", "yaml")
HAS_DEPENDENCIES = all(importlib.util.find_spec(module) is not None for module in REQUIRED)


@unittest.skipUnless(HAS_DEPENDENCIES, "Snakemake and the workflow metadata dependencies are required")
class WorkflowConfigurationTests(unittest.TestCase):
    def setUp(self):
        import yaml
        self.yaml = yaml
        self.temporary = tempfile.TemporaryDirectory(prefix="trios-workflow-")
        self.work = Path(self.temporary.name)
        self.addCleanup(self.temporary.cleanup)
        (self.work / "tmp").mkdir()
        self.ref = self.work / "ref.fa"
        self.ref.write_text(">chr1\n" + "A" * 1000 + "\n")
        Path(str(self.ref) + ".fai").write_text("chr1\t1000\t6\t1000\t1001\n")
        self.ref.with_suffix(".dict").write_text("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n")
        for suffix in (".amb", ".ann", ".bwt", ".pac", ".sa"):
            Path(str(self.ref) + suffix).touch()
        self.interval = self.work / "interval.bed"
        self.interval.write_text("chr1\t0\t1000\n")
        self.exclude = self.work / "legacy_exclude.bed"
        self.exclude.write_text("chr1\t500\t600\n")
        self.ped = self.work / "ped"
        self.ped.mkdir()
        (self.ped / "FAM1.ped").write_text("FAM1 dad 0 0 1 1\nFAM1 mom 0 0 2 1\nFAM1 kid dad mom 1 2\n")
        self.manifest = self.work / "samples.csv"
        with self.manifest.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["sample_name", "SAMPLE_ID", "BAM"])
            for sample in ("dad", "mom", "kid"):
                bam = self.work / (sample + ".bam")
                bam.touch()
                writer.writerow([sample, sample, str(bam)])
        self.pep = self.work / "pep.yaml"
        self.write_pep()
        self.config = {
            "name": "synthetic_trio", "pepfile": str(self.pep), "output_dir": "output",
            "ref": {"sequence": str(self.ref)}, "ped_dir": str(self.ped),
            "call_dnm": {"interval": str(self.interval)},
            "bam_qc": {"flagstat": {"enable": False}, "collectwgsmetrics": {"enable": False}, "collectmultiplemetrics": {"enable": False}},
            "fastq_input": {"enable": False, "fastqc": {"enable": False}},
            "multiqc": {"enable": False},
        }
        self.env = dict(os.environ, XDG_CACHE_HOME=str(self.work / "cache"), TMPDIR=str(self.work / "tmp"))
        # Exercise each launch mode independently of the test runner's scheduler.
        self.env.pop("JOB_ID", None)
        self.env.pop("TRIOSCOMPASS_SGE_WORKER", None)
        self.env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + self.env["PATH"]

    def write_pep(self):
        self.pep.write_text(self.yaml.safe_dump({"pep_version": "2.0.0", "sample_table": str(self.manifest)}))

    def dryrun(self, targets=(), profile=False, expect_success=True, extra_args=()):
        configfile = self.work / "config.yaml"
        configfile.write_text(self.yaml.safe_dump(self.config))
        command = [sys.executable, "-m", "snakemake", "--snakefile", str(REPO / "workflow" / "Snakefile"),
                   "--directory", str(self.work), "--configfile", str(configfile),
                   "--cores", "2", "--dry-run", "--printshellcmds", "--nolock", "--nocolor"]
        if profile:
            self.prepare_profile_runtime()
            command.extend(["--profile", str(REPO / "workflow" / "profiles" / "biowulf")])
        command.extend(extra_args)
        command.extend(targets)
        result = subprocess.run(command, cwd=self.work, env=self.env, text=True, capture_output=True, check=False, timeout=60)
        output = result.stdout + result.stderr
        if expect_success:
            self.assertEqual(result.returncode, 0, output)
            self.assertIn("This was a dry-run", output)
            self.assertFalse((self.work / "output" / "dnm_vcf_summary" / "DNM_summary.txt").exists())
        return result, output

    def test_legacy_config_omits_new_options_and_builds_complete_dag(self):
        _, output = self.dryrun(targets=("all",))
        self.assertIn("rule all:", output)
        self.assertIn("rule gatkhc_pb:", output)
        self.assertIn("rule deepvariant_pb:", output)
        self.assertIn("rule dnm_vcf_summary:", output)
        self.assertIn("bcftools filter -i 'QD", output)
        for name in ("run_rufus", "telomerecat", "bam2bam", "igv_reports_dnsv", "calibrate_small_variants",
                     "small_variant_mq60_bam"):
            self.assertNotIn("rule " + name + ":", output)

    def test_mq60_routes_only_enabled_small_variant_callers(self):
        targets = ("output/deepvariant_pb/kid.deepvariant.g.vcf.gz.tbi",
                   "output/gatkhc_pb/kid.gatk.g.vcf.gz.tbi")
        raw = str(self.work / "kid.bam")
        filtered = "output/mq60/proper_pairs/kid.bam"
        for dv, hc in ((True, False), (False, True), (True, True)):
            with self.subTest(deepvariant=dv, gatk_hc=hc):
                self.config["deepvariant"] = {"mq60_only": dv}
                self.config["gatk_hc"] = {"mq60_only": hc}
                reset_rg = dv and hc
                self.config["bam_input"] = {"reset_RG": reset_rg}
                self.config["ref"]["calling_contigs"] = ["chr1"] if reset_rg else []
                _, output = self.dryrun(targets)
                self.assertEqual(output.count("rule small_variant_mq60_bam:"), 1)
                self.assertIn("-f 3 -F 12 -e 'mapq == 60'", output)
                producer_inputs = output.split("rule small_variant_mq60_bam:\n", 1)[1].splitlines()[0]
                source = "output/fixed-rg/kid.bam" if reset_rg else raw
                self.assertIn(source, producer_inputs)
                if reset_rg:
                    self.assertIn("rule replace_rg:", output)
                    index = "output/chromosome_coverage/indexes/kid.idx"
                    self.assertIn(index, producer_inputs)
                    self.assertIn("-M -X --write-index", output)
                    self.assertIn(f"{source} {index} chr1", output)
                else:
                    self.assertNotIn("indexes/kid.idx", producer_inputs)
                    self.assertNotIn("-M -X --write-index", output)
                for rule, program, enabled in (("deepvariant_pb", "deepvariant", dv),
                                               ("gatkhc_pb", "haplotypecaller", hc)):
                    caller_inputs = output.split(f"rule {rule}:\n", 1)[1].splitlines()[0]
                    self.assertEqual(filtered + ".bai" in caller_inputs, enabled)
                    args = output.split(f"pbrun {program} ", 1)[1].split("--out-variants", 1)[0].split()
                    self.assertEqual(args[args.index("--in-bam") + 1], filtered if enabled else raw)
                    if reset_rg:
                        self.assertEqual(args[args.index("-L") + 1], "chr1")

    def test_direct_qsub_disables_benchmarks_but_sge_login_keeps_them(self):
        target = ("output/deepvariant_pb/kid.deepvariant.g.vcf.gz",)
        self.env["SGE_ROOT"] = "/opt/gridengine"
        _, local = self.dryrun(target)
        self.assertIn("benchmark: output/benchmark/deepvariant_pb/kid.tsv", local)

        self.env["JOB_ID"] = "12345"
        _, queued = self.dryrun(target)
        self.assertIn("rule deepvariant_pb:", queued)
        self.assertNotIn("benchmark:", queued)

    def test_native_mq60_scattered_trio_uses_source_bams_on_sge(self):
        self.configure_scatter_reference()
        self.config["ref"]["calling_contigs"] = ["chr1", "chr2"]
        self.config["bam_qc"]["chromosome_coverage"] = {"enable": False}
        for caller in ("deepvariant", "gatk_hc"):
            self.config[caller] = {"backend": "cpu", "mq60_only": True, "mq60_mode": "native"}
        self.prepare_profile_runtime()
        profile = REPO / "workflow/profiles/sge"
        _, output = self.dryrun(("output/dnm_vcf/FAM1.dnm.vcf.gz",),
                                extra_args=("--profile", str(profile), "--conda-frontend", "conda"))
        self.assertNotIn("rule small_variant_mq60_bam:", output)
        self.assertNotIn("rule chromosome_coverage_index:", output)
        self.assertNotIn("output/mq60/", output)
        self.assertIn("rule dnm_vcf:", output)
        for sample in ("kid", "mom", "dad"):
            bam = self.work / f"{sample}.bam"
            self.assertEqual(output.count(f"--reads {bam} "), 2)
            self.assertEqual(output.count(f"-I {bam} "), 2)
        self.assertEqual(output.count("--make_examples_extra_args=min_mapping_quality=60"), 6)
        self.assertEqual(output.count("--minimum-mapping-quality 60"), 6)
        self.assertEqual(output.count("--maximum-mapping-quality 60"), 6)

    def test_cpu_mq60_modes_are_independent(self):
        targets = ("output/deepvariant_pb/kid.deepvariant.g.vcf.gz.tbi",
                   "output/gatkhc_pb/kid.gatk.g.vcf.gz.tbi")
        filtered = "output/mq60/proper_pairs/kid.bam"
        for dv, hc in (("native", "native"), ("native", "bam"), ("bam", "native"), (None, None)):
            with self.subTest(deepvariant=dv, gatk_hc=hc):
                for caller, mode in (("deepvariant", dv), ("gatk_hc", hc)):
                    self.config[caller] = {"backend": "cpu", "mq60_only": mode is not None,
                                           "mq60_mode": mode or "native"}
                _, output = self.dryrun(targets)
                prefilter = int("bam" in (dv, hc))
                self.assertEqual(output.count("rule small_variant_mq60_bam:"), prefilter)
                self.assertEqual(output.count("-f 3 -F 12 -e 'mapq == 60'"), prefilter)
                for mode, command, flag, options in (
                    (dv, "run_deepvariant --model_type", "--reads", ["--make_examples_extra_args=min_mapping_quality=60"]),
                    (hc, " HaplotypeCaller ", "-I", ["--minimum-mapping-quality 60", "--maximum-mapping-quality 60"]),
                ):
                    line, = [line for line in output.splitlines() if command in line]
                    args = shlex.split(line)
                    expected = filtered if mode == "bam" else str(self.work / "kid.bam")
                    self.assertEqual(args[args.index(flag) + 1], expected)
                    for option in options:
                        self.assertEqual(line.count(option), int(mode == "native"))

    def test_switch_to_native_mq60_refreshes_only_the_selected_caller(self):
        # A native threshold changes no input paths. Record both unfiltered
        # calls so a dry run must detect the change via Snakemake metadata.
        self.config["bam_qc"]["chromosome_coverage"] = {"enable": False}
        self.config["small_variants"] = {"scatter_by_chromosome": True}
        for caller in ("deepvariant", "gatk_hc"):
            self.config[caller] = {"backend": "cpu"}
        configfile = self.work / "config.yaml"
        configfile.write_text(self.yaml.safe_dump(self.config))
        bed = self.work / "output/small_variant_intervals/chr1.bed"
        bed.parent.mkdir(parents=True)
        bed.write_text(self.interval.read_text())
        rules = {"deepvariant": "deepvariant_cpu_chrom", "gatk_hc": "gatkhc_cpu_chrom"}
        targets = [f"output/{rule}/chr1/kid.g.vcf.gz" for rule in rules.values()]
        for target in targets:
            path = self.work / target
            path.parent.mkdir(parents=True)
            path.touch()
            Path(str(path) + ".tbi").touch()
        self.prepare_trio_command(configfile, keep_temp=True)
        result = self.invoke_trio(*targets, "--touch", "--force")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        for selected in rules:
            with self.subTest(selected=selected):
                for caller in rules:
                    self.config[caller] = {"backend": "cpu", "mq60_only": caller == selected, "mq60_mode": "native"}
                _, output = self.dryrun(targets)
                for caller, rule in rules.items():
                    self.assertEqual(output.count(f"rule {rule}:"), int(caller == selected))
                self.assertNotIn("rule small_variant_mq60_bam:", output)

    def test_mq60_mode_validation(self):
        for caller, settings, error in (
            ("deepvariant", {"mq60_only": "true"}, "mq60_only must be true or false"),
            ("gatk_hc", {"mq60_mode": "unknown"}, "mq60_mode must be bam or native"),
            ("deepvariant", {"mq60_only": True, "mq60_mode": "native"}, "mq60_mode native requires deepvariant.backend: cpu"),
            ("gatk_hc", {"mq60_only": True, "mq60_mode": "native"}, "mq60_mode native requires gatk_hc.backend: cpu"),
        ):
            with self.subTest(caller=caller, settings=settings):
                self.config[caller] = settings
                result, output = self.dryrun(("output/dnm_vcf/FAM1.dnm.vcf.gz",), expect_success=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(f"{caller}.{error}", output)
                del self.config[caller]

    def test_cpu_trio_dnm_uses_mq60_and_only_the_scoped_chromosome(self):
        self.configure_container_only()
        self.config["containers"]["deepvariant_cpu"] = "/images/deepvariant_cpu.sif"
        self.config["deepvariant"] = {"backend": "cpu", "mq60_only": True}
        self.config["gatk_hc"] = {"backend": "cpu", "mq60_only": True}
        self.config["ref"]["calling_contigs"] = ["chr1"]
        profile = REPO / "workflow/profiles/biowulf-container"
        _, output = self.dryrun(("output/dnm_vcf/FAM1.dnm.vcf.gz",),
                                extra_args=("--profile", str(profile)))
        for rule in ("small_variant_mq60_bam", "deepvariant_cpu", "gatkhc_cpu"):
            self.assertEqual(output.count(f"rule {rule}:"), 3)
        for rule in ("gatk_genotype_gvcf_cpu", "call_dnm_dv", "call_dnm_gatk", "dnm_vcf"):
            self.assertIn(f"rule {rule}:", output)
        for sample in ("kid", "dad", "mom"):
            bam = f"output/mq60/proper_pairs/{sample}.bam"
            self.assertRegex(output, r"--reads[= ]" + re.escape(bam))
            self.assertIn("-I " + bam, output)
        self.assertEqual(output.count("-f 3 -F 12 -e 'mapq == 60'"), 3)
        self.assertEqual(len(re.findall(r"--regions[= ]chr1\b", output)), 3)
        self.assertGreaterEqual(output.count("-L chr1"), 3)
        for gpu_request in ("pbrun ", "--nv ", "gpu=1", "partition=gpu", "gres=gpu"):
            self.assertNotIn(gpu_request, output)

    def test_cpu_backends_select_callers_independently(self):
        for dv, hc in (("cpu", "parabricks"), ("parabricks", "cpu")):
            with self.subTest(deepvariant=dv, gatk_hc=hc):
                self.config["deepvariant"] = {"backend": dv}
                self.config["gatk_hc"] = {"backend": hc}
                _, output = self.dryrun(("output/dnm_vcf/FAM1.dnm.vcf.gz",))
                for cpu_rule, gpu_rule, backend in (
                    ("deepvariant_cpu", "deepvariant_pb", dv),
                    ("gatkhc_cpu", "gatkhc_pb", hc),
                    ("gatk_genotype_gvcf_cpu", "gatk_genotype_gvcf_pb", hc),
                ):
                    self.assertEqual(f"rule {cpu_rule}:" in output, backend == "cpu")
                    self.assertEqual(f"rule {gpu_rule}:" in output, backend == "parabricks")

    def configure_scatter_reference(self):
        self.config["small_variants"] = {"scatter_by_chromosome": True}
        chromosomes = ("chr2", "chr1", "chr3")
        sequence = "A" * 1000 + "\n"
        self.ref.write_text("".join(f">{chrom}\n{sequence}" for chrom in chromosomes))
        Path(str(self.ref) + ".fai").write_text("".join(
            f"{chrom}\t1000\t{6 + i * 1007}\t1000\t1001\n" for i, chrom in enumerate(chromosomes)))
        self.ref.with_suffix(".dict").write_text("@HD\tVN:1.6\n" + "".join(
            f"@SQ\tSN:{chrom}\tLN:1000\n" for chrom in chromosomes))

    def test_direct_cpu_calls_and_chromosome_shards_require_parental_checks(self):
        self.configure_scatter_reference()
        for caller in ("deepvariant", "gatk_hc"):
            self.config[caller] = {"backend": "cpu", "mq60_only": True}
        targets = ("output/deepvariant_pb/kid.deepvariant.g.vcf.gz",
                   "output/gatkhc_pb/kid.gatk.g.vcf.gz",
                   "output/glnexus/FAM1.dv_combined.vcf.gz",
                   "output/gatk_combine_gvcf/FAM1.combine_gvcf.g.vcf.gz",
                   "output/gatk_genotype_gvcf_pb/FAM1.genotype_gvcf.g.vcf.gz")
        for scatter in (False, True):
            with self.subTest(scatter=scatter):
                self.config["small_variants"]["scatter_by_chromosome"] = scatter
                direct_shards = ("output/deepvariant_cpu_chrom/chr1/kid.g.vcf.gz",
                                 "output/gatkhc_cpu_chrom/chr1/kid.g.vcf.gz") if scatter else ()
                _, output = self.dryrun(targets + direct_shards)
                rules = ["deepvariant_cpu", "gatkhc_cpu", "glnexus_dv", "gatk_combine_gvcf",
                         "gatk_genotype_gvcf_cpu"]
                if scatter:
                    rules = [rule + "_chrom" for rule in rules]
                    rules.extend(["deepvariant_cpu_gather", "gatkhc_cpu_gather", "deepvariant_trio_gather",
                                  "gatk_combined_gvcf_gather", "gatk_trio_gather"])
                for rule in [*rules, "small_variant_mq60_bam"]:
                    inputs = re.findall(rf"(?m)^rule {rule}:\n\s+input: (.+)$", output)
                    self.assertTrue(inputs, rule)
                    for paths in inputs:
                        self.assertIn("output/chromosome_coverage/parental_sex.pass", paths, rule)

    def check_deepvariant_helper(self, command):
        # A home-directory source cache may be hidden by the container's --home.
        helper = str(REPO / "workflow" / "scripts" / "deepvariant_contigs.py")
        invocation = next(line for line in command.splitlines()
                          if line.strip().startswith("python3 ") and "deepvariant_contigs.py" in line)
        self.assertEqual(shlex.split(invocation)[1], helper)
        self.assertIn(helper, command.splitlines()[0])
        before, after = command.split("run_deepvariant --model_type", 1)
        self.assertIn(invocation, after)
        self.assertIn(f"[[ ! -f {shlex.quote(helper)}", before)

    def check_deepvariant_preflight(self, command):
        # Exercise the actual rendered shell with the checker hidden or tabix absent.
        # No calls to the real variant caller or access to a sample BAM are needed.
        start = command.index("if [[ ! -f ")
        preflight = command[start:command.index("if ! samtools view -H", start)]
        helper = str(REPO / "workflow" / "scripts" / "deepvariant_contigs.py")
        for visible, tabix, error in ((False, True, "cannot read the contig checker"),
                                      (True, False, "requires tabix"), (True, True, None)):
            with self.subTest(visible=visible, tabix=tabix):
                script = preflight if visible else preflight.replace(shlex.quote(helper), "missing.py")
                tools = "python3() { :; }\n" + ("tabix() { :; }\n" if tabix else "")
                result = subprocess.run(["/bin/bash", "-euo", "pipefail", "-c", tools + script],
                                        cwd=self.work, env={"PATH": ""}, capture_output=True,
                                        text=True, timeout=10)
                if error:
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(error, result.stderr)
                else:
                    self.assertEqual(result.returncode, 0, result.stderr)

    def test_cpu_deepvariant_checks_every_read_group_before_assigning_sample(self):
        self.configure_scatter_reference()
        self.config["deepvariant"] = {"backend": "cpu"}
        for scatter, target in ((True, "output/deepvariant_cpu_chrom/chr1/kid.g.vcf.gz"),
                                (False, "output/deepvariant_pb/kid.deepvariant.g.vcf.gz")):
            with self.subTest(scatter=scatter):
                self.config["small_variants"]["scatter_by_chromosome"] = scatter
                _, output = self.dryrun((target,))
                rule = "deepvariant_cpu_chrom" if scatter else "deepvariant_cpu"
                command = output.split(f"rule {rule}:\n", 1)[1]
                self.assertIn("--sample_name kid", command)
                self.check_deepvariant_guard(command)
                self.check_deepvariant_helper(command)
                self.check_deepvariant_preflight(command)

    def check_deepvariant_guard(self, output):
        # Execute the actual rendered guard, substituting only the header reader.
        match = re.search(r"(?ms)^[^\n]*samtools view -H .*?(?=^\s*scratch=\$\(dirname)", output)
        self.assertIsNotNone(match, output)
        script = 'samtools() { printf "%s" "$HEADER"; }\n' + match.group()
        first = "@RG\tID:lane1\tSM:kid\n"
        for tags in (None, "", "\tSM:", "\tSM:other", "\tSM:kid\tSM:kid", "\tSM:kid"):
            with self.subTest(tags=tags):
                header = "@HD\tVN:1.6\n" if tags is None else first + "@RG\tID:lane2" + tags + "\n"
                check = subprocess.run(["bash", "-euo", "pipefail", "-c", script],
                                       env=dict(self.env, HEADER=header), cwd=self.work,
                                       capture_output=True, text=True, timeout=10)
                if tags == "\tSM:kid":
                    self.assertEqual(check.returncode, 0, check.stderr)
                else:
                    self.assertNotEqual(check.returncode, 0)
                    self.assertIn("must match pedigree sample kid", check.stderr)

    def test_cpu_chromosome_jobs_gather_selected_contigs_in_reference_order(self):
        self.configure_scatter_reference()
        self.config["ref"]["calling_contigs"] = ["chr1", "chr2"]
        for caller in ("deepvariant", "gatk_hc"):
            self.config[caller] = {"backend": "cpu", "mq60_only": True}
        self.prepare_profile_runtime()
        profile = REPO / "workflow" / "profiles" / "sge"
        _, output = self.dryrun(("output/dnm_vcf/FAM1.dnm.vcf.gz",),
                                extra_args=("--profile", str(profile), "--conda-frontend", "conda"))
        self.assertNotIn("benchmark:", output)
        for caller, region_option in (("deepvariant_cpu", "--regions"), ("gatkhc_cpu", "-L")):
            shards = output.split(f"rule {caller}_chrom:\n")[1:]
            self.assertEqual(len(shards), 6)
            for block in shards:
                sample = re.search(r"\bsubj=(\w+)", block).group(1)
                chrom = re.search(r"\bchrom=(chr\d+)", block).group(1)
                self.assertIn(chrom, ("chr2", "chr1"))
                self.assertIn(f"output/mq60/proper_pairs/{sample}.bam", block.splitlines()[0])
                command = block.split("\n\n[", 1)[0]
                self.assertRegex(command, rf"{region_option}[= ]\S*/{chrom}\.bed\b")
                if caller == "deepvariant_cpu":
                    self.assertIn(f"--sample_name {sample}", command)
                    self.check_deepvariant_helper(command)
            self.assertNotIn(f"rule {caller}_gather:", output)
            self.assertNotIn(f"rule {caller}:", output)
        for joint_rule, sample_rule in (("glnexus_dv_chrom", "deepvariant_cpu_chrom"),
                                        ("gatk_combine_gvcf_chrom", "gatkhc_cpu_chrom")):
            jobs = re.findall(rf"^rule {joint_rule}:\n\s+input: (.+)$", output, re.MULTILINE)
            self.assertEqual(len(jobs), 2)
            for inputs in jobs:
                if joint_rule == "glnexus_dv_chrom":
                    gvcfs = [Path(p) for p in inputs.split(", ") if p.endswith(".g.vcf.gz")]
                    self.assertEqual(len({p.name for p in gvcfs}), 3, "GLnexus identifies datasets by basename")
                samples = re.findall(rf"{sample_rule}/(chr\d+)/([^/]+)\.g\.vcf\.gz(?=,|$)", inputs)
                self.assertEqual(sorted(sample for chrom, sample in samples), ["dad", "kid", "mom"])
                self.assertEqual(len({chrom for chrom, sample in samples}), 1)
        self.assertEqual(output.count("rule gatk_genotype_gvcf_cpu_chrom:"), 2)
        for rule in ("deepvariant_trio_gather", "gatk_trio_gather"):
            inputs = re.search(rf"^rule {rule}:\n\s+input: (.+)$", output, re.MULTILINE).group(1)
            chunks = [item for item in inputs.split(", ") if item.endswith(".vcf.gz")]
            self.assertEqual(len(chunks), 2)
            self.assertIn("chr2", chunks[0])
            self.assertIn("chr1", chunks[1])
        self.assertEqual(output.count("rule small_variant_mq60_bam:"), 3)
        for rule in ("glnexus_dv", "gatk_combine_gvcf", "gatk_genotype_gvcf_cpu"):
            self.assertNotIn(f"rule {rule}:", output)
        self.assertIn("rule dnm_vcf:", output)
        self.assertNotIn("gpu=1", output)
        self.assertNotIn("rule gatk_trio_plain_vcf:", output)

        targets = ("output/deepvariant_pb/kid.deepvariant.g.vcf.gz.tbi",
                   "output/gatkhc_pb/kid.gatk.g.vcf.gz.tbi")
        _, sample_output = self.dryrun(targets)
        for caller in ("deepvariant_cpu", "gatkhc_cpu"):
            inputs = re.search(rf"^rule {caller}_gather:\n\s+input: (.+)$", sample_output, re.MULTILINE).group(1)
            chroms = re.findall(rf"{caller}_chrom/(chr\d+)/kid\.g\.vcf\.gz(?=,|$)", inputs)
            self.assertEqual(chroms, ["chr2", "chr1"])
            self.assertNotIn(f"rule {caller}_plain_gvcf:", sample_output)

        plain = ("output/deepvariant_pb/kid.deepvariant.g.vcf", "output/gatkhc_pb/kid.gatk.g.vcf",
                 "output/gatk_genotype_gvcf_pb/FAM1.genotype_gvcf.g.vcf")
        _, plain_output = self.dryrun(plain)
        for path in plain:
            self.assertIn(f"gzip -dc {path}.gz > {path}", plain_output)

    def prepare_gatk_programs(self, scatter, create_index=False):
        self.config["small_variants"] = {"scatter_by_chromosome": scatter}
        self.config["gatk_hc"] = {"backend": "cpu"}
        self.config["bam_qc"]["chromosome_coverage"] = {"enable": False}
        self.config["threads"] = {"gatkhc_cpu": 1, "gatk_combine_gvcf": 1}
        if create_index:
            Path(str(self.ref) + ".fai").unlink()
        configfile = self.work / "config.yaml"
        configfile.write_text(self.yaml.safe_dump(self.config))
        programs = {
            "samtools": r'''if [[ "$1" == faidx ]]; then
    printf 'chr1\t1000\t6\t1000\t1001\n' > "$2.fai"
else
    test "$1" = view
    while [[ "$1" != -o ]]; do shift; done
    touch "${2%%##idx##*}" "${2#*##idx##}"
fi''',
            "gatk": r'''printf '%s %s\n' "$3" "$2" >> invocations
alt=T
input=
while [[ "$1" != -O ]]; do
    case "$1" in
        -I) if [[ "$2" == */mq60/* ]]; then alt=C; fi ;;
        -V) input="$2" ;;
    esac
    shift
done
if [[ -e fail-kid && "$2" == */kid.g.vcf.gz ]]; then
    if [[ $(cat fail-kid) == partial ]]; then gzip -c /dev/null > "$2"; fi
    exit 1
fi
if [[ -n "$input" ]]; then
    cp "$input" "$2"
else
    {
        printf '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'
        printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        printf 'chr1\t10\t.\tA\t%s\t99\tPASS\t.\nchr1\t20\t.\tA\tG\t99\tPASS\t.\n' "$alt"
    } | gzip > "$2"
fi
touch "$2.tbi"''',
            "bcftools": r"""case "$1" in
    concat)
        if [[ -e fail-gather ]]; then exit 1; fi
        cat "${@:5}" > "$4" ;;
    norm) gzip -dc "${!#}" ;;
    view) if [[ "$2" == -R ]]; then cp "$4" "${!#}"; else cat; fi ;;
    filter)
        if [[ -e fail-normalize ]]; then
            awk '/^#/ || $2 == 10' | gzip > "${!#}"
            exit 1
        fi
        gzip > "${!#}" ;;
    *) exit 1 ;;
esac""",
            "slivar": 'echo slivar >> invocations; gzip -dc "$3" > "$8"',
            "bgzip": 'gzip -c "$2"',
            "tabix": 'touch "${!#}.tbi"',
        }
        for program, script in programs.items():
            path = self.work / program
            path.write_text("#!/bin/bash\nset -eu\n" + script + "\n")
            path.chmod(0o700)
        self.env["PATH"] = str(self.work) + os.pathsep + self.env["PATH"]
        return configfile, "output/gatk_genotype_gvcf_pb/FAM1.genotype_gvcf.g.vcf.gz"

    def run_gatk_workers(self, scatter, create_index=False):
        # Run real Snakemake worker processes locally. A controller dry-run
        # cannot detect a worker rerunning its dependencies with a lower heap.
        configfile, target = self.prepare_gatk_programs(scatter, create_index)
        profile = REPO / "workflow/profiles/sge"
        settings = self.yaml.safe_load((profile / "config.yaml").read_text())
        command = [sys.executable, "-m", "snakemake", target, "--snakefile", str(REPO / "workflow/Snakefile"),
                   "--configfile", str(configfile), "--cluster-sync", "/bin/bash", "--jobs", "1",
                   "--jobscript", str(profile / "sge-jobscript.sh"), "--scheduler", "greedy",
                   "--default-resources", *settings["default-resources"], "--set-resources", *settings["set-resources"]]
        result = subprocess.run(command, cwd=self.work, env=self.env, capture_output=True, text=True, timeout=180)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertTrue((self.work / (target + ".tbi")).exists())
        self.assertEqual((self.work / target).with_suffix("").exists(), not scatter)
        calls = (self.work / "invocations").read_text().splitlines()
        self.assertEqual([call.split()[0] for call in calls],
                         ["HaplotypeCaller"] * 3 + ["CombineGVCFs", "GenotypeGVCFs"], calls)
        self.assertIn("-Xmx75904m", calls[3])
        self.assertFalse((self.work / "output/benchmark").exists())

    def prepare_trio_command(self, configfile, keep_temp):
        self.trio_command = [
            sys.executable, "-m", "snakemake", "--snakefile", str(REPO / "workflow/Snakefile"),
            "--configfile", str(configfile), "--cores", "1", "--scheduler", "greedy",
            "--rerun-incomplete", "--keep-incomplete", "--latency-wait", "1",
        ]
        if keep_temp:
            self.trio_command.append("--notemp")

    def prepare_cached_trio(self, *, normalize=False, keep_temp=True, scatter=True, mq60=False):
        configfile, target = self.prepare_gatk_programs(scatter=scatter)
        if mq60:
            self.config["gatk_hc"]["mq60_only"] = True
            configfile.write_text(self.yaml.safe_dump(self.config))
        self.gather_target = target
        self.normalized_target = "output/gatk_cgp/FAM1.cgp_norm.vcf.gz"
        self.dnm_target = "output/slivar/GATK_FAM1.dnm.vcf.gz"
        if normalize:
            target = self.normalized_target
        self.trio_outputs = (self.work / target, self.work / (target + ".tbi"))
        self.prepare_trio_command(configfile, keep_temp)
        self.run_local_trio()
        shard = self.work / "output/gatk_genotype_gvcf_cpu_chrom/FAM1/chr1.vcf.gz"
        self.assertEqual(shard.exists(), scatter and keep_temp)
        if not normalize:
            self.remove_trio_gather()

    def remove_trio_gather(self):
        for output in self.trio_outputs:
            output.unlink(missing_ok=True)

    def invoke_trio(self, target, *args):
        return subprocess.run([*self.trio_command, str(target), *args], cwd=self.work, env=self.env,
                              capture_output=True, text=True, timeout=120)

    def run_local_trio(self, *args, expect_success=True, target=None):
        outputs = self.trio_outputs if target is None else [self.work / target]
        result = self.invoke_trio(outputs[0].relative_to(self.work), *args)
        self.assertEqual(result.returncode, 0 if expect_success else 1, result.stdout + result.stderr)
        if not expect_success and not self.ref.exists():
            self.assertIn("Reference FASTA unavailable", result.stdout + result.stderr)
        for output in outputs:
            self.assertEqual(output.exists(), expect_success, output)

    def test_archived_dnm_rejects_changed_mq60_behind_normalized_vcf(self):
        # A cached gatk_cgp output can hide a rejected upstream gather when
        # Snakemake treats the existing normalized VCF as an external input.
        # Use normal temp cleanup to distinguish this from an interrupted job.
        self.prepare_cached_trio(normalize=True, keep_temp=False)
        self.ref.unlink()
        target = "output/slivar/GATK_FAM1.dnm.vcf.gz"
        self.run_local_trio(target=target)
        calls = (self.work / "invocations").read_text()
        self.assertEqual(calls.splitlines()[-1], "slivar")

        for path in (self.work / "output/slivar").glob("GATK_FAM1.*"):
            path.unlink()
        self.config["gatk_hc"]["mq60_only"] = True
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        self.run_local_trio(target=target, expect_success=False)
        self.assertEqual((self.work / "invocations").read_text(), calls)

    def test_archived_dnm_cannot_ignore_caller_selection_behind_normalized_vcf(self):
        self.prepare_cached_trio(normalize=True)
        self.ref.unlink()
        target = "output/slivar/GATK_FAM1.dnm.vcf.gz"
        calls = (self.work / "invocations").read_text()
        for flag in ("--forcerun", "--omit-from"):
            with self.subTest(flag=flag):
                self.run_local_trio(flag, "gatkhc_cpu_chrom", target=target, expect_success=False)
                self.assertEqual((self.work / "invocations").read_text(), calls)

    def cached_alts(self, path):
        with gzip.open(self.work / path, "rt") as source:
            return [row.split("\t")[4] for row in source if not row.startswith("#")]

    def check_dnm_blocked(self, *args, expected_error="Reference FASTA unavailable"):
        calls = (self.work / "invocations").read_text()
        result = self.invoke_trio(self.dnm_target, *args)
        log = result.stdout + result.stderr
        self.assertEqual(result.returncode, 1, log)
        self.assertIn(expected_error, log)
        self.assertFalse((self.work / self.dnm_target).exists(), log)
        self.assertEqual((self.work / "invocations").read_text(), calls, log)

    def test_mq60_regional_unchanged_parent_with_archived_bam_and_index(self):
        # The last successful run used each source BAM's matching sidecar.
        # Moving the BAM and BAI offline must not look like an index change.
        self.config["ref"]["calling_contigs"] = ["chr1"]
        for sample in ("kid", "mom", "dad"):
            (self.work / f"{sample}.bam.bai").write_text("synthetic index")
        self.prepare_cached_trio(normalize=True, keep_temp=False, mq60=True)
        (self.work / "mom.bam.bai").unlink()
        self.check_current_calls_without_mother_bam()
        self.config["gatk_hc"]["mq60_mode"] = "native"
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        self.check_dnm_blocked("--dry-run", expected_error="mom.bam")

    def test_mq60_merged_target_checks_only_selected_caller_until(self):
        self.prepare_dv_chromosome(archive=False, record_calls=True)
        (self.work / "mom.bam").unlink()
        for caller in ("deepvariant", "gatk_hc"):
            self.config[caller].update(mq60_only=True, mq60_mode="native")
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        target = "output/dnm_vcf/FAM1.dnm.vcf.gz"
        for chosen, other in (("deepvariant_cpu_chrom", "gatkhc_cpu_chrom"),
                              ("gatkhc_cpu_chrom", "deepvariant_cpu_chrom")):
            with self.subTest(chosen=chosen):
                shard = f"output/{chosen}/chr1/kid.g.vcf.gz"
                result = self.invoke_trio(target, "--dry-run", "--until", shard)
                log = result.stdout + result.stderr
                self.assertEqual(result.returncode, 0, log)
                self.assertEqual(log.count(f"rule {chosen}:"), 1, log)
                self.assertNotIn(f"rule {other}:", log)
                self.assertNotIn("rule dnm_vcf:", log)

    def check_current_calls_without_mother_bam(self):
        # Snakemake can drop a producer whose input is missing. The existing
        # sample call is still safe to use until its inputs or settings change.
        (self.work / "mom.bam").unlink()
        _, plan = self.dryrun((self.dnm_target,))
        self.assertNotIn("rule gatkhc_cpu_chrom:", plan)
        self.assertNotIn("rule deepvariant_cpu_chrom:", plan)

    def test_gatk_native_mq60_requires_missing_parent_bam(self):
        self.prepare_cached_trio(normalize=True, keep_temp=False)
        self.check_current_calls_without_mother_bam()
        self.config["gatk_hc"].update(mq60_only=True, mq60_mode="native")
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        self.check_dnm_blocked("--dry-run", expected_error="mom.bam")

    def test_gatk_proper_pair_migration_requires_missing_parent_bam(self):
        self.prepare_cached_trio(normalize=True, keep_temp=False, mq60=True)
        self.check_current_calls_without_mother_bam()
        # Recreate the recorded BAM/BAI paths from the MAPQ-only workflow.
        # The same YAML now selects proper pairs, with the temporary BAMs gone.
        for sample in ("dad", "mom", "kid"):
            bam = f"output/mq60/proper_pairs/{sample}.bam"
            self.assertFalse((self.work / bam).exists())
            for suffix in ("", ".tbi"):
                path = f"output/gatkhc_cpu_chrom/chr1/{sample}.g.vcf.gz{suffix}"
                record = self.work / ".snakemake/metadata" / urlsafe_b64encode(path.encode()).decode()
                metadata = json.loads(record.read_text())
                self.assertIn(bam, metadata["input"])
                metadata["input"] = [p.replace("mq60/proper_pairs/", "mq60/") for p in metadata["input"]]
                record.write_text(json.dumps(metadata))
        self.check_dnm_blocked("--dry-run", expected_error="mom.bam")

    def test_cached_dnm_rejects_stale_normalization_after_mq60_refresh(self):
        self.prepare_cached_trio(normalize=True)
        # Only refresh the trio. The simulated caller emits C for MQ60 inputs
        # and T for the original alignment, so stale data are distinguishable.
        self.config["gatk_hc"]["mq60_only"] = True
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        self.run_local_trio(target=self.gather_target)
        self.assertEqual(self.cached_alts(self.gather_target), ["C", "G"])
        self.assertEqual(self.cached_alts(self.normalized_target), ["T", "G"])
        archived = self.ref.rename(self.work / "ref.fa.archived")
        self.check_dnm_blocked()
        archived.rename(self.ref)
        self.run_local_trio(target=self.dnm_target)
        self.assertEqual(self.cached_alts(self.dnm_target), ["C", "G"])

    def test_cached_dnm_respects_gather_and_normalization_selection(self):
        self.prepare_cached_trio(normalize=True)
        self.ref.unlink()
        for flag, rule in (
            ("--omit-from", "gatk_trio_gather"),
            ("--forcerun", "gatk_trio_gather"),
            ("--omit-from", "gatk_cgp"),
            ("--forcerun", "gatk_cgp"),
            ("--omit-from", "small_variant_scatter_index"),
        ):
            with self.subTest(rule=rule, flag=flag):
                for path in (self.work / "output/slivar").glob("GATK_FAM1.*"):
                    path.unlink()
                self.check_dnm_blocked(flag, rule)

    def incomplete_markers(self, outputs):
        return [self.work / ".snakemake/incomplete" / urlsafe_b64encode(path.encode()).decode()
                for path in outputs]

    def interrupt_trio_stage(self, stage):
        self.prepare_cached_trio(normalize=True)
        target = self.gather_target if stage == "gather" else self.normalized_target
        fail = self.work / ("fail-" + stage)
        fail.touch()
        result = self.invoke_trio(target, "--forcerun", target)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        fail.unlink()
        outputs = (target, target + ".tbi")
        markers = self.incomplete_markers(outputs)
        self.assertTrue(all(marker.exists() for marker in markers))
        self.assertFalse((self.work / outputs[1]).exists())
        if stage == "gather":
            self.assertFalse((self.work / target).exists())
            self.assertEqual(self.cached_alts(self.normalized_target), ["T", "G"])
        else:
            # A valid compressed VCF containing only the first record.
            self.assertEqual(self.cached_alts(target), ["T"])
        return outputs, markers

    def check_failed_trio_stage(self, stage):
        outputs, markers = self.interrupt_trio_stage(stage)
        archived = self.ref.rename(self.work / "ref.fa.archived")
        self.check_dnm_blocked()
        self.assertTrue(all(marker.exists() for marker in markers))
        archived.rename(self.ref)
        self.run_local_trio(target=self.dnm_target)
        self.assertTrue(all((self.work / path).exists() for path in outputs))
        self.assertFalse(any(marker.exists() for marker in markers))
        self.assertEqual(self.cached_alts(self.dnm_target), ["T", "G"])

    def test_cached_dnm_rejects_interrupted_normalization(self):
        self.check_failed_trio_stage("normalize")

    def test_cached_dnm_rejects_interrupted_gather(self):
        self.check_failed_trio_stage("gather")

    def check_archived_until_gather(self, expected):
        self.ref.unlink()
        normalized = self.work / self.normalized_target
        before = normalized.read_bytes()
        result = self.invoke_trio(self.dnm_target, "--until", self.gather_target)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.cached_alts(self.gather_target), expected)
        self.assertTrue((self.work / (self.gather_target + ".tbi")).exists())
        self.assertEqual(normalized.read_bytes(), before)
        self.assertFalse((self.work / self.dnm_target).exists())
        self.check_dnm_blocked()  # A full DNM run still needs normalization.

    def update_shard_alt(self, path, old, new):
        with gzip.open(self.work / path, "rt") as source:
            records = source.read().replace(f"\tA\t{old}\t", f"\tA\t{new}\t")
        with gzip.open(self.work / path, "wt") as out:
            out.write(records)

    def check_restricted_gatk_normalization(self, *, scatter):
        self.prepare_cached_trio(normalize=True, scatter=scatter)
        self.update_shard_alt(self.gather_target, "T", "C")
        self.check_dnm_blocked("--allowed-rules", "call_dnm_gatk",
                               expected_error="Remove --allowed-rules or include gatk_cgp")
        self.assertEqual(self.cached_alts(self.normalized_target), ["T", "G"])
        self.run_local_trio("--allowed-rules", "call_dnm_gatk", "gatk_cgp", target=self.dnm_target)
        self.assertEqual(self.cached_alts(self.normalized_target), ["C", "G"])
        self.assertEqual(self.cached_alts(self.dnm_target), ["C", "G"])

    def test_gatk_restricted_controller_blocks_stale_normalization(self):
        self.check_restricted_gatk_normalization(scatter=True)

    def test_gatk_restricted_controller_blocks_stale_unsplit_normalization(self):
        self.check_restricted_gatk_normalization(scatter=False)

    def test_gatk_restricted_controller_reuses_current_normalization(self):
        self.prepare_cached_trio(normalize=True, keep_temp=False)
        self.run_local_trio("--allowed-rules", "call_dnm_gatk", target=self.dnm_target)
        self.assertEqual(self.cached_alts(self.dnm_target), ["T", "G"])

    def test_gatk_restricted_controller_requires_stale_gather_refresh(self):
        self.prepare_cached_trio(normalize=True)
        self.update_shard_alt("output/gatk_genotype_gvcf_cpu_chrom/FAM1/chr1.vcf.gz", "T", "C")
        self.check_dnm_blocked("--allowed-rules", "call_dnm_gatk", "gatk_cgp",
                               expected_error="Remove --allowed-rules or include gatk_trio_gather")
        self.assertEqual(self.cached_alts(self.gather_target), ["T", "G"])
        self.assertEqual(self.cached_alts(self.normalized_target), ["T", "G"])
        self.run_local_trio("--allowed-rules", "call_dnm_gatk", "gatk_cgp", "gatk_trio_gather",
                            target=self.dnm_target)
        self.assertEqual(self.cached_alts(self.dnm_target), ["C", "G"])

    def test_gatk_restricted_controller_stops_at_gather_with_reference(self):
        self.prepare_cached_trio(normalize=True)
        self.update_shard_alt("output/gatk_genotype_gvcf_cpu_chrom/FAM1/chr1.vcf.gz", "T", "C")
        result = self.invoke_trio(self.dnm_target, "--until", self.gather_target,
                                  "--allowed-rules", "call_dnm_gatk", "gatk_trio_gather")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.cached_alts(self.gather_target), ["C", "G"])
        self.assertEqual(self.cached_alts(self.normalized_target), ["T", "G"])
        self.assertFalse((self.work / self.dnm_target).exists())

    def check_gatk_restricted_until(self, target, rule, *, by_rule=False, scatter=True):
        self.prepare_cached_trio(normalize=True, scatter=scatter)
        self.update_shard_alt(self.gather_target, "T", "C")

        # The stale normalization and its index must survive an upstream stop.
        def downstream():
            return [(path.read_bytes(), path.stat().st_mtime_ns) for path in self.trio_outputs]

        before = downstream()
        output = self.work / target
        output.unlink(missing_ok=True)  # The checkpoint copy may never have been needed.
        result = self.invoke_trio(self.dnm_target, "--until", rule if by_rule else target,
                                  "--allowed-rules", "call_dnm_gatk", rule)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertGreater(output.stat().st_size, 0)
        self.assertEqual(downstream(), before)
        self.assertFalse((self.work / self.dnm_target).exists())
        return output

    def test_gatk_restricted_until_chromosome_vcf(self):
        shard = self.check_gatk_restricted_until("output/gatk_genotype_gvcf_cpu_chrom/FAM1/chr1.vcf.gz",
                                                "gatk_genotype_gvcf_cpu_chrom")
        self.assertEqual(self.cached_alts(shard), ["T", "G"])
        self.assertEqual(self.cached_alts(self.gather_target), ["C", "G"])

    def test_gatk_restricted_until_interval_bed(self):
        bed = self.check_gatk_restricted_until("output/small_variant_intervals/chr1.bed",
                                              "small_variant_scatter_interval")
        self.assertEqual(bed.read_text().split(), ["chr1", "0", "1000"])

    def test_gatk_restricted_until_scatter_index(self):
        index = self.check_gatk_restricted_until("output/small_variant_intervals/reference.fai",
                                                "small_variant_scatter_index")
        self.assertEqual(index.read_bytes(), Path(str(self.ref) + ".fai").read_bytes())

    def test_gatk_restricted_until_chromosome_rule(self):
        shard = self.check_gatk_restricted_until("output/gatkhc_cpu_chrom/chr1/kid.g.vcf.gz",
                                                "gatkhc_cpu_chrom", by_rule=True)
        self.assertEqual(self.cached_alts(shard), ["T", "G"])

    def test_gatk_restricted_until_genotype_rule_restores_selected_chromosomes(self):
        self.configure_scatter_reference()
        self.config["ref"]["calling_contigs"] = ["chr1", "chr2"]
        self.prepare_cached_trio(normalize=True, keep_temp=False)
        self.update_shard_alt(self.gather_target, "T", "C")
        directory = self.work / "output/gatk_genotype_gvcf_cpu_chrom/FAM1"
        self.assertFalse(list(directory.glob("*.vcf.gz")))
        rule = "gatk_genotype_gvcf_cpu_chrom"
        result = self.invoke_trio(self.dnm_target, "--until", rule,
                                  "--allowed-rules", "call_dnm_gatk", rule)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertCountEqual([p.name for p in directory.glob("*.vcf.gz")], ["chr1.vcf.gz", "chr2.vcf.gz"])
        self.assertEqual(self.cached_alts(self.gather_target), ["C", "G", "C", "G"])
        self.assertEqual(self.cached_alts(self.normalized_target), ["T", "G", "T", "G"])
        self.assertFalse((self.work / self.dnm_target).exists())

    def test_gatk_restricted_until_unsplit_combine(self):
        trio = self.check_gatk_restricted_until("output/gatk_combine_gvcf/FAM1.combine_gvcf.g.vcf.gz",
                                               "gatk_combine_gvcf", scatter=False)
        self.assertEqual(self.cached_alts(trio), ["T", "G"])

    def test_gatk_restricted_until_keeps_downstream_checks(self):
        self.prepare_cached_trio(normalize=True)
        self.update_shard_alt(self.gather_target, "T", "C")
        bed = "output/small_variant_intervals/chr1.bed"
        for extra in ((self.dnm_target,), ("--omit-from", "call_dnm_gatk")):
            with self.subTest(extra=extra):
                self.check_dnm_blocked("--until", bed, *extra, "--allowed-rules", "call_dnm_gatk",
                                       "small_variant_scatter_interval", expected_error="include gatk_cgp")

    def fail_gatk_child(self, child, *, partial=False):
        fail = self.work / "fail-kid"
        fail.write_text("partial" if partial else "early")
        result = self.invoke_trio(child, "--forcerun", child)
        fail.unlink()
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual((self.work / child).exists(), partial)
        markers = self.incomplete_markers((child, child + ".tbi"))
        self.assertTrue(all(p.exists() for p in markers))
        self.assertFalse((self.work / (child + ".tbi")).exists())
        return markers

    def prepare_interrupted_gatk_stop(self, *, partial=False):
        self.prepare_cached_trio(normalize=True)
        child = "output/gatkhc_cpu_chrom/chr1/kid.g.vcf.gz"
        genotype = "output/gatk_genotype_gvcf_cpu_chrom/FAM1/chr1.vcf.gz"
        # The cached combined gVCF will produce C. Retrying the child produces T.
        self.update_shard_alt(child, "T", "C")
        self.run_local_trio()
        self.assertEqual(self.cached_alts(genotype), ["C", "G"])
        markers = self.fail_gatk_child(child, partial=partial)
        return child, genotype, markers

    def check_gatk_stop_retry(self, *, by_rule):
        child, genotype, markers = self.prepare_interrupted_gatk_stop()
        if not by_rule:
            (self.work / genotype).unlink()
        before = (self.work / "invocations").read_text()
        stage = "gatk_genotype_gvcf_cpu_chrom"
        result = self.invoke_trio(self.dnm_target, "--until", stage if by_rule else genotype,
                                  "--allowed-rules", "call_dnm_gatk", stage,
                                  "gatk_combine_gvcf_chrom", "gatkhc_cpu_chrom")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        calls = (self.work / "invocations").read_text()[len(before):].splitlines()
        self.assertEqual([line.split()[0] for line in calls],
                         ["HaplotypeCaller", "CombineGVCFs", "GenotypeGVCFs"])
        self.assertFalse(any(p.exists() for p in markers))
        for path in (child, genotype):
            self.assertEqual(self.cached_alts(path), ["T", "G"])
            self.assertTrue((self.work / (path + ".tbi")).exists())
        for path in (self.gather_target, self.normalized_target):
            self.assertEqual(self.cached_alts(path), ["C", "G"])
        self.assertFalse((self.work / self.dnm_target).exists())

    def test_gatk_stop_retries_child_before_rebuilding_chromosome_file(self):
        self.check_gatk_stop_retry(by_rule=False)

    def test_gatk_stop_retries_child_behind_cached_chromosome_rule(self):
        self.check_gatk_stop_retry(by_rule=True)

    def test_gatk_stop_rejects_interrupted_child_without_retry(self):
        _, genotype, markers = self.prepare_interrupted_gatk_stop()
        self.trio_command.remove("--rerun-incomplete")
        self.check_dnm_blocked("--until", genotype, "--allowed-rules", "call_dnm_gatk",
                               "gatk_genotype_gvcf_cpu_chrom", "gatk_combine_gvcf_chrom",
                               "gatkhc_cpu_chrom", expected_error="--rerun-incomplete")
        self.assertTrue(all(p.exists() for p in markers))

    def test_gatk_stop_rejects_interrupted_child_or_combine_excluded_from_retry(self):
        child, genotype, markers = self.prepare_interrupted_gatk_stop(partial=True)
        # Even a surviving pair of files is unsafe if its producer failed.
        (self.work / (child + ".tbi")).touch()
        for allowed, blocked in (("gatk_combine_gvcf_chrom", "gatkhc_cpu_chrom"),
                                 ("gatkhc_cpu_chrom", "gatk_combine_gvcf_chrom")):
            with self.subTest(blocked=blocked):
                self.check_dnm_blocked("--until", genotype, "--allowed-rules", "call_dnm_gatk",
                                       "gatk_genotype_gvcf_cpu_chrom", allowed, expected_error=blocked)
                self.assertTrue(all(p.exists() for p in markers))

    def test_gatk_stop_requires_source_only_for_a_needed_retry(self):
        child, genotype, markers = self.prepare_interrupted_gatk_stop()
        (self.work / genotype).unlink()
        bam = self.work / "kid.bam"
        archived = bam.rename(self.work / "kid.bam.offline")
        selection = ("--until", genotype)
        restricted = ("--allowed-rules", "call_dnm_gatk", "gatk_genotype_gvcf_cpu_chrom",
                      "gatk_combine_gvcf_chrom", "gatkhc_cpu_chrom")
        for flags in (restricted, ()):
            with self.subTest(restricted=bool(flags)):
                self.check_dnm_blocked(*selection, *flags, expected_error="kid.bam")
                self.assertFalse((self.work / genotype).exists())
                self.assertTrue(all(p.exists() for p in markers))

        # A current parent's gVCF can still be reused without its BAM.
        archived.rename(bam)
        (self.work / "mom.bam").unlink()
        result = self.invoke_trio(self.dnm_target, *selection, *restricted)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.cached_alts(child), ["T", "G"])
        self.assertEqual(self.cached_alts(genotype), ["T", "G"])
        self.assertFalse(any(p.exists() for p in markers))

    def test_gatk_stop_checks_excluded_intermediate_even_with_final_rules_allowed(self):
        self.prepare_cached_trio(normalize=True)
        self.update_shard_alt("output/gatkhc_cpu_chrom/chr1/kid.g.vcf.gz", "T", "C")
        self.check_dnm_blocked("--until", "gatk_genotype_gvcf_cpu_chrom", "--allowed-rules",
                               "call_dnm_gatk", "gatk_cgp", "gatk_trio_gather",
                               "gatk_genotype_gvcf_cpu_chrom", "gatkhc_cpu_chrom",
                               expected_error="gatk_combine_gvcf_chrom")

    def test_gatk_stop_restores_unsplit_compressed_genotype_and_index(self):
        self.prepare_cached_trio(normalize=True, scatter=False)
        self.remove_trio_gather()  # Remove only normalization and its index.
        compressed = self.work / self.gather_target
        compressed.unlink()
        index = self.work / (self.gather_target + ".tbi")
        index.unlink()
        self.assertTrue(compressed.with_suffix("").exists())
        stage = "gatk_genotype_gvcf_cpu"
        result = self.invoke_trio(self.dnm_target, "--until", stage,
                                  "--allowed-rules", "call_dnm_gatk", stage)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.cached_alts(compressed), ["T", "G"])
        self.assertTrue(index.exists())
        self.assertFalse(any(p.exists() for p in self.trio_outputs))
        self.assertFalse((self.work / self.dnm_target).exists())

    def test_gatk_stop_restores_only_missing_index_behind_cached_dnm(self):
        self.configure_scatter_reference()
        self.config["ref"]["calling_contigs"] = ["chr1", "chr2"]
        self.prepare_cached_trio(normalize=True)
        self.run_local_trio(target=self.dnm_target)
        base = self.work / "output/gatk_genotype_gvcf_cpu_chrom/FAM1"
        missing = base / "chr1.vcf.gz.tbi"
        missing.unlink()
        protected = [base / "chr2.vcf.gz", base / "chr2.vcf.gz.tbi",
                     self.work / self.gather_target, *self.trio_outputs, self.work / self.dnm_target]
        before = [p.stat().st_mtime_ns for p in protected]
        stage = "gatk_genotype_gvcf_cpu_chrom"
        for expected in (1, 0):
            calls = (self.work / "invocations").read_text()
            result = self.invoke_trio(self.dnm_target, "--until", stage, "--rerun-triggers", "mtime",
                                      "--allowed-rules", "call_dnm_gatk", stage)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertTrue(missing.exists())
            extra = (self.work / "invocations").read_text()[len(calls):].splitlines()
            self.assertEqual([line.split()[0] for line in extra], ["GenotypeGVCFs"] * expected)
            self.assertEqual([p.stat().st_mtime_ns for p in protected], before)

    def test_gatk_stop_ignores_interruption_on_unselected_chromosome(self):
        self.configure_scatter_reference()
        self.config["ref"]["calling_contigs"] = ["chr1", "chr2"]
        self.prepare_cached_trio(normalize=True)
        child = "output/gatkhc_cpu_chrom/chr2/kid.g.vcf.gz"
        markers = self.fail_gatk_child(child)
        directory = self.work / "output/gatk_genotype_gvcf_cpu_chrom/FAM1"
        untouched = (directory / "chr2.vcf.gz").stat().st_mtime_ns
        target = directory / "chr1.vcf.gz"
        allowed = ("--allowed-rules", "call_dnm_gatk", "gatk_genotype_gvcf_cpu_chrom")
        # Only chr2 needs the missing source. chr1 has a current combined gVCF.
        (self.work / "kid.bam").unlink()
        for flags in (allowed, ()):
            with self.subTest(restricted=bool(flags)):
                target.unlink()
                result = self.invoke_trio(self.dnm_target, "--until", str(target.relative_to(self.work)), *flags)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertEqual(self.cached_alts(target), ["T", "G"])
                self.assertEqual((directory / "chr2.vcf.gz").stat().st_mtime_ns, untouched)
                self.assertTrue(all(p.exists() for p in markers))
        self.check_dnm_blocked("--until", "gatk_genotype_gvcf_cpu_chrom", *allowed,
                               expected_error="Interrupted gatkhc_cpu_chrom")

    def test_gatk_stop_preserves_unrelated_interrupted_normalization(self):
        _, markers = self.interrupt_trio_stage("normalize")
        genotype = "output/gatk_genotype_gvcf_cpu_chrom/FAM1/chr1.vcf.gz"
        (self.work / genotype).unlink()
        result = self.invoke_trio(self.dnm_target, "--until", genotype, "--allowed-rules",
                                  "call_dnm_gatk", "gatk_genotype_gvcf_cpu_chrom")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.cached_alts(genotype), ["T", "G"])
        self.assertEqual(self.cached_alts(self.normalized_target), ["T"])
        self.assertTrue(all(p.exists() for p in markers))
        self.assertFalse((self.work / self.dnm_target).exists())

    def test_gatk_restricted_controller_retries_only_interrupted_normalization(self):
        _, markers = self.interrupt_trio_stage("normalize")
        self.check_dnm_blocked("--allowed-rules", "call_dnm_gatk",
                               expected_error="Interrupted gatk_cgp")
        self.assertTrue(all(marker.exists() for marker in markers))
        self.run_local_trio("--allowed-rules", "call_dnm_gatk", "gatk_cgp", target=self.dnm_target)
        self.assertFalse(any(marker.exists() for marker in markers))
        self.assertEqual(self.cached_alts(self.dnm_target), ["T", "G"])

    def test_archived_until_gather_refreshes_changed_chromosome(self):
        self.prepare_cached_trio(normalize=True)
        self.update_shard_alt("output/gatk_genotype_gvcf_cpu_chrom/FAM1/chr1.vcf.gz", "T", "C")
        self.assertEqual(self.cached_alts(self.gather_target), ["T", "G"])
        self.check_archived_until_gather(["C", "G"])
        self.check_dnm_blocked("--until", self.gather_target, self.dnm_target)

    def test_archived_until_gather_rule_needs_no_normalization(self):
        self.prepare_cached_trio()
        self.ref.unlink()
        result = self.invoke_trio(self.dnm_target, "--until", "gatk_trio_gather")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.cached_alts(self.gather_target), ["T", "G"])
        self.assertFalse((self.work / self.normalized_target).exists())
        self.assertFalse((self.work / self.dnm_target).exists())

    def test_archived_until_gather_preserves_interrupted_normalization(self):
        _, markers = self.interrupt_trio_stage("normalize")
        for suffix in ("", ".tbi"):
            (self.work / (self.gather_target + suffix)).unlink()
        self.check_archived_until_gather(["T", "G"])
        self.assertTrue(all(marker.exists() for marker in markers))

    def prepare_dv_chromosome(self, *, archive=True, record_calls=False):
        configfile, _ = self.prepare_gatk_programs(scatter=True)
        self.config["deepvariant"] = {"backend": "cpu"}
        configfile.write_text(self.yaml.safe_dump(self.config))
        self.prepare_trio_command(configfile, keep_temp=True)
        self.dnm_target = "output/slivar/DV_FAM1.dnm.vcf.gz"
        self.gather_target = "output/glnexus/FAM1.dv_combined.vcf.gz"
        bed = self.work / "output/small_variant_intervals/chr1.bed"
        bed.parent.mkdir(parents=True)
        bed.write_text(self.interval.read_text())
        # Retain the three sample calls and the GLnexus joint chromosome,
        # without ever creating a combined trio VCF.
        paths = [f"output/deepvariant_cpu_chrom/chr1/{sample}.g.vcf.gz" for sample in ("kid", "dad", "mom")]
        paths.append("output/glnexus_dv_chrom/FAM1/chr1.vcf.gz")
        for path in paths:
            (self.work / path).parent.mkdir(parents=True, exist_ok=True)
            with gzip.open(self.work / path, "wt") as out:
                out.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                          "chr1\t10\t.\tA\tC\t99\tPASS\t.\n")
            (self.work / (path + ".tbi")).touch()
        (self.work / "invocations").touch()
        if record_calls:
            result = self.invoke_trio(*paths, "--touch", "--force")
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        if archive:
            self.ref.unlink()

    def test_dv_native_mq60_requires_missing_parent_bam(self):
        self.prepare_dv_chromosome(archive=False, record_calls=True)
        self.check_current_calls_without_mother_bam()
        self.config["deepvariant"].update(mq60_only=True, mq60_mode="native")
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        self.check_dnm_blocked("--dry-run", expected_error="mom.bam")

    def test_dv_restricted_gather_rejects_pre_native_joint_calls(self):
        self.prepare_dv_chromosome(archive=False, record_calls=True)
        allowed = ("--allowed-rules", "call_dnm_dv", "deepvariant_trio_gather")
        # With the original settings the controller can safely gather the
        # chromosome. After a change it must also be allowed to refresh GLnexus.
        self.config["deepvariant"].update(mq60_only=True, mq60_mode="native")
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        self.check_dnm_blocked("--dry-run", *allowed, expected_error="Remove --allowed-rules")
        self.config["deepvariant"]["mq60_only"] = False
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        self.run_local_trio(*allowed, target=self.dnm_target)
        self.assertEqual(self.cached_alts(self.dnm_target), ["C"])

    def test_archived_dv_dnm_gathers_complete_chromosomes(self):
        self.prepare_dv_chromosome()
        self.run_local_trio(target=self.dnm_target)
        self.assertEqual(self.cached_alts(self.gather_target), ["C"])
        self.assertTrue((self.work / (self.gather_target + ".tbi")).exists())
        self.assertEqual(self.cached_alts(self.dnm_target), ["C"])

    def test_archived_dv_dnm_refreshes_updated_joint_chromosome(self):
        self.prepare_dv_chromosome()
        self.run_local_trio(target=self.gather_target)
        self.update_shard_alt("output/glnexus_dv_chrom/FAM1/chr1.vcf.gz", "C", "G")
        self.run_local_trio(target=self.dnm_target)
        self.assertEqual(self.cached_alts(self.gather_target), ["G"])
        self.assertEqual(self.cached_alts(self.dnm_target), ["G"])

    def check_restricted_stale_gather(self, *, archive):
        self.prepare_dv_chromosome(archive=archive)
        self.run_local_trio(target=self.gather_target)
        self.update_shard_alt("output/glnexus_dv_chrom/FAM1/chr1.vcf.gz", "C", "G")
        # The validation plan sees the pending gather, but the controller
        # cannot run it. Never let slivar consume the old C allele.
        self.check_dnm_blocked("--allowed-rules", "call_dnm_dv",
                               expected_error="Remove --allowed-rules or include deepvariant_trio_gather")
        self.assertEqual(self.cached_alts(self.gather_target), ["C"])

    def test_archived_dv_restricted_controller_blocks_stale_gather(self):
        self.check_restricted_stale_gather(archive=True)

    def test_dv_restricted_controller_blocks_stale_gather_with_reference(self):
        self.check_restricted_stale_gather(archive=False)

    def test_archived_dv_restricted_controller_reuses_current_gather(self):
        self.prepare_dv_chromosome()
        self.run_local_trio(target=self.gather_target)
        self.run_local_trio("--allowed-rules", "call_dnm_dv", target=self.dnm_target)
        self.assertEqual(self.cached_alts(self.dnm_target), ["C"])

    def test_archived_dv_restricted_controller_can_refresh_gather(self):
        self.prepare_dv_chromosome()
        self.run_local_trio(target=self.gather_target)
        self.update_shard_alt("output/glnexus_dv_chrom/FAM1/chr1.vcf.gz", "C", "G")
        self.run_local_trio("--allowed-rules", "call_dnm_dv", "deepvariant_trio_gather",
                            target=self.dnm_target)
        self.assertEqual(self.cached_alts(self.gather_target), ["G"])
        self.assertEqual(self.cached_alts(self.dnm_target), ["G"])

    def test_archived_dv_dnm_rejects_selected_or_interrupted_gather(self):
        self.prepare_dv_chromosome()
        for flag in ("--omit-from", "--forcerun"):
            self.check_dnm_blocked(flag, "deepvariant_trio_gather")
        fail = self.work / "fail-gather"
        fail.touch()
        result = self.invoke_trio(self.gather_target)
        self.assertNotEqual(result.returncode, 0)
        fail.unlink()
        markers = self.incomplete_markers((self.gather_target, self.gather_target + ".tbi"))
        self.assertTrue(all(marker.exists() for marker in markers))
        self.check_dnm_blocked()
        self.check_dnm_blocked("--allowed-rules", "call_dnm_dv",
                               expected_error="Interrupted deepvariant_trio_gather")
        self.assertTrue(all(marker.exists() for marker in markers))

    def test_gatk_mtime_refreshes_changed_native_calls(self):
        self.prepare_cached_trio(normalize=True, keep_temp=False)
        self.config["gatk_hc"].update(mq60_only=True, mq60_mode="native")
        configfile = self.work / "config.yaml"
        configfile.write_text(self.yaml.safe_dump(self.config))
        # Make sure these are real rebuilds and the next run is a no-op.
        before = (self.work / "invocations").read_text()
        self.run_local_trio("--rerun-triggers", "mtime", target=self.dnm_target)
        after = (self.work / "invocations").read_text()
        calls = after[len(before):]
        self.assertEqual(calls.count("HaplotypeCaller"), 3, calls)
        self.assertEqual(calls.count("CombineGVCFs"), 1, calls)
        self.run_local_trio("--rerun-triggers", "mtime", target=self.dnm_target)
        self.assertEqual((self.work / "invocations").read_text(), after)

    def test_unsplit_gatk_mtime_rechecks_bam_selection(self):
        self.prepare_cached_trio(normalize=True, scatter=False)
        self.config["gatk_hc"].update(mq60_only=True, mq60_mode="bam")
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        result = self.invoke_trio(self.dnm_target, "--dry-run", "--rerun-triggers", "mtime")
        log = result.stdout + result.stderr
        self.assertEqual(result.returncode, 0, log)
        self.assertEqual(log.count("rule small_variant_mq60_bam:"), 3, log)
        self.assertEqual(log.count("rule gatkhc_cpu:"), 3, log)

    def test_dv_mtime_rechecks_native_settings_even_with_restricted_gather(self):
        self.prepare_dv_chromosome(archive=False, record_calls=True)
        self.config["deepvariant"].update(mq60_only=True, mq60_mode="native")
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        args = ("--dry-run", "--rerun-triggers", "mtime")
        result = self.invoke_trio(self.dnm_target, *args)
        log = result.stdout + result.stderr
        self.assertEqual(result.returncode, 0, log)
        self.assertEqual(log.count("rule deepvariant_cpu_chrom:"), 3, log)
        self.assertIn("rule glnexus_dv_chrom:", log)
        self.check_dnm_blocked(*args, "--allowed-rules", "call_dnm_dv", "deepvariant_trio_gather",
                               expected_error="Remove --allowed-rules")

    def test_dv_mtime_checks_only_selected_chromosome_jobs(self):
        self.prepare_dv_chromosome(archive=False, record_calls=True)
        self.config["deepvariant"].update(mq60_only=True, mq60_mode="native")
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        (self.work / "mom.bam").unlink()
        args = ("--dry-run", "--rerun-triggers", "mtime")
        shard = "output/deepvariant_cpu_chrom/chr1/kid.g.vcf.gz"
        result = self.invoke_trio(self.dnm_target, *args, "--until", shard)
        log = result.stdout + result.stderr
        self.assertEqual(result.returncode, 0, log)
        self.assertEqual(log.count("rule deepvariant_cpu_chrom:"), 1, log)
        self.assertNotIn("rule glnexus_dv_chrom:", log)
        self.check_dnm_blocked(*args, expected_error="mom.bam")

    def test_archived_trio_rejects_changed_native_mq60_with_same_bam(self):
        self.prepare_cached_trio()
        self.ref.unlink()
        calls = (self.work / "invocations").read_text()
        # Both runs use the same source alignment. Only the caller arguments change.
        self.config["gatk_hc"].update(mq60_only=True, mq60_mode="native")
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        self.run_local_trio(expect_success=False)
        self.run_local_trio("--rerun-triggers", "mtime", expect_success=False)
        self.assertEqual((self.work / "invocations").read_text(), calls)

    def test_archived_trio_rejects_changed_mq60_inputs(self):
        self.prepare_cached_trio()
        self.ref.unlink()
        # Unchanged upstream calls must still be reusable without the FASTA.
        calls = (self.work / "invocations").read_text()
        self.run_local_trio()
        self.assertEqual((self.work / "invocations").read_text(), calls)

        self.remove_trio_gather()
        self.config["gatk_hc"]["mq60_only"] = True
        (self.work / "config.yaml").write_text(self.yaml.safe_dump(self.config))
        self.run_local_trio(expect_success=False)
        self.run_local_trio("--rerun-triggers", "mtime", expect_success=False)

    def test_archived_trio_cannot_ignore_upstream_caller_selection(self):
        self.prepare_cached_trio()
        self.ref.unlink()
        for flag in ("--forcerun", "--omit-from"):
            with self.subTest(flag=flag):
                self.remove_trio_gather()
                self.run_local_trio(flag, "gatkhc_cpu_chrom", expect_success=False)

    def check_interrupted_sample(self, *, partial):
        self.prepare_cached_trio()
        # Fail a sample overwrite after a successful trio run. The genotype
        # shard itself still looks complete and has no incomplete marker.
        shard = "output/gatkhc_cpu_chrom/chr1/kid.g.vcf.gz"
        markers = self.fail_gatk_child(shard, partial=partial)
        outputs = (shard, shard + ".tbi")
        self.assertTrue((self.work / "output/gatk_genotype_gvcf_cpu_chrom/FAM1/chr1.vcf.gz").exists())
        archived = self.ref.rename(self.work / "ref.fa.archived")
        self.run_local_trio(expect_success=False)
        self.assertTrue(all(marker.exists() for marker in markers))
        archived.rename(self.ref)
        self.run_local_trio()
        self.assertTrue(all((self.work / path).exists() for path in outputs))
        self.assertFalse(any(marker.exists() for marker in markers))

    def test_archived_trio_rejects_interrupted_sample_behind_cached_genotypes(self):
        self.check_interrupted_sample(partial=True)

    def test_archived_trio_rejects_failure_before_either_sample_output(self):
        self.check_interrupted_sample(partial=False)

    def test_scattered_gatk_workers_execute_each_stage_once(self):
        self.run_gatk_workers(scatter=True)

    def test_scattered_gatk_workers_create_missing_index_once(self):
        self.run_gatk_workers(scatter=True, create_index=True)

    def test_unsplit_gatk_workers_execute_each_stage_once(self):
        self.run_gatk_workers(scatter=False)

    def test_whole_reference_scatter_applies_only_to_cpu_caller(self):
        self.configure_scatter_reference()
        self.config["deepvariant"] = {"backend": "cpu"}
        targets = ("output/deepvariant_pb/kid.deepvariant.g.vcf.gz.tbi",
                   "output/gatkhc_pb/kid.gatk.g.vcf.gz.tbi")
        _, output = self.dryrun(targets)
        self.assertEqual(output.count("rule deepvariant_cpu_chrom:"), 3)
        self.assertIn("rule deepvariant_cpu_gather:", output)
        for chrom in ("chr2", "chr1", "chr3"):
            self.assertRegex(output, rf"--regions[= ]\S*/{chrom}\.bed\b")
        self.assertIn("rule gatkhc_pb:", output)
        self.assertNotIn("rule gatkhc_cpu_chrom:", output)
        self.assertNotIn("rule small_variant_mq60_bam:", output)

    def test_scattered_child_strand_filter_gathers_only_the_child_hc_gvcf(self):
        self.configure_scatter_reference()
        self.config["gatk_hc"] = {"backend": "cpu"}
        self.config["call_dnm"]["hc"] = {"child_strand_bias": {}}
        _, output = self.dryrun(("output/dnm_vcf/FAM1.dnm.vcf.gz",))
        self.assertEqual(output.count("rule gatkhc_cpu_gather:"), 1)
        self.assertIn("--gvcf output/gatkhc_pb/kid.gatk.g.vcf.gz --child kid", output)
        self.assertIn("rule gatk_trio_gather:", output)

    def test_chromosome_scatter_rejects_unknown_contig(self):
        self.configure_scatter_reference()
        self.config["ref"]["calling_contigs"] = ["chr8"]
        self.config["gatk_hc"] = {"backend": "cpu"}
        result, output = self.dryrun(("output/gatkhc_pb/kid.gatk.g.vcf.gz",), expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertRegex(output, r"ref\.calling_contigs entries absent from .*: chr8")

    def test_chromosome_scoped_primary_and_structural_callers(self):
        self.config["ref"]["calling_contigs"] = ["chr1"]
        cram = self.work / "kid.cram"
        cram.touch()
        self.manifest.write_text(self.manifest.read_text().replace(str(self.work / "kid.bam"), str(cram)))
        self.config["dnSV"] = {"enable": True, "exclude_bed": str(self.exclude),
                               "GraphTyper2+smoove": {"enable": True}, "Manta": {"enable": True}}
        _, output = self.dryrun()
        self.assertGreaterEqual(output.count("-L chr1"), 6)
        self.assertGreaterEqual(output.count("--region chr1"), 4)
        self.assertIn("svimmer output/trio_manta_list/FAM1.manta_vcf.lst chr1 --ids", output)
        self.assertIn("--force_use_input_ref_for_cram_reading", output)
        self.assertIn(" ::: chr1", output)
        self.assertIn("for chrom in chr1;", output)
        self.assertNotIn(" ::: chr1 chr2", output)

    def test_child_strand_rule_uses_ped_child_and_optional_cutoffs(self):
        self.config["call_dnm"]["hc"] = {"child_strand_bias": {"max_sor": 2.5, "min_alt_per_strand": 1}}
        _, output = self.dryrun(targets=("output/dnm_vcf/FAM1.dnm.vcf.gz",))
        for rule in ("gatk_dnm_strand_candidates", "call_dnm_gatk"):
            self.assertRegex(output, rf"rule {rule}:\n\s+input: [^\n]*chromosome_coverage/parental_sex\.pass")
        self.assertIn("--gvcf output/gatkhc_pb/kid.gatk.g.vcf.gz --child kid", output)
        self.assertIn("INFO/CHILD_SOR", output)
        self.assertIn("INFO/CHILD_ALT_STRAND_MIN", output)
        self.assertIn("FORMAT/SB --pair-logic exact -a output/slivar/GATK_FAM1.dnm.vcf.gz", output)

    def calibration_archive(self):
        archived = self.work / "archived"
        for name in ("glnexus/FAM1.dv_combined.vcf.gz", "gatk_cgp/FAM1.cgp_norm.vcf.gz",
                     "gatk_genotype_gvcf_pb/FAM1.genotype_gvcf.g.vcf.gz", "slivar/DV_FAM1.dnm.vcf.gz",
                     "slivar/GATK_FAM1.dnm.vcf.gz", "GATK_DV/D_and_G.FAM1.dnm.vcf.gz"):
            path = archived / name
            path.parent.mkdir(exist_ok=True, parents=True)
            path.touch()
            if name.startswith(("glnexus/", "gatk_cgp/")):
                Path(str(path) + ".tbi").touch()
        review = self.work / "reviewed sites.tsv"
        review.write_text("family_id\tchild_id\tchrom\tpos_1based\tref\talt\tlabel\n"
                          "FAM1\tkid\tchr1\t105\tA\tC\tuncertain\n")
        self.config["calibration"] = {"enable": True, "reviews": str(review), "tp": None, "fp": "",
                                      "source_dir": str(archived), "reference_build": "toy"}
        return archived

    def test_calibrate_an_archived_run_without_scheduling_callers(self):
        archived = self.calibration_archive()
        _, output = self.dryrun(targets=("calibrate_small_variants",))
        self.assertIn("rule calibrate_small_variants:", output)
        self.assertIn("--reviews", output)
        self.assertNotIn("--auto-search", output)
        self.assertNotIn("rule call_dnm_dv:", output)
        self.assertNotIn("rule gatkhc_pb:", output)
        # Even if a producer has new parameters, a co-located complete archive
        # must not be re-created as part of the calibration audit.
        self.config["output_dir"] = str(archived)
        del self.config["calibration"]["source_dir"]
        _, output = self.dryrun(targets=("calibrate_small_variants",), extra_args=("--forcerun", "call_dnm_dv", "--"))
        self.assertIn("rule calibrate_small_variants:", output)
        self.assertNotIn("rule call_dnm_dv:", output)

    def test_calibration_waits_for_regenerated_calls_in_combined_runs(self):
        archived = self.calibration_archive()
        self.config["output_dir"] = str(archived)
        del self.config["calibration"]["source_dir"]
        # Make the original decision files older than the callable interval.
        for path in (archived / "slivar").glob("*.vcf.gz"):
            os.utime(path, (100, 100))
        for targets in (("all",), ("calibrate_small_variants", str(archived / "dnm_vcf/FAM1.dnm.vcf.gz"))):
            with self.subTest(targets=targets):
                _, output = self.dryrun(targets=targets)
                self.assertIn("rule call_dnm_dv:", output)
                self.assertIn("rule call_dnm_gatk:", output)
                job = output.split("rule calibrate_small_variants:", 1)[1].splitlines()
                sources = next(line for line in job if line.strip().startswith("input:"))
                for name in ("slivar/DV_FAM1.dnm.vcf.gz", "slivar/GATK_FAM1.dnm.vcf.gz",
                             "GATK_DV/D_and_G.FAM1.dnm.vcf.gz"):
                    self.assertIn(str(archived / name), sources)

    def test_manifest_uses_each_archive_and_pedigree(self):
        # FAM2 exists only in the second archived run, outside the controller PED directory.
        runs = self.work / "run manifests"
        runs.mkdir()
        reviews = []
        cutoffs = self.yaml.safe_load((REPO / "config/config.yaml").read_text())["call_dnm"]
        for run_id, family in (("first", "FAM1"), ("second", "FAM2")):
            workdir = runs / run_id
            workdir.mkdir()
            (workdir / "peds").mkdir()
            (workdir / "peds" / (family + ".ped")).write_text(
                (self.ped / "FAM1.ped").read_text().replace("FAM1", family))
            for name in (f"glnexus/{family}.dv_combined.vcf.gz", f"gatk_cgp/{family}.cgp_norm.vcf.gz",
                         f"gatk_genotype_gvcf_pb/{family}.genotype_gvcf.g.vcf.gz", f"slivar/DV_{family}.dnm.vcf.gz",
                         f"slivar/GATK_{family}.dnm.vcf.gz", f"GATK_DV/D_and_G.{family}.dnm.vcf.gz"):
                path = workdir / "out" / name
                path.parent.mkdir(exist_ok=True, parents=True)
                path.touch()
                if name.startswith(("glnexus/", "gatk_cgp/")):
                    Path(str(path) + ".tbi").touch()
            (workdir / "dataset.yaml").write_text(self.yaml.safe_dump({
                "output_dir": "out", "ped_dir": "peds", "ref": {"build": "toy", "sequence": str(self.ref)},
                "call_dnm": dict(cutoffs, interval=str(self.interval)),
            }))
            review = workdir / "sites.tsv"
            review.write_text("family_id\tchild_id\tchrom\tpos_1based\tref\talt\tlabel\n"
                              f"{family}\tkid\tchr1\t105\tA\tC\tTP\n")
            reviews.append(str(review))
        manifest = runs / "runs.tsv"
        manifest.write_text("run_id\tconfig\nfirst\tfirst/dataset.yaml\nsecond\tsecond/dataset.yaml\n")
        self.config["calibration"] = {"enable": True, "run_manifest": str(manifest), "reviews": reviews,
                                      "auto_search": True, "heldout_families": ["FAM2"],
                                      "max_fp_retention": [0.40, 0.30], "fp_ceiling_only": True}
        _, output = self.dryrun(targets=("calibrate_small_variants",))
        self.assertIn("--run-manifest", output)
        self.assertIn("--auto-search", output)
        self.assertIn("--heldout-family FAM2", output)
        self.assertIn("--max-fp-retention 0.4 0.3", output)
        self.assertIn("--fp-ceiling-only", output)
        self.assertNotIn("--profiles", output)
        self.assertIn(str(runs / "second" / "out" / "glnexus" / "FAM2.dv_combined.vcf.gz"), output)
        self.assertIn(str(runs / "first" / "dataset.yaml"), output)
        self.assertNotIn("--settings-json", output)
        self.assertNotIn("rule call_dnm_dv:", output)
        # A rerun must not let Snakemake replace a directory containing the reviews.
        nested = self.work / "output/calibration/sites.tsv"
        nested.parent.mkdir(parents=True)
        nested.write_text(Path(reviews[0]).read_text())
        self.config["calibration"]["reviews"] = [str(nested), reviews[1]]
        result, output = self.dryrun(targets=("calibrate_small_variants",), expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("inside the calibration output directory", output)

        # Each trio sheet and the mapping file are tracked inputs. Referenced sheets
        # inside the replaceable calibration results directory must also be rejected.
        mapping = runs / "trios.tsv"
        sheet_header = "chr\tpos\tref\talt\tIGV_result\tRemark\tSource\n"
        rows = ["run_id\tfamily_id\tchild_id\treview_tsv\n"]
        for run_id, family in (("first", "FAM1"), ("second", "FAM2")):
            sheet = runs / run_id / "IGV review.tsv"
            sheet.write_text(sheet_header + "chr1\t105\tA\tC\tTRUE\tReviewed\t.\n")
            rows.append(f"{run_id}\t{family}\tkid\t{sheet.relative_to(runs)}\n")
        mapping.write_text("".join(rows))
        del self.config["calibration"]["reviews"]
        self.config["calibration"]["trio_reviews"] = str(mapping)
        _, output = self.dryrun(targets=("calibrate_small_variants",))
        self.assertIn("--trio-reviews", output)
        self.assertIn(str(mapping), output)
        self.assertIn(str(sheet), output)
        self.assertNotIn("rule call_dnm_dv:", output)

        nested.write_text(sheet.read_text())
        rows[-1] = f"second\tFAM2\tkid\t{nested}\n"
        mapping.write_text("".join(rows))
        _, output = self.dryrun(targets=("calibrate_small_variants",), expect_success=False)
        self.assertIn("inside the calibration output directory", output)

        # A single manifest can take the family and child from explicitly named
        # PEDs. The run configs need no ped_dir, and the PED names need no pattern.
        del self.config["calibration"]["run_manifest"]
        rows = ["ped\treview_tsv\tconfig\n"]
        for run_id, family in (("first", "FAM1"), ("second", "FAM2")):
            workdir = runs / run_id
            ped = workdir / "reviewed trio.ped"
            (workdir / "peds" / f"{family}.ped").rename(ped)
            dataset = workdir / "dataset.yaml"
            cfg = self.yaml.safe_load(dataset.read_text())
            del cfg["ped_dir"]
            dataset.write_text(self.yaml.safe_dump(cfg))
            rows.append(f"{run_id}/reviewed trio.ped\t{run_id}/IGV review.tsv\t{run_id}/dataset.yaml\n")
        mapping.write_text("".join(rows))
        _, output = self.dryrun(targets=("calibrate_small_variants",))
        self.assertIn("--trio-reviews", output)
        self.assertNotIn("--run-manifest", output)
        self.assertNotIn("--settings-json", output)
        for run_id, family in (("first", "FAM1"), ("second", "FAM2")):
            for relative in ("reviewed trio.ped", "IGV review.tsv", "dataset.yaml",
                             f"out/glnexus/{family}.dv_combined.vcf.gz"):
                self.assertIn(str(runs / run_id / relative), output)

        nested_ped = nested.parent / "family.ped"
        ped.rename(nested_ped)
        rows[-1] = rows[-1].replace("second/reviewed trio.ped", str(nested_ped))
        mapping.write_text("".join(rows))
        _, output = self.dryrun(targets=("calibrate_small_variants",), expect_success=False)
        self.assertIn("inside the calibration output directory", output)

    def test_analysis_directory_uses_shipped_baseline_and_archived_inputs(self):
        analysis = self.work / "analysis one"
        ped = analysis / "peds" / "original.ped"
        ped.parent.mkdir(parents=True)
        ped.write_text((self.ped / "FAM1.ped").read_text())
        baseline = (REPO / "config/config.yaml").resolve()
        defaults = self.yaml.safe_load(baseline.read_text())
        ref = analysis / defaults["ref"]["sequence"]
        interval = analysis / defaults["call_dnm"]["interval"]
        for path in (ref, Path(str(ref) + ".fai"), interval):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()
        archive = analysis / "output"
        for name in ("glnexus/FAM1.dv_combined.vcf.gz", "gatk_cgp/FAM1.cgp_norm.vcf.gz",
                     "gatk_genotype_gvcf_pb/FAM1.genotype_gvcf.g.vcf.gz", "slivar/DV_FAM1.dnm.vcf.gz",
                     "slivar/GATK_FAM1.dnm.vcf.gz", "GATK_DV/D_and_G.FAM1.dnm.vcf.gz"):
            path = archive / name
            path.parent.mkdir(exist_ok=True, parents=True)
            path.touch()
            if name.startswith(("glnexus/", "gatk_cgp/")):
                Path(str(path) + ".tbi").touch()
        sheet = self.work / "IGV review.tsv"
        sheet.write_text("chr\tpos\tref\talt\tIGV_result\tRemark\tSource\nchr1\t10\tA\tC\tTRUE\tReviewed\tDV\n")
        manifest = self.work / "trios.tsv"
        manifest.write_text(f"analysis_dir\treview_tsv\n{analysis.name}\t{sheet.name}\n")
        self.config["calibration"] = {"enable": True, "trio_reviews": str(manifest)}
        _, output = self.dryrun(targets=("calibrate_small_variants",))
        inputs = next(line for line in output.splitlines() if line.lstrip().startswith("input:"))
        for path in (baseline, ped, sheet, manifest, ref, interval, archive / "glnexus/FAM1.dv_combined.vcf.gz"):
            self.assertIn(str(path), inputs)
        self.assertIn(f"--default-config {baseline}", output)
        self.assertNotIn("rule call_dnm_dv:", output)
        self.assertNotIn("rule call_dnm_gatk:", output)

        # Only the external reference directory contains these files for the second dry run.
        shared = self.work / "central-ref"
        shared.mkdir()
        original_inputs = (ref, Path(str(ref) + ".fai"), interval)
        for path in original_inputs:
            path.rename(shared / path.name)
        self.config["calibration"]["ref_dir"] = shared.name
        _, output = self.dryrun(targets=("calibrate_small_variants",))
        inputs = next(line for line in output.splitlines() if line.lstrip().startswith("input:"))
        for path in original_inputs:
            self.assertIn(str(shared / path.name), inputs)
            self.assertNotIn(str(path), inputs)
        self.assertIn(f"--ref-dir {shared}", output)
        self.assertNotIn("rule call_dnm_dv:", output)
        self.assertNotIn("rule call_dnm_gatk:", output)

    def test_calibration_rejects_invalid_search_settings(self):
        for options, message in (
            ({"auto_search": "true"}, "calibration.auto_search must be true or false"),
            ({"auto_search": True, "profiles": "profiles.yaml", "heldout_families": ["FAM2"]},
             "Set only one of calibration.auto_search and calibration.profiles"),
            ({"auto_search": True}, "calibration.auto_search requires calibration.heldout_families"),
            ({"max_fp_retention": [0.3]}, "calibration.max_fp_retention requires calibration.auto_search"),
            ({"fp_ceiling_only": True}, "calibration.fp_ceiling_only requires calibration.max_fp_retention"),
        ):
            with self.subTest(options=options):
                self.config["calibration"] = {"enable": True, "reviews": "reviews.tsv", **options}
                result, output = self.dryrun(targets=("calibrate_small_variants",), expect_success=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, output)

    def test_calibration_sites_get_their_own_jigv_report(self):
        review = self.work / "FAM1.review.vcf"
        review.touch()
        self.config["JIGV"] = {"enable": True, "review_sites_template": str(self.work / "{fam}.review.vcf")}
        _, output = self.dryrun(targets=("output/calibration_JIGV/FAM1.html",))
        self.assertIn("rule call_calibration_JIGV:", output)
        self.assertIn(str(review), output)
        self.assertNotIn("rule merge_DV_GATK:", output)

    def test_default_target_remains_all_without_multiqc(self):
        _, output = self.dryrun()
        self.assertIn("rule all:", output)
        self.assertIn("output/dnm_vcf_summary/DNM_summary.txt", output)
        self.assertNotIn("rule multiqc:", output)

    def test_gatk_without_hard_filter_renders_the_input_gvcf(self):
        self.config["gatk_hc"] = {"gatk_hard_filter": {"enable": False}}
        _, output = self.dryrun()
        self.assertIn("rule gatk_cgp:", output)
        self.assertIn("output/gatk_genotype_gvcf_pb/FAM1.genotype_gvcf.g.vcf.gz | bcftools view", output)
        self.assertNotIn("bcftools filter -i 'QD", output)

    def test_all_new_modules_build_into_the_full_dag(self):
        self.config["rufus"] = {"enable": True, "threads": 2}
        self.config["igv_reports"] = {"enable": True, "source": "rufus"}
        self.config["bam_qc"].update({"telomerecat": {"enable": True, "threads": 2}, "bam2bam": {"enable": True, "threads": 2}})
        _, output = self.dryrun()
        for name in ("all", "run_rufus", "rufus_summary", "telomerecat", "bam2bam", "igv_reports_dnsv", "dnm_vcf_summary"):
            self.assertIn("rule " + name + ":", output)
        self.assertIn("output/rufus/FAM1.rufus.vcf", output)
        self.assertNotIn("--in-bam output/bam2bam", output)

    def test_igv_sources_connect_to_their_callers(self):
        for source, caller, vcf in (
            ("joint", "joint_dnSV", "output/joint_dnSV/FAM1.dnSV.vcf"),
            ("manta", "dnSV_manta", "output/dnSV_manta/FAM1.dnSV.manta.vcf"),
            ("rufus", "run_rufus", "output/rufus/FAM1.rufus.vcf"),
        ):
            with self.subTest(source=source):
                self.config["igv_reports"] = {"enable": True, "source": source}
                self.config["rufus"] = {"enable": source == "rufus"}
                self.config["dnSV"] = {"enable": source != "rufus", "exclude_bed": str(self.exclude),
                    "GraphTyper2+smoove": {"enable": source == "joint"}, "Manta": {"enable": source == "manta"}}
                _, output = self.dryrun()
                self.assertIn("rule " + caller + ":", output)
                self.assertIn("rule igv_reports_dnsv:", output)
                self.assertIn("--vcf " + vcf, output)

    def set_fastq_manifest(self, invalid_lane=False):
        self.config["fastq_input"]["enable"] = True
        self.config["pepschema"] = str(REPO / "workflow" / "schemas" / "rerf_fastq_schema.yaml")
        with self.manifest.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["sample_name", "SAMPLE_ID", "FLOWCELL", "LANE", "INDEX", "R1", "R2"])
            for sample in ("dad", "mom", "kid"):
                lanes = range(1, 10 if invalid_lane else 9) if sample == "dad" else (1,)
                for lane in lanes:
                    reads = []
                    for read in (1, 2):
                        path = self.work / f"{sample}_FC1_L{lane}.R{read}.fastq.gz"
                        path.touch()
                        reads.append(str(path))
                    writer.writerow([f"{sample}_FC1_L{lane}", sample, "FC1", lane, "IDX001", *reads])
        self.write_pep()

    def test_fastq_mode_accepts_all_eight_lanes(self):
        self.set_fastq_manifest()
        _, output = self.dryrun()
        self.assertIn("rule fq2bam:", output)
        self.assertIn("dad_FC1_L8", output)
        self.assertIn("rule dnm_vcf_summary:", output)
        self.assertIn("--num-gpus 1 --low-memory", output)

    def test_fastq_schema_rejects_lane_nine(self):
        self.set_fastq_manifest(invalid_lane=True)
        result, output = self.dryrun(expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("EidoValidationError", output)
        self.assertIn("Validation unsuccessful", output)

    def test_null_top_level_exclusion_keeps_the_legacy_path(self):
        self.config["dnSV"] = {"enable": True, "exclude_bed": None,
            "GraphTyper2+smoove": {"enable": True, "exclude_bed": str(self.exclude)}, "Manta": {"enable": False}}
        _, output = self.dryrun()
        self.assertIn("rule smoove:", output)
        self.assertIn("--exclude " + str(self.exclude), output)

    def configure_container_only(self):
        self.config["runtime"] = {"container_only": True, "args": ["--cleanenv"]}
        self.config["parabricks"] = {"singularity_cmd": "apptainer exec --cleanenv --nv /images/parabricks.sif"}
        self.config["containers"] = {name: "/images/" + name + ".sif" for name in (
            "utility", "bcftools", "tabix", "glnexus", "gatk4", "slivar", "graphtyper",
            "vcflib", "survivor", "trtools", "csvtk", "whatshap", "rufus", "igv-reports",
            "samtools", "picard", "telomerecat", "hipstr", "manta", "manta_joint",
            "svimmer", "smoove", "monstr", "jigv", "multiqc")}
        self.prepare_profile_runtime()
        return ("--use-singularity", "--singularity-args", " --cleanenv")

    def test_container_only_covers_every_enabled_bam_branch(self):
        args = self.configure_container_only()
        self.config["bam_input"] = {"reset_RG": True}
        self.config["containers"]["bwa"] = "/images/bwa.sif"
        self.config["rufus"] = {"enable": True, "executable": "/opt/rufus/runRufus.sh"}
        self.config["igv_reports"] = {"enable": True, "source": "joint"}
        self.config["phasing"] = {"enable": True}
        self.config["JIGV"] = {"enable": True}
        self.config["dnSV"] = {"enable": True, "exclude_bed": str(self.exclude),
                                "GraphTyper2+smoove": {"enable": True}, "Manta": {"enable": True}}
        panel = self.work / "str_panel.bed"
        panel.write_text("chr1\t10\t20\t2\t5\n")
        self.config["dnSTR"] = {"enable": True, "split_n": 2, "dup_reg": str(self.exclude),
                               "hipstr": {"enable": True, "ref_panel": str(panel)}}
        for feature in ("flagstat", "collectwgsmetrics", "collectmultiplemetrics", "telomerecat", "bam2bam"):
            self.config["bam_qc"][feature] = {"enable": True}
        self.config["multiqc"] = {"enable": True, "output_dir": "multiqc"}
        _, output = self.dryrun(extra_args=args)
        for name in ("run_rufus", "igv_reports_dnsv", "graphtyper", "dnSV_manta", "hipstr",
                     "dumpstr_call", "monstr", "call_JIGV", "scatter_dnms", "replace_rg", "multiqc"):
            self.assertIn(name, output)
        self.assertIn("apptainer exec --cleanenv /images/tabix.sif bgzip", output)
        self.assertIn("python3", output)
        self.assertIn("parallel --jobs 1 'graphtyper", output)
        self.assertNotIn("Creating conda environment", output)

    def test_container_only_fastq_uses_explicit_tools_without_wrappers(self):
        args = self.configure_container_only()
        self.set_fastq_manifest()
        self.config["fastq_input"]["fastqc"]["enable"] = True
        self.config["containers"].update({name: "/images/" + name + ".sif" for name in ("bwa", "fastp", "fastqc")})
        Path(str(self.ref) + ".bwt").unlink()
        _, output = self.dryrun(extra_args=args)
        self.assertIn("bwa index", output)
        self.assertIn("fastqc --quiet --threads", output)
        self.assertIn("pbrun fq2bam", output)
        self.assertNotIn("Creating conda environment", output)

    def test_container_only_fails_before_execution_when_tool_image_is_missing(self):
        args = self.configure_container_only()
        del self.config["containers"]["glnexus"]
        result, output = self.dryrun(extra_args=args, expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("requires containers.glnexus", output)

    def test_container_profile_rejects_legacy_native_fallback(self):
        self.config["parabricks"] = {"singularity_cmd": "apptainer exec --cleanenv --nv /images/parabricks.sif"}
        self.prepare_profile_runtime()
        profile = REPO / "workflow" / "profiles" / "biowulf-container"
        result, output = self.dryrun(extra_args=("--profile", str(profile)), expect_success=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("runtime.container_only requires containers.tabix", output)

    def prepare_profile_runtime(self):
        # Snakemake probes deployment tools even in dry-run mode. These metadata-
        # only stubs reject any pull, environment creation, or scheduler action.
        bindir = self.work / "probe_tools"
        bindir.mkdir()
        source = r'''import json
import os
from pathlib import Path
import sys
name = Path(sys.argv[0]).name
args = sys.argv[1:]
if name == "singularity" and args == ["--version"]:
    print("singularity version 3.11.4")
elif name in ("conda", "mamba") and args == ["--version"]:
    print(name + " 24.1.0")
elif name == "conda" and args == ["info", "--json"]:
    print(json.dumps({"conda_prefix": os.environ["MOCK_CONDA_PREFIX"], "platform": "linux-64"}))
elif name == "conda" and args == ["config", "--get", "channel_priority", "--json"]:
    print(json.dumps({"get": {"channel_priority": "strict"}}))
else:
    sys.exit("Unexpected execution in workflow dry-run: " + name + " " + " ".join(args))
'''
        for name in ("singularity", "conda", "mamba", "sbatch", "scancel"):
            executable = bindir / name
            executable.write_text("#!" + sys.executable + "\n" + source)
            executable.chmod(0o700)
        self.env["PATH"] = str(bindir) + os.pathsep + self.env["PATH"]
        self.env["MOCK_CONDA_PREFIX"] = str(self.work / "mock_conda")

    def test_biowulf_profile_resolves_for_a_dry_run(self):
        from snakemake import get_profile_file
        profile = REPO / "workflow" / "profiles" / "biowulf"
        settings = self.yaml.safe_load((profile / "config.yaml").read_text())
        for key, filename in (("cluster", "slurm-submit.py"), ("cluster-status", "slurm-status.py"), ("jobscript", "slurm-jobscript.sh")):
            resolved = Path(get_profile_file(str(profile), settings[key])).resolve()
            self.assertEqual(resolved, (profile.parent / "slurm" / filename).resolve())
            self.assertTrue(resolved.is_file())
            self.assertTrue(os.access(resolved, os.X_OK))
        _, output = self.dryrun(profile=True)
        self.assertIn("rule all:", output)
        self.assertIn("partition=gpu", output)
        self.assertIn("mem_mb=200000", output)
        self.assertIn("benchmark: output/benchmark/deepvariant_pb/kid.tsv", output)


if __name__ == "__main__":
    unittest.main()
