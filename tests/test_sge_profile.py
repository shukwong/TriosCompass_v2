"""Exercise the SGE profile with mocked scheduler commands."""

import importlib.util
import os
from pathlib import Path
import runpy
import subprocess
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, call, patch


PROFILE = Path(__file__).resolve().parents[1] / "workflow" / "profiles" / "sge"


@unittest.skipUnless(importlib.util.find_spec("snakemake"), "Snakemake is required")
class SgeProfileTests(unittest.TestCase):
    def setUp(self):
        from snakemake.io import load_configfile
        from snakemake.resources import DefaultResources

        config = load_configfile(str(PROFILE / "config.yaml"))
        self.config = config
        self.cluster = load_configfile(str(PROFILE / "cluster.yaml"))
        spec = importlib.util.spec_from_file_location("sge_submit", PROFILE / "sge-submit.py")
        self.submit = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.submit)
        defaults = DefaultResources(config["default-resources"])
        inputs = SimpleNamespace(size_mb=520)
        self.resources = {
            name: value(None, inputs, 1, 1, "gatk_trio_gather") if callable(value) else value
            for name, value in defaults.parsed.items() if not name.startswith("_")
        }

    def qsub_resources(self, **overrides):
        properties = {
            "type": "single", "rule": "gatk_trio_gather", "threads": 1, "jobid": 7,
            "resources": {**self.resources, **overrides},
        }
        with patch("sys.argv", ["sge-submit.py", "--async", "job.sh"]), \
                patch("snakemake.utils.read_job_properties", return_value=properties), \
                patch("os.makedirs"), patch("builtins.print"), \
                patch("subprocess.check_output", return_value=b"42\n") as qsub:
            runpy.run_path(str(PROFILE / "sge-submit.py"), run_name="__main__")
        args = qsub.call_args.args[0]
        self.assertEqual(args[:2], ["qsub", "-terse"])
        return [args[i + 1] for i, arg in enumerate(args) if arg == "-l"]

    def test_disk_estimate_does_not_cap_plain_vcf_size(self):
        self.assertEqual(self.resources["disk_mb"], 1040)
        resources = self.qsub_resources(disk_mib=992)
        self.assertFalse(any(item.startswith("h_fsize=") for item in resources))
        self.assertIn("s_vmem=2000M", resources)
        self.assertIn("h_rt=10:00:00", resources)
        self.assertIn("h_fsize=8192M", self.qsub_resources(h_fsize=8192))
        self.assertIn("h_fsize=8G", self.qsub_resources(h_fsize="8G"))

    def test_rule_minutes_override_fallback_and_explicit_sge_time_wins(self):
        self.assertIn("h_rt=24:00:00", self.qsub_resources(runtime=1440))
        self.assertIn("h_rt=01:30:00", self.qsub_resources(runtime=90))
        for options in ({"h_rt": "36:00:00", "runtime": 1440},
                        {"runtime": 1440, "h_rt": "36:00:00"}):
            with self.subTest(options=options):
                times = [r for r in self.qsub_resources(**options) if r.startswith("h_rt=")]
                self.assertEqual(times, ["h_rt=36:00:00"])

    def request(self, rule, slots, **overrides):
        resources = dict(self.resources)
        for entry in self.config["set-resources"]:
            name, pair = entry.split(":", 1)
            if name == rule:
                key, value = pair.split("=", 1)
                resources[key] = int(value) if value.isdigit() else value
        props = {"type": "single", "rule": rule, "threads": slots, "jobid": 7,
                 "resources": {**resources, **overrides}}
        return self.submit.command(props, self.cluster, "a job.sh", sync=True)[0]

    def test_shirokane_memory_is_per_slot(self):
        for rule, slots, overrides, expected in (
            ("small_variant_mq60_bam", 4, {}, "2048M"),
            ("deepvariant_cpu_chrom", 8, {}, "8192M"),
            ("deepvariant_cpu", 8, {"mem_mb": 32000}, "4000M"),
            ("gatkhc_cpu_chrom", 4, {"mem_mb": 16000}, "8192M"),
            ("gatk_genotype_gvcf_cpu_chrom", 1, {"mem_mb": 16000}, "32768M"),
            ("glnexus_dv_chrom", 8, {}, "10000M"),
            ("replace_rg", 4, {}, "15000M"),
            ("run_rufus", 24, {"mem_mb": 256000}, "10667M"),
            ("test", 3, {"s_vmem": "3G", "mem_mb": 1000}, "3G"),
        ):
            with self.subTest(rule=rule):
                argv = self.request(rule, slots, **overrides)
                self.assertEqual([arg for arg in argv if arg.startswith("s_vmem=")],
                                 ["s_vmem=" + expected])
                self.assertEqual(argv[argv.index("-pe")+1:][:2], ["def_slot", str(slots)])

    def test_worker_starts_with_single_threaded_math_libraries(self):
        template = (PROFILE / self.config["jobscript"]).read_text()
        script = template.format(properties="{}", exec_job="/usr/bin/env")
        names = ("OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "OMP_NUM_THREADS",
                 "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")
        for inherited in ({}, dict.fromkeys(names, "16")):
            with self.subTest(inherited=inherited):
                output = subprocess.check_output(
                    ["/bin/bash", "-c", script], text=True, env={"NSLOTS": "4", **inherited}
                )
                env = dict(line.split("=", 1) for line in output.splitlines())
                self.assertEqual({key: env.get(key) for key in names}, dict.fromkeys(names, "1"))
                self.assertEqual(env["NSLOTS"], "4")

    def test_gatk_dnm_resources_use_the_workflow_rule_name(self):
        argv = self.request("call_dnm_gatk", 1)
        self.assertIn("s_vmem=20000M", argv)
        self.assertIn("h_rt=24:00:00", argv)
        self.assertFalse(any(item.startswith("call_dnm_hc:") for item in self.config["set-resources"]))

    def test_queue_selection_and_limits(self):
        self.assertIn("ljob", self.request("gatk_combine_gvcf_chrom", 1))
        self.assertNotIn("ljob", self.request("test", 1, runtime=48*60))
        self.assertIn("ljob", self.request("test", 1, h_rt="48:00:01"))
        self.assertIn("lmem", self.request("test", 8, mem_mb=800000, runtime=14*1440))
        for values in ({"runtime": 62*1440+1}, {"mem_mb": 800000, "runtime": 14*1440+1},
                       {"gpu": 1, "runtime": 4*1440+1}):
            with self.assertRaisesRegex(ValueError, "limit"):
                self.request("test", 1, **values)

    def test_gpu_selection_does_not_leak_to_cpu_rules(self):
        with patch.dict(os.environ, {}, clear=True):
            self.assertIn("l4=1", self.request("deepvariant_pb", 16, gpu=1))
            self.assertNotIn("l4=1", self.request("deepvariant_cpu_chrom", 8))
        for model in ("a100", "h100", "l4"):
            with patch.dict(os.environ, SHIROKANE_GPU=model):
                argv = self.request("deepvariant_pb", 16, gpu=1)
                self.assertIn(model + "=1", argv)
                self.assertNotIn("v100=1", argv)
                self.assertNotIn(model + "=1", self.request("deepvariant_cpu", 8))
        with patch.dict(os.environ, SHIROKANE_GPU="v100"), self.assertRaisesRegex(ValueError, "GPU"):
            self.request("deepvariant_pb", 4, gpu=1)

    def test_bad_requests_fail_before_submission(self):
        for resources in ({"mem_mb": 0}, {"s_vmem": "-2G"}, {"gpu": -1}, {"v100": 1},
                          {"h_rt": "10:60:00"}, {"queue": "injected"}):
            with self.assertRaises(ValueError):
                self.request("test", 1, **resources)
        with self.assertRaises(ValueError):
            self.request("test", 0)

    def test_sync_command_and_environment(self):
        self.assertEqual(self.config["jobs"], 100)
        self.assertEqual(self.config["cluster-sync"], "sge-submit.py")
        self.assertTrue(os.access(PROFILE / "sge-submit.py", os.X_OK))
        self.assertFalse({"cluster", "cluster-status", "cluster-cancel", "configfile"} & self.config.keys())
        with patch.dict(os.environ, {"PATH": "/bin", "CUDA_VISIBLE_DEVICES": "2"}, clear=True):
            argv = self.request("sample", 2)
        self.assertEqual(argv[:3], ["qsub", "-sync", "y"])
        self.assertIn("-cwd", argv)
        self.assertEqual(argv[argv.index("-S") + 1], "/bin/bash")
        self.assertNotIn("-V", argv)
        self.assertEqual(argv[argv.index("-v") + 1], "PATH")
        self.assertEqual(argv[-1], "a job.sh")

    def test_preview_does_not_submit_or_write(self):
        props = {"type": "single", "rule": "test", "jobid": 5, "threads": 2,
                 "resources": self.resources}
        with patch("sys.argv", ["sge-submit.py", "--preview", "job.sh"]), \
                patch.object(self.submit, "read_job_properties", return_value=props), \
                patch("builtins.print") as output, patch("os.execvp") as submit, \
                patch("os.makedirs") as mkdir:
            self.submit.main()
        self.assertIn("qsub -sync y", output.call_args.args[0])
        self.assertIn("-pe def_slot 2", output.call_args.args[0])
        submit.assert_not_called()
        mkdir.assert_not_called()


class SgeStatusTests(unittest.TestCase):
    def setUp(self):
        spec = importlib.util.spec_from_file_location("sge_status", PROFILE / "sge-status.py")
        self.status = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.status)

    def test_both_exit_fields_must_be_zero(self):
        for text, expected in (
            ("failed 0\nexit_status 0", "success"),
            ("failed 37 : qmaster enforced h_rt\nexit_status 0", "failed"),
            ("failed 0\nexit_status 137", "failed"),
            ("failed 0\nexit_status 25", "failed"),
            ("failed 11 : before job", "failed"),
            ("", None),
            ("failed 0", None),
            ("exit_status 0", None),
            ("failed ?\nexit_status 0", None),
            ("failed 0\nexit_status 0x1", None),
            ("jobnumber 704\nfailed 0\nexit_status 0", None),
        ):
            with self.subTest(text=text):
                self.assertEqual(self.status.accounting_status(text, 42), expected)

    def test_use_latest_matching_master_record(self):
        success = "========\njobnumber 42\npe_taskid NONE\nfailed 0\nexit_status 0\n"
        failure = "========\njobnumber 42\nfailed 37\nexit_status 0\n"
        other_job = success.replace("jobnumber 42", "jobnumber 142")
        worker = success.replace("pe_taskid NONE", "pe_taskid 1.host")
        self.assertEqual(self.status.accounting_status(success + failure + worker + other_job, 42),
                         "failed")
        self.assertEqual(self.status.accounting_status(failure + success, 42), "success")
        self.assertIsNone(self.status.accounting_status(success + "========\njobnumber 42\nfailed 0", 42))
        self.assertIsNone(self.status.accounting_status("failed 0\n========\nexit_status 0", 42))

    def test_live_queue_wins_over_stale_accounting(self):
        for state, expected in (("r", "running"), ("qw", "running"), ("s", "running"), ("Eqw", "failed")):
            listing = f"job-ID prior name user state\n-----\n42 0.5 job user {state}\n".encode()
            with self.subTest(state=state), patch("subprocess.check_output", return_value=listing) as query:
                self.assertEqual(self.status.job_status(42, Mock()), expected)
                query.assert_called_once_with(("qstat", "-s", "prs"), timeout=30)

    def test_delayed_accounting_rechecked_without_blocking_other_jobs(self):
        marker = Mock()
        with patch("subprocess.check_output", side_effect=[
                b"", subprocess.CalledProcessError(1, "qacct"),
                b"", b"failed 0\nexit_status 0\n"]) as query:
            self.assertEqual(self.status.job_status(42, marker), "running")
            marker.touch.assert_called_once_with(exist_ok=False)
            self.assertEqual(self.status.job_status(42, marker), "success")
            marker.unlink.assert_called_once()
            self.assertEqual(query.call_args_list, [
                call(("qstat", "-s", "prs"), timeout=30),
                call(("qacct", "-j", "42"), timeout=30),
            ] * 2)

    def test_migration_and_rescheduling_wait_for_the_final_attempt(self):
        master = b"========\njobnumber 42\npe_taskid NONE\n"
        success = master + b"failed 0\nexit_status 0\n"
        for transition, final, expected in (
            (b"failed 24 : Migrating\nexit_status 0\n", success, "success"),
            (b"failed 25 : Rescheduling\nexit_status 99\n",
             master + b"failed 37\nexit_status 0\n", "failed"),
        ):
            pending = success + master + transition
            marker = Mock()
            with self.subTest(transition=transition), patch("subprocess.check_output", side_effect=[
                    b"", pending, b"", pending + final]):
                self.assertEqual(self.status.job_status(42, marker), "running")
                marker.touch.assert_called_once_with(exist_ok=False)
                marker.unlink.assert_not_called()
                self.assertEqual(self.status.job_status(42, marker), expected)
                marker.unlink.assert_called_once()

    def test_stalled_rescheduling_expires_after_the_accounting_grace_period(self):
        marker = Mock()
        marker.touch.side_effect = FileExistsError
        marker.stat.return_value.st_mtime = 1000
        with patch("subprocess.check_output", side_effect=[b"", b"failed 25\nexit_status 0"]), \
                patch("time.time", return_value=1000 + self.status.ACCOUNTING_GRACE_SECONDS), \
                patch("sys.stderr"):
            self.assertEqual(self.status.job_status(42, marker), "failed")
            marker.touch.assert_called_once_with(exist_ok=False)
            marker.unlink.assert_called_once()

    def test_incomplete_accounting_has_a_finite_grace_period(self):
        marker = Mock()
        marker.touch.side_effect = FileExistsError
        marker.stat.return_value.st_mtime = 1000
        with patch("subprocess.check_output", side_effect=[
                b"", b"failed 0", b"", b"exit_status ???"]), \
                patch("time.time", side_effect=[1001, 1000 + self.status.ACCOUNTING_GRACE_SECONDS]), \
                patch("sys.stderr"):
            self.assertEqual(self.status.job_status(42, marker), "running")
            self.assertEqual(self.status.job_status(42, marker), "failed")
            marker.unlink.assert_called_once()
