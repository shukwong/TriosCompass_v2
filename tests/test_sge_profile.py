"""Exercise the SGE submitter with Snakemake job properties and a mocked qsub."""

import importlib.util
import os
from pathlib import Path
import runpy
from types import SimpleNamespace
import unittest
from unittest.mock import patch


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
            ("deepvariant_cpu_chrom", 8, {"mem_mb": 32000}, "4000M"),
            ("gatkhc_cpu_chrom", 4, {"mem_mb": 16000}, "4000M"),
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
