"""Exercise the SGE submitter with Snakemake job properties and a mocked qsub."""

import importlib.util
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
        with patch("sys.argv", ["sge-submit.py", "job.sh"]), \
                patch("snakemake.utils.read_job_properties", return_value=properties), \
                patch("os.makedirs"), patch("builtins.print"), \
                patch("subprocess.check_output", return_value=b"42\n") as qsub:
            runpy.run_path(str(PROFILE / "sge-submit.py"))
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
