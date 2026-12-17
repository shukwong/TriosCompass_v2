"""Check helper imports when only the first module is visible in the source cache."""
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


WORKFLOW = Path(__file__).resolve().parents[1] / "workflow"


@unittest.skipUnless(importlib.util.find_spec("snakemake"), "Snakemake is required")
class WorkflowHelperImportTests(unittest.TestCase):
    def test_pedigree_helper_available_before_cache_refresh(self):
        # Run the real startup sequence through runtime.smk and common.smk.
        # Import the next helper before it appears in the cache, as can happen
        # with a stale directory listing on a shared filesystem.
        startup, marker, _ = (WORKFLOW / "Snakefile").read_text().partition(
            'include: "rules/pedigree.smk"'
        )
        self.assertTrue(marker)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            workflow = root / "workflow"
            workflow.mkdir()
            for name in ("scripts", "rules"):
                (workflow / name).symlink_to(WORKFLOW / name, target_is_directory=True)
            (root / "config").mkdir()
            (root / "config/config.yaml").write_text("ref: {sequence: ref.fa}\noutput_dir: out\n")
            snakefile = workflow / "Snakefile"
            snakefile.write_text(startup + 'from trio_pedigree import read_trios\n')
            env = dict(os.environ, XDG_CACHE_HOME=str(root / "cache"))
            env.pop("PYTHONPATH", None)
            result = subprocess.run(
                [sys.executable, "-m", "snakemake", "--snakefile", str(snakefile), "--list"],
                cwd=root, env=env, capture_output=True, text=True, timeout=60,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
