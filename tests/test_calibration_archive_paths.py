"""Archive location overrides for pooled small-variant calibration."""

import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))
from calibration_manifest import read_manifest


class ArchivePathTests(unittest.TestCase):
    def setUp(self):
        project = tempfile.TemporaryDirectory()
        self.addCleanup(project.cleanup)
        self.root = Path(project.name)
        self.manifest = self.root / "runs.tsv"
        self.cfg = self.root / "config.yaml"
        self.cfg.write_text(json.dumps({
            "output_dir": "original",
            "ped_dir": "ped",
            "ref": {"sequence": "ref.fa"},
            "call_dnm": {"interval": "regions.bed"},
        }))

    def write_manifest(self, rows, *, override=True):
        columns = ["run_id", "config", "workdir"] + (["output_dir"] if override else [])
        with self.manifest.open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(columns)
            writer.writerows(rows)

    def test_relative_and_absolute_archives_with_independent_workdirs(self):
        self.write_manifest([
            ["A", self.cfg.name, "analysisA", "moved archives/first"],
            ["B", self.cfg.name, "analysisB", self.root / "separate mount" / "second"],
            ["C", self.cfg.name, "analysisC", ""],
        ])
        runs = read_manifest(self.manifest)
        self.assertEqual(runs["A"]["output_dir"], str(self.root / "moved archives/first"))
        self.assertEqual(runs["B"]["output_dir"], str(self.root / "separate mount/second"))
        self.assertEqual(runs["C"]["output_dir"], str(self.root / "analysisC/original"))
        for name, run in runs.items():
            workdir = self.root / f"analysis{name}"
            self.assertEqual(run["ped_dir"], str(workdir / "ped"))
            self.assertEqual(run["ref"]["sequence"], str(workdir / "ref.fa"))
            self.assertEqual(run["call_dnm"]["interval"], str(workdir / "regions.bed"))

    def test_existing_manifest_without_override_column(self):
        self.write_manifest([["A", self.cfg.name, "analysis"]], override=False)
        self.assertEqual(read_manifest(self.manifest)["A"]["output_dir"],
                         str(self.root / "analysis/original"))

    def test_original_repeat_bed_uses_each_workdir_with_shared_reference(self):
        config = json.loads(self.cfg.read_text())
        config["call_dnm"]["exclude_regions_bed"] = "tracks/repeats.bed"
        self.cfg.write_text(json.dumps(config))
        self.write_manifest([["A", self.cfg.name, "analysis", ""]])
        run = read_manifest(self.manifest, ref_dir=self.root / "shared-ref")["A"]
        self.assertEqual(run["call_dnm"]["exclude_regions_bed"], str(self.root / "analysis/tracks/repeats.bed"))
        self.assertEqual(run["call_dnm"]["interval"], str(self.root / "shared-ref/regions.bed"))

    def test_duplicate_effective_archive_is_rejected(self):
        self.write_manifest([
            ["A", self.cfg.name, "analysisA", ""],
            ["B", self.cfg.name, "analysisB", self.root / "analysisA/original"],
        ])
        with self.assertRaisesRegex(ValueError, "point to the same archive"):
            read_manifest(self.manifest)
