"""Check original-run audit, BED-only comparison and fixed-mask fitting via the public CLI."""
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from test_calibration_manifest import CLI, TOOLS, make_run, read_tsv


@unittest.skipUnless(TOOLS, "requires bcftools, slivar, pysam, and PyYAML")
class RepeatBedCalibrationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        (self.root / "ref.fa").write_text(">chr1\n" + "A" * 60 + "\n")
        (self.root / "ref.fa.fai").write_text("chr1\t60\t6\t60\t61\n")
        manifest = ["run_id\tconfig"]
        reviews = ["run_id\tfamily_id\tchild_id\tchrom\tpos_1based\tref\talt\tlabel"]
        # Site 25 is unreviewed and affects only the genome-wide workload.
        calls = [(pos, 20, 10) if pos == 14 else (pos, 16, 16) for pos in (4, 5, 6, 12, 13, 14, 25)]
        self.original = self.root / "validation" / "original.bed"
        for family, ab in (("training", 0.25), ("validation", 0.30)):
            folder = self.root / family
            archived = [c for c in calls if family == "training" or c[0] != 5]
            cfg = make_run(folder, family, ab, calls, archived)
            if family == "validation":
                self.original.write_text("chr1\t4\t5\n")
                cfg["call_dnm"].update(exclude_regions_bed=self.original.name,
                                       cluster_reports=True, cluster_distance_bp=46415)
            (folder / "config.yaml").write_text(json.dumps(cfg))
            (folder / "callable.bed").write_text("chr1\t0\t60\n")
            manifest.append(f"{family}\t{family}/config.yaml")
            for pos, _, _ in calls[:-1]:
                label = "FP" if pos in (12, 14) else "TP"
                reviews.append(f"{family}\t{family}\t{family}_child\tchr1\t{pos}\tA\tG\t{label}")
        (self.root / "runs.tsv").write_text("\n".join(manifest) + "\n")
        (self.root / "reviews.tsv").write_text("\n".join(reviews) + "\n")
        self.bed = self.root / "proposed repeats.bed.gz"
        with gzip.open(self.bed, "wt") as out:
            out.write("track name=repeats\nchr1\t11\t14\trepeatA\nchr1\t24\t25\trepeatB\n")

    def calibrate(self, *args):
        out = self.root / "results"
        cmd = [sys.executable, str(CLI), "--run-manifest", "runs.tsv", "--reviews", "reviews.tsv",
               "--heldout-family", "validation", "--min-labels-per-class", "1", "--outdir", str(out), *args]
        result = subprocess.run(cmd, cwd=self.root, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr[-4000:])
        return out

    def test_bed_only_with_heterogeneous_archives_and_full_pool(self):
        import yaml

        out = self.calibrate("--exclude-regions-bed", self.bed.name, "--auto-search", "--full-pool",
                             "--max-fp-retention", "0.50", "--min-tp-retention", "0.75")
        audit = read_tsv(out / "baseline_audit.tsv")
        self.assertEqual({(r["run_id"], r["archived_count"], r["replay_count"], r["mismatched_keys"]) for r in audit},
                         {("training", "7", "7", "0"), ("validation", "6", "6", "0")})
        run = json.loads((out / "run.json").read_text())
        self.assertEqual(run["comparison_exclude_regions_bed"], str(self.bed))
        self.assertEqual(run["runs"]["validation"]["exclude_regions_bed"], str(self.original))
        evidence = {r["pos_1based"]: r for r in read_tsv(out / "reviewed_evidence.tsv")
                    if r["family_id"] == "validation"}
        self.assertEqual((evidence["5"]["original_excluded_region"], evidence["5"]["excluded_region"]), ("1", "0"))
        self.assertEqual((evidence["12"]["original_excluded_region"], evidence["12"]["excluded_region"]), ("0", "1"))
        search = json.loads((out / "search.json").read_text())
        self.assertEqual(search["tuning_label_counts"], {"TP": 4, "FP": 2})
        self.assertEqual(search["modelled_observations"], 3)
        decisions = {(r["profile"], r["pos_1based"]): r for r in read_tsv(out / "decisions.tsv")
                     if r["split"] == "heldout"}
        self.assertEqual(decisions["baseline", "5"]["dv_reason"], "excluded_region")
        self.assertEqual(decisions["bed_only", "5"]["change"], "gained")
        self.assertEqual(decisions["bed_only", "13"]["hc_reason"], "excluded_region")
        self.assertEqual(decisions["bed_only", "13"]["change"], "lost")
        scores = {r["profile"]: r for r in read_tsv(out / "profile_summary.tsv")
                  if r["split"] == "heldout" and r["variant_type"] == "all"}
        for name, expected in (("baseline", ("4", "3", "2", "2")), ("bed_only", ("4", "3", "2", "0"))):
            self.assertEqual(tuple(scores[name][k] for k in ("TP", "TP_retained", "FP", "FP_retained")), expected)
        workloads = {(r["run_id"], r["profile"]): r for r in read_tsv(out / "workload.tsv")}
        self.assertEqual(workloads["training", "bed_only"]["full_pool_change"], "-4")
        self.assertEqual(workloads["validation", "bed_only"]["full_pool_change"], "-3")
        self.assertEqual(json.loads((out / "selection.json").read_text())["recommended_profile"], "bed_only")
        target, = read_tsv(out / "fp_target_summary.tsv")
        self.assertEqual(target["profile"], "bed_only")
        for path in (out / "recommended.yaml", out / target["config_file"]):
            self.assertEqual(yaml.safe_load(path.read_text()), {"call_dnm": {"exclude_regions_bed": str(self.bed)}})

    def test_fitted_profile_exports_the_prospective_bed(self):
        import yaml

        bed = self.root / "one-repeat.bed"
        bed.write_text("chr1\t11\t12\n")
        out = self.calibrate("--exclude-regions-bed", bed.name, "--auto-search")
        report = json.loads((out / "selection.json").read_text())
        self.assertTrue(report["recommended_profile"].startswith("auto_"))
        selected = yaml.safe_load((out / "recommended.yaml").read_text())["call_dnm"]
        self.assertEqual(set(selected), {"AB", "max_err", "dv", "hc", "exclude_regions_bed"})
        self.assertEqual(selected["exclude_regions_bed"], str(bed))
        heldout = {r["profile"]: r for r in read_tsv(out / "profile_summary.tsv")
                   if r["split"] == "heldout" and r["variant_type"] == "all"}
        self.assertEqual(heldout["bed_only"]["FP_retained"], "1")
        self.assertEqual(heldout[report["recommended_profile"]]["FP_retained"], "0")

    def test_masked_tp_still_counts_toward_floor_with_no_numeric_sweep(self):
        out = self.calibrate("--exclude-regions-bed", self.bed.name)
        self.assertEqual(json.loads((out / "selection.json").read_text())["status"],
                         "no_evaluable_profile_meets_training_floor")
        self.assertFalse((out / "recommended.yaml").exists())
        heldout = {r["profile"] for r in read_tsv(out / "profile_summary.tsv") if r["split"] == "heldout"}
        self.assertEqual(heldout, {"baseline", "bed_only"})

    def test_original_bed_inherited_without_comparison(self):
        import yaml

        out = self.calibrate("--auto-search", "--min-tp-retention", "0.75")
        audit = read_tsv(out / "baseline_audit.tsv")
        self.assertTrue(all(r["mismatched_keys"] == "0" for r in audit))
        self.assertNotIn("bed_only", {r["profile"] for r in read_tsv(out / "profile_summary.tsv")})
        # With different original masks, a numeric recommendation preserves each run's exclusion.
        overlay = yaml.safe_load((out / "recommended.yaml").read_text())["call_dnm"]
        self.assertEqual(set(overlay), {"AB", "max_err", "dv", "hc"})
        evidence = {r["pos_1based"]: r for r in read_tsv(out / "reviewed_evidence.tsv")
                    if r["family_id"] == "validation"}
        self.assertEqual((evidence["5"]["excluded_region"], evidence["5"]["baseline_consensus"]), ("1", "0"))
        self.assertEqual(evidence["5"]["baseline_hc_reason"], "excluded_region")
