import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from calibration_profiles import compare_profiles, meets_fp_target, normalize_fp_targets, resolve_profiles
from test_calibration_profiles import BASE


class TargetReportTests(unittest.TestCase):
    def test_strict_fraction_and_target_validation(self):
        self.assertTrue(meets_fp_target(9, 32, 0.30))
        self.assertFalse(meets_fp_target(10, 32, 0.30))
        self.assertFalse(meets_fp_target(4, 10, 0.40))
        self.assertFalse(meets_fp_target(0, 0, 0.40))
        self.assertEqual(normalize_fp_targets([0.40, 0.30, 0.40, 1]), [0.40, 0.30, 1.0])
        for invalid in ("0.4", [0], [True], [1.01], [float("nan")], [float("inf")], [None]):
            with self.subTest(invalid=invalid), self.assertRaisesRegex(ValueError, "max_fp_retention"):
                normalize_fp_targets(invalid)

    def make_result(self, root, heldout_compromise=(10, 4), min_labels=1, baseline=(10, 6),
                    fp_ceiling_only=False, tuning_rejected=(7, 0), heldout_rejected=(10, 0)):
        profiles = resolve_profiles(BASE, {"compromise": {"AB": 0.3}, "strict": {"AB": 0.31},
                                           "rejected": {"AB": 0.32}})
        rows, callsets, archives = [], {}, {}
        for fam in ("T", "H"):
            # Positions 1..10 are TPs, 11..20 FPs. The best TP recovery under
            # the looser cap differs from the minimum-FP primary winner.
            counts = {"baseline": baseline, "compromise": (10, 3), "strict": (9, 1), "rejected": tuning_rejected}
            if fam == "H":
                counts["compromise"] = heldout_compromise
                counts["rejected"] = heldout_rejected
            for pos in range(1, 21):
                rows.append(dict(family_id=fam, child_id=fam + "_child", chrom="chr1", pos_1based=pos,
                                 ref="A", alt="G", label="TP" if pos <= 10 else "FP"))
            for name, (tp, fp) in counts.items():
                vcf = root / f"{fam}_{name}.vcf"
                positions = [*range(1, tp + 1), *range(11, 11 + fp)]
                vcf.write_text("".join(f"chr1\t{p}\t.\tA\tG\t.\tPASS\t.\n" for p in positions))
                callsets[fam, name] = dict.fromkeys(("dv", "hc", "consensus"), vcf)
            archives[fam] = callsets[fam, "baseline"]
        calls = []

        def replay(family, profile, full_pool):
            calls.append((family, profile, full_pool))
            return callsets[family, profile]

        result = compare_profiles(rows, profiles, replay, archives, output_dir=root, heldout_families=["H"],
                                  min_tp_retention=.9, min_labels_per_class=min_labels, auto_search=True,
                                  full_pool=True, fp_targets=[.4, .3, .1, .35], fp_ceiling_only=fp_ceiling_only)
        return profiles, calls, result

    def test_caps_use_tuning_only_and_replay_unique_winners(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            profiles, calls, result = self.make_result(root)
            self.assertEqual(result["recommended_profile"], "strict")
            self.assertEqual(yaml.safe_load((root / "recommended.yaml").read_text()), {"call_dnm": profiles["strict"]})
            self.assertEqual(result, json.loads((root / "selection.json").read_text()))
            loose, strict, infeasible, duplicate = result["fp_targets"]
            self.assertEqual((loose["profile"], loose["status"]), ("compromise", "heldout_fp_target_missed"))
            self.assertEqual((loose["tuning_TP_retained"], loose["tuning_FP_retained"]), (10, 3))
            self.assertEqual((loose["heldout_TP_retained"], loose["heldout_FP_retained"]), (10, 4))
            self.assertEqual((loose["baseline_heldout_TP_retained"], loose["baseline_heldout_FP_retained"]), (10, 6))
            self.assertTrue(loose["heldout_meets_tp_floor"])
            self.assertFalse(loose["heldout_meets_fp_target"])
            self.assertEqual((strict["profile"], strict["status"]), ("strict", "heldout_targets_met"))
            self.assertEqual(infeasible["status"], "no_tuning_profile_meets_target")
            self.assertIsNone(infeasible["profile"])
            self.assertIsNone(infeasible["heldout_FP_retained"])
            self.assertEqual(infeasible["heldout_FP"], 10)
            self.assertEqual(loose["config_file"], duplicate["config_file"])
            self.assertEqual(yaml.safe_load((root / loose["config_file"]).read_text()),
                             {"call_dnm": profiles["compromise"]})
            self.assertEqual(len(list((root / "target_profiles").glob("*.yaml"))), 2)
            with (root / "fp_target_summary.tsv").open() as stream:
                self.assertEqual([r["profile"] for r in csv.DictReader(stream, delimiter="\t")],
                                 ["compromise", "strict", "", "compromise"])
            self.assertEqual(calls.count(("T", "compromise", True)), 1)
            self.assertEqual(calls.count(("H", "compromise", True)), 1)
            self.assertFalse(any(fam == "H" and name == "rejected" for fam, name, _ in calls))
            with (root / "workload.tsv").open() as stream:
                work = {(r["family_id"], r["profile"]): r for r in csv.DictReader(stream, delimiter="\t")}
            self.assertEqual(work["T", "compromise"]["full_pool_consensus"], "13")
            self.assertEqual(work["T", "rejected"]["full_pool_consensus"], "")

    def test_no_reselection_after_heldout_failure_and_label_floor(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, _, heldout = self.make_result(root, heldout_compromise=(0, 8))
            row = heldout["fp_targets"][0]
            self.assertEqual((row["profile"], row["status"]), ("compromise", "heldout_tp_and_fp_targets_missed"))
            _, _, underpowered = self.make_result(root, min_labels=11)
            row = underpowered["fp_targets"][1]
            self.assertEqual(row["status"], "insufficient_labels_for_validation")
            self.assertTrue(row["heldout_meets_tp_floor"] and row["heldout_meets_fp_target"])

    def test_baseline_can_meet_a_target(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, _, result = self.make_result(Path(tmp), baseline=(10, 2))
            loose = result["fp_targets"][0]
            self.assertEqual((loose["profile"], loose["status"]), ("baseline", "heldout_targets_met"))
            self.assertIsNone(loose["config_file"])
            self.assertEqual(loose["heldout_FP_retained"], loose["baseline_heldout_FP_retained"])

    def test_ceiling_only_keeps_strict_cap_and_primary_tp_floor(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, _, standard = self.make_result(root, heldout_rejected=(6, 0))
            self.assertIsNone(standard["fp_targets"][2]["profile"])
            profiles, _, result = self.make_result(root, fp_ceiling_only=True, heldout_rejected=(6, 0))
            loose, strict, fallback, _ = result["fp_targets"]
            self.assertEqual([loose["profile"], strict["profile"]],
                             [r["profile"] for r in standard["fp_targets"][:2]])
            self.assertEqual((fallback["profile"], fallback["status"]),
                             ("rejected", "heldout_fp_target_met_below_tp_floor"))
            self.assertEqual((fallback["tuning_TP_retained"], fallback["tuning_FP_retained"]), (7, 0))
            self.assertEqual((fallback["heldout_TP_retained"], fallback["heldout_FP_retained"]), (6, 0))
            self.assertTrue(fallback["fp_ceiling_only"] and fallback["heldout_meets_fp_target"])
            self.assertFalse(fallback["tuning_meets_tp_floor"])
            self.assertFalse(fallback["heldout_meets_tp_floor"])
            self.assertEqual(result["recommended_profile"], "strict")
            self.assertEqual(yaml.safe_load((root / "recommended.yaml").read_text()), {"call_dnm": profiles["strict"]})
            self.assertEqual(yaml.safe_load((root / fallback["config_file"]).read_text()),
                             {"call_dnm": profiles["rejected"]})

    def test_ceiling_only_allows_zero_tp_but_never_relaxes_fp_ceiling(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, _, result = self.make_result(root, fp_ceiling_only=True, tuning_rejected=(0, 0), heldout_rejected=(0, 1))
            target = result["fp_targets"][2]
            self.assertEqual((target["profile"], target["tuning_TP_retained"]), ("rejected", 0))
            self.assertEqual(target["status"], "heldout_fp_target_missed")
            self.assertFalse(target["heldout_meets_tp_floor"])
            self.assertFalse(target["heldout_meets_fp_target"])
            _, _, no_match = self.make_result(root, fp_ceiling_only=True, tuning_rejected=(7, 1))
            self.assertEqual(no_match["fp_targets"][2]["status"], "no_tuning_profile_meets_target")


if __name__ == "__main__":
    unittest.main()
