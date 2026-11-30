import copy
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from calibration_profiles import resolve_profiles
from calibration_search import _features, learn_profiles


CALLER = dict(min_00_gq=20, min_01_gq=20, min_PL=20, min_dp=10, max_dp=100)
BASE = dict(AB=0.25, max_err=0.02, dv=CALLER.copy(), hc=CALLER.copy())


def review(label, run="east", child_ad="16,16", chrom="chr1"):
    row = dict(label=label, run_id=run, family_id="F", child_sex="1", chrom=chrom,
               callable=1, dv_present=1, hc_present=1, evidence_status="resolved")
    for caller in ("dv", "hc"):
        for role in ("father", "mother", "child"):
            child = role == "child"
            prefix = f"{caller}_{role}_"
            row.update({prefix + "AD": child_ad if child else "32,0", prefix + "GT": "0/1" if child else "0/0",
                        prefix + "GQ": "80", prefix + "PL": "75,0,75" if child else "0,75,75"})
    return row


class SearchTests(unittest.TestCase):
    def test_data_driven_shared_cutoff_missing_and_excluded_observations(self):
        tp = review("TP")
        fp = review("FP", child_ad="22,10")
        missed = dict(tp, dv_present=0, hc_present=0)
        ignored = [dict(fp, label="uncertain"), dict(tp, evidence_status="ambiguous")]
        profiles, meta = learn_profiles([tp, fp, missed, *ignored], {"east": BASE}, min_tp_retention=0.5)
        first = profiles["auto_01"]
        self.assertTrue(10 / 32 < first["AB"] < 0.5)
        self.assertEqual(meta["tuning_label_counts"], {"TP": 2, "FP": 1})
        self.assertEqual(meta["modelled_observations"], 2)
        self.assertLessEqual(len(profiles), 16)
        for profile in profiles.values():
            self.assertEqual(resolve_profiles(BASE, {"candidate": profile})["candidate"], profile)
        self.assertEqual((profiles, meta), learn_profiles([missed, fp, tp], {"east": BASE}, min_tp_retention=0.5))

    def test_caller_specific_quality_search_can_tighten_both_or_branches(self):
        tp, fp = review("TP"), review("FP")
        fp.update(dv_child_GQ="30", dv_child_PL="38,0,38")
        profiles, _ = learn_profiles([tp, fp], {"east": BASE})
        first = profiles["auto_01"]
        self.assertGreater(first["dv"]["min_01_gq"], 30)
        self.assertGreater(first["dv"]["min_PL"], 38)
        self.assertLessEqual(first["dv"]["min_01_gq"], 80)
        self.assertEqual(first["hc"], BASE["hc"])

    def test_parent_error_depth_and_chrX_boundaries(self):
        tp, fp = review("TP"), review("FP")
        fp["dv_mother_AD"] = "63,1"  # Below the existing 0.02 parent error cutoff.
        profiles, _ = learn_profiles([tp, fp], {"east": BASE})
        self.assertTrue(any(0 < p["max_err"] < 1 / 64 for p in profiles.values()))
        fp = review("FP")
        fp["hc_child_AD"] = "9,9"
        profiles, _ = learn_profiles([tp, fp], {"east": BASE})
        self.assertTrue(any(18 < p["hc"]["min_dp"] <= 32 for p in profiles.values()))

        x = review("TP", child_ad="0,14", chrom="chrX")
        x.update(dv_child_GT="1", dv_child_PL="50,50,0", dv_father_AD="9,0")
        v = _features(x)
        self.assertEqual(v["dv.min_dp"], 18)
        self.assertEqual(v["dv.max_dp"], 32)
        self.assertEqual(v["AB"], float("inf"))
        self.assertEqual((v["dv_child_gq"], v["dv_child_pl"]), (80, 50))
        self.assertIsNone(_features(dict(x, hc_child_AD="1,13")))

    def test_anchor_ignores_noncontributing_runs_and_missing_training_metrics(self):
        rows = [review("TP"), review("FP", "west", child_ad="22,10")]
        other = dict(copy.deepcopy(BASE), AB=0.28)
        runs = {"west": other, "east": BASE}
        first = learn_profiles(rows, runs)
        second = learn_profiles(rows[::-1], dict(east=BASE, heldout=dict(AB=0.49), west=other))
        self.assertEqual(first, second)
        profiles, meta = first
        self.assertEqual(profiles["auto_01"], BASE)
        self.assertEqual(meta["anchor"], BASE)
        for insufficient in ([rows[0]], [dict(r, callable=0) for r in rows]):
            profiles, meta = learn_profiles(insufficient, runs)
            self.assertFalse(profiles)
            self.assertEqual(meta["status"], "insufficient_tuning_evidence")
