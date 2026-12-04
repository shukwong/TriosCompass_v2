"""Check retrospective profile and marker accounting against production classification."""
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys
import unittest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'workflow/scripts'))

import mosaic_snv as mosaic

# The benchmark filename also exists in the standard library.
spec = spec_from_file_location('giab_profile', REPO / 'benchmarks/mosaic_giab80x/replays/profile.py')
profile = module_from_spec(spec)
spec.loader.exec_module(profile)


class ProfileSummaryTest(unittest.TestCase):
    def test_pass_subset_matches_classifier(self):
        order = ('child', 'father', 'mother')
        medians = dict(father=77.187672, mother=76.582828)
        limits = {r: d * 1.5 for r, d in medians.items()}
        def person(depth, alt, phase='uninformative'):
            return dict(dp=depth, alt=alt, other=0, vaf=alt/depth, phase=phase,
                        alt_forward=alt//2, alt_reverse=alt-alt//2, alt_end=0, alt_noisy=0)
        reference = person(80, 0)
        people = [
            (person(80, 4), reference, reference),
            (person(80, 5), reference, person(80, 1)),
            (person(80, 5), reference, reference),
            (person(80, 40), person(80, 12), reference),
            (person(80, 40), person(80, 12, 'partial_haplotype'), reference),
            (person(80, 40), reference, person(115, 10, 'partial_haplotype')),
            (person(80, 40), reference, person(114, 10, 'partial_haplotype')),
            (person(80, 40), reference, person(80, 35, 'partial_haplotype')),
        ]
        for trio in people:
            label, tier, _ = mosaic.classify(trio)
            self.assertEqual(tier, 'PASS')
            row = {role+'_'+k: v for role, sample in zip(order, trio) for k,v in sample.items()}
            projected = profile.pass_rules(row, profile.CARRIER[label], limits, 0.005)
            actual = mosaic.classify(trio, min_child_alt=5, max_parental_alt=0, require_parent_phase=True,
                                     max_parent_depths=(limits['father'],limits['mother']), min_parent_balance_z=3)
            self.assertEqual((label, projected['profile_pass']), (actual[0], actual[1] == 'PASS'))

    def test_marker_unavailable_and_uninformative_are_distinct(self):
        cnt = Counter()
        profile.add_phase(cnt, {'father_phase':'uninformative', 'father_marker_pos':'.'}, 'father')
        profile.add_phase(cnt, {'father_phase':'partial_haplotype', 'father_marker_pos':'51'}, 'father')
        stats = profile.phase_summary(cnt)
        self.assertEqual(stats['eligible_marker_fraction'], 0.5)
        self.assertEqual(stats['phase_informative_fraction'], 0.5)
        profile.add_phase(cnt, {'father_phase':'complete_haplotype'}, 'father')
        stats = profile.phase_summary(cnt)
        self.assertIsNone(stats['eligible_marker_fraction'])
        self.assertEqual(stats['phase_informative'], 2)
