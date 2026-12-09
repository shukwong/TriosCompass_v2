"""Check retrospective profile and marker accounting against production classification."""
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import json
import subprocess
from tempfile import TemporaryDirectory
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
    def test_live_replay_rejects_an_unverified_program(self):
        replay = REPO / 'benchmarks/mosaic_giab80x/replays/coverage_gates/live'
        original = json.loads((replay / 'results/manifest.json').read_text())
        with TemporaryDirectory() as temp:
            for key in ('code_commit', 'classifier_sha256', 'reporter_sha256'):
                with self.subTest(key=key):
                    manifest = {**original, key: '0' * len(original[key])}
                    (Path(temp) / 'manifest.json').write_text(json.dumps(manifest))
                    result = subprocess.run([sys.executable, str(replay / 'replay.py'),
                                             '--check', '--output', temp], capture_output=True, text=True)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn('differs from the pinned benchmark code', result.stderr)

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

    def classify_z5(self, row, limits):
        people = []
        for role in profile.ROLES:
            person = {field: int(row[role + '_' + field]) for field in
                      ('dp', 'alt', 'other', 'alt_forward', 'alt_reverse', 'alt_end', 'alt_noisy')}
            person['phase'] = row[role + '_phase']
            person['vaf'] = float(row[role + '_vaf'])
            people.append(person)
        return mosaic.classify(people, max_parent_depths=(limits['father'], limits['mother']), min_parent_balance_z=5)

    def test_parental_depth_and_z5_on_all_regional_candidates(self):
        # The parental-only profile leaves the child thresholds at their defaults.
        regional = REPO / 'benchmarks/mosaic_giab80x/replays/regions/followup_default/evidence.tsv.gz'
        limits = {'father': 1.5 * 77.187672, 'mother': 1.5 * 76.582828}
        parental_pass = 0
        total = 0
        for row in profile.rows([regional]):
            label, tier, _ = self.classify_z5(row, limits)
            expected = row['tier']
            role = profile.CARRIER.get(row['classification'])
            if expected == 'PASS' and role in ('father', 'mother'):
                if not profile.pass_rules(row, role, limits, 0.005)['depth_and_z5']:
                    expected = 'REVIEW'
            self.assertEqual((label, tier), (row['classification'], expected), profile.key(row))
            parental_pass += role in ('father', 'mother') and tier == 'PASS'
            total += 1
        self.assertEqual((total, parental_pass), (1075, 162))

    def test_current_genome_parental_outcomes_match_remeasured_fragments(self):
        measured = REPO / 'benchmarks/mosaic_giab80x/replays/genome/marker_veto_z5/evidence.tsv.gz'
        limits = {'father': 1.5 * 77.187672, 'mother': 1.5 * 76.582828}
        n = 0
        for row in profile.rows([measured]):
            self.assertEqual(self.classify_z5(row, limits), (row['classification'], row['tier'], row['reason']),
                             profile.key(row))
            n += 1
        self.assertEqual(n, 391)

    def test_depth_floor_and_read_depth_cap(self):
        limits = {'father': 35 * 1.5}
        for depth, expected in [(45, False), (46, True), (52, True), (53, False)]:
            row = dict(father_dp=depth, father_alt=4, father_phase='uninformative')
            self.assertEqual(profile.pass_rules(row, 'father', limits, 0.005)['depth_and_z5'], expected)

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
