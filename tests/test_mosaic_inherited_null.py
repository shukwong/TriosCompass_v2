"""Exact parent misclassification probability under a simple inherited-heterozygote null."""
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
import mosaic_snv as mosaic


def inherited_parent_pass_probability(depth, rho):
    # A balanced child, a reference parent, no phase marker and otherwise clean evidence.
    # The carrier parent's ALT count follows the same beta-binomial used for balance_z.
    def person(alt):
        return dict(dp=depth, alt=alt, other=0, vaf=alt / depth, phase='uninformative',
                    alt_forward=alt // 2, alt_reverse=alt - alt // 2, alt_end=0, alt_noisy=0)

    child, other = person(depth // 2), person(0)
    alpha = (1 / rho - 1) / 2
    # Start with weight 1 at zero alternate observations and use the exact
    # beta-binomial adjacent-count ratio. Normalizing cancels the unknown scale.
    weights = [1.0]
    for k in range(depth):
        weights.append(weights[-1] * (depth-k) / (k+1) * (k+alpha) / (depth-k-1+alpha))
    pass_weights = [weight for k, weight in enumerate(weights)
                    if mosaic.classify([child, person(k), other], rho=rho)[:2] == ('paternal_mosaic', 'PASS')]
    return math.fsum(pass_weights) / math.fsum(weights)


class TestInheritedNull(unittest.TestCase):
    def test_parental_pass_rate_with_clean_unphased_heterozygotes(self):
        # A regression ceiling on the current model's conditional error probability.
        # This omits discovery, mapping artifacts and the separate phasing route.
        for depth in (40, 80, 120):
            with self.subTest(depth=depth):
                rate = inherited_parent_pass_probability(depth, 0.005)
                self.assertLessEqual(rate, 0.0015)
