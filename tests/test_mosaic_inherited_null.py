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
        rates = {d: inherited_parent_pass_probability(d, 0.005) for d in range(20, 201)}
        depth = max(rates, key=rates.get)
        self.assertLessEqual(rates[depth], 0.00171, f"Worst depth: {depth}")

    def test_third_haplotype_can_rescue_near_heterozygote(self):
        def measure(pairs, marker=None):
            reads = {i: (b, 35, 18, i % 2 == 0, 60, 1, link) for i, (b, link) in enumerate(pairs)}
            return mosaic.measurements(reads, 'A', 'T', marker)

        father = measure([('T', 'C')] * 28 + [('A', 'C')] * 8 + [('A', 'G')] * 40,
                         (200, ('C', 'G')))
        child = measure([('T', '')] * 40 + [('A', '')] * 40)
        mother = measure([('A', '')] * 80)
        self.assertEqual(father['phase'], 'partial_haplotype')
        self.assertEqual(mosaic.classify([child, father, mother])[:2], ('paternal_mosaic', 'PASS'))
        # Requiring phase and ordinary depth alone cannot reject this pattern.
        gates = dict(require_parent_phase=True, max_parent_depths=(120, 120))
        self.assertEqual(mosaic.classify([child, father, mother], **gates)[1], 'PASS')
        self.assertEqual(mosaic.classify([child, father, mother], min_parent_balance_z=3, **gates),
                         ('paternal_mosaic', 'REVIEW', 'parent_balance_z_below_minimum'))

        # A more skewed third-haplotype mixture crosses z=3 with the same 8/76
        # discordant REF fragments. The z=5 requirement still sends it to review.
        father = measure([('T', 'C')] * 19 + [('A', 'C')] * 8 + [('A', 'G')] * 49,
                         (200, ('C', 'G')))
        self.assertEqual(father['phase'], 'partial_haplotype')
        self.assertEqual(mosaic.classify([child, father, mother], min_parent_balance_z=3, **gates)[:2],
                         ('paternal_mosaic', 'PASS'))
        self.assertEqual(mosaic.classify([child, father, mother], min_parent_balance_z=5,
                                         max_parent_depths=(120, 120)),
                         ('paternal_mosaic', 'REVIEW', 'parent_balance_z_below_minimum'))
