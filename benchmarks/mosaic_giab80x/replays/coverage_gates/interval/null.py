"""Chance flags from independent, diploid Poisson site depths with fixed sample medians."""
from math import ceil, exp, floor, fsum, sqrt

LOW_DP, HIGH_DP = 20, 200


def poisson_depths(mean):
    """Conditional mass and unconditional probability of depth eligibility."""
    probability = exp(-mean)
    mass = []
    for d in range(1, HIGH_DP + 1):
        probability *= mean / d
        if d >= LOW_DP:
            mass.append(probability)
    eligible = fsum(mass)
    return [p / eligible for p in mass], eligible


def accepted_counts(relative_count, scale, interval):
    """Integer carrier depths that pass one contrast, given the observed reference depth."""
    # The normalized point ratio is scale * carrier_count / relative_count.
    expected = relative_count / scale
    low, high = 0.7 * expected, 1.4 * expected
    if interval:
        # The Wilson interval contains ratio 1 exactly when
        # (scale * carrier_count - relative_count)^2 <= z^2 * scale * (carrier_count + relative_count).
        # Passing either this test or the point window gives a single contiguous range.
        z = 1.96
        center = relative_count + z**2 / 2
        radius = z * sqrt(relative_count * (1 + scale) + z**2 / 4)
        low = min(low, (center - radius) / scale)
        high = max(high, (center + radius) / scale)
    return ceil(low - 1e-9), floor(high + 1e-9)


def gate_probabilities(child_mean, carrier_mean, other_mean):
    children, child_eligibility = poisson_depths(child_mean)
    carriers, carrier_eligibility = poisson_depths(carrier_mean)
    others, other_eligibility = poisson_depths(other_mean)
    cdf = [0.0]
    for p in carriers:
        cdf.append(cdf[-1] + p)

    def flagged(low, high):
        low, high = max(LOW_DP, low), min(HIGH_DP, high)
        if low > high:
            return 1.0
        return 1 - (cdf[high - LOW_DP + 1] - cdf[low - LOW_DP])

    result = {}
    for interval in (False, True):
        mean_flags, pair_flags = [], []
        child_ranges = [accepted_counts(c, child_mean / carrier_mean, interval)
                        for c in range(LOW_DP, HIGH_DP + 1)]
        other_ranges = [accepted_counts(o, other_mean / carrier_mean, interval)
                        for o in range(LOW_DP, HIGH_DP + 1)]
        for child, pc in enumerate(children, LOW_DP):
            child_low, child_high = child_ranges[child - LOW_DP]
            for other, po in enumerate(others, LOW_DP):
                weight = pc * po
                other_low, other_high = other_ranges[other - LOW_DP]
                pair_flags.append(weight * flagged(max(child_low, other_low), min(child_high, other_high)))
                # Match the weighted relative depth sum to a scaled Poisson count.
                normalized = child / child_mean + other / other_mean
                variance = child / child_mean**2 + other / other_mean**2
                count = normalized**2 / variance
                scale = 2 * normalized / (variance * carrier_mean)
                mean_flags.append(weight * flagged(*accepted_counts(count, scale, interval)))
        suffix = "_ci" if interval else ""
        result["mean" + suffix] = fsum(mean_flags)
        result["pairwise" + suffix] = fsum(pair_flags)
    return child_eligibility * carrier_eligibility * other_eligibility, result
