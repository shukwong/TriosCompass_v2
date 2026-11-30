"""Learn a bounded shortlist of absolute DNM cutoff profiles from tuning reviews."""

from collections import Counter
from itertools import combinations, product
import math

from calibration_profiles import CALLERS, CALLER_CUTOFFS, _eligible


FIELDS = ("AB", "max_err", *(f"{c}.{f}" for c in CALLERS for f in CALLER_CUTOFFS))
ROLES = ("child", "father", "mother")
MAX_PROFILES = 16
GRID_QUANTILES = 7
_count_bits = getattr(int, "bit_count", lambda n: bin(n).count("1"))


def _flatten(profile):
    return tuple(profile[f] if "." not in f else profile[f.split(".")[0]][f.split(".")[1]] for f in FIELDS)


def _profile(values):
    fields = dict(zip(FIELDS, values))
    return dict(AB=fields["AB"], max_err=fields["max_err"],
                **{c: {f: fields[f"{c}.{f}"] for f in CALLER_CUTOFFS} for c in CALLERS})


def _number(raw):
    try:
        value = int(raw)
    except (ValueError, TypeError):
        return None
    return value if value >= 0 else None


def _features(row):
    """Decision boundaries in the same units as the production predicates."""
    if any(str(row.get(k)) != "1" for k in ("callable", "dv_present", "hc_present")):
        return None
    male_x = row["chrom"] == "chrX" and str(row["child_sex"]) == "1"
    values = {"AB": math.inf, "max_err": 0}
    for caller in CALLERS:
        depths = []
        for role in ROLES:
            prefix = f"{caller}_{role}_"
            gt = str(row[prefix + "GT"]).replace("|", "/").split("/")
            ad = [_number(x) for x in str(row[prefix + "AD"]).split(",")[:2]]
            if any(a not in ("0", "1") for a in gt) or len(ad) != 2 or None in ad or not sum(ad):
                return None  # Both callers need complete genotypes and evaluable allelic depths.
            depth = sum(ad)
            fraction = ad[1] / depth
            halved_depth = row["chrom"] == "chrX" and (role == "father" or (role == "child" and male_x))
            depths.append(depth * (2 if halved_depth else 1))
            if role == "child":
                if male_x and fraction <= 0.98:
                    return None  # Fixed production gate.
                if not male_x:
                    values["AB"] = min(values["AB"], min(ad) / depth)
                genotype = 2 if male_x else 1
            else:
                values["max_err"] = max(values["max_err"], fraction)
                genotype = 0
            expected = ({"0"}, {"0", "1"}, {"1"})[genotype]
            values[prefix + "gq"] = _number(row[prefix + "GQ"]) if set(gt) == expected else None
            pl = [_number(x) for x in str(row[prefix + "PL"]).split(",")[:3]]
            values[prefix + "pl"] = None
            if len(pl) == 3 and None not in pl and pl[genotype] == 0:
                values[prefix + "pl"] = min(n for i, n in enumerate(pl) if i != genotype)
        values[caller + ".min_dp"] = min(depths)
        values[caller + ".max_dp"] = max(depths)
    return values


def _channels(field):
    if field in ("AB", "max_err") or field.endswith("_dp"):
        return (field,)
    caller, name = field.split(".")
    roles = {"min_01_gq": ("child",), "min_00_gq": ("father", "mother"), "min_PL": ROLES}[name]
    metric = "pl" if name == "min_PL" else "gq"
    return tuple(f"{caller}_{role}_{metric}" for role in roles)


def _grid(samples, channels, field, anchor):
    # Sample ranks within each class so a large FP list cannot crowd out rare TPs.
    points = set()
    for label in ("TP", "FP"):
        vals = sorted({s[key] for kind, s in samples if kind == label for key in channels
                       if s[key] is not None and math.isfinite(s[key])})
        if vals:
            points.update(vals[i * (len(vals) - 1) // (GRID_QUANTILES - 1)] for i in range(GRID_QUANTILES))
    if not points:
        return [anchor]
    fraction = field in ("AB", "max_err")
    # Include outer intervals for relaxing a floor beyond the observed range.
    points.update((0, (0.5 if field == "AB" else 1) if fraction else max(points) + 1, anchor))
    ordered = sorted(points)
    cutoffs = {anchor}
    for lo, hi in zip(ordered, ordered[1:]):
        midpoint = (lo + hi) / 2
        cutoffs.add(round(midpoint, 8) if fraction else math.floor(midpoint) + 1)
    # Zero is also an admissible cutoff (e.g. keep a diploid child with low but nonzero balance).
    cutoffs.add(ordered[0])
    return sorted(cutoffs)


def _mask(passes):
    bits = bytearray()
    for i, match in enumerate(passes):
        if i % 8 == 0:
            bits.append(0)
        if match:
            bits[-1] |= 1 << (i % 8)
    return int.from_bytes(bits, "little")


def _passes(value, cutoff, field):
    if value is None:
        return False
    if field == "AB":
        return value > cutoff
    if field == "max_err" or field.endswith(".max_dp"):
        return value < cutoff
    return value >= cutoff


def _consensus(masks, values):
    gate = {f: m[v] for f, m, v in zip(FIELDS, masks, values)}
    hits = gate["AB"][0] & gate["max_err"][0]
    for caller in CALLERS:
        hits &= gate[caller + ".min_dp"][0] & gate[caller + ".max_dp"][0]
        gqs = (*gate[caller + ".min_01_gq"], *gate[caller + ".min_00_gq"])
        for gq, pl in zip(gqs, gate[caller + ".min_PL"]):
            hits &= gq | pl
    return hits


def learn_profiles(tuning_rows, tuning_baselines, *, min_tp_retention=0.95):
    """Propose common profiles. The caller provides only tuning rows and their runs' baselines.

    A compact gate model proposes profiles; production slivar replay decides which one wins.
    Rows outside the callable pool or missing callers still count towards the TP retention floor.
    """
    if not 0 <= min_tp_retention <= 1 or not math.isfinite(min_tp_retention):
        raise ValueError("min_tp_retention must be between 0 and 1")
    reviewed = [r for r in tuning_rows if _eligible(r)]
    counts = Counter(r["label"] for r in reviewed)
    samples = []
    for row in reviewed:
        entry = _features(row)
        if entry is not None:
            samples.append((row["label"], entry))
    meta = dict(method="bounded empirical midpoint search", max_profiles=MAX_PROFILES,
                tuning_label_counts={k: counts[k] for k in ("TP", "FP")},
                modelled_observations=len(samples), fields=list(FIELDS),
                max_ranks_per_class=GRID_QUANTILES, max_changed_cutoffs=4,
                anchor_rule="most frequent tuning-run baseline, ties by cutoff vector in fields order")
    if not (counts["TP"] and counts["FP"] and samples):
        return {}, dict(meta, status="insufficient_tuning_evidence", candidates=0)
    # One vote per contributing tuning run. Ties use the lexicographic cutoff vector.
    contributing = {r.get("run_id") for r in reviewed}
    anchors = Counter(_flatten(tuning_baselines[run]) for run in contributing)
    anchor = min(anchors, key=lambda p: (-anchors[p], p))
    meta["anchor"] = _profile(anchor)
    tps = _mask(label == "TP" for label, _ in samples)
    fps = _mask(label == "FP" for label, _ in samples)
    required = math.ceil(counts["TP"] * min_tp_retention - 1e-12)

    def score(mask):
        tp = _count_bits(mask & tps)
        return max(0, required - tp), _count_bits(mask & fps), -tp

    masks, grids, paired = [], [], []
    for idx, (field, default) in enumerate(zip(FIELDS, anchor)):
        channels = _channels(field)
        cuts = _grid(samples, channels, field, default)
        masks.append({v: tuple(_mask(_passes(s[k], v, field) for _, s in samples) for k in channels)
                      for v in cuts})
        grids.append([v for v in cuts if v != default])
        # Select two distinct discriminating gate outcomes per axis for pair/beam moves.
        outcomes = {}
        for v in cuts:
            gate = masks[idx][v]
            together = gate[0]
            for other in gate[1:]:
                together &= other
            if gate == masks[idx][default]:
                continue
            rank = (*score(together), abs(v - default), v)
            if gate not in outcomes or rank < outcomes[gate][0]:
                outcomes[gate] = (rank, v)
        paired.append([v for _, v in sorted(outcomes.values())[:2]])

    ranked = {}
    baseline_mask = _consensus(masks, anchor)

    def consider(changes):
        values = list(anchor)
        for index, v in changes:
            values[index] = v
        for c in CALLERS:
            if values[FIELDS.index(c + ".min_dp")] >= values[FIELDS.index(c + ".max_dp")]:
                return
        values = tuple(values)
        pred = _consensus(masks, values)
        if pred == baseline_mask:
            return
        dist = sum(abs(v - anchor[i]) / max(abs(anchor[i]), 1) for i, v in changes)
        rank = (*score(pred), len(changes), dist, values)
        if pred not in ranked or rank < ranked[pred][0]:
            ranked[pred] = (rank, values)

    for i, cuts in enumerate(grids):
        for v in cuts:
            consider([(i, v)])
    for i, j in combinations(range(len(FIELDS)), 2):
        for a, b in product(paired[i], paired[j]):
            consider([(i, a), (j, b)])
    # Extend the four leading observed decision patterns up to four changed axes.
    for size in (3, 4):
        leaders = sorted(ranked.values())[:4]
        for _, values in leaders:
            changed = [(i, v) for i, v in enumerate(values) if v != anchor[i]]
            if len(changed) != size - 1:
                continue
            for i, cuts in enumerate(paired):
                if values[i] == anchor[i]:
                    for v in cuts:
                        consider([*changed, (i, v)])

    finalists = [v for _, v in sorted(ranked.values())]
    # Pooled archives can have different baselines. A complete common anchor is a
    # meaningful comparison even when no single cutoff changes its training calls.
    if len(anchors) > 1:
        finalists.insert(0, anchor)
    profiles = {f"auto_{i:02d}": _profile(v) for i, v in enumerate(finalists[:MAX_PROFILES], 1)}
    return profiles, dict(meta, status="candidates_generated" if profiles else "no_distinct_training_decisions",
                          candidates=len(profiles))
