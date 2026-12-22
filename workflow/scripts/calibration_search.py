"""Learn a bounded shortlist of absolute DNM cutoff profiles from tuning reviews."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import math

from calibration_profiles import CALLERS, CALLER_CUTOFFS, _eligible, normalize_fp_targets


FIELDS = ("AB", "max_err", *(f"{c}.{f}" for c in CALLERS for f in CALLER_CUTOFFS))
STRAND_METRICS = {"max_fs": "hc_child_FS", "max_sor": "hc_child_SOR",
                  "min_alt_per_strand": "hc_child_ALT_STRAND_MIN"}
# This internal sentinel disables a gate, including for a missing measurement.
STRAND_OFF = -1
ROLES = ("child", "father", "mother")
MAX_PROFILES = 16
GRID_QUANTILES = 7
TARGET_GRID_QUANTILES = 31
TARGET_BEAM_WIDTH = 4
TARGET_MAX_CHANGES = 6
TARGET_FINALISTS = 4
_count_bits = getattr(int, "bit_count", lambda n: bin(n).count("1"))


def _flatten(profile, fields):
    standard = tuple(profile[f] if "." not in f else profile[f.split(".")[0]][f.split(".")[1]] for f in FIELDS)
    strand = profile["hc"].get("child_strand_bias", {})
    return standard + tuple(strand.get(f, STRAND_OFF) for f in fields[len(FIELDS):])


def _profile(values, search_fields):
    fields = dict(zip(FIELDS, values))
    profile = dict(AB=fields["AB"], max_err=fields["max_err"],
                   **{c: {f: fields[f"{c}.{f}"] for f in CALLER_CUTOFFS} for c in CALLERS})
    if len(search_fields) > len(FIELDS):
        profile["hc"]["child_strand_bias"] = {f: v for f, v in zip(search_fields[len(FIELDS):], values[len(FIELDS):])
                                              if v != STRAND_OFF}
    return profile


def _number(raw):
    try:
        value = int(raw)
    except (ValueError, TypeError):
        return None
    return value if value >= 0 else None


def _features(row, child_strand_bias=False):
    """Decision boundaries in the same units as the production predicates."""
    if str(row.get("excluded_region")) == "1":
        return None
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
    if child_strand_bias:
        for field, column in STRAND_METRICS.items():
            try:
                value = float(row[column])
            except (KeyError, TypeError, ValueError):
                value = math.nan
            values[field] = value if math.isfinite(value) and value >= 0 else None
    return values


def _channels(field):
    if field in STRAND_METRICS or field in ("AB", "max_err") or field.endswith("_dp"):
        return (field,)
    caller, name = field.split(".")
    roles = {"min_01_gq": ("child",), "min_00_gq": ("father", "mother"), "min_PL": ROLES}[name]
    metric = "pl" if name == "min_PL" else "gq"
    return tuple(f"{caller}_{role}_{metric}" for role in roles)


def _grid(samples, channels, field, anchor, ranks, retention_counts):
    # Sample ranks within each class so a large FP list cannot crowd out rare TPs.
    points = set()
    for label in ("TP", "FP"):
        vals = sorted({s[key] for kind, s in samples if kind == label for key in channels
                       if s[key] is not None and math.isfinite(s[key])})
        if vals:
            points.update(vals[i * (len(vals) - 1) // (ranks - 1)] for i in range(ranks))
        if retention_counts:
            # Use the two observations bracketing each proposed retained count,
            # with tied measurements weighted by their number of reviewed rows.
            for key in channels:
                observed = sorted(s[key] for kind, s in samples if kind == label
                                  and s[key] is not None and math.isfinite(s[key]))
                for count in retention_counts[label]:
                    upper_bound = field in ("max_err", "max_fs", "max_sor") or field.endswith(".max_dp")
                    cut = count if upper_bound else len(observed) - count
                    points.update(observed[i] for i in (cut - 1, cut) if 0 <= i < len(observed))
    if not points:
        return [anchor]
    if field in STRAND_METRICS:
        # The strand cutoffs are inclusive, so observed values define the boundaries.
        if field == "min_alt_per_strand":
            points = {int(value) for value in points}
        return sorted(points | {anchor, STRAND_OFF})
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
    if field in STRAND_METRICS and cutoff == STRAND_OFF:
        return True
    if value is None:
        return False
    if field in ("max_fs", "max_sor"):
        return value <= cutoff
    if field == "AB":
        return value > cutoff
    if field == "max_err" or field.endswith(".max_dp"):
        return value < cutoff
    return value >= cutoff


def _consensus(masks, values, fields):
    gate = {f: m[v] for f, m, v in zip(fields, masks, values)}
    hits = gate["AB"][0] & gate["max_err"][0]
    for f in fields[len(FIELDS):]:
        hits &= gate[f][0]
    for caller in CALLERS:
        hits &= gate[caller + ".min_dp"][0] & gate[caller + ".max_dp"][0]
        gqs = (*gate[caller + ".min_01_gq"], *gate[caller + ".min_00_gq"])
        for gq, pl in zip(gqs, gate[caller + ".min_PL"]):
            hits &= gq | pl
    return hits


def _target_rank(entry, fp_limit, fp_ceiling_only):
    rank, _ = entry
    tp_shortfall, fp, negative_tp, changes, distance, values = rank
    # FP-only search can keep exploring feasible profiles below the primary TP floor.
    return (0 if fp_ceiling_only else tp_shortfall, max(0, fp - fp_limit),
            negative_tp, fp, changes, distance, values)


def learn_profiles(tuning_rows, tuning_baselines, *, min_tp_retention=0.95, fp_targets=(), fp_ceiling_only=False,
                   child_strand_bias=False):
    """Propose common profiles. The caller provides only tuning rows and their runs' baselines.

    A compact gate model proposes profiles; production slivar replay decides which one wins.
    Rows outside the callable pool or missing callers still count towards the TP retention floor.
    """
    if not 0 <= min_tp_retention <= 1 or not math.isfinite(min_tp_retention):
        raise ValueError("min_tp_retention must be between 0 and 1")
    targets = sorted(normalize_fp_targets(fp_targets))
    if fp_ceiling_only and not targets:
        raise ValueError("--fp-ceiling-only requires --max-fp-retention")
    reviewed = [r for r in tuning_rows if _eligible(r)]
    contributing = {r.get("run_id") for r in reviewed}
    use_strand = child_strand_bias or any("child_strand_bias" in tuning_baselines[run]["hc"] for run in contributing)
    fields = (*FIELDS, *STRAND_METRICS) if use_strand else FIELDS
    samples = []
    for row in reviewed:
        entry = _features(row, use_strand)
        if entry is not None:
            samples.append((row["label"], entry))
    profiles, details = _propose(reviewed, samples, tuning_baselines, fields, min_tp_retention, (), {})
    if not targets:
        return profiles, details
    return _propose(reviewed, samples, tuning_baselines, fields, min_tp_retention, targets, profiles, fp_ceiling_only)


def _propose(reviewed, samples, tuning_baselines, fields, min_tp_retention, targets, standard_profiles, fp_ceiling_only=False):
    counts = Counter(r["label"] for r in reviewed)
    grid_ranks = TARGET_GRID_QUANTILES if targets else GRID_QUANTILES
    meta = dict(method="bounded empirical midpoint search", max_profiles=MAX_PROFILES,
                tuning_label_counts={k: counts[k] for k in ("TP", "FP")},
                modelled_observations=len(samples), fields=list(fields),
                max_ranks_per_class=grid_ranks, max_changed_cutoffs=4,
                anchor_rule="most frequent tuning-run baseline, ties by cutoff vector in fields order")
    if targets:
        meta.update(method="bounded target-aware empirical midpoint search",
                    fp_retention_targets=targets, fp_ceiling_only=fp_ceiling_only,
                    max_changed_cutoffs=TARGET_MAX_CHANGES,
                    target_beam_width=TARGET_BEAM_WIDTH, extra_finalists_per_target=TARGET_FINALISTS,
                    preserved_standard_profiles=len(standard_profiles),
                    max_profiles=MAX_PROFILES + 1 + len(targets) * TARGET_FINALISTS)
        if fp_ceiling_only:
            meta["additional_ceiling_only_finalists_per_target"] = TARGET_FINALISTS
            meta["max_profiles"] += len(targets) * TARGET_FINALISTS
    if not (counts["TP"] and counts["FP"] and samples):
        return {}, dict(meta, status="insufficient_tuning_evidence", candidates=0)
    # One vote per contributing tuning run. Ties use the lexicographic cutoff vector.
    contributing = {r.get("run_id") for r in reviewed}
    anchors = Counter(_flatten(tuning_baselines[run], fields) for run in contributing)
    anchor = min(anchors, key=lambda p: (-anchors[p], p))
    meta["anchor"] = _profile(anchor, fields)
    tps = _mask(label == "TP" for label, _ in samples)
    fps = _mask(label == "FP" for label, _ in samples)
    required = math.ceil(counts["TP"] * min_tp_retention - 1e-12)
    # For a strict cap (e.g. <30% of 10 FPs), 3 FPs already fails.
    fp_limits = sorted({math.ceil(Fraction(str(cap)) * counts["FP"]) - 1 for cap in targets})
    retention_counts = {"TP": [required], "FP": fp_limits} if targets else {}

    def score(mask):
        tp = _count_bits(mask & tps)
        return max(0, required - tp), _count_bits(mask & fps), -tp

    masks, grids, paired, distinct = [], [], [], []
    for idx, (field, default) in enumerate(zip(fields, anchor)):
        channels = _channels(field)
        cuts = _grid(samples, channels, field, default, grid_ranks, retention_counts)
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
        distinct.append([v for _, v in sorted(outcomes.values())])
        paired.append(distinct[-1][:2])

    ranked = {}
    baseline_mask = _consensus(masks, anchor, fields)

    def consider(changes):
        values = list(anchor)
        for index, v in changes:
            values[index] = v
        for c in CALLERS:
            if values[FIELDS.index(c + ".min_dp")] >= values[FIELDS.index(c + ".max_dp")]:
                return
        values = tuple(values)
        pred = _consensus(masks, values, fields)
        if pred == baseline_mask:
            return
        dist = sum(abs(v - anchor[i]) / max(abs(anchor[i]), 1) for i, v in changes)
        rank = (*score(pred), len(changes), dist, values)
        if pred not in ranked or rank < ranked[pred][0]:
            ranked[pred] = (rank, values)

    for i, cuts in enumerate(grids):
        for v in cuts:
            consider([(i, v)])
    for i, j in combinations(range(len(fields)), 2):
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

    if targets:
        # GQ or PL can independently rescue each genotype; a one-axis move can
        # have no effect until its complementary quality gate is changed too.
        for caller in CALLERS:
            pl = FIELDS.index(f"{caller}.min_PL")
            for quality in ("min_00_gq", "min_01_gq"):
                gq = FIELDS.index(f"{caller}.{quality}")
                for a, b in product(distinct[gq], distinct[pl]):
                    consider([(gq, a), (pl, b)])
        # Preserve both ordinary and joint-target shortlist names when adding
        # ceiling-only candidates. Each beam extends the same mask catalogue.
        finalists = [_flatten(profile, fields) for profile in standard_profiles.values()]
        for ceiling_only in ((False, True) if fp_ceiling_only else (False,)):
            # Expand leaders at each depth for each distinct FP budget; a
            # globally ranked beam alone can drop useful intermediate moves.
            for depth in range(1, TARGET_MAX_CHANGES):
                layer = [entry for entry in ranked.values() if entry[0][3] == depth]
                leaders = set()
                for limit in fp_limits:
                    best = sorted(layer, key=lambda entry: _target_rank(entry, limit, ceiling_only))[:TARGET_BEAM_WIDTH]
                    leaders.update(values for _, values in best)
                for values in sorted(leaders):
                    changed = [(i, v) for i, v in enumerate(values) if v != anchor[i]]
                    for i, cuts in enumerate(distinct):
                        if values[i] == anchor[i]:
                            for v in cuts:
                                consider([*changed, (i, v)])
            if not ceiling_only and ranked:
                best_global = min(ranked.values())[1]
                if best_global not in finalists:
                    finalists.append(best_global)
            for limit in fp_limits:
                best = sorted(ranked.values(), key=lambda entry: _target_rank(entry, limit, ceiling_only))[:TARGET_FINALISTS]
                finalists.extend(values for _, values in best if values not in finalists)
    else:
        finalists = [v for _, v in sorted(ranked.values())[:MAX_PROFILES]]
        # Pooled archives can have different baselines. A complete common anchor
        # is a meaningful comparison independently of its observed calls.
        if len(anchors) > 1:
            finalists.insert(0, anchor)
        finalists = finalists[:MAX_PROFILES]
    profiles = {f"auto_{i:02d}": _profile(v, fields) for i, v in enumerate(finalists, 1)}
    return profiles, dict(meta, status="candidates_generated" if profiles else "no_distinct_training_decisions",
                          candidates=len(profiles))
