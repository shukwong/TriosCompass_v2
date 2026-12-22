"""Replay production DNM filters and compare profiles on family-separated reviews."""

import csv
import gzip
import hashlib
import json
import math
import re
import subprocess
import tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path

from dnm_filter import child_strand_expression, dnm_expression, dnm_predicates
from repeat_bed import repeat_target_args


CALLERS = ("dv", "hc")
STAGES = (*CALLERS, "consensus")
CALLER_CUTOFFS = ("min_00_gq", "min_01_gq", "min_PL", "min_dp", "max_dp")


def _number(value):
    return type(value) in (int, float) and math.isfinite(value)


def resolve_profiles(baseline, overrides):
    """Validate partial overrides and produce complete, executable cutoff dictionaries."""
    allowed = {"AB", "max_err", *CALLERS}
    if not isinstance(baseline, dict):
        raise ValueError("The original run's call_dnm settings must be a mapping")
    missing = sorted(allowed - baseline.keys())
    if missing:
        raise ValueError("Provide the original run's complete call_dnm settings. Missing: " + ", ".join(missing))
    if set(baseline) - allowed - {"interval", "exclude_regions_bed", "cluster_reports", "cluster_distance_bp"}:
        raise ValueError("Unsupported baseline call_dnm keys")
    profiles = {}
    for name, change in [("baseline", {})] + list(overrides.items()):
        if name in profiles or not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name):
            raise ValueError(f"Invalid or reserved profile name {name!r}")
        if not isinstance(change, dict) or set(change) - allowed:
            raise ValueError(f"Unsupported override for {name}")
        profile = {}
        for field, upper in (("AB", 0.5), ("max_err", 1)):
            value = change.get(field, baseline[field])
            if not _number(value) or not 0 <= value <= upper:
                raise ValueError(f"{name}.{field} must be in [0, {upper}]")
            profile[field] = value
        for caller in CALLERS:
            partial = change.get(caller, {})
            if not isinstance(partial, dict):
                raise ValueError(f"{name}.{caller} must be a mapping")
            fields = dict(baseline[caller], **partial)
            numeric_keys = set(fields)
            if caller == "hc" and "child_strand_bias" in fields:
                child_strand_expression(fields)
                numeric_keys.remove("child_strand_bias")
            if numeric_keys != set(CALLER_CUTOFFS):
                raise ValueError(f"Invalid cutoff keys for {name}.{caller}")
            for field in CALLER_CUTOFFS:
                if not _number(fields[field]) or fields[field] < 0:
                    raise ValueError(f"Invalid numeric cutoff {name}.{caller}.{field}")
            if fields["min_dp"] >= fields["max_dp"]:
                raise ValueError(f"{name}.{caller}.min_dp must be less than max_dp")
            profile[caller] = fields
        profiles[name] = profile
    return profiles


def _run(tool, *args):
    if isinstance(tool, (str, Path)):
        tool = [tool]
    subprocess.run([str(arg) for arg in [*tool, *args]], check=True)


def _records(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as stream:
        for line in stream:
            if not line.startswith("#"):
                fields = line.rstrip("\n").split("\t", 8)
                yield (fields[0], int(fields[1]), fields[3], fields[4]), fields[7]


def _review_input(bcftools, original, regions, dest):
    # Query split records by normalized POS. The callable BED below uses production overlap semantics.
    _run(bcftools, "view", "--regions-overlap", "0", "-R", regions, "-Oz", "-o", dest, original)


def _diagnostics(slivar, source, ped, predicates, path):
    """Evaluate each named gate in the Slivar engine on review sites only."""
    flags = ["--trio", "tc_cal_evaluated:true"]
    for name, expr in predicates.items():
        flags.extend(["--trio", f"tc_cal_{name}:!({expr})"])
    _run(slivar, "expr", "--vcf", source, "--ped", ped, "--out-vcf", path, *flags)
    reasons = {}
    for key, info in _records(path):
        tags = {tag.partition("=")[0] for tag in info.split(";")}
        if "tc_cal_evaluated" in tags:
            reasons[key] = [name for name in predicates if "tc_cal_" + name in tags]
    return reasons


def replay_family(profile, *, dv_vcf, hc_vcf, ped, interval, workdir, regions=None,
                  review_regions=None, slivar=("slivar",), bcftools=("bcftools",),
                  child_gvcf=None, child=None, reference=None, exclude_regions_bed=None):
    """Return indexed per-stage callsets plus diagnostic gates for the reviewed sites.

    regions restricts the actual replay to normalized allele positions. Omitting
    it evaluates the full candidate pool. review_regions limits diagnostic output.
    exclude_regions_bed is an optional prepared BED of normalized POS anchors.
    """
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    outputs = {}
    with tempfile.TemporaryDirectory(prefix="replay-", dir=workdir) as tmp:
        tmp = Path(tmp)
        reviewed = review_regions if review_regions is not None else regions
        for caller, original in zip(CALLERS, (dv_vcf, hc_vcf)):
            source = original
            if regions is not None:
                source = tmp / f"{caller}.subset.vcf.gz"
                _review_input(bcftools, original, regions, source)
            raw = tmp / f"{caller}.slivar.vcf"
            _run(slivar, "expr", "--vcf", source, "--ped", ped, "--pass-only", "--out-vcf", raw,
                 "--trio", dnm_expression(profile, caller))
            strand_filter = None
            if caller == "hc" and "child_strand_bias" in profile["hc"]:
                from child_strand_bias import annotate_vcf

                if not child_gvcf or not child:
                    raise ValueError("Child strand-bias replay requires the PED child and indexed child gVCF")
                annotated = tmp / "hc.child_strand.vcf"
                annotate_vcf(raw, annotated, child_gvcf, child, reference=reference)
                raw = annotated
                strand_filter = child_strand_expression(profile["hc"])
            compressed = tmp / f"{caller}.all_intervals.vcf.gz"
            _run(bcftools, "view", *(["-i", strand_filter] if strand_filter else []), "-Oz", "-o", compressed, raw)
            _run(bcftools, "index", "-t", compressed)
            result = tmp / f"{caller}.vcf.gz"
            _run(bcftools, "view", "-R", interval, *repeat_target_args(exclude_regions_bed),
                 "-Oz", "-o", result, compressed)
            _run(bcftools, "index", "-t", result)
            reasons = {}
            if reviewed is not None:
                diagnostic_input = source
                if reviewed != regions:
                    diagnostic_input = tmp / f"{caller}.diagnostic_input.vcf.gz"
                    _review_input(bcftools, original, reviewed, diagnostic_input)
                reasons = _diagnostics(slivar, diagnostic_input, ped, dnm_predicates(profile, caller),
                                       tmp / f"{caller}.diagnostics.vcf")
                if strand_filter:
                    strand_failures = tmp / "hc.strand_failures.vcf"
                    _run(bcftools, "view", "-T", reviewed, "--targets-overlap", "0", "-e", strand_filter,
                         "-Ov", "-o", strand_failures, raw)
                    for key, _ in _records(strand_failures):
                        failures = reasons.setdefault(key, [])
                        if "child_strand_bias" not in failures:
                            failures.append("child_strand_bias")
            outputs[f"{caller}_reasons"] = reasons
        merged = tmp / "merged.bcf"
        inputs = [tmp / f"{caller}.vcf.gz" for caller in CALLERS]
        # A missing caller excludes every allele from the two-caller consensus.
        # Header-only merge preserves the six samples and avoids an empty-input
        # crash in some bcftools builds.
        header_only = any(next(_records(path), None) is None for path in inputs)
        _run(bcftools, "merge", *(["--print-header"] if header_only else []),
             "--force-samples", "-m", "none", "-Ob", "-o", merged, *inputs)
        both = tmp / "consensus.vcf.gz"
        _run(bcftools, "filter", "-i", "N_MISSING == 0", "-Oz", "-o", both, merged)
        _run(bcftools, "index", "-t", both)
        for stage in STAGES:
            path = workdir / f"{stage}.vcf.gz"
            for suffix in ("", ".tbi"):
                (tmp / (path.name + suffix)).replace(str(path) + suffix)
            outputs[stage] = path
    return outputs



def _write_tsv(path, columns, rows):
    with open(path, "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _allele(row):
    return (row["chrom"], int(row["pos_1based"]), row["ref"], row["alt"])


def _family_run(row):
    return (row["run_id"], row["family_id"]) if "run_id" in row else row["family_id"]


def _decisions(result, row):
    key = _allele(row)
    return {stage: int(key in result[stage]) for stage in STAGES}


def _reasons(row, caller, result, passes, excluded):
    if passes:
        return "pass"
    if str(row.get(caller + "_present")) == "0":
        if caller == "hc" and str(row.get("hc_raw_present")) == "1":
            return "hc_site_filter"
        return "allele_absent"
    failures = list(result.get(caller + "_reasons", {}).get(_allele(row), ()))
    if str(row.get("callable")) == "0":
        failures.append("outside_callable_interval")
    if excluded:
        failures.append("excluded_region")
    return ",".join(failures) or "no_passing_trio_record"


def _decision_row(row, name, result, split):
    decision = _decisions(result, row)
    fields = ("run_id", "family_id", "child_id", "chrom", "pos_1based", "ref", "alt", "label")
    output = {field: row[field] for field in fields if field in row}
    output.update(profile=name, split=split, **decision)
    mask_column = "original_excluded_region" if name == "baseline" else "excluded_region"
    excluded = str(row.get(mask_column)) == "1"
    for caller in CALLERS:
        output[caller + "_reason"] = _reasons(row, caller, result, decision[caller], excluded)
    if decision["consensus"]:
        output["consensus_reason"] = "pass"
    elif all(decision[caller] for caller in CALLERS):
        output["consensus_reason"] = "merge_incomplete_genotype_or_allele_mismatch"
    else:
        output["consensus_reason"] = ",".join(c for c in CALLERS if not decision[c]) + "_failed"
    return output


def _eligible(row):
    return row["label"] in ("TP", "FP") and row.get("evidence_status") != "ambiguous"


def _variant_type(row):
    if len(row["ref"]) == len(row["alt"]) == 1:
        return "SNV"
    if len(row["ref"]) != len(row["alt"]):
        return "indel"
    return "other"


def _biological_allele(row):
    return (row["family_id"], row["child_id"], *_allele(row))


def _unique_label_counts(rows):
    return {label: len({_biological_allele(row) for row in rows if row["label"] == label and _eligible(row)})
            for label in ("TP", "FP")}


def _score(rows, calls, name):
    counts = {"TP": 0, "FP": 0, "TP_retained": 0, "FP_retained": 0}
    for row in rows:
        if _eligible(row):
            label = row["label"]
            counts[label] += 1
            counts[label + "_retained"] += _allele(row) in calls[_family_run(row)][name]["consensus"]
    for label in ("TP", "FP"):
        denominator = counts[label]
        counts[label + "_fraction"] = counts[label + "_retained"] / denominator if denominator else None
    return counts


def _cutoff_changes(profile, baseline):
    shared = sum(profile[key] != baseline[key] for key in ("AB", "max_err"))
    per_caller = sum(profile[caller][key] != baseline[caller][key]
                     for caller in CALLERS for key in CALLER_CUTOFFS)
    strand = profile["hc"].get("child_strand_bias", {})
    original = baseline["hc"].get("child_strand_bias", {})
    return shared + per_caller + sum(strand.get(key) != original.get(key) for key in strand.keys() | original.keys())


def validate_score_options(min_tp_retention, min_labels_per_class):
    if not _number(min_tp_retention) or not 0 <= min_tp_retention <= 1:
        raise ValueError("min_tp_retention must be a fraction in [0, 1]")
    if type(min_labels_per_class) is not int or min_labels_per_class < 1:
        raise ValueError("min_labels_per_class must be a positive integer")


def normalize_fp_targets(targets):
    if not isinstance(targets, (list, tuple)) or not all(type(t) in (int, float) and 0 < t <= 1 for t in targets):
        raise ValueError("max_fp_retention must be a list of fractions greater than 0 and at most 1")
    return list(dict.fromkeys(float(t) for t in targets))


def meets_fp_target(retained, total, target):
    """Compare a count ratio with a strict decimal target without rounding the boundary."""
    limit = Fraction(str(target))
    return total > 0 and retained * limit.denominator < total * limit.numerator


def _target_report(out, choices, profiles, tuning, validation, enough_labels, min_tp, fp_ceiling_only):
    """Report independently scored, tuning-selected profiles, including explicit infeasible targets."""
    import yaml

    rows = []
    written = set()
    for target, name in choices.items():
        train = tuning.get(name, {})
        check = validation.get(name, {})
        train_meets_tp = train["TP_fraction"] >= min_tp if train.get("TP") else None
        meets_tp = check["TP_fraction"] >= min_tp if check.get("TP") else None
        meets_fp = meets_fp_target(check["FP_retained"], check["FP"], target) if check.get("FP") else None
        if name is None:
            status = "no_tuning_profile_meets_target"
        elif not validation:
            status = "no_heldout_families"
        elif not enough_labels:
            status = "insufficient_labels_for_validation"
        elif not fp_ceiling_only and not meets_tp and not meets_fp:
            status = "heldout_tp_and_fp_targets_missed"
        elif not meets_fp:
            status = "heldout_fp_target_missed"
        elif not meets_tp:
            status = "heldout_fp_target_met_below_tp_floor" if fp_ceiling_only else "heldout_tp_retention_below_floor"
        else:
            status = "heldout_targets_met"

        config_file = None
        if name is not None and name != "baseline":
            config_file = f"target_profiles/{name}.yaml"
            if name not in written:
                path = out / config_file
                path.parent.mkdir(exist_ok=True)
                with path.open("w") as stream:
                    yaml.safe_dump({"call_dnm": profiles[name]}, stream, sort_keys=False)
                written.add(name)
        row = dict(fp_target=target, profile=name, status=status, config_file=config_file,
                   fp_ceiling_only=fp_ceiling_only, tuning_meets_tp_floor=train_meets_tp,
                   heldout_meets_tp_floor=meets_tp, heldout_meets_fp_target=meets_fp)
        for split, score, baseline in (("tuning", train, tuning["baseline"]),
                                       ("heldout", check, validation.get("baseline", {}))):
            for key in ("TP", "TP_retained", "TP_fraction", "FP", "FP_retained", "FP_fraction"):
                # Denominators belong to the split, even when no profile was feasible.
                row[f"{split}_{key}"] = baseline.get(key) if key in ("TP", "FP") else score.get(key)
                row[f"baseline_{split}_{key}"] = baseline.get(key)
        rows.append(row)
    _write_tsv(out / "fp_target_summary.tsv", list(rows[0]), rows)
    return rows


def compare_profiles(rows, profiles, replays, archives, *, output_dir, heldout_families=(),
                     min_tp_retention=0.95, min_labels_per_class=5, full_pool=False, baselines=None, auto_search=False,
                     fp_targets=(), fp_ceiling_only=False, comparison_baseline="baseline"):
    """Audit baseline parity before comparing profiles; never rank on held-out families.

    For a full-pool replay, also compare every archived allele's multiplicity.
    For a regional replay, verify membership on the reviewed allele keys only.
    Replays can be precomputed or supplied by a callback (unit, profile, full_pool).
    Automatic search screens reviewed sites before replaying selected profiles genome-wide.
    """
    families = {row["family_id"] for row in rows}
    # Legacy calls key by family string. A manifest can contain the same family
    # in multiple archived runs, each with its own files and baseline decisions.
    manifest = baselines is not None
    if any(("run_id" in row) != manifest for row in rows):
        raise ValueError("Manifest reviews require a run_id and per-run baselines")
    identities = {_family_run(row): {k: row[k] for k in ("run_id", "family_id") if k in row} for row in rows}
    reviewed_keys = {key: set() for key in identities}
    for row in rows:
        reviewed_keys[_family_run(row)].add(_allele(row))
    if (not callable(replays) and set(identities) - set(replays)) or set(identities) - set(archives):
        raise ValueError("Every reviewed family and run must have replayed and archived callsets")
    if manifest:
        if set(identities) != set(baselines):
            raise ValueError("Every reviewed family and run must have its own baseline")
        labels = {}
        for row in rows:
            if row["label"] in ("TP", "FP"):
                allele = _biological_allele(row)
                previous = labels.setdefault(allele, row["label"])
                if previous != row["label"]:
                    raise ValueError(f"Conflicting TP and FP labels across runs for {allele}; adjudicate the reviews")
    heldout = set(heldout_families)
    if not rows or not heldout <= families or heldout == families:
        raise ValueError("Review rows and at least one tuning family are required; held-out families must be reviewed")
    validate_score_options(min_tp_retention, min_labels_per_class)
    fp_targets = normalize_fp_targets(fp_targets)
    if fp_ceiling_only and not fp_targets:
        raise ValueError("--fp-ceiling-only requires --max-fp-retention")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    recommended = out / "recommended.yaml"
    if recommended.exists():
        recommended.unlink()

    def read_calls(unit, name, genome_wide):
        source = replays(unit, name, genome_wide) if callable(replays) else replays[unit][name]
        result = dict(source)
        for stage in STAGES:
            result[stage] = Counter(key for key, _ in _records(source[stage]))
        return result

    calls = {}
    audited = {}
    differences = []
    audit_rows = []
    for unit, identity in sorted(identities.items()):
        calls[unit] = {"baseline": read_calls(unit, "baseline", full_pool)}
        archived = {stage: Counter(key for key, _ in _records(archives[unit][stage])) for stage in STAGES}
        audited[unit] = archived
        for stage in STAGES:
            replayed = calls[unit]["baseline"][stage]
            keys = (archived[stage].keys() | replayed.keys()) if full_pool else reviewed_keys[unit]
            digests = [hashlib.sha256(), hashlib.sha256()]
            totals = [0, 0]
            mismatch_count = 0
            for key in sorted(keys):
                for i, count in enumerate((archived[stage][key], replayed[key])):
                    if count:
                        digests[i].update(("\t".join(map(str, (*key, count))) + "\n").encode())
                        totals[i] += count
                if replayed[key] != archived[stage][key]:
                    mismatch_count += 1
                    differences.append(dict(zip(("chrom", "pos_1based", "ref", "alt"), key), **identity,
                                            stage=stage, archive_count=archived[stage][key], replay_count=replayed[key]))
            audit_rows.append(dict(**identity, stage=stage, scope="full_pool" if full_pool else "reviewed_alleles",
                                   archived_count=totals[0], replay_count=totals[1], mismatched_keys=mismatch_count,
                                   archived_sha256=digests[0].hexdigest(), replay_sha256=digests[1].hexdigest()))
    _write_tsv(out / "baseline_audit.tsv", list(audit_rows[0]), audit_rows)
    _write_tsv(out / "baseline_disagreements.tsv",
               [*next(iter(identities.values())), "stage", "chrom", "pos_1based", "ref", "alt", "archive_count", "replay_count"],
               differences)
    evidence = []
    for row in rows:
        unit = _family_run(row)
        base = _decision_row(row, "baseline", calls[unit]["baseline"], "")
        added = {f"baseline_{stage}": base[stage] for stage in STAGES}
        added.update({f"archived_{stage}": int(_allele(row) in audited[unit][stage]) for stage in STAGES})
        added.update({f"baseline_{stage}_reason": base[stage + "_reason"] for stage in STAGES})
        evidence.append(dict(row, **added))
    columns = dict.fromkeys(field for row in evidence for field in row)
    _write_tsv(out / "reviewed_evidence.tsv", list(columns), evidence)
    if differences:
        raise ValueError(f"Baseline replay differs from the archive in {len(differences)} stage/allele counts; see baseline_disagreements.tsv")

    tuning = [row for row in rows if row["family_id"] not in heldout]
    validation = [row for row in rows if row["family_id"] in heldout]
    tuning_units = sorted({_family_run(row) for row in tuning})
    for unit in tuning_units:
        for name in profiles:
            if name != "baseline":
                calls[unit][name] = read_calls(unit, name, full_pool and not auto_search)
    scores = {name: _score(tuning, calls, name) for name in profiles}
    # When comparing a new BED, the original run is an audit/reference, while
    # every deployable candidate (including the unchanged numeric cutoffs) uses the BED.
    evaluable = [name for name, score in scores.items() if score["TP"] and score["FP"]
                 and (name != "baseline" or name == comparison_baseline)]
    eligible_profiles = [name for name in evaluable if scores[name]["TP_fraction"] >= min_tp_retention]
    tuning_baselines = {"baseline": profiles["baseline"]}
    if manifest:
        tuning_baselines = {row["run_id"]: baselines[_family_run(row)] for row in tuning
                            if not auto_search or _eligible(row)}

    def changes_from_baseline(name):
        if name == comparison_baseline:
            return 0
        return sum(_cutoff_changes(profiles[name], baseline) for baseline in tuning_baselines.values())

    def rank(name):
        # In search mode, choose a sensitivity gain at equal FP count before
        # breaking ties by the number of cutoff changes.
        changes = changes_from_baseline(name)
        tp = -scores[name]["TP_retained"]
        fp = scores[name]["FP_retained"]
        tie = (comparison_baseline != "baseline" and name != comparison_baseline, name)
        return (fp, tp, changes, *tie) if auto_search else (fp, changes, tp, *tie)

    chosen = min(eligible_profiles, key=rank, default=None)
    target_choices = {}
    target_candidates = evaluable if fp_ceiling_only else eligible_profiles
    for target in fp_targets:
        feasible = (name for name in target_candidates
                    if meets_fp_target(scores[name]["FP_retained"], scores[name]["FP"], target))
        target_choices[target] = min(feasible, key=lambda name: (
            -scores[name]["TP_retained"], scores[name]["FP_retained"],
            changes_from_baseline(name), name != comparison_baseline, name), default=None)

    # Freeze all choices before held-out replay, and replay a shared winner only once.
    validation_names = list(dict.fromkeys(
        name for name in ("baseline", comparison_baseline, chosen, *target_choices.values()) if name is not None))
    validation_units = sorted({_family_run(row) for row in validation})
    for name in validation_names[1:]:
        if auto_search and full_pool:
            for unit in tuning_units:
                genome = read_calls(unit, name, True)
                regional = calls[unit][name]
                if any(genome[stage][key] != regional[stage][key] for stage in STAGES for key in reviewed_keys[unit]):
                    raise ValueError(f"Regional and full-pool replay disagree on reviewed alleles in {unit!r}")
                calls[unit][name] = genome
        for unit in validation_units:
            calls[unit][name] = read_calls(unit, name, full_pool)
    validation_scores = {name: _score(validation, calls, name) for name in validation_names} if validation else {}
    enough_labels = all(n >= min_labels_per_class for split in (tuning, validation)
                        for n in _unique_label_counts(split).values())
    reason = "validated_improvement"
    if not chosen:
        reason = "no_evaluable_profile_meets_training_floor"
    elif chosen == "baseline":
        reason = "baseline_preferred_on_tuning_families"
    elif not validation:
        reason = "no_heldout_families"
    else:
        check = validation_scores[chosen]
        base = validation_scores["baseline"]
        if not enough_labels:
            reason = "insufficient_labels_for_validation"
        elif check["TP_fraction"] < min_tp_retention:
            reason = "heldout_tp_retention_below_floor"
        elif not (check["FP_retained"] < base["FP_retained"] or (
                check["FP_retained"] == base["FP_retained"] and check["TP_retained"] > base["TP_retained"])):
            reason = "no_heldout_improvement"

    decisions, summary, workload = [], [], []
    for split, partition, names in (("tuning", tuning, profiles), ("heldout", validation, validation_names)):
        if not partition:
            continue
        for name in names:
            for row in partition:
                unit = _family_run(row)
                entry = _decision_row(row, name, calls[unit][name], split)
                base = _decisions(calls[unit]["baseline"], row)
                entry["change"] = ("gained" if entry["consensus"] else "lost") if entry["consensus"] != base["consensus"] else "unchanged"
                decisions.append(entry)
            for category in ("all", "SNV", "indel", "other"):
                subset = [row for row in partition if category == "all" or _variant_type(row) == category]
                stats = _score(subset, calls, name)
                if manifest:
                    stats.update({f"unique_{label}": count for label, count in _unique_label_counts(subset).items()})
                summary.append(dict(profile=name, split=split, variant_type=category,
                                    excluded_reviews=sum(not _eligible(r) for r in subset), **stats))
            for unit in sorted({_family_run(row) for row in partition}):
                result = calls[unit][name]["consensus"]
                baseline = calls[unit]["baseline"]["consensus"]
                genome_wide = full_pool and (not auto_search or name in validation_names)
                workload.append(dict(**identities[unit], profile=name, split=split,
                                     reviewed_consensus=sum(key in result for key in reviewed_keys[unit]),
                                     full_pool_consensus=sum(result.values()) if genome_wide else None,
                                     full_pool_change=sum(result.values()) - sum(baseline.values()) if genome_wide else None))
    for filename, data in (("profile_summary.tsv", summary), ("decisions.tsv", decisions), ("workload.tsv", workload)):
        _write_tsv(out / filename, list(data[0]), data)
    report = dict(status=reason, tuning_choice=chosen, recommended_profile=chosen if reason == "validated_improvement" else None,
                  min_tp_retention=min_tp_retention, min_labels_per_class=min_labels_per_class,
                  tuning_families=sorted(families - heldout), heldout_families=sorted(heldout),
                  baseline_audit_scope="full_pool" if full_pool else "reviewed_alleles",
                  baseline_disagreements=0, profiles=profiles)
    if auto_search:
        report["search_file"] = "search.json"
    if manifest:
        report["profiles"] = {name: profile for name, profile in profiles.items() if name != "baseline"}
        report["baselines_by_run"] = {run: baseline for (run, fam), baseline in sorted(baselines.items())}
        report["review_unit"] = "run, family, child, normalized allele"
    if target_choices:
        report["fp_targets"] = _target_report(out, target_choices, profiles, scores, validation_scores,
                                              enough_labels, min_tp_retention, fp_ceiling_only)
    if reason == "validated_improvement":
        import yaml
        with open(recommended, "w") as stream:
            yaml.safe_dump({"call_dnm": profiles[chosen]}, stream, sort_keys=False)
    (out / "selection.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return report
