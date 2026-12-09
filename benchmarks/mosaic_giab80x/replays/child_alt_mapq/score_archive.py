"""Score child and parental PASS profiles from the archived 2610686 GIAB trio evidence."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "genome" / "followup_default"
sys.path.insert(0, str(HERE.parent / "coverage_gates"))
import score as replay
sys.path.insert(0, str(HERE.parents[1] / "rebenchmark"))
from score_child import BINS, SCORE_BINS, bin_vaf, wilson

PROFILES = {
    "default": {},
    "child_amq50": {"min_child_alt_mapq": 50},
    "child_alt5_amq50": {"min_child_alt": 5, "min_child_alt_mapq": 50},
    "strict": {"min_child_alt": 5, "max_parental_alt": 0},
    "strict_child_amq50": {"min_child_alt": 5, "max_parental_alt": 0, "min_child_alt_mapq": 50},
}
PARENT_PROFILES = {
    "default": {},
    "child_amq50": {"min_child_alt_mapq": 50},
    "carrier_amq50": {"min_parent_alt_mapq": 50},
    "both_amq50": {"min_child_alt_mapq": 50, "min_parent_alt_mapq": 50},
}


def records(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def verify_inputs():
    manifest = json.loads((ARCHIVE / "manifest.json").read_text())
    for name in ("GIAB.evidence.tsv.gz", "child/child_queries.tsv.gz", "child/child_per_truth.tsv"):
        digest = hashlib.sha256()
        with (ARCHIVE / name).open("rb") as stream:
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                digest.update(chunk)
        if digest.hexdigest() != manifest["sha256"][name]:
            raise ValueError(f"Archived input checksum mismatch: {name}")
    return manifest


def rate_fields(hits, total, metric):
    estimate, lo, hi = wilson(hits, total)
    return {metric: estimate, "wilson95_low": lo, "wilson95_high": hi}


def score_parent(row, counts, discordant):
    role = replay.CLASS[row["classification"]]
    people = replay.people(row)
    child_mq, carrier_mq = (replay.caller.available_mapq(row[r + "_alt_mapq"]) for r in ("child", role))
    child_ok = child_mq is not None and child_mq >= 50
    carrier_ok = carrier_mq is not None and carrier_mq >= 50
    for profile, opts in PARENT_PROFILES.items():
        expected = (child_ok or "min_child_alt_mapq" not in opts) and (carrier_ok or "min_parent_alt_mapq" not in opts)
        label, tier, _ = replay.caller.classify(people, **opts)
        if label != row["classification"] or tier != ("PASS" if expected else "REVIEW"):
            raise ValueError(f"Parental classification differs from measured MAPQ rule: {profile}, {replay.key(row)}")
        counts[profile, role] += int(expected)
    if child_ok != carrier_ok:
        discordant.append(dict(chrom=row["chrom"], pos=row["pos"], ref=row["ref"], alt=row["alt"], carrier=role,
                               child_alt_mapq=child_mq, carrier_alt_mapq=carrier_mq,
                               failing_floor="child" if not child_ok else "carrier"))


def residual_summary(calls):
    """Count overlapping features among scored child PASS calls retained at MAPQ 50."""
    strata = {
        "all": calls,
        "exactly_four_alt": [r for r in calls if r["child_alt"] == 4],
        "alt_bq_below_30": [r for r in calls if r["child_alt_bq"] < 30],
        "mutect_only": [r for r in calls if r["sources"] == "M2"],
        "four_alt_and_bq_below_30": [r for r in calls if r["child_alt"] == 4 and r["child_alt_bq"] < 30],
        "four_alt_and_mutect_only": [r for r in calls if r["child_alt"] == 4 and r["sources"] == "M2"],
        "strict_counts": [r for r in calls if r["child_alt"] >= 5 and r["max_parent_alt"] == 0],
        "strict_counts_and_bq_at_least_30": [r for r in calls if r["child_alt"] >= 5 and r["max_parent_alt"] == 0
                                             and r["child_alt_bq"] >= 30],
    }
    return [dict(feature=feature, TP=sum(r["truth"] for r in rows), FP=sum(1 - r["truth"] for r in rows))
            for feature, rows in strata.items()]


def score():
    manifest = verify_inputs()
    evidence = ARCHIVE / "GIAB.evidence.tsv.gz"
    truth = {replay.key(r): r for r in records(ARCHIVE / "child/child_per_truth.tsv")}
    queries = {}
    for q in records(ARCHIVE / "child/child_queries.tsv.gz"):
        k = replay.key(q)
        if (k in truth) != bool(int(q["truth_allele"])):
            raise ValueError(f"Exact truth match disagrees with archived query: {k}")
        if q["tier"] == "PASS" or k in truth:
            if k in queries:
                raise ValueError(f"Duplicate query: {k}")
            queries[k] = q
    if len(truth) != 85 or not truth.keys() <= queries.keys():
        raise ValueError("Expected all 85 truth alleles in this archive's child PASS+REVIEW queries")

    burden, scored, recall, overlap, quality = (Counter() for _ in range(5))
    matched = set()
    dep_positions = Counter()
    parent_pass = Counter()
    discordant, retained = [], []
    total = baseline_pass = truth_phase_dependent = 0
    for row in records(evidence):
        total += 1
        k = replay.key(row)
        archived_pass = (row["classification"], row["tier"]) == ("child_mosaic", "PASS")
        if row["tier"] == "PASS" and row["classification"] in replay.CLASS:
            score_parent(row, parent_pass, discordant)
        if not archived_pass and k not in truth:
            continue
        if k in matched or k not in queries:
            raise ValueError(f"Missing or duplicate archived child query: {k}")
        matched.add(k)
        q = queries[k]
        people = replay.people(row)
        child, father, mother = people
        n_alt = child["alt"]
        parental_alt = max(father["alt"], mother["alt"])
        obs_bin = bin_vaf(n_alt / child["dp"])
        if (obs_bin, child["dp"], n_alt, row["tier"]) != (q["observed_bin"], int(q["child_dp"]),
                                                         int(q["child_alt"]), q["tier"]):
            raise ValueError(f"Evidence disagrees with scored query: {k}")
        is_truth = k in truth
        in_bed = q["giab_region"] == "1"
        is_scored = in_bed and obs_bin in SCORE_BINS
        stratum = ("outside_GIAB_BED" if not in_bed else "scored" if is_scored else
                   "inside_BED_below_5pct" if obs_bin == BINS[0] else "inside_BED_above_30pct")
        mapq = replay.caller.available_mapq(child["alt_mapq"])
        low_mapq = mapq is not None and mapq < 50
        baseline = row["classification"], row["tier"], row["reason"]
        if replay.caller.classify(people) != baseline:
            raise ValueError(f"Production default differs from archive: {k}")
        if is_truth:
            if q["tier"] != truth[k]["tier"]:
                raise ValueError(f"Archived per-truth tier mismatch: {k}")
            quality["truth", mapq] += 1
        if archived_pass:
            baseline_pass += 1
            quality["pass", mapq] += 1
            if is_truth:
                quality["pass_truth", mapq] += 1
            if "child" in replay.caller.phase_required_roles(people, "child_mosaic", "PASS"):
                if row["child_marker_pos"] == ".":
                    raise ValueError(f"Missing required historical marker position: {k}")
                dep_positions[k[0], row["child_marker_pos"]] += 1
                truth_phase_dependent += int(is_truth)
            if is_scored:
                if q["coverage_callable"] != "1":
                    raise ValueError(f"Scored archive PASS outside trio callable intersection: {k}")
                overlap["TP" if is_truth else "FP", low_mapq, bool(parental_alt)] += 1
        for profile, opts in PROFILES.items():
            label, tier, _ = replay.caller.classify(people, **opts)
            expected = (archived_pass and n_alt >= opts.get("min_child_alt", 4) and
                        parental_alt <= opts.get("max_parental_alt", 1) and
                        ("min_child_alt_mapq" not in opts or (mapq is not None and mapq >= 50)))
            if (label, tier) != ("child_mosaic", "PASS" if expected else "REVIEW"):
                raise ValueError(f"Production classification differs from independent rule: {profile}, {k}")
            if is_truth:
                truth_bin = bin_vaf(int(truth[k]["orthogonal_alt"]) / int(truth[k]["orthogonal_depth"]))
                if truth_bin != truth[k]["bin_orthogonal"]:
                    raise ValueError(f"Orthogonal VAF mismatch: {k}")
                for group in ("all", truth_bin):
                    recall[profile, group, tier] += 1
            if tier == "PASS":
                burden[profile, stratum] += 1
                if is_scored:
                    if profile == "child_amq50":
                        retained.append(dict(chrom=row["chrom"], pos=row["pos"], ref=row["ref"], alt=row["alt"],
                                             truth=int(is_truth), observed_vaf_bin=obs_bin, child_alt=n_alt,
                                             child_alt_bq=float(row["child_alt_bq"]), max_parent_alt=parental_alt,
                                             sources=row["sources"]))
                    for group in ("5-30%", obs_bin):
                        scored[profile, group, "TP" if is_truth else "FP"] += 1
    if matched != queries.keys() or total != manifest["callset"]["all_evidence_rows"]:
        raise ValueError("Archived queries or evidence rows did not reconcile")

    # The historical archive lacks the elected marker alleles. Match positions only.
    marker_classes = defaultdict(set)
    for row in records(evidence):
        loc = row["chrom"], row["pos"]
        if loc in dep_positions:
            marker_classes[loc].add(row["classification"])
    summary, precision_rows, recall_rows, error_rows = [], [], [], []
    for profile in PROFILES:
        counts = {s: burden[profile, s] for s in ("outside_GIAB_BED", "inside_BED_below_5pct",
                                                   "inside_BED_above_30pct", "scored")}
        tp, fp = (scored[profile, "5-30%", label] for label in ("TP", "FP"))
        if tp + fp != counts["scored"]:
            raise ValueError(f"Scored burden mismatch: {profile}")
        tpass, treview = (recall[profile, "all", t] for t in ("PASS", "REVIEW"))
        summary.append(dict(profile=profile, autosomal_child_pass=sum(counts.values()), **counts,
                            TP=tp, FP=fp, precision=wilson(tp, tp + fp)[0], truth_pass=tpass,
                            truth_review=treview, all_truth=len(truth), recall=wilson(tpass, len(truth))[0]))
        for group in ("5-30%", *SCORE_BINS):
            tp, fp = (scored[profile, group, label] for label in ("TP", "FP"))
            precision_rows.append(dict(profile=profile, observed_vaf=group, scored_child_pass=tp + fp,
                                       TP=tp, FP=fp, **rate_fields(tp, tp + fp, "precision")))
        for group in ("all", *BINS):
            tp, review = (recall[profile, group, t] for t in ("PASS", "REVIEW"))
            recall_rows.append(dict(profile=profile, orthogonal_truth_vaf=group, truth_count=tp + review,
                                    child_pass=tp, child_review=review, **rate_fields(tp, tp + review, "recall")))
    for low in (False, True):
        for parent in (False, True):
            error_rows.append(dict(child_median_alt_mapq_below_50=int(low), parental_alt_observed=int(parent),
                                   TP=overlap["TP", low, parent], FP=overlap["FP", low, parent]))

    parental_summary = [dict(profile=profile, paternal_pass=parent_pass[profile, "father"],
                             maternal_pass=parent_pass[profile, "mother"],
                             total_pass=parent_pass[profile, "father"] + parent_pass[profile, "mother"])
                        for profile in PARENT_PROFILES]
    audit = dict(
        source_commit=manifest["code"]["frozen_modules_commit"],
        evidence_sha256=manifest["sha256"]["GIAB.evidence.tsv.gz"], evidence_rows=total,
        baseline_child_pass_reclassified=baseline_pass, truth_alleles_reclassified=len(truth),
        baseline_child_pass_unavailable_alt_mapq=quality["pass", None],
        baseline_child_pass_truth_mapq60=quality["pass_truth", 60], all_truth_mapq60=quality["truth", 60],
        baseline_pass_child_phase_dependent=sum(dep_positions.values()),
        baseline_pass_truth_child_phase_dependent=truth_phase_dependent,
        dependent_calls_with_nominated_marker_position=sum(dep_positions[p] for p in marker_classes),
        dependent_calls_with_noninherited_marker_position=sum(dep_positions[p] for p, v in marker_classes.items()
                                                              if v != {"inherited"}),
    )
    return {**{name: replay.table(rows) for name, rows in [
        ("profiles.tsv", summary), ("precision_by_vaf.tsv", precision_rows),
        ("recall_by_vaf.tsv", recall_rows), ("signal_overlap.tsv", error_rows),
        ("broad_parent_mapq.tsv", parental_summary), ("broad_parent_discordant.tsv", discordant),
        ("retained_child_calls.tsv", retained), ("residual_features.tsv", residual_summary(retained))]},
        "audit.json": json.dumps(audit, indent=2) + "\n"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate packaged results; default checks them")
    args = parser.parse_args()
    for name, data in score().items():
        path = HERE / name
        if args.write:
            path.write_text(data)
        elif path.read_text() != data:
            raise ValueError(f"Archived child MAPQ replay differs: {path}")
    print("Verified archived child and parental MAPQ profiles, VAF strata, residual calls and phase dependencies.")
