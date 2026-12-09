"""Independently join exact marker alleles, validate live decisions, and score the truth labels."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from replay import BASE, CALLER, CLASS, CORES, GENOME, HERE, OUTPUTS, REGIONAL, REPLAYS, SAMPLES, intervals, records, sha

sys.path.insert(0, str(REPLAYS / "coverage_gates"))
import score

# Immutable Git identity of the source used for the measurement. Works with full
# clones after changes to the caller. --classifier-source also supports exported files.
CALLER_BLOB = "f72a806e083a63f1bf71d042f6b8dfcfe1c86cb1"
LIVE = HERE / "live"
DECISION = ("classification", "tier", "reason")
KEY = ("chrom", "pos", "ref", "alt")


def verify_inputs(source=None):
    manifest = json.loads((LIVE / "manifest.json").read_text())
    regional = json.loads(REGIONAL.read_text())
    genome = json.loads(GENOME.read_text())["inputs"]
    old = json.loads((BASE / "genome_z5/manifest.json").read_text())
    if source is not None:
        code = source.read_bytes()
    elif sha(CALLER) == manifest["classifier_sha256"]:
        code = CALLER.read_bytes()
    else:
        code = subprocess.check_output(["git", "cat-file", "blob", CALLER_BLOB], cwd=CALLER.parent)
    blob = hashlib.sha1(f"blob {len(code)}\0".encode() + code).hexdigest()
    if blob != CALLER_BLOB or hashlib.sha256(code).hexdigest() != manifest["classifier_sha256"]:
        raise ValueError("Executed classifier provenance differs from the recorded Git source")
    if (manifest["genome_screen_evidence_sha256"] != old["result_sha256"] or
            sha(BASE / "genome_z5/evidence.tsv.gz") != old["result_sha256"] or
            manifest["genome_bams"] != genome["bams"] or
            manifest["genome_joint_vcf_sha256"] != genome["joint_vcf_sha256"] or
            manifest["regional_input_sha256"] != regional["input_sha256"] or
            manifest["replay_input_sha256"] != {"reference": regional["reference_sha256"],
                                                 "reference_fai": regional["reference_fai_sha256"],
                                                 "parent_qc": old["depth_table_sha256"]}):
        raise ValueError("Inputs differ from the benchmark remeasurements")
    previous = list(records(BASE / "genome_z5/evidence.tsv.gz"))
    passing = [r for r in previous if r["tier"] == "PASS" and r["classification"] in CLASS.values()]
    expected, cores_used = [], set()
    for chrom, left, right in intervals(passing):
        for line in CORES.read_text().splitlines():
            shard, region = line.split()
            contig, bounds = region.split(":")
            start, end = map(int, bounds.split("-"))
            if contig == chrom and start <= right and end >= left:
                expected.append(f"{chrom}:{max(left, start)}-{min(right, end)}")
                cores_used.add(shard + ".vcf.gz")
    spike = []
    for line in (REPLAYS.parent / "parental/blocks.bed").read_text().splitlines():
        chrom, left, right = line.split()
        spike.append(f"{chrom}:{int(left)+1}-{right}")
    if (manifest["regions_1based"] != dict(genome_z5=expected, regions_default=spike, regions_z5=spike)
            or manifest["genome_mutect_core_sha256"] != {c: old["mutect_core_sha256"][c] for c in cores_used}):
        raise ValueError("Incomplete window or discovery-core coverage")
    for name in OUTPUTS:
        path = LIVE / (name + ".tsv.gz")
        if sha(path) != manifest["output_sha256"][path.name]:
            raise ValueError(f"Changed live output: {path}")


def profiles(dataset, medians):
    if dataset == "regions_default":
        yield "broad", {}
        return
    z5 = dict(max_parent_depths=tuple(1.5 * m for m in medians[1:]), min_parent_balance_z=5)
    yield "z5", z5
    for mode in ("mean", "pairwise", "mean_ci", "pairwise_ci"):
        yield mode + "_amq50", dict(z5, parent_relative_depth_mode=mode, min_parent_alt_mapq=50,
                                    trio_depth_medians=medians)


def adjudicate(row, lookup, options):
    people = score.people(row)
    label, tier, why = score.caller.classify(people, **options)
    required, demotions, evidence = [], [], []
    if tier == "PASS":
        for i, role in enumerate(score.ROLES):
            if people[i]["phase"] == "uninformative":
                continue
            stripped = list(people)
            stripped[i] = dict(people[i], phase="uninformative")
            alternate = score.caller.classify(stripped, **options)
            if alternate[:2] == (label, tier):
                continue
            required.append(role)
            mpos, mref, malt = (row[role + "_marker_" + field] for field in ("pos", "ref", "alt"))
            marker = lookup.get((row["chrom"], mpos, mref, malt))
            classification = marker["classification"] if marker else "."
            if marker and classification != "inherited":
                demotions.append("candidate_phase_marker_" + role)
            evidence.append(dict(role=role, phase=people[i]["phase"], marker_pos=mpos, marker_ref=mref,
                                 marker_alt=malt, marker_class=classification,
                                 marker_role_alt=marker[role+"_alt"] if marker else ".",
                                 marker_role_dp=marker[role+"_dp"] if marker else ".",
                                 unphased_class=alternate[0], unphased_tier=alternate[1], unphased_reason=alternate[2]))
    decision = (label, "REVIEW", ",".join(demotions)) if demotions else (label, tier, why)
    return decision, ",".join(required) or ".", evidence


def audit():
    truth = {score.key(r): r for r in score.rows(REPLAYS.parent / "parental/truth.tsv")}
    denominators = Counter((r["source_parent"], r["target_vaf"]) for r in truth.values()
                           if r["scenario"].startswith("transmitted_"))
    medians = score.caller.sample_depth_medians(REPLAYS / "coverage_gates/trio_qc.tsv", list(SAMPLES.values()))
    summaries, vaf, dependencies = [], [], []
    shortlist = {}
    for dataset in OUTPUTS:
        rows = list(records(LIVE / (dataset + ".tsv.gz")))
        if any(row["phase_marker_outside_region_roles"] != "." for row in rows):
            raise ValueError(f"Required marker extends beyond its measurement in {dataset}")
        lookup = {score.key(r): r for r in rows}
        baseline = list(records(BASE / dataset / "evidence.tsv.gz"))
        if dataset == "genome_z5":
            baseline = [r for r in baseline if r["tier"] == "PASS" and r["classification"] in CLASS.values()]
        previous = {score.key(r): r for r in baseline}
        if (len(lookup) != len(rows) or not previous.keys() <= lookup.keys() or
                (dataset != "genome_z5" and previous.keys() != lookup.keys())):
            raise ValueError(f"Unexpected candidate universe: {dataset}")
        for original in baseline:
            key = score.key(original)
            for col, value in original.items():
                if col not in DECISION and lookup[key][col] != value:
                    raise ValueError(f"Changed source, fragment or phase measurement at {dataset} {key}: {col}")
        for profile, opts in profiles(dataset, medians):
            observed = Counter()
            by_arm = Counter()
            for key, row in lookup.items():
                final, needed, links = adjudicate(row, lookup, opts)
                if profile in ("broad", "z5"):
                    if tuple(row[c] for c in DECISION) != final or row["phase_required_roles"] != needed:
                        raise ValueError(f"Independent exact allele join disagrees at {dataset} {key}")
                    if key in previous:
                        baseline_result = score.caller.classify(score.people(row), **opts)
                        if tuple(previous[key][c] for c in DECISION) != baseline_result:
                            raise ValueError(f"Previous decision differs at {dataset} {key}")
                if key not in previous:
                    continue  # genome live windows include the marker nominees for ascertainment
                label, tier, why = final
                if dataset == "genome_z5":
                    if key not in shortlist:
                        shortlist[key] = dict(zip(KEY, key))
                        shortlist[key].update(parent=score.CLASS[label], previous_tier=previous[key]["tier"])
                    shortlist[key][profile + "_tier"] = tier
                    shortlist[key][profile + "_reason"] = why
                parent = score.CLASS.get(label)
                design = truth.get(key) if dataset != "genome_z5" else None
                if profile in ("broad", "z5"):
                    for entry in links:
                        dependencies.append(dict(dataset=dataset, **dict(zip(KEY, key)), classification=label,
                                                 after_tier=tier, after_reason=why,
                                                 design=design["scenario"] if design else ".", **entry))
                observed[label, tier] += 1
                if dataset == "genome_z5" or parent is None:
                    continue
                group = ("off_design" if design is None else "control" if not design["scenario"].startswith("transmitted_")
                         else "correct" if parent == design["source_parent"] else "wrong")
                observed[group, tier] += 1
                if group == "correct":
                    by_arm[parent, design["target_vaf"], tier] += 1
            metrics = dict(dataset=dataset, profile=profile, evaluated=len(baseline),
                           father_pass=observed["paternal_mosaic","PASS"], mother_pass=observed["maternal_mosaic","PASS"])
            for group in ("correct", "wrong", "control", "off_design"):
                metrics[group + "_parent_pass"] = observed[group, "PASS"] if dataset != "genome_z5" else "."
            metrics["child_pass"] = observed["child_mosaic", "PASS"] if dataset != "genome_z5" else "."
            summaries.append(metrics)
            if dataset != "genome_z5":
                for (parent, target), n in sorted(denominators.items()):
                    passed, review = (by_arm[parent, target, t] for t in ("PASS", "REVIEW"))
                    vaf.append(dict(profile=profile, parent=parent, target_vaf=target, n=n,
                                    correct_pass=passed, correct_review=review, correct_pass_or_review=passed+review))
    return {name: score.table(data) for name, data in (("profiles.tsv", summaries), ("by_vaf.tsv", vaf),
                                                        ("required_markers.tsv", dependencies),
                                                        ("genome_shortlist.tsv", list(shortlist.values())))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--classifier-source", type=Path, help="Exact caller file used for the live replay")
    args = parser.parse_args()
    verify_inputs(args.classifier_source)
    for name, data in audit().items():
        if args.write:
            (HERE / name).write_text(data)
        elif (HERE / name).read_text() != data:
            raise ValueError(f"Changed result: {name}")
    print("Verified genome shortlist and eight-block allele, phase, and parental VAF outcomes.")
