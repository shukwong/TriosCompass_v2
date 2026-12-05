"""Derive marker transitions and recall from deposited before/after BAM remeasurements."""
import argparse
import csv
import gzip
import io
from collections import Counter
import json
from pathlib import Path
import sys

from replay import HERE, SHA

REPLAYS = HERE.parent
sys.path.insert(0, str(REPLAYS))
from check_parent_z5 import CLASS, SAMPLES, key, sha

DECISION = ("classification", "tier", "reason")
LOCUS = ("chrom", "pos", "ref", "alt")


def rows(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def by_key(path):
    records = rows(path)
    result = {key(row): row for row in records}
    if len(result) != len(records):
        raise ValueError(f"Repeated allele in {path}")
    return result


def table(data):
    out = io.StringIO()
    writer = csv.DictWriter(out, delimiter="\t", fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    return out.getvalue()


def compare(profile, old_folder, new_folder, truth):
    old_manifest, new_manifest = (json.loads((d / "manifest.json").read_text()) for d in (old_folder, new_folder))
    if new_manifest["classifier_sha256"] != SHA:
        raise ValueError(f"Unexpected caller in {profile}")
    identical = (("input_sha256", "reference_sha256", "scorer_sha256", "classifier_overrides")
                 if profile.startswith("regions") else
                 ("mutect_core_sha256", "archive_evidence_sha256", "depth_table_sha256", "cores_sha256", "settings"))
    if any(old_manifest[k] != new_manifest[k] for k in identical):
        raise ValueError(f"Input identity or settings differ in {profile}")
    for folder, manifest in ((old_folder, old_manifest), (new_folder, new_manifest)):
        expected = manifest["result_sha256"]
        if isinstance(expected, str):
            expected = {"evidence.tsv.gz": expected}
        for name, digest in expected.items():
            if sha(folder / name) != digest:
                raise ValueError(f"Checksum mismatch: {folder/name}")

    old, new = (by_key(d / "evidence.tsv.gz") for d in (old_folder, new_folder))
    if old.keys() != new.keys():
        raise ValueError(f"Candidate universe changed in {profile}")
    phase = tuple(r + "_" + s for r in SAMPLES for s in ("phase", "marker_pos"))
    transitions = []
    for locus, before in old.items():
        after = new[locus]
        if any(k not in after or v != after[k] for k, v in before.items() if k not in (*phase, *DECISION)):
            raise ValueError(f"Nomination or nonphase measurements changed at {profile} {locus}")
        if all(before[k] == after[k] for k in (*phase, *DECISION)):
            continue
        design = truth.get(locus, {}) if profile.startswith("regions") else {}
        event = {"profile": profile, **dict(zip(LOCUS, locus)), "scenario": design.get("scenario", "."),
                 "source_parent": design.get("source_parent", "."), "target_vaf": design.get("target_vaf", ".")}
        for k in (*DECISION, *phase):
            event["before_" + k] = before[k]
            event["after_" + k] = after[k]
        transitions.append(event)
    return old, new, transitions


def summarize():
    truth = by_key(REPLAYS.parent / "parental/truth.tsv")
    bins, transitions, rechecks, restoration = {}, [], [], []
    regional_outcomes = []
    for profile in ("default", "z5"):
        old_folder, new_folder = REPLAYS / ("regions/marker_veto_" + profile), HERE / ("regions_" + profile)
        old, new, changes = compare("regions_" + profile, old_folder, new_folder, truth)
        transitions.extend(changes)
        for rule, evidence in (("previous", old), ("one_gq", new)):
            groups = Counter()
            for site, call in evidence.items():
                design = truth.get(site)
                if design is None:
                    group = "off_design"
                elif design["scenario"].startswith("transmitted_"):
                    group = "spiked_transmission"
                else:
                    group = design["scenario"]
                groups[group, call["classification"], call["tier"]] += 1
            for site in truth.keys() - evidence.keys():
                d = truth[site]
                group = "spiked_transmission" if d["scenario"].startswith("transmitted_") else d["scenario"]
                groups[group, "not_discovered", "NONE"] += 1
            for (group, cls, tier), n in sorted(groups.items()):
                regional_outcomes.append({"profile": profile, "marker_rule": rule, "group": group,
                                          "classification": cls, "tier": tier, "n": n})
        for rule, folder in (("previous", old_folder), ("one_gq", new_folder)):
            metrics = rows(folder / "by_target_vaf.tsv")
            per_site = by_key(folder / "per_site.tsv.gz")
            if per_site.keys() != truth.keys():
                raise ValueError("Incomplete regional design")
            for m in metrics:
                role, vaf = m["source_parent"], m["target_vaf"]
                group = [s for s, d in truth.items() if d["source_parent"] == role and d["target_vaf"] == vaf
                         and d["scenario"].startswith("transmitted_")]
                correct = sum(per_site[s]["tier"] == "PASS" and per_site[s]["classification"] == CLASS[role]
                              for s in group)
                if (correct, len(group)) != (int(m["correct_pass"]), int(m["n"])):
                    raise ValueError(f"Recall disagreement for {role}, {vaf}")
                row = bins.setdefault((role, vaf), {"source_parent": role, "target_vaf": vaf, "n": len(group)})
                row[profile + "_" + rule + "_pass"] = correct
        if profile == "default":
            for veto in rows(REPLAYS / "marker_veto_audit/carrier_marker_changes.tsv"):
                site, role = key(veto), veto["carrier"]
                marker = role + "_marker_pos"
                if old[site][marker] != veto["new_marker"]:
                    raise ValueError(f"Historical carrier marker disagrees at {site}")
                restoration.append({**dict(zip(LOCUS, site)), "carrier": role, "target_vaf": veto["target_vaf"],
                                    "original_marker": veto["old_marker"], "previous_marker": old[site][marker],
                                    "one_gq_marker": new[site][marker], "original_veto": veto["old_marker_veto"],
                                    "restored": int(new[site][marker] == veto["old_marker"]),
                                    "before_tier": old[site]["tier"], "after_tier": new[site]["tier"]})

    old_folder = REPLAYS / "genome/marker_veto_z5"
    old, new, changes = compare("genome_z5", old_folder, HERE / "genome_z5", truth)
    transitions.extend(changes)
    previous = json.loads((old_folder / "manifest.json").read_text())["results"]
    for chrom, pos, ref, alt in previous["lost_from_projection"]:
        site = (chrom, pos, ref, alt)
        before, after = old[site], new[site]
        row = {**dict(zip(LOCUS, site)), "father_alt": after["father_alt"], "father_dp": after["father_dp"]}
        for k in (*DECISION, "child_marker_pos", "child_phase", "father_marker_pos", "father_phase"):
            row["before_" + k], row["after_" + k] = before[k], after[k]
        row["after_father_marker_vetoes"] = after["father_marker_vetoes"]
        rechecks.append(row)
    return {"by_target_vaf.tsv": list(bins.values()), "transitions.tsv": transitions,
            "regional_outcomes.tsv": regional_outcomes, "restored_markers.tsv": restoration,
            "paternal_rechecks.tsv": rechecks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate audit tables in this directory")
    args = parser.parse_args()
    for name, data in summarize().items():
        text = table(data)
        if args.write:
            (HERE / name).write_text(text)
        elif (HERE / name).read_text() != text:
            raise ValueError(f"Audit differs: {name}")
        print(f"{name}: {len(data)} rows")
