"""Reconstruct the positional phase-dependency audit from the 2610686 genome archive."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import importlib.util
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "coverage_gates"))
import score

GENOME = HERE.parent / "genome/followup_default/GIAB.evidence.tsv.gz"


def records():
    with gzip.open(GENOME, "rt") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def audit(archived_caller=None):
    nominated, noninherited, dependencies = set(), set(), defaultdict(list)
    identity = json.loads(GENOME.with_name("manifest.json").read_text())
    expected_digest = identity["sha256"]["GIAB.evidence.tsv.gz"]
    with GENOME.open("rb") as stream:
        actual = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            actual.update(chunk)
    if actual.hexdigest() != expected_digest:
        raise ValueError("Historical candidate evidence differs from its archived manifest")
    classify = score.caller.classify
    if archived_caller:
        frozen_digest = identity["code"]["frozen_module_sha256"]["mosaic_snv.py"]
        if hashlib.sha256(archived_caller.read_bytes()).hexdigest() != frozen_digest:
            raise ValueError("Historical classifier source differs from the 2610686 manifest")
        spec = importlib.util.spec_from_file_location("baseline_mosaic_2610686", archived_caller)
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        classify = module.classify
    total = parent_pass = 0
    for row in records():
        total += 1
        people = score.people(row)
        if classify(people) != tuple(row[k] for k in ("classification", "tier", "reason")):
            raise ValueError(f"Historical baseline classification differs at {score.key(row)}")
        loc = row["chrom"], row["pos"]
        nominated.add(loc)
        if row["classification"] != "inherited":
            noninherited.add(loc)
        if row["tier"] != "PASS" or row["classification"] not in score.CLASS:
            continue
        parent_pass += 1
        for role in ("child", score.CLASS[row["classification"]]):
            idx = score.ROLES.index(role)
            if people[idx]["phase"] == "uninformative":
                continue
            removed = list(people)
            removed[idx] = dict(people[idx], phase="uninformative")
            label, tier, reason = classify(removed)
            if (label, tier) == (row["classification"], "PASS"):
                continue
            dependencies[row["chrom"], row[role + "_marker_pos"]].append(
                dict(chrom=row["chrom"], pos=row["pos"], ref=row["ref"], alt=row["alt"],
                     classification=row["classification"], required_role=role,
                     phase=row[role + "_phase"], marker_pos=row[role + "_marker_pos"],
                     unphased_class=label, unphased_tier=tier, unphased_reason=reason))

    marker_calls = defaultdict(list)
    erase_counts = {"all_nominated": Counter(), "noninherited_nominated": Counter()}
    for row in records():
        loc = row["chrom"], row["pos"]
        if loc in dependencies:
            marker_calls[loc].append((row["ref"], row["alt"], row["classification"]))
        # Test deleting the entire phase observation, including vetoes, under
        # two definitions of the excluded set. Legacy fields identify positions only.
        roles = [r for r in score.ROLES if row[r + "_phase"] != "uninformative"
                 and (row["chrom"], row[r + "_marker_pos"]) in nominated]
        if not roles:
            continue
        suspect = [r for r in roles if (row["chrom"], row[r + "_marker_pos"]) in noninherited]
        measured = score.people(row)
        for mode, erased in (("all_nominated", roles), ("noninherited_nominated", suspect)):
            if not erased:
                continue
            people = [dict(person, phase="uninformative") if role in erased else person
                      for role, person in zip(score.ROLES, measured)]
            label, tier, _ = classify(people)
            if row["tier"] != "PASS" and tier == "PASS":
                erase_counts[mode]["gained_pass_all_classes"] += 1
                if label in score.CLASS:
                    erase_counts[mode]["gained_pass_parental"] += 1
            if row["classification"] == "inherited" and tier == "REVIEW":
                erase_counts[mode]["inherited_to_review"] += 1

    links = []
    for loc, calls in marker_calls.items():
        for entry in dependencies[loc]:
            links.append({**entry, "nominee_alleles": ",".join(f"{r}>{a}" for r, a, _ in calls),
                          "nominee_classes": ",".join(c for _, _, c in calls)})
    links.sort(key=lambda r: (int(r["chrom"][3:]), int(r["pos"]), r["ref"], r["alt"], r["required_role"]))
    def affected(predicate):
        return len({score.key(r) for r in links if predicate(r["nominee_classes"].split(","))})
    summary = dict(nominations=total, baseline_class_tier_reason_verified=total,
                   evidence_sha256=expected_digest, archived_caller_sha256=identity["code"]["frozen_module_sha256"]["mosaic_snv.py"],
                   parental_pass=parent_pass, parental_pass_with_needed_nominated_position=affected(lambda _: True),
                   required_child_complete=sum(r["required_role"] == "child" and r["phase"] == "complete_haplotype" for r in links),
                   required_carrier_partial=sum(r["required_role"] != "child" and r["phase"] == "partial_haplotype" for r in links),
                   any_mosaic_or_unresolved_marker=affected(lambda classes: any(c.endswith("_mosaic") or c == "unresolved" for c in classes)),
                   any_noninherited_marker=affected(lambda classes: any(c != "inherited" for c in classes)),
                   links_with_multiple_nominated_alleles=sum("," in r["nominee_alleles"] for r in links),
                   deleting_phase_by_marker_position=erase_counts)
    return {"historical_dependencies.tsv": score.table(links), "historical.json": json.dumps(summary, indent=2) + "\n"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--archived-caller", type=Path, help="Verify and use the exact 2610686 classifier source")
    args = parser.parse_args()
    for name, contents in audit(args.archived_caller).items():
        if args.write:
            (HERE / name).write_text(contents)
        elif (HERE / name).read_text() != contents:
            raise ValueError(f"Historical reconstruction differs: {name}")
    print("Historical genome marker dependencies and erasure counts verified.")
