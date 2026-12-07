"""Count age-of-evidence drift and exact PASS gains/losses relative to the 2610686 whole-genome benchmark."""
import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from pack import HERE, KEY, gz_writer

OLD = HERE.parent / "genome/followup_default/GIAB.evidence.tsv.gz"
CLASS = ("child_mosaic", "paternal_mosaic", "maternal_mosaic")
ROLES = ("child", "father", "mother")
SHARED = KEY + ("classification", "tier", "reason", "sources") + tuple(
    f"{role}_{field}" for role in ROLES for field in ("alt", "dp", "phase", "marker_pos"))
EXTRA = ("phase_required_roles", "child_marker_ref", "child_marker_alt", "father_marker_ref",
         "father_marker_alt", "mother_marker_ref", "mother_marker_alt")


def allele_key(r):
    return int(r["chrom"].removeprefix("chr")), int(r["pos"]), r["ref"], r["alt"]


def rows(path, extra=()):
    with gzip.open(path, "rt") as f:
        columns = f.readline().rstrip("\n").split("\t")
        used = [(name, columns.index(name)) for name in SHARED + extra]
        previous = None
        for ln in f:
            fields = ln.rstrip("\n").split("\t")
            row = {name: fields[i] for name, i in used}
            key = allele_key(row)
            if previous and previous >= key:
                raise ValueError(f"Duplicate or out-of-order allele {key} in {path}")
            previous = key
            yield key, row


def join(new):
    prior, current = rows(OLD), rows(new, EXTRA)
    a, b = next(prior, None), next(current, None)
    while a or b:
        if b is None or (a and a[0] < b[0]):
            yield a[1], {}
            a = next(prior, None)
        elif a is None or b[0] < a[0]:
            yield {}, b[1]
            b = next(current, None)
        else:
            yield a[1], b[1]
            a, b = next(prior, None), next(current, None)


def compare(new, out):
    totals, movement = Counter(), {cl: Counter() for cl in CLASS}
    extra = ("prior_origin", "prior_tier", "prior_reason", "current_origin", "current_tier", "current_reason")
    with ExitStack() as stack:
        changed = gz_writer(stack, out / "pass_changes.tsv.gz")
        changed.write(("\t".join(KEY + extra + EXTRA) + "\n").encode())
        for before, after in join(new):
            match = bool(before and after)
            totals["both" if match else "current_only" if after else "archived_only"] += 1
            if match:
                for field in ("sources", "classification", "tier", "reason"):
                    totals["changed_" + field] += int(before[field] != after[field])
                for field in ("alt", "dp", "phase", "marker_pos"):
                    totals["changed_any_" + field] += int(any(before[r + "_" + field] != after[r + "_" + field] for r in ROLES))
            old_origin = before.get("classification") if before.get("tier") == "PASS" else None
            new_origin = after.get("classification") if after.get("tier") == "PASS" else None
            if after.get("tier") == "REVIEW" and "candidate_phase_marker_" in after.get("reason", ""):
                movement[after["classification"]]["current_candidate_marker_reviews"] += 1
            if old_origin == new_origin:
                if old_origin in movement:
                    movement[old_origin]["retained"] += 1
                continue
            if old_origin in movement:
                movement[old_origin]["lost"] += 1
                movement[old_origin]["lost_current_candidate_marker_review"] += int(
                    after.get("tier") == "REVIEW" and "candidate_phase_marker_" in after.get("reason", ""))
            if new_origin in movement:
                movement[new_origin]["gained"] += 1
            if old_origin in movement or new_origin in movement:
                r = after or before
                values = [r[k] for k in KEY] + [v.get(k, ".") for v in (before, after)
                                                 for k in ("classification", "tier", "reason")]
                changed.write(("\t".join(values + [after.get(k, ".") for k in EXTRA]) + "\n").encode())
    for key in ("archived_only", "current_only", "both"):
        totals.setdefault(key, 0)
    for c in movement.values():
        for key in ("gained", "lost", "retained", "current_candidate_marker_reviews", "lost_current_candidate_marker_review"):
            c.setdefault(key, 0)
        c["archived_pass"] = c["lost"] + c["retained"]
        c["current_pass"] = c["gained"] + c["retained"]
    result = dict(archive="2610686", source="f0e15ba", candidate_inventory=dict(totals),
                  pass_transitions={c: dict(v) for c, v in movement.items()})
    (out / "archive_comparison.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--evidence", type=Path, default=HERE / "default/GIAB.evidence.tsv.gz")
    ap.add_argument("--output", type=Path, help="Write a new comparison; default verifies deposited results")
    args = ap.parse_args()
    if args.output:
        print(json.dumps(compare(args.evidence, args.output), indent=2))
    else:
        with TemporaryDirectory() as staging:
            reconstructed = Path(staging)
            result = compare(args.evidence, reconstructed)
            if json.loads((HERE / "archive_comparison.json").read_text()) != result:
                raise ValueError("Drift counts differ from the complete allele comparison")
            with gzip.open(HERE / "pass_changes.tsv.gz", "rb") as published, \
                    gzip.open(reconstructed / "pass_changes.tsv.gz", "rb") as observed:
                if published.read() != observed.read():
                    raise ValueError("Exact PASS transitions differ")
            print("Verified exact allele changes between the archived and freshly measured default genome.")
