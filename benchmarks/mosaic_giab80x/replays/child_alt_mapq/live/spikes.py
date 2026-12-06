"""Re-score the eight edited blocks using the deposited post-guard fragment evidence."""
import argparse
from collections import Counter
import csv
import gzip
import io
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPLAYS = HERE.parents[1]
SOURCES = REPLAYS / "candidate_marker_audit/live"
DESIGN = REPLAYS.parent / "parental/truth.tsv"
CLASS = {"paternal_mosaic": "father", "maternal_mosaic": "mother"}
FLOORS = {"off": (), "child50": ("child",), "carrier50": ("carrier",), "both50": ("child", "carrier")}
KEY = ("chrom", "pos", "ref", "alt")


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def key(r):
    return tuple(r[k] for k in KEY)


def tsv(rows):
    out = io.StringIO()
    w = csv.DictWriter(out, rows[0].keys(), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return out.getvalue()


def mq(row, role):
    value = row.get(role + "_alt_mapq")
    return float(value) if int(row.get(role + "_alt", 0)) and value not in (".", "", None) else None


def gated(r, floor):
    roles = {"carrier": CLASS.get(r["classification"]), "child": "child"}
    for who in FLOORS[floor]:
        role = roles[who]
        if role and (mq(r, role) is None or mq(r, role) < 50):
            return "REVIEW"
    return "PASS"


def summarize():
    design = {key(r): r for r in read(DESIGN)}
    targets = {k: r for k, r in design.items() if r["scenario"].startswith("transmitted_")}
    if len(targets) != 480 or len(design) != 600:
        raise ValueError("Unexpected design")
    perf, totals, mq_summary, shortlist = [], [], [], []
    for base, source in (("broad", "regions_default"), ("z5", "regions_z5"), ("parent_z5", "genome_z5")):
        rows = read(SOURCES / (source + ".tsv.gz"))
        lookup = {key(r): r for r in rows}
        if len(rows) != len(lookup):
            raise ValueError(f"Duplicate nominees in {source}")
        if base == "parent_z5":
            for r in rows:
                role = CLASS.get(r["classification"])
                if role and r["tier"] == "PASS":
                    passed = {floor: gated(r, floor) for floor in FLOORS}
                    shortlist.append({**dict(zip(KEY, key(r))), "parent": role, "child_alt_mapq": mq(r, "child"),
                                      "carrier_alt_mapq": mq(r, role), **passed})
            continue
        for floor in FLOORS:
            counts, group = Counter(), Counter()
            for site, r in lookup.items():
                role = CLASS.get(r["classification"])
                if role is None:
                    continue
                tier = gated(r, floor) if r["tier"] == "PASS" else r["tier"]
                if site not in design:
                    cohort = "off_design"
                elif site not in targets:
                    cohort = "control"
                elif role != targets[site]["source_parent"]:
                    cohort = "wrong"
                else:
                    cohort = "correct"
                    counts[role, targets[site]["target_vaf"], tier] += 1
                    if tier == "PASS" and r["phase_required_roles"] != ".":
                        group["phase_dependent_correct", tier] += 1
                group[cohort, tier] += 1
            totals.append(dict(profile=base, floors=floor, targets=480, controls=120,
                               correct_pass=group["correct", "PASS"], correct_review=group["correct", "REVIEW"],
                               phase_dependent_correct_pass=group["phase_dependent_correct", "PASS"],
                               wrong_parent_pass=group["wrong", "PASS"], control_parent_pass=group["control", "PASS"],
                               off_design_parent_pass=group["off_design", "PASS"]))
            for (role, vaf), n in sorted(Counter((r["source_parent"], r["target_vaf"]) for r in targets.values()).items()):
                passed, rev = (counts[role, vaf, t] for t in ("PASS", "REVIEW"))
                perf.append(dict(profile=base, floors=floor, parent=role, target_vaf=vaf, n=n, correct_pass=passed,
                                 correct_review=rev, correct_pass_or_review=passed + rev))
        if base == "broad":
            for k, d in targets.items():
                r = lookup.get(k, {})
                cmq, pmq = (mq(r, role) for role in ("child", d["source_parent"]))
                state = ("not_nominated" if not r else "no_carrier_alt" if pmq is None else
                         "no_child_alt" if cmq is None else "equal" if pmq == cmq else "different")
                mq_summary.append(dict(**dict(zip(KEY, k)), parent=d["source_parent"], target_vaf=d["target_vaf"],
                                       child_alt=r.get("child_alt", "."), carrier_alt=r.get(d["source_parent"] + "_alt", "."),
                                       child_amq=cmq if cmq is not None else ".", carrier_amq=pmq if pmq is not None else ".",
                                       comparison=state))
    if len(shortlist) != 16:
        raise ValueError("Unexpected size of current z5 parental shortlist")
    return {name: tsv(rows) for name, rows in (("parent_z5.tsv", shortlist), ("spikes_by_vaf.tsv", perf),
                                                ("spikes_summary.tsv", totals), ("spike_mapq_pairs.tsv", mq_summary))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for filename, content in summarize().items():
        if args.write:
            (HERE / filename).write_text(content)
        elif (HERE / filename).read_text() != content:
            raise ValueError(f"Does not reproduce: {filename}")
