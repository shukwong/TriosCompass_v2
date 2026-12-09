"""Apply the production z >= 5 parental classifier to two measured marker policies."""
import argparse
from collections import Counter
import csv
import gzip
import io
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REPLAYS = HERE.parent
sys.path.insert(0, str(HERE.parents[3] / "workflow/scripts"))
import mosaic_snv as caller

ROLES = ("child", "father", "mother")
SAMPLES = ("HG002_NA24385_son", "HG003_NA24149_father", "HG004_NA24143_mother")
CLASS = {"paternal_mosaic": "father", "maternal_mosaic": "mother"}
POLICIES = {
    "all_GQ": ("genome/marker_veto_z5", "regions/marker_veto_z5"),
    "one_GQ": ("marker_gq_support/genome_z5", "marker_gq_support/regions_z5"),
}


def rows(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def key(row):
    return tuple(row[k] for k in ("chrom", "pos", "ref", "alt"))


def people(row):
    samples = []
    for role in ROLES:
        sample = {field: int(row[role + "_" + field]) for field in
                  ("dp", "alt", "other", "alt_forward", "alt_reverse", "alt_end", "alt_noisy")}
        sample.update(phase=row[role + "_phase"], vaf=float(row[role + "_vaf"]),
                      alt_mapq=row[role + "_alt_mapq"])
        samples.append(sample)
    return samples


def profiles(medians):
    for label, mode, floor, norm in (("z5", "off", None, True), ("amq50", "off", 50, True),
                                     ("raw_mean_amq50", "mean", 50, False),
                                     ("raw_pairwise_amq50", "pairwise", 50, False),
                                     ("qc_mean_amq50", "mean", 50, True),
                                     ("qc_pairwise_amq50", "pairwise", 50, True)):
        yield label, dict(min_parent_balance_z=5, max_parent_depths=[1.5 * m for m in medians[1:]],
                          parent_relative_depth_mode=mode, min_parent_alt_mapq=floor,
                          trio_depth_medians=medians if norm else (1, 1, 1))


def table(data):
    out = io.StringIO()
    writer = csv.DictWriter(out, data[0], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
    return out.getvalue()


def score():
    medians = caller.sample_depth_medians(HERE / "trio_qc.tsv", SAMPLES)
    truth = {key(r): r for r in rows(REPLAYS.parent / "parental/truth.tsv")}
    truth_bins = Counter((r["source_parent"], r["target_vaf"]) for r in truth.values()
                         if r["scenario"].startswith("transmitted_"))
    summaries, by_vaf, shortlist = [], [], []
    for policy, folders in POLICIES.items():
        for dataset, folder in zip(("genome", "spike"), folders):
            records = rows(REPLAYS / folder / "evidence.tsv.gz")
            if len({key(r) for r in records}) != len(records):
                raise ValueError(f"Duplicate {dataset} alleles")
            trios = [people(r) for r in records]
            for profile, options in profiles(medians):
                totals, passed, pass_review = Counter(), Counter(), Counter()
                for row, trio in zip(records, trios):
                    label, tier, reason = caller.classify(trio, **options)
                    if profile == "z5" and (label, tier, reason) != tuple(row[k] for k in ("classification", "tier", "reason")):
                        raise ValueError(f"Baseline classification differs at {key(row)}")
                    role = CLASS.get(label)
                    if role is None:
                        continue
                    totals[role, tier] += 1
                    if dataset == "genome" and row["tier"] == "PASS":
                        i = ROLES.index(role)
                        ratios = caller.normalized_depth_ratios([p["dp"] for p in trio], medians, i)
                        shortlist.append(dict(marker_policy=policy, profile=profile,
                                              **dict(zip(("chrom", "pos", "ref", "alt"), key(row))),
                                              parent=role, tier=tier, reason=reason,
                                              normalized_mean=f"{ratios[0]:.6f}", normalized_child=f"{ratios[1]:.6f}",
                                              normalized_other_parent=f"{ratios[2]:.6f}", alt_mapq=trio[i]["alt_mapq"]))
                    if dataset == "spike":
                        entry = truth.get(key(row))
                        group = ("off_design" if entry is None else
                                 "control" if not entry["scenario"].startswith("transmitted_") else
                                 "correct_parent" if entry["source_parent"] == role else "wrong_parent")
                        totals[group, tier] += 1
                        if group == "correct_parent" and tier in ("PASS", "REVIEW"):
                            arm = (role, entry["target_vaf"])
                            pass_review[arm] += 1
                            passed[arm] += tier == "PASS"
                summary = dict(marker_policy=policy, dataset=dataset, profile=profile, evaluated=len(records),
                               paternal_pass=totals["father", "PASS"], maternal_pass=totals["mother", "PASS"])
                for group in ("correct_parent", "wrong_parent", "control", "off_design"):
                    summary[group + "_pass"] = totals[group, "PASS"] if dataset == "spike" else "."
                summaries.append(summary)
                if dataset == "spike":
                    for (role, vaf), n in sorted(truth_bins.items()):
                        by_vaf.append(dict(marker_policy=policy, profile=profile, parent=role, target_vaf=vaf,
                                           designed=n, correct_pass=passed[role, vaf],
                                           correct_pass_or_review=pass_review[role, vaf]))
    return {p: table(data) for p, data in (("profiles.tsv", summaries), ("by_target_vaf.tsv", by_vaf),
                                            ("genome_shortlist.tsv", shortlist))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for name, content in score().items():
        if args.check:
            if (HERE / name).read_text() != content:
                raise ValueError(f"Reclassified evidence differs in {name}")
        else:
            (HERE / name).write_text(content)
    print("Verified parental gate outcomes in both marker policies.")
