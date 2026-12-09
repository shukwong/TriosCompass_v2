"""Reproduce conditional Poisson chance flags and relative-depth gate costs in the 851b4d8 GIAB data."""
import argparse
from collections import Counter
from pathlib import Path
import sys

from null import gate_probabilities

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import score

MODES = ("mean", "mean_ci", "pairwise", "pairwise_ci")


def model_table(medians):
    table = []
    for coverage in ((30, 30, 30), (60, 30, 30), (77, 77, 77), medians):
        for role, carrier, other in (("father", 1, 2), ("mother", 2, 1)):
            if carrier == 2 and coverage[1] == coverage[2]:
                continue
            eligible, rates = gate_probabilities(coverage[0], coverage[carrier], coverage[other])
            table.append(dict(zip(("child_mean", "father_mean", "mother_mean"), coverage),
                              carrier="either" if coverage[1] == coverage[2] else role,
                              eligible_prob=f"{eligible:.10f}",
                              **{mode + "_flag_prob": f"{rates[mode]:.10f}" for mode in MODES}))
    return table


def empirical(medians):
    """Condition on prior correct-parent PASS and vary the depth rule; marker votes stay fixed."""
    truth = {score.key(r): r for r in score.rows(score.REPLAYS.parent / "parental/truth.tsv")}
    arms = Counter((r["source_parent"], r["target_vaf"]) for r in truth.values()
                   if r["scenario"].startswith("transmitted_"))
    groups, genome = [], []
    columns = ("baseline", "amq50", *MODES, *(mode + "_amq50" for mode in MODES))
    for dataset in ("genome_z5", "regions_default", "regions_z5"):
        totals = Counter()
        rows = score.rows(score.REPLAYS / "marker_gq_support" / dataset / "evidence.tsv.gz")
        base = (dict(min_parent_balance_z=5, max_parent_depths=tuple(1.5 * m for m in medians[1:]))
                if dataset.endswith("_z5") else {})
        for row in rows:
            people = score.people(row)
            label, tier, reason = score.caller.classify(people, **base)
            if (label, tier, reason) != (row["classification"], row["tier"], row["reason"]):
                raise ValueError(f"Historical baseline differs at {score.key(row)}")
            role = score.CLASS.get(label)
            if not role or tier != "PASS":
                continue
            arm = None
            if dataset.startswith("regions"):
                entry = truth.get(score.key(row))
                if not entry or entry["scenario"] != "transmitted_" + role:
                    continue
                arm = role, entry["target_vaf"]
            outcomes = {}
            for column in columns:
                mode = column.removesuffix("_amq50")
                options = dict(base, trio_depth_medians=medians,
                               min_parent_alt_mapq=50 if column.endswith("amq50") else None,
                               parent_relative_depth_mode=mode if mode in MODES else "off")
                _, new_tier, _ = score.caller.classify(people, **options)
                outcomes[column] = int(new_tier == "PASS")
                totals["all", column] += outcomes[column]
                if arm:
                    totals[arm, column] += outcomes[column]
            if dataset == "genome_z5":
                genome.append(dict(zip(("chrom", "pos", "ref", "alt"), score.key(row)),
                                   parent=role, **outcomes))
        slices = [("all", "all", "all", len(genome) if dataset == "genome_z5" else sum(arms.values()))]
        if dataset.startswith("regions"):
            slices += [(key, *key, n) for key, n in sorted(arms.items())]
        for arm, role, vaf, n in slices:
            groups.append(dict(dataset=dataset, parent=role, target_vaf=vaf, denominator=n,
                               **{column: totals[arm, column] for column in columns}))
    return groups, genome


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    medians = score.caller.sample_depth_medians(HERE.parent / "trio_qc.tsv", score.SAMPLES)
    groups, genome = empirical(medians)
    for name, rows in (("poisson.tsv", model_table(medians)), ("giab.tsv", groups), ("genome.tsv", genome)):
        table = score.table(rows)
        if args.check:
            if (HERE / name).read_text() != table:
                raise ValueError(f"Regenerated table differs: {name}")
        else:
            (HERE / name).write_text(table)
    print("Verified conditional Poisson probabilities and GIAB gate counts.")


if __name__ == "__main__":
    main()
