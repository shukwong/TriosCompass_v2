"""Display original single-sample and joint calls together for each trio member."""

from collections import defaultdict


def print_summary(classifications):
    if not classifications:
        print("No kept, reviewed held-out FPs.")
        return

    pairs = defaultdict(dict)
    runs_by_family = defaultdict(set)
    for r in classifications:
        run = r.get("run_id", "")
        family = r["family_id"]
        key = (run, family, r["child_id"], r["chrom"], int(r["pos_1based"]),
               r["ref"], r["alt"], r["role"], r["sample_id"])
        pairs[key][r["caller"]] = r
        runs_by_family[family].add(run)

    show_run = any(len(runs) > 1 for runs in runs_by_family.values())
    headers = ["Family", "Reviewed variant", "Member", "HC (original -> joint)", "DV (original -> joint)"]
    if show_run:
        headers.insert(0, "Run")
    table = [headers]
    transitions = []
    for (run, family, child, chrom, pos, ref, alt, role, sample), calls in sorted(pairs.items()):
        locus = f"{chrom}:{pos} {ref}>{alt}"
        cells = [family, locus, f"{role} {sample}"]
        if show_run:
            cells.insert(0, run)
        for caller in ("hc", "dv"):
            if caller not in calls:
                cells.append(".")
                continue
            r = calls[caller]
            joint = r["joint_gt"]
            cells.append(f"{r['record_class']} {r['original_gt']} -> {joint}")
            if r["gt_class"] == "reviewed_alt" and set(joint.replace("|", "/").split("/")) == {"0"}:
                transitions.append("  ".join(cells[:4 if show_run else 3] + [caller.upper()]))
        table.append(cells)
    widths = [max(len(value) for value in col) for col in zip(*table)]
    for line in table:
        print("  ".join(value.ljust(width) for value, width in zip(line, widths)).rstrip())
    print(f"Original GT called the reviewed ALT and joint GT called reference: {len(transitions)} sample/caller rows.")
    for change in transitions:
        print(change)
