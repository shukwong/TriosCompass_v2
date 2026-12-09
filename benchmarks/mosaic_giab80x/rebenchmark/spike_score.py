"""Score blinded output after discovery. All expected sites count, including those without a call."""
import argparse
import csv
import gzip
import json
import math
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path
from statistics import median
import pysam


def wilson(k, n):
    z = 1.959964
    p = k / n
    center = (p + z * z / (2 * n)) / (1 + z * z / n)
    width = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / (1 + z * z / n)
    return max(0, center - width), min(1, center + width)


def counts(bam, s):
    pos = int(s["pos"]) - 1
    seen = defaultdict(set)
    for r in bam.fetch(s["chrom"], pos, pos + 1):
        if r.flag & 3844 or r.mapping_quality < 30 or r.query_qualities is None:
            continue
        for q, p in r.get_aligned_pairs(matches_only=True):
            if p == pos:
                if r.query_qualities[q] >= 20 and r.query_sequence[q] in "ACGT":
                    seen[r.get_tag("RG") if r.has_tag("RG") else "", r.query_name].add(
                        r.query_sequence[q]
                    )
                break
    single = Counter(next(iter(bases)) for bases in seen.values() if len(bases) == 1)
    return sum(single.values()), single[s["alt"]]


def write(path, rows):
    with path.open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def key(r):
    return (r["chrom"], r["pos"], r["ref"], r["alt"])


OUTCOMES = (
    "correct_pass",
    "correct_review",
    "wrong_parent_pass",
    "wrong_parent_review",
    "child_pass",
    "child_review",
    "unresolved_review",
    "other_reject",
    "not_discovered",
)


def outcome(site, label, tier):
    expected = {"father": "paternal_mosaic", "mother": "maternal_mosaic"}[site["source_parent"]]
    if label in ("paternal_mosaic", "maternal_mosaic"):
        return ("correct_" if expected == label else "wrong_parent_") + tier.lower()
    if label == "child_mosaic":
        return "child_" + tier.lower()
    if label == "not_discovered":
        return label
    if tier == "REVIEW":
        return "unresolved_review"
    return "other_reject"


def frac_bin(f):
    for low, high in (
        (0, 0.02),
        (0.02, 0.05),
        (0.05, 0.1),
        (0.1, 0.2),
        (0.2, 0.3),
        (0.3, 0.4),
        (0.4, 1.01),
    ):
        if low <= f < high:
            return low
    raise ValueError(f)


def summary(rows, by):
    g = defaultdict(list)
    for r in rows:
        if r["scenario"].startswith("transmitted_"):
            g[(r["source_parent"], r[by])].append(r)
    results = []
    for (role, binvalue), v in sorted(g.items(), key=lambda a: (a[0][0], float(a[0][1]))):
        n = len(v)
        c = Counter(x["outcome"] for x in v)
        k = c["correct_pass"]
        lo, hi = wilson(k, n)
        all_af = [x[role + "_realized_vaf"] for x in v]
        results.append(
            dict(
                source_parent=role,
                **{by: binvalue},
                n=n,
                median_realized_vaf=round(median(all_af), 5),
                min_realized_vaf=round(min(all_af), 5),
                max_realized_vaf=round(max(all_af), 5),
                **{k: c[k] for k in OUTCOMES},
                correct_pass_recall=round(k / n, 5),
                correct_pass_ci95_lo=round(lo, 5),
                correct_pass_ci95_hi=round(hi, 5),
                correct_pass_or_review_recall=round((k + c["correct_review"]) / n, 5),
            )
        )
        assert sum(c[x] for x in OUTCOMES) == n
    return results


def run(args):
    d = args.directory
    out = args.output_dir or d
    out.mkdir(parents=True, exist_ok=True)
    with (d / "truth.tsv").open() as f:
        truth = list(csv.DictReader(f, delimiter="\t"))
    with (d / "blocks.bed").open() as f:
        chroms = [x.split("\t")[0] for x in f]
    if (
        set(chroms) != {"chr1", "chr2", "chr3", "chr5", "chr7", "chr10", "chr14", "chr20"}
        or len(chroms) != 8
    ):
        raise ValueError("Expected one evidence file for each of the eight spike-in regions")
    if len({key(row) for row in truth}) != len(truth):
        raise ValueError("Duplicate truth allele")
    callmap = {}
    all_counts = Counter()
    for c in chroms:
        with gzip.open(d / "classified" / (c + ".tsv.gz"), "rt") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                k = key(r)
                if k in callmap:
                    raise ValueError(k)
                callmap[k] = r
                all_counts[r["classification"], r["tier"]] += 1
    rows = []
    with ExitStack() as stack:
        rolebams = {
            role: stack.enter_context(pysam.AlignmentFile(str(d / (role + ".bam")), "rb"))
            for role in ("child", "father", "mother")
        }
        for s in truth:
            r = callmap.get(key(s))
            observed_class = r["classification"] if r else "not_discovered"
            observed_tier = r["tier"] if r else "NONE"
            t = dict(
                s,
                classification=observed_class,
                tier=observed_tier,
                reason=r["reason"] if r else "absent_from_candidate_set",
                sources=r["sources"] if r else ".",
                outcome=outcome(s, observed_class, observed_tier),
            )
            for role, bam in rolebams.items():
                dp, alt = counts(bam, s)
                if r and (int(r[role + "_dp"]) != dp or int(r[role + "_alt"]) != alt):
                    raise ValueError(
                        f"Independent fragment counts disagree at {key(s)} role {role}: {dp}/{alt}, {r[role+'_dp']}/{r[role+'_alt']}"
                    )
                t[role + "_dp"] = dp
                t[role + "_alt"] = alt
                t[role + "_realized_vaf"] = alt / dp
            t["observed_bin_lower"] = frac_bin(t[s["source_parent"] + "_realized_vaf"])
            rows.append(t)
    if Counter(
        (r["source_parent"], float(r["target_vaf"]))
        for r in rows
        if r["scenario"].startswith("transmitted_")
    ) != Counter(
        {(role, p): 48 for role in ("father", "mother") for p in (0.02, 0.05, 0.10, 0.20, 0.35)}
    ):
        raise ValueError("Unexpected truth denominators")
    controls = Counter(
        (r["source_parent"], r["scenario"])
        for r in rows
        if not r["scenario"].startswith("transmitted_")
    )
    expected = {
        (role, label): 12
        for role in ("father", "mother")
        for label in (
            "ordinary_inherited",
            "constitutional_child",
            "single_parent_error",
            "trace_parent_signal",
            "child_only_mosaic",
        )
    }
    if controls != Counter(expected):
        raise ValueError("Unexpected control denominators")
    write(out / "per_site.tsv", rows)
    write(out / "by_target_vaf.tsv", summary(rows, "target_vaf"))
    write(out / "by_observed_vaf.tsv", summary(rows, "observed_bin_lower"))
    ctrl = Counter(
        (r["scenario"], r["classification"], r["tier"])
        for r in rows
        if not r["scenario"].startswith("transmitted_")
    )
    write(
        out / "controls.tsv",
        [dict(scenario=x[0], classification=x[1], tier=x[2], n=n) for x, n in sorted(ctrl.items())],
    )
    write(
        out / "all_region_calls.tsv",
        [dict(classification=x[0], tier=x[1], n=n) for x, n in sorted(all_counts.items())],
    )
    (out / "complete.json").write_text(
        json.dumps(
            dict(
                spiked_sites=len(rows),
                positive=480,
                control=120,
                scored_regions=len(chroms),
                candidate_records=len(callmap),
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument(
        "--output-dir", type=Path, help="Write result tables separately from the run directory"
    )
    run(parser.parse_args())
