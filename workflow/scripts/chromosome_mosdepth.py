"""Reduce mosdepth 0.3.3 BED-region outputs to one depth measurement per chromosome."""

import argparse
import bisect
import csv
import gzip
import math
import os
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path


FIELDS = ("reference_contig", "length_bp", "eligible_acgt_bases", "acgt_mean_x",
          "acgt_median_x", "acgt_positive_mode_x", "acgt_uncovered_bases",
          "acgt_pct_uncovered", "acgt_pct_ge20x")
TERRITORY_FIELDS = ("reference_contig", "length_bp", "eligible_bases")
SUMMARY_FIELDS = ("chrom", "length", "bases", "mean", "min", "max")


class UnresolvedTail(Exception):
    """The lossy native distribution cannot establish an exact result."""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_table(path, fields):
    with path.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        require(tuple(reader.fieldnames or ()) == fields, f"{path}: unexpected TSV header")
        for row in reader:
            require(None not in row and None not in row.values(), f"{path}: malformed row")
            yield row


def read_territory(path):
    territory = {}
    for row in read_table(path, TERRITORY_FIELDS):
        name = row["reference_contig"]
        size, eligible = int(row["length_bp"]), int(row["eligible_bases"])
        require(name and name not in territory and size > 0 and 0 <= eligible <= size,
                f"{path}: invalid or duplicate chromosome {name}")
        territory[name] = (size, eligible)
    require(territory, f"{path}: no chromosomes in alignment/reference territory")
    return territory


def read_summary(path):
    summary = {}
    for row in read_table(path, SUMMARY_FIELDS):
        name = row["chrom"]
        n, total = int(row["length"]), int(row["bases"])
        minimum, maximum = int(row["min"]), int(row["max"])
        # Negative int32 depths wrap to unsigned in the native summary.
        require(name not in summary and n >= 0 and 0 <= minimum <= maximum < 2**31
                and n * minimum <= total <= n * maximum,
                f"{path}: invalid or duplicate summary for {name}")
        require(math.isclose(float(row["mean"]), total / n if n else 0.,
                             rel_tol=1e-12, abs_tol=1e-12), f"{path}: invalid mean for {name}")
        summary[name] = (n, total, maximum)
    require("total_region" in summary and "total" in summary, f"{path}: incomplete summary")
    for label in ("total", "total_region"):
        members = [values for name, values in summary.items() if name not in ("total", "total_region")
                   and name.endswith("_region") == (label == "total_region")]
        require(summary[label][:2] == (sum(r[0] for r in members), sum(r[1] for r in members)),
                f"{path}: {label} disagrees with per-contig lengths or summed depths")
    return summary


def read_distributions(path, territory):
    result = defaultdict(list)
    with path.open() as stream:
        for line in stream:
            name, depth, proportion = line.rstrip("\n").split("\t")
            if name != "total":
                require(name in territory, f"{path}: unexpected region distribution for {name}")
                result[name].append((int(depth), proportion))
    return result


def survival_count(fraction, length):
    # At 12 decimals the formatting and float64 summation errors are well
    # below one base for human chromosomes; check before returning the integer.
    require("." in fraction and len(fraction.split(".")[1]) >= 12,
            "MOSDEPTH_PRECISION=12 or greater is required")
    raw = float(fraction) * length
    require(math.isfinite(raw), "Non-finite mosdepth fraction")
    count = round(raw)
    tolerance = 6e-12 * length + 1.e-6
    require(tolerance < 0.1 and abs(raw - count) <= tolerance and 0 <= count <= length,
            "Cannot recover an integer base count from mosdepth fraction")
    return count


def distribution_stats(rows, n, total, maximum):
    """Exact median, positive-only mode, zero count and >=20 count when provable."""
    # mosdepth v0.3.3 folds all depths >400000 to bin 399990. Cumulative
    # probabilities are still exact through 399990. The native maximum and
    # summed depth, taken from the separate summary file, are uncensored.
    clip = 399990 if maximum > 400000 else None
    depths, survival = [], []
    for depth, fraction in reversed(rows):
        if clip is not None and depth > clip:
            continue
        count = survival_count(fraction, n)
        if depths:
            require(depth > depths[-1] and count <= survival[-1], "Nonmonotonic region distribution")
            require(depth == depths[-1] + 1 or depths[-1] >= 300,
                    "Missing depth in dense portion of region distribution")
        depths.append(depth)
        survival.append(count)
    require(depths and depths[0] == 0 and survival[0] == n, "Missing cumulative 0× fraction")
    top, group = depths[-1], survival[-1]
    require(top <= maximum, "Distribution exceeds native maximum")

    # Unprinted interior rows >300 have zero mass. Only the last printed
    # group can hide larger depths (cumulative fraction below 8e-5 or clip).
    if top == clip:
        hidden = group
    elif top < maximum:
        hidden = min(group, math.ceil(n * 8e-5))
    else:
        hidden = 0
    mass = {a: ca - cb for a, ca, cb in zip(depths, survival, survival[1:])}
    known_sum = sum((b - a) * count for a, b, count in zip(depths, depths[1:], survival[1:]))
    span = maximum - top
    require(span <= total - known_sum <= span * hidden, "Summary depth incompatible with cumulative counts")
    if not hidden:
        mass[top] = group

    def at_least(threshold):
        index = bisect.bisect_left(depths, threshold)
        if index < len(depths):
            return survival[index]
        if threshold > maximum:
            return 0
        raise UnresolvedTail()

    def ordered_depth(rank):
        if rank > n - hidden:
            raise UnresolvedTail()
        return next(depth for depth, count in zip(reversed(depths), reversed(survival)) if count > n - rank)

    positive = [depth for depth in mass if depth > 0 and mass[depth] > 0]
    mode = min(positive, key=lambda depth: (-mass[depth], depth)) if positive else None
    if hidden and (mode is None or mass[mode] < group):
        if top > 0 and group - hidden > max(mass.get(mode, 0), hidden):
            mode = top
        else:
            raise UnresolvedTail()
    median = (ordered_depth((n + 1) // 2) + ordered_depth(n // 2 + 1)) / 2
    return median, mode, n - at_least(1), at_least(20)


def read_bed(path, territory):
    mask = defaultdict(list)
    with path.open() as stream:
        for line in stream:
            name, left, right = line.rstrip("\n").split("\t")[:3]
            start, end = int(left), int(right)
            require(name in territory and 0 <= start < end <= territory[name][0]
                    and (not mask[name] or start >= mask[name][-1][1]),
                    f"{path}: invalid or overlapping BED interval for {name}")
            mask[name].append((start, end))
    for name, (_, n) in territory.items():
        require(sum(b - a for a, b in mask[name]) == n, f"{path}: BED length mismatch for {name}")
    return mask


def verify_zero_regions(regions, name, intervals):
    """A no-read contig lacks summary/CDF rows but has explicit zero BED rows."""
    require(regions is not None, f"{name}: need native interval output to verify missing summary")
    seen = []
    with gzip.open(regions, "rt") as stream:
        for line in stream:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == name:
                # 12-place native means distinguish a single aligned base.
                mean = fields[-1]
                require("." in mean and len(mean.split(".")[1]) >= 12 and float(mean) == 0.,
                        f"{name}: missing native summary without a precise zero interval mean")
                seen.append((int(fields[1]), int(fields[2])))
    require(seen == intervals, f"{name}: missing or inconsistent zero-depth BED evidence")


def masked_histogram(path, name, length, intervals):
    """Intersect sorted native run-length depth records with disjoint A/C/G/T runs."""
    counts = Counter()
    i = end = 0
    with gzip.open(path, "rt") as stream:
        for line in stream:
            contig, left, right, value = line.rstrip("\n").split("\t")
            start, stop, depth = int(left), int(right), int(value)
            require(contig == name and end == start < stop <= length and depth >= 0,
                    f"{path}: invalid or discontinuous native per-base coverage")
            end = stop
            while i < len(intervals) and intervals[i][0] < stop:
                a, b = intervals[i]
                overlap = min(stop, b) - max(start, a)
                if overlap > 0:
                    counts[depth] += overlap
                if b > stop:
                    break
                i += 1
    require(end == length and i == len(intervals), f"{path}: incomplete per-base coverage")
    return counts


def exact_workdir(shared):
    """Place the large per-base BED on allocated scratch or a designated work disk."""
    candidates = []
    job = os.environ.get("SLURM_JOB_ID", "")
    if job.isdecimal():
        candidates.append(Path("/lscratch") / job)
    tmpdir = os.environ.get("TMPDIR")
    if tmpdir:
        path = Path(tmpdir).resolve()
        # Compute-node system temp directories are shared by all jobs.
        if not {Path("/tmp"), Path("/var/tmp")}.intersection((path, *path.parents)):
            candidates.append(path)
    for path in candidates:
        if path.is_dir() and os.access(path, os.W_OK | os.X_OK):
            return path
    return shared


def exact_stats(args, name, length, n, total, maximum, intervals):
    require(args.alignment is not None, f"{name}: need alignment to resolve censored native depths")
    with tempfile.TemporaryDirectory(dir=exact_workdir(args.summary.parent), prefix="exact_mosdepth.") as tmp:
        prefix = Path(tmp) / "depth"
        command = ["mosdepth", "--chrom", name, "-Q", "20", "-F", "3844", "-t", str(args.threads)]
        if args.fasta is not None:
            command.extend(["-f", str(args.fasta)])
        subprocess.run([*command, str(prefix), str(args.alignment)], check=True)
        counts = masked_histogram(Path(str(prefix) + ".per-base.bed.gz"), name, length, intervals)
    require(sum(counts.values()) == n and max(counts) == maximum
            and sum(d * count for d, count in counts.items()) == total,
            f"{name}: native targeted depths disagree with original summary")
    depths = sorted(counts)
    cumulative, lower, upper = 0, None, None
    for depth in depths:
        cumulative += counts[depth]
        if lower is None and cumulative >= (n + 1) // 2:
            lower = depth
        if cumulative >= n // 2 + 1:
            upper = depth
            break
    mode = min((d for d in depths if d), key=lambda d: (-counts[d], d), default=None)
    return (lower + upper) / 2, mode, counts[0], sum(v for d, v in counts.items() if d >= 20)


def reduce_sample(args):
    territory = read_territory(args.territory)
    summary = read_summary(args.summary)
    distributions = read_distributions(args.distribution, territory)
    mask = read_bed(args.bed, territory) if args.bed is not None else None
    rows = []
    for name, (length, n) in territory.items():
        reg = summary.get(name + "_region")
        chrom = summary.get(name)
        cdf = distributions.get(name, [])
        if reg is not None:
            require(chrom is not None and chrom[0] == length and reg[0] == n
                    and reg[1] <= chrom[1] and reg[2] <= chrom[2], f"{name}: alignment/reference mismatch")
        if n == 0:
            require(not cdf and (reg is None or reg[1] == 0), f"{name}: depth on empty territory")
            rows.append((name, length, 0, None, None, None, 0, None, None))
            continue
        if reg is None:
            require(chrom is None and not cdf and mask is not None,
                    f"{name}: incomplete native results or missing BED evidence")
            verify_zero_regions(args.regions, name, mask[name])
            total = 0
            median, mode, zero, ge20 = 0, None, n, 0
        else:
            total, maximum = reg[1:]
            try:
                median, mode, zero, ge20 = distribution_stats(cdf, n, total, maximum)
            except UnresolvedTail:
                require(mask is not None, f"{name}: need A/C/G/T BED to resolve censored native depths")
                median, mode, zero, ge20 = exact_stats(args, name, length, n, total, maximum, mask[name])
        rows.append((name, length, n, total / n, median, mode, zero, 100 * zero / n, 100 * ge20 / n))
    with tempfile.TemporaryDirectory(dir=args.output.parent, prefix=".mosdepth_report.") as directory:
        temp = Path(directory) / "sample.tsv"
        with temp.open("w") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(FIELDS)
            for row in rows:
                writer.writerow("NA" if x is None else format(x, ".12g") if isinstance(x, float) else x for x in row)
        temp.replace(args.output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("summary", "distribution", "territory", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--regions", type=Path, help="native regions.bed.gz to verify no-read chromosomes")
    parser.add_argument("--bed", type=Path, help="A/C/G/T intervals supplied to mosdepth --by")
    parser.add_argument("--alignment", type=Path, help="indexed BAM/CRAM for an exact targeted fallback")
    parser.add_argument("--fasta", type=Path)
    parser.add_argument("--threads", type=int, default=0)
    args = parser.parse_args()
    require(args.threads >= 0, "Invalid number of decompression threads")
    reduce_sample(args)


if __name__ == "__main__":
    main()
