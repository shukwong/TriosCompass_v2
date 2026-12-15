"""Summarize sampled or whole-chromosome depth and check parental sex-chromosome patterns."""

import argparse
import csv
import math
import os
import sys
from collections import Counter
from dataclasses import dataclass, field
from html import escape
from pathlib import Path
from statistics import median
from typing import Optional, Tuple
from urllib.parse import quote

from trio_pedigree import read_members


AUTOSOMES = tuple(str(i) for i in range(1, 23))
NUCLEAR = (*AUTOSOMES, "X", "Y")
CHROMOSOMES = (*NUCLEAR, "MT")
NA = "NA"
ROLE_SEX = {"father": "1", "mother": "2"}
SEX_PATTERN = {"1": "XY-like", "2": "XX-like"}
MIN_AUTOSOMAL_DEPTH = 5.0
MIN_AUTOSOMAL_BREADTH = 0.50
MIN_X_BREADTH = 0.25
MIN_XY_Y_BREADTH = 0.05
XX_X = (0.75, 1.25)
XX_Y_MAX = 0.05
XY_X = (0.30, 0.70)
XY_Y = (0.08, 0.80)

CHROM_FIELDS = ("sample", "chromosome", "reference_contig", "length_bp",
                "selected_reads", "covered_bases", "covered_percent", "mean_depth",
                "autosomal_median_depth", "relative_depth", "measurement", "measured_bases", "windows",
                "median_depth", "mode_depth", "eligible_bases", "uncovered_bases", "uncovered_percent")
CHECK_FIELDS = ("family", "sample", "role", "ped_sex", "expected_pattern", "expectation_source",
                "autosomal_median_depth", "x_to_autosomes", "y_to_autosomes",
                "coverage_pattern", "status", "reason")
BLOCKING = {"PARENT_MISMATCH", "PARENT_PED_CONFLICT"}
NONBLOCKING = {"MATCH", "REVIEW", "CHILD_MISMATCH", "NO_EXPECTATION"}


@dataclass(frozen=True)
class WindowDepth:
    start: int
    end: int
    mean_depth: Optional[float]
    median_depth: Optional[float]
    mode_depth: Optional[int]


@dataclass(frozen=True)
class Coverage:
    reference: str
    length: int
    reads: Optional[int]
    bases: int
    depth: Optional[float]
    measured_bases: Optional[int] = None
    windows: Optional[int] = None
    window_depths: Tuple[WindowDepth, ...] = ()
    median_depth: Optional[float] = None
    mode_depth: Optional[int] = None
    eligible_bases: Optional[int] = None

    @property
    def depth_denominator(self):
        return self.measured_length if self.eligible_bases is None else self.eligible_bases

    @property
    def breadth(self):
        return self.bases / self.depth_denominator if self.depth_denominator else None

    @property
    def uncovered_bases(self):
        return self.depth_denominator - self.bases

    @property
    def uncovered_percent(self):
        return 100 * self.uncovered_bases / self.depth_denominator if self.depth_denominator else None

    @property
    def measured_length(self):
        return self.length if self.measured_bases is None else self.measured_bases

    @property
    def measurement(self):
        method = "whole_chromosome" if self.windows is None else "bedcov_windows"
        return method if self.eligible_bases is None else method + "_acgt"


@dataclass(frozen=True)
class MosdepthCoverage(Coverage):
    pct_ge20x: Optional[float] = None

    @property
    def measurement(self):
        return "mosdepth_acgt"

    def table_metrics(self):
        return {key: NA if value is None else str(value) for key, value in (
            ("acgt_mean_x", self.depth), ("acgt_median_x", self.median_depth),
            ("acgt_positive_mode_x", self.mode_depth), ("acgt_pct_uncovered", self.uncovered_percent),
            ("acgt_pct_ge20x", self.pct_ge20x))}


def canonical(reference):
    chrom = reference[3:] if reference.startswith("chr") else reference
    return "MT" if chrom == "M" else chrom


WINDOW_FIELDS = ("reference_contig", "start0", "end0", "length_bp", "sum_depth", "covered_bases")
WINDOW_DEPTH_FIELDS = (*WINDOW_FIELDS, "median_depth", "mode_depth")
WINDOW_HIST_FIELDS = (*WINDOW_DEPTH_FIELDS, "depth_histogram")
ACGT_FIELDS = ("reference_contig", "start0", "end0", "length_bp", "measurement", "eligible_bases", "depth_histogram")


MOSDEPTH_METRICS = ("eligible_acgt_bases", "acgt_mean_x", "acgt_median_x", "acgt_positive_mode_x",
                    "acgt_uncovered_bases", "acgt_pct_uncovered")
MOSDEPTH_FIELDS = ("reference_contig", "length_bp", *MOSDEPTH_METRICS, "acgt_pct_ge20x")


def mosdepth_coverage(reference, length, row):
    """Read mosdepth statistics on the same reference territory used for the gate."""
    eligible = int(row["eligible_acgt_bases"])
    uncovered = int(row["acgt_uncovered_bases"])
    if not 0 <= uncovered <= eligible <= length or length <= 0:
        raise ValueError("incompatible A/C/G/T base counts")
    covered = eligible - uncovered
    mode = None if row["acgt_positive_mode_x"] == NA else int(row["acgt_positive_mode_x"])
    if (mode is None) != (covered == 0) or (mode is not None and mode < 1):
        raise ValueError("expected a positive-depth mode, or NA if all bases are uncovered")

    def number(key):
        return None if row.get(key, NA) == NA else float(row[key])

    mean, med, pct, ge20 = (number(key) for key in
                            ("acgt_mean_x", "acgt_median_x", "acgt_pct_uncovered", "acgt_pct_ge20x"))
    if eligible:
        if (any(v is None or not math.isfinite(v) or v < 0 for v in (mean, med, pct))
                or pct > 100 or not math.isclose(pct, 100 * uncovered / eligible, abs_tol=0.005)
                or (not covered and (mean or med)) or (ge20 is not None and not 0 <= ge20 <= 100)):
            raise ValueError("invalid mosdepth statistics")
    elif any(v is not None for v in (mean, med, pct, ge20)):
        raise ValueError("expected NA for empty A/C/G/T territory")
    return MosdepthCoverage(reference, length, None, covered, mean, eligible_bases=eligible,
                            median_depth=med, mode_depth=mode, pct_ge20x=ge20)


def parse_histogram(text):
    counts = Counter()
    for pair in text.split(","):
        depth, bases = map(int, pair.split(":"))
        if depth < 0 or bases <= 0 or depth in counts:
            raise ValueError("Invalid depth histogram entry")
        counts[depth] = bases
    return counts


def depth_statistics(counts):
    """Median and lowest tied mode over individual bases in a depth histogram."""
    if not counts:
        return None, None
    n = sum(counts.values())
    lower_rank = (n + 1) // 2
    upper_rank = n // 2 + 1
    mode = min(counts, key=lambda d: (-counts[d], d))
    lower = None
    cumulative = 0
    for depth in sorted(counts):
        cumulative += counts[depth]
        if lower is None and cumulative >= lower_rank:
            lower = depth
        if cumulative >= upper_rank:
            return (lower + depth) / 2, mode


@dataclass
class WindowTotal:
    reference: str
    length: int
    last_end: int = 0
    window_depths: list = field(default_factory=list)
    measured: int = 0
    depth_sum: int = 0
    covered: int = 0
    counts: Counter = field(default_factory=Counter)
    eligible: Optional[int] = None
    selected_reads: Optional[int] = None

    def coverage(self, whole=False):
        median_depth = mode_depth = None
        if self.counts:
            median_depth, mode_depth = depth_statistics(self.counts)
        elif len(self.window_depths) == 1:
            window = self.window_depths[0]
            median_depth, mode_depth = window.median_depth, window.mode_depth
        denominator = self.measured if self.eligible is None else self.eligible
        return Coverage(self.reference, self.length, self.selected_reads, self.covered,
                        self.depth_sum / denominator if denominator else None, self.measured,
                        None if whole else len(self.window_depths), () if whole else tuple(self.window_depths),
                        median_depth, mode_depth, self.eligible)


def read_windows(path, reader):
    has_histogram = tuple(reader.fieldnames) == WINDOW_HIST_FIELDS
    has_depth_stats = has_histogram or tuple(reader.fieldnames) == WINDOW_DEPTH_FIELDS
    totals = {}
    for row in reader:
        name = row["reference_contig"]
        chrom = canonical(name)
        start, end, length, depth_sum, covered = (int(row[k]) for k in WINDOW_FIELDS[1:])
        if (chrom not in CHROMOSOMES or not 0 <= start < end <= length
                or not 0 <= covered <= end - start or depth_sum < covered
                or (depth_sum == 0) != (covered == 0)):
            raise ValueError(f"{path}: invalid window coverage for {name} at {start}-{end}")
        if chrom not in totals:
            totals[chrom] = WindowTotal(name, length)
        entry = totals[chrom]
        if entry.reference != name or entry.length != length or entry.last_end > start:
            raise ValueError(f"{path}: inconsistent or overlapping windows for {chrom}")
        entry.last_end = end
        median_depth = mode_depth = None
        if has_depth_stats:
            try:
                median_depth = float(row["median_depth"])
                mode_depth = int(row["mode_depth"])
            except (TypeError, ValueError):
                raise ValueError(f"{path}: invalid window depth for {name} at {start}-{end}") from None
            if (not 0 <= median_depth <= depth_sum or not (median_depth * 2).is_integer()
                    or not 0 <= mode_depth <= depth_sum):
                raise ValueError(f"{path}: invalid window depth for {name} at {start}-{end}")
        if has_histogram:
            try:
                counts = parse_histogram(row["depth_histogram"] or "")
            except ValueError:
                raise ValueError(f"{path}: invalid depth histogram for {name} at {start}-{end}") from None
            if (sum(counts.values()) != end - start or counts[0] != end - start - covered
                    or sum(depth * n for depth, n in counts.items()) != depth_sum
                    or depth_statistics(counts) != (median_depth, mode_depth)):
                raise ValueError(f"{path}: inconsistent depth histogram for {name} at {start}-{end}")
            entry.counts.update(counts)
        entry.window_depths.append(WindowDepth(start, end, depth_sum / (end - start), median_depth, mode_depth))
        entry.measured += end - start
        entry.depth_sum += depth_sum
        entry.covered += covered
    if not totals:
        raise ValueError(f"{path}: no sampled chromosome windows")
    return {chrom: entry.coverage() for chrom, entry in totals.items()}


def read_acgt(path, lines, fields):
    """Parse raw tab-delimited histograms without the CSV parser's per-field length limit."""
    totals = {}
    method = None
    for line_number, line in enumerate(lines, 2):
        values = line.rstrip("\r\n").split("\t")
        if len(values) != len(fields):
            raise ValueError(f"{path}:{line_number}: incorrect number of ACGT coverage columns")
        name, start, end, length, row_method, eligible, histogram = values[:7]
        chrom = canonical(name)
        if row_method not in ("whole_chromosome_acgt", "bedcov_windows_acgt") or method not in (None, row_method):
            raise ValueError(f"{path}:{line_number}: invalid or mixed ACGT measurements")
        method = row_method
        whole = method == "whole_chromosome_acgt"
        try:
            start, end, length, eligible = map(int, (start, end, length, eligible))
            counts = parse_histogram(histogram) if histogram else Counter()
            reads = int(values[7]) if len(values) > 7 and values[7] not in ("", NA) else None
        except ValueError as error:
            raise ValueError(f"{path}:{line_number}: invalid ACGT coverage for {name}") from error
        if (chrom not in CHROMOSOMES or not 0 <= start < end <= length or not 0 <= eligible <= end - start
                or (whole and (start != 0 or end != length)) or sum(counts.values()) != eligible
                or (reads is not None and (not whole or reads < 0))):
            raise ValueError(f"{path}:{line_number}: invalid ACGT interval, eligible bases or histogram for {name}")
        if chrom not in totals:
            totals[chrom] = WindowTotal(name, length, eligible=0)
        entry = totals[chrom]
        if entry.reference != name or entry.length != length or entry.last_end > start:
            raise ValueError(f"{path}:{line_number}: inconsistent or overlapping intervals for {chrom}")
        entry.last_end = end
        entry.measured += end - start
        entry.eligible += eligible
        entry.covered += eligible - counts[0]
        depth_sum = sum(d * n for d, n in counts.items())
        entry.depth_sum += depth_sum
        entry.counts.update(counts)
        if whole:
            entry.selected_reads = reads
        else:
            med, mode = depth_statistics(counts)
            entry.window_depths.append(WindowDepth(start, end, depth_sum / eligible if eligible else None, med, mode))
    if not totals:
        raise ValueError(f"{path}: no ACGT coverage intervals")
    return {chrom: entry.coverage(whole=method == "whole_chromosome_acgt") for chrom, entry in totals.items()}


def read_coverage(path):
    result = {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = tuple(reader.fieldnames or ())
        if set(MOSDEPTH_FIELDS).issubset(fields):
            for row in reader:
                name = row["reference_contig"]
                chrom = canonical(name)
                if chrom not in CHROMOSOMES or chrom in result:
                    raise ValueError(f"{path}: unexpected or duplicate mosdepth contig {name}")
                result[chrom] = mosdepth_coverage(name, int(row["length_bp"]), row)
            if not result:
                raise ValueError(f"{path}: empty mosdepth measurements")
            return result
        if fields in (ACGT_FIELDS, (*ACGT_FIELDS, "selected_reads")):
            return read_acgt(path, f, fields)
        if fields in (WINDOW_FIELDS, WINDOW_DEPTH_FIELDS, WINDOW_HIST_FIELDS):
            return read_windows(path, reader)
        required = {"#rname", "startpos", "endpos", "numreads", "covbases", "meandepth"}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError(f"{path}: expected an ACGT histogram, samtools coverage or bedcov window table")
        for row in reader:
            reference = row["#rname"]
            chrom = canonical(reference)
            if chrom not in CHROMOSOMES:
                continue
            if chrom in result:
                raise ValueError(f"{path}: duplicate reference aliases for chromosome {chrom}")
            value = Coverage(reference, int(row["endpos"]), int(row["numreads"]),
                             int(row["covbases"]), float(row["meandepth"]))
            if (int(row["startpos"]) != 1 or value.length <= 0 or value.reads < 0
                    or not 0 <= value.bases <= value.length or not math.isfinite(value.depth)
                    or value.depth < 0 or (value.bases == 0) != (value.depth == 0)):
                raise ValueError(f"{path}: invalid whole-chromosome coverage for {reference}")
            result[chrom] = value
    return result


def fmt(value):
    return NA if value is None else format(value, ".8g")


def baseline(data):
    if all(chrom in data and data[chrom].depth is not None for chrom in AUTOSOMES):
        return median(data[chrom].depth for chrom in AUTOSOMES)
    return None


def ratio(value, auto_depth):
    return value.depth / auto_depth if value is not None and value.depth is not None and auto_depth else None


def infer_pattern(data, auto_depth, x, y):
    missing = [chrom for chrom in NUCLEAR if chrom not in data]
    if missing:
        return "indeterminate", "Missing reference contigs: " + ", ".join(missing)
    ineligible = [chrom for chrom in NUCLEAR if data[chrom].eligible_bases == 0]
    if ineligible:
        return "indeterminate", "No eligible A/C/G/T reference bases: " + ", ".join(ineligible)
    if auto_depth < MIN_AUTOSOMAL_DEPTH:
        return "indeterminate", "Low median autosomal depth"
    if median(data[c].breadth for c in AUTOSOMES) < MIN_AUTOSOMAL_BREADTH:
        return "indeterminate", "Low median autosomal coverage breadth"
    if data["X"].breadth < MIN_X_BREADTH:
        return "indeterminate", "Low chromosome X coverage breadth"
    if XX_X[0] <= x <= XX_X[1] and y <= XX_Y_MAX:
        return "XX-like", ""
    if XY_X[0] <= x <= XY_X[1] and XY_Y[0] <= y <= XY_Y[1]:
        if data["Y"].breadth < MIN_XY_Y_BREADTH:
            return "indeterminate", "Low chromosome Y coverage breadth for an XY-like pattern"
        return "XY-like", ""
    return "indeterminate", "X and Y ratios fall outside the joint screening ranges"


def check_member(member, data):
    family, sample, role, ped_sex = member
    auto_depth = baseline(data)
    x, y = (ratio(data.get(chrom), auto_depth) for chrom in ("X", "Y"))
    pattern, reason = infer_pattern(data, auto_depth, x, y)
    expected_sex = ped_sex if ped_sex in SEX_PATTERN else ROLE_SEX.get(role)
    expected = SEX_PATTERN.get(expected_sex, NA)
    source = "PED" if ped_sex in SEX_PATTERN else ("parent_role" if role in ROLE_SEX else NA)
    if role in ROLE_SEX and ped_sex in SEX_PATTERN and ROLE_SEX[role] != ped_sex:
        status, reason = "PARENT_PED_CONFLICT", f"PED sex code {ped_sex} conflicts with the {role} role"
    elif pattern == "indeterminate":
        status = "REVIEW"
    elif expected == NA:
        status, reason = "NO_EXPECTATION", "No recorded sex for comparison"
    elif pattern == expected:
        status, reason = "MATCH", "Coverage agrees with expected pattern"
    else:
        status = "PARENT_MISMATCH" if role in ROLE_SEX else "CHILD_MISMATCH"
        reason = f"Expected {expected}, observed {pattern}"
    return dict(zip(CHECK_FIELDS, (family, sample, role, ped_sex, expected, source, fmt(auto_depth),
                                   fmt(x), fmt(y), pattern, status, reason)))


def chromosome_rows(all_data, *, include_ge20=False):
    for sample, data in all_data.items():
        auto_depth = baseline(data)
        for chrom in CHROMOSOMES:
            value = data.get(chrom)
            if value is None:
                if chrom == "MT":
                    continue
                fields = (NA,) * 6
            else:
                fields = (value.reference, value.length, NA if value.reads is None else value.reads, value.bases,
                          fmt(100 * value.breadth if value.breadth is not None else None), fmt(value.depth))
            row = (sample, chrom, *fields, fmt(auto_depth), fmt(ratio(value, auto_depth)),
                   NA if value is None else value.measurement,
                   NA if value is None else value.measured_length,
                   NA if value is None or value.windows is None else value.windows,
                   fmt(value.median_depth if value else None), fmt(value.mode_depth if value else None),
                   NA if value is None or value.eligible_bases is None else value.eligible_bases,
                   NA if value is None else value.uncovered_bases,
                   fmt(value.uncovered_percent if value else None))
            if include_ge20:
                row += (fmt(value.pct_ge20x if value else None),)
            yield row


def write_tsv(path, fields, rows):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def heat_color(value):
    if value is None:
        return "#e5e7eb"
    neutral = (250, 250, 247)
    endpoint = (100, 172, 215) if value < 1 else (239, 157, 95)
    weight = min(1, abs(1 - value))
    return "#%02x%02x%02x" % tuple(round(a + weight * (b - a)) for a, b in zip(neutral, endpoint))


def heatmap_svg(all_data):
    chromosomes = [c for c in CHROMOSOMES if c != "MT" or any(c in d for d in all_data.values())]
    # Reserve space for the actual sample IDs in the left-hand labels.
    left = max(100, 9 * max(len(sample) for sample in all_data) + 28)
    cell_w, cell_h, top = 54, 33, 110
    width = left + cell_w * len(chromosomes) + 20
    bottom = top + cell_h * len(all_data)
    height = bottom + 64
    methods = {v.measurement for data in all_data.values() for v in data.values()}
    method_text = {"bedcov_windows": "Sampled window depth", "whole_chromosome": "Whole-chromosome depth"}
    title = " and ".join(method_text[method] for method in sorted(methods)) or "Chromosome depth"
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
           f'viewBox="0 0 {width} {height}" role="img" aria-label="Chromosome coverage heatmap">',
           f'<title>{title} relative to each sample’s median autosomal depth</title>',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="sans-serif" font-size="13" fill="#142536">',
           f'<text x="12" y="30" font-size="23" font-weight="bold">{title}</text>',
           '<text x="12" y="57">Mean chromosome depth divided by the sample’s median depth across autosomes 1–22.</text>',
           f'<text x="12" y="{top-10}" font-weight="bold">Sample</text>']
    for j, chrom in enumerate(chromosomes):
        x = left + j * cell_w + cell_w // 2
        svg.append(f'<text x="{x}" y="{top-10}" text-anchor="middle" font-weight="bold">{chrom}</text>')
    for i, (sample, data) in enumerate(all_data.items()):
        auto_depth = baseline(data)
        y = top + i * cell_h
        label_y = y + (cell_h // 2) + 5
        svg.append(f'<text x="{left-9}" y="{label_y}" text-anchor="end">{escape(sample)}</text>')
        for j, chrom in enumerate(chromosomes):
            value = data.get(chrom)
            relative = ratio(value, auto_depth)
            tooltip = ("Contig absent" if value is None else
                     f"{value.depth:.3g}× mean depth, {value.breadth:.1%} of {value.measured_length:,} measured bases covered")
            label = NA if relative is None else ("&lt;0.01" if 0 < relative < 0.01 else f"{relative:.2f}")
            x = left + j * cell_w
            svg.append(f'<g><title>{tooltip}</title><rect x="{x}" y="{y}" width="{cell_w-1}" '
                       f'height="{cell_h-1}" fill="{heat_color(relative)}"/>'
                       f'<text x="{x+cell_w//2}" y="{label_y}" text-anchor="middle">{label}</text></g>')
    svg.append(f'<text x="12" y="{bottom+26}">Relative depth</text>')
    for j, (value, label) in enumerate(((0, "0.00"), (0.5, "0.50"), (1, "1.00"), (1.5, "1.50"),
                                        (2, "≥2.00"), (None, "unavailable"))):
        x = 115 + j * 82
        svg.append(f'<rect x="{x}" y="{bottom+12}" width="18" height="18" fill="{heat_color(value)}" '
                   f'stroke="#aab2ba"/><text x="{x+24}" y="{bottom+26}">{label}</text>')
    svg.append("</g></svg>")
    return "\n".join(svg)


def read_mosdepth_table(path, all_data):
    """Match a per-chromosome mosdepth summary to the report's A/C/G/T territory."""
    expected = {(sample, chrom): c for sample, data in all_data.items() for chrom, c in data.items()}
    if any(c.measurement != "whole_chromosome_acgt" for c in expected.values()):
        raise ValueError("A mosdepth table requires whole-chromosome A/C/G/T coverage")
    fields = {"sample", "chromosome", *MOSDEPTH_METRICS}
    rows = {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not fields.issubset(reader.fieldnames or ()):
            raise ValueError(f"{path}: missing required mosdepth columns")
        for row in reader:
            if any(row[k] is None for k in fields):
                raise ValueError(f"{path}:{reader.line_num}: incomplete mosdepth row")
            key = row["sample"], canonical(row["chromosome"])
            if key not in expected or key in rows:
                raise ValueError(f"{path}:{reader.line_num}: unexpected or duplicate mosdepth row {key}")
            record = expected[key]
            comparison = mosdepth_coverage(record.reference, record.length, row)
            if comparison.eligible_bases != record.eligible_bases:
                raise ValueError(f"{path}:{reader.line_num}: incompatible A/C/G/T base counts for {key}")
            rows[key] = row
    if rows.keys() != expected.keys():
        missing = sorted(expected.keys() - rows.keys())
        raise ValueError(f"{path}: missing mosdepth sample/chromosome rows: {missing}")
    return rows


def write_plot(args, all_data, checks, mosdepth_rows=None):
    matrix_samples = {s: d for s, d in all_data.items()
                      if any(v.windows is not None or v.eligible_bases is not None for v in d.values())}
    whole_samples = {s: d for s, d in all_data.items() if s not in matrix_samples}
    whole_svg = heatmap_svg(whole_samples) if whole_samples else None
    if matrix_samples:
        from window_depth_plot import coverage_table

        chromosomes = [c for c in CHROMOSOMES if c != "MT" or any(c in d for d in matrix_samples.values())]
        svg, window_html = coverage_table(matrix_samples, chromosomes)
        if mosdepth_rows is not None:
            from window_depth_plot import mosdepth_table

            window_html = mosdepth_table(mosdepth_rows, matrix_samples, chromosomes)
    else:
        svg, window_html = whole_svg, ""
    heatmap = getattr(args, "heatmap", None)
    if heatmap:
        Path(heatmap).write_text(svg + "\n", encoding="utf-8")
    with open(args.plot, "w", encoding="utf-8") as f:
        f.write("""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Chromosome coverage QC</title>
<style>body{font:16px system-ui,sans-serif;color:#142536;margin:2rem}section{overflow-x:auto}
table{border-collapse:collapse;margin-bottom:1.5rem;font-size:.87rem}th,td{padding:.4rem .45rem;border:1px solid #ccc}
th{text-align:left;background:#f3f5f7}
.depth-controls{display:flex;flex-wrap:wrap;align-items:end;gap:1rem;margin:1rem 0}
.depth-controls label{display:grid;gap:.3rem;font-weight:600}.depth-controls select,.depth-controls input{
font:inherit;padding:.3rem .5rem;border:1px solid #a1afb8;border-radius:4px;min-height:2.1rem;box-sizing:border-box}
#depth-min{width:8rem}#depth-count{padding-bottom:.4rem;font-variant-numeric:tabular-nums}
#depth-table{font-variant-numeric:tabular-nums;color:#142536}
#depth-table caption{text-align:left;font-weight:600;padding:.6rem 0}
#depth-table td{padding:0;text-align:center;min-width:5rem}
#depth-table td span:not([hidden]){display:block;padding:.24rem .75rem;font-weight:600}
#depth-table .uncovered{display:block;padding:.2rem .5rem;font-size:.76rem;white-space:nowrap}
#depth-table th[scope=row]{position:sticky;left:0}
#depth-table th[scope=col]{white-space:nowrap}
.block{background:#fdd8d6}.review{background:#ffefc6}p{max-width:85ch}</style>
<h1>Chromosome coverage QC</h1>""")
        blockers = [row for row in checks if row["status"] in BLOCKING]
        if blockers:
            f.write(f"<p><strong>Post-alignment parental check blocked.</strong> {len(blockers)} parental "
                    "check(s) failed. Review the highlighted families below.</p>")
        else:
            reviews = sum(row["status"] != "MATCH" for row in checks)
            f.write(f"<p><strong>No blocking post-alignment parental discrepancies.</strong> {reviews} record(s) flagged for review.</p>")
        f.write("<p>")
        if getattr(args, "mosdepth_table", None):
            links = [(args.mosdepth_table, "Mosdepth chromosome table (TSV)"),
                     (args.chromosomes, "Read-depth QC (TSV)"), (args.sex_checks, "Sex checks TSV")]
            if heatmap:
                links.append((heatmap, "Read-depth QC median (SVG)"))
        else:
            links = [(args.chromosomes, "Chromosome coverage TSV"), (args.sex_checks, "Sex checks TSV")]
            if heatmap:
                links.append((heatmap, "Download coverage table (SVG)" if matrix_samples else "Download heatmap (SVG)"))
        for path, label in links:
            relative_path = quote(os.path.relpath(path, Path(args.plot).parent))
            f.write(f'<a href="{relative_path}">{label}</a> &nbsp; ')
        f.write("</p>")
        f.write(window_html)
        if mosdepth_rows is not None and not getattr(args, "mosdepth_table", None):
            f.write("<h2>Mosdepth measurement and files</h2><p>Mosdepth measures depth on A/C/G/T "
                    "intervals using MAPQ ≥20, excluded flags 0xF04 and mate-overlap correction. "
                    "The chromosome mean uses the native sum of depths divided by eligible bases. "
                    "The depth distribution supplies the median, mode and coverage percentages.</p>"
                    "<p>Each sample’s <code>mosdepth/</code> output includes a chromosome summary, "
                    "cumulative depth distributions for whole contigs and A/C/G/T intervals, and "
                    "an indexed BED of mean depth per interval.</p>")
        f.write("<h2>Sex matches PED</h2><p>Observed X/Y coverage is compared with the sex recorded "
                "in the PED file. When a parent's sex code is missing, the parental role supplies the "
                "expected sex.</p><section><table><thead><tr>")
        display = {"family": "Family", "sample": "Sample", "role": "Role", "expected_pattern": "Expected",
                   "expectation_source": "Source", "autosomal_median_depth": "Autosomal depth (×)",
                   "x_to_autosomes": "X/A", "y_to_autosomes": "Y/A", "coverage_pattern": "Observed",
                   "status": "Sex matches PED", "reason": "Reason"}
        f.write("".join(f"<th>{v}</th>" for v in display.values()) + "</tr></thead><tbody>")
        for row in sorted(checks, key=lambda r: (r["status"] not in BLOCKING, r["status"] == "MATCH")):
            status = row["status"]
            style = "block" if status in BLOCKING else ("review" if status != "MATCH" else "")
            f.write(f'<tr class="{style}">' + "".join(f"<td>{escape(row[k])}</td>" for k in display) + "</tr>")
        f.write("</tbody></table></section><p>Parental mismatches and conflicting parental PED records stop "
                "variant calling. Indeterminate results and child discrepancies are reported for review.</p>")
        f.write(f"<p>Screening requires all 22 autosomes, X and Y, median autosomal depth ≥{MIN_AUTOSOMAL_DEPTH:g}×, "
                f"median autosomal breadth ≥{MIN_AUTOSOMAL_BREADTH:.0%} and X breadth ≥{MIN_X_BREADTH:.0%}. "
                f"XX-like requires X/A {XX_X[0]:g}–{XX_X[1]:g} and Y/A ≤{XX_Y_MAX:g}. "
                f"XY-like requires X/A {XY_X[0]:g}–{XY_X[1]:g}, Y/A {XY_Y[0]:g}–{XY_Y[1]:g} "
                f"and Y breadth ≥{MIN_XY_Y_BREADTH:.0%}.</p>")
        if whole_svg:
            f.write(f"<h2>Whole-chromosome depth</h2><section>{whole_svg}</section>")
        f.write("</html>\n")


def report(args):
    if len(args.samples) != len(args.coverage) or len(set(args.samples)) != len(args.samples):
        raise ValueError("Supply exactly one coverage file per unique sample")
    all_data = {s: read_coverage(p) for s, p in zip(args.samples, args.coverage)}
    mosdepth_path = getattr(args, "mosdepth_table", None)
    mosdepth_rows = read_mosdepth_table(mosdepth_path, all_data) if mosdepth_path else None
    members = read_members(args.ped)
    member_ids = {m[1] for m in members}
    missing = sorted(member_ids - all_data.keys())
    if missing:
        raise ValueError("Missing coverage input for pedigree samples: " + ", ".join(missing))
    members.extend((NA, s, "unassigned", "0") for s in all_data if s not in member_ids)
    checks = [check_member(m, all_data[m[1]]) for m in members]
    native = all(isinstance(c, MosdepthCoverage) for data in all_data.values() for c in data.values())
    if native:
        mosdepth_rows = {(sample, chrom): c.table_metrics()
                         for sample, data in all_data.items() for chrom, c in data.items()}
    fields = (*CHROM_FIELDS, "pct_ge20x") if native else CHROM_FIELDS
    write_tsv(args.chromosomes, fields, chromosome_rows(all_data, include_ge20=native))
    write_tsv(args.sex_checks, CHECK_FIELDS, ([r[k] for k in CHECK_FIELDS] for r in checks))
    write_plot(args, all_data, checks, mosdepth_rows)


def gate(args):
    marker = Path(args.output)
    if marker.exists():
        marker.unlink()
    with open(args.sex_checks, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not set(CHECK_FIELDS).issubset(reader.fieldnames or ()):
            raise ValueError("Incomplete sex checks table")
        checks = list(reader)
    if not checks or any(r["status"] not in BLOCKING | NONBLOCKING for r in checks):
        raise ValueError("Empty sex checks table or unrecognized status")
    blocked, reviews = [], []
    for row in checks:
        detail = "{family}/{sample} ({role}): {status}: {reason}".format(**row)
        if row["status"] in BLOCKING:
            blocked.append(detail)
        elif row["status"] != "MATCH":
            reviews.append(detail)
    if reviews:
        print("Review recommended:\n" + "\n".join(reviews), file=sys.stderr)
    if blocked:
        raise ValueError("Variant calling blocked. " + "; ".join(blocked) + f". See {args.sex_checks}")
    marker.write_text(f"No blocking parental discrepancies. {len(reviews)} record(s) require review.\n"
                      + "".join(item + "\n" for item in reviews))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    rep = sub.add_parser("report")
    for arg in ("samples", "coverage", "ped"):
        rep.add_argument("--" + arg, nargs="+", required=True)
    for arg in ("chromosomes", "sex-checks", "plot"):
        rep.add_argument("--" + arg, required=True)
    rep.add_argument("--heatmap", help="Write a standalone SVG heatmap")
    rep.add_argument("--mosdepth-table", help="Display precomputed whole-chromosome A/C/G/T mosdepth statistics")
    check = sub.add_parser("gate")
    check.add_argument("--sex-checks", required=True)
    check.add_argument("--output", required=True)
    args = parser.parse_args()
    try:
        (report if args.command == "report" else gate)(args)
    except (ValueError, OSError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
