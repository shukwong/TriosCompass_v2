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
                "median_depth", "mode_depth")
CHECK_FIELDS = ("family", "sample", "role", "ped_sex", "expected_pattern", "expectation_source",
                "autosomal_median_depth", "x_to_autosomes", "y_to_autosomes",
                "coverage_pattern", "status", "reason")
BLOCKING = {"PARENT_MISMATCH", "PARENT_PED_CONFLICT"}
NONBLOCKING = {"MATCH", "REVIEW", "CHILD_MISMATCH", "NO_EXPECTATION"}


@dataclass(frozen=True)
class WindowDepth:
    start: int
    end: int
    mean_depth: float
    median_depth: Optional[float]
    mode_depth: Optional[int]


@dataclass(frozen=True)
class Coverage:
    reference: str
    length: int
    reads: Optional[int]
    bases: int
    depth: float
    measured_bases: Optional[int] = None
    windows: Optional[int] = None
    window_depths: Tuple[WindowDepth, ...] = ()
    median_depth: Optional[float] = None
    mode_depth: Optional[int] = None

    @property
    def breadth(self):
        return self.bases / self.measured_length

    @property
    def measured_length(self):
        return self.length if self.measured_bases is None else self.measured_bases

    @property
    def measurement(self):
        return "whole_chromosome" if self.windows is None else "bedcov_windows"


def canonical(reference):
    chrom = reference[3:] if reference.startswith("chr") else reference
    return "MT" if chrom == "M" else chrom


WINDOW_FIELDS = ("reference_contig", "start0", "end0", "length_bp", "sum_depth", "covered_bases")
WINDOW_DEPTH_FIELDS = (*WINDOW_FIELDS, "median_depth", "mode_depth")
WINDOW_HIST_FIELDS = (*WINDOW_DEPTH_FIELDS, "depth_histogram")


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

    def coverage(self):
        median_depth = mode_depth = None
        if self.counts:
            median_depth, mode_depth = depth_statistics(self.counts)
        elif len(self.window_depths) == 1:
            window = self.window_depths[0]
            median_depth, mode_depth = window.median_depth, window.mode_depth
        return Coverage(self.reference, self.length, None, self.covered, self.depth_sum / self.measured,
                        self.measured, len(self.window_depths), tuple(self.window_depths), median_depth, mode_depth)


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


def read_coverage(path):
    result = {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if tuple(reader.fieldnames or ()) in (WINDOW_FIELDS, WINDOW_DEPTH_FIELDS, WINDOW_HIST_FIELDS):
            return read_windows(path, reader)
        required = {"#rname", "startpos", "endpos", "numreads", "covbases", "meandepth"}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError(f"{path}: expected a samtools coverage or bedcov window table")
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
    if all(chrom in data for chrom in AUTOSOMES):
        return median(data[chrom].depth for chrom in AUTOSOMES)
    return None


def ratio(value, auto_depth):
    return value.depth / auto_depth if value is not None and auto_depth else None


def infer_pattern(data, auto_depth, x, y):
    missing = [chrom for chrom in NUCLEAR if chrom not in data]
    if missing:
        return "indeterminate", "Missing reference contigs: " + ", ".join(missing)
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


def chromosome_rows(all_data):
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
                          fmt(100 * value.breadth), fmt(value.depth))
            yield (sample, chrom, *fields, fmt(auto_depth), fmt(ratio(value, auto_depth)),
                   NA if value is None else value.measurement,
                   NA if value is None else value.measured_length,
                   NA if value is None or value.windows is None else value.windows,
                   fmt(value.median_depth if value else None), fmt(value.mode_depth if value else None))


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


def write_plot(args, all_data, checks):
    window_samples = {s: d for s, d in all_data.items() if any(v.window_depths for v in d.values())}
    whole_samples = {s: d for s, d in all_data.items() if s not in window_samples}
    whole_svg = heatmap_svg(whole_samples) if whole_samples else None
    if window_samples:
        from window_depth_plot import coverage_table

        chromosomes = [c for c in CHROMOSOMES if c != "MT" or any(c in d for d in window_samples.values())]
        svg, window_html = coverage_table(window_samples, chromosomes)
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
#depth-table td span:not([hidden]){display:block;padding:.4rem .75rem}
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
        links = [(args.chromosomes, "Chromosome coverage TSV"), (args.sex_checks, "Sex checks TSV")]
        if heatmap:
            links.append((heatmap, "Download coverage table (SVG)" if window_samples else "Download heatmap (SVG)"))
        for path, label in links:
            relative_path = quote(os.path.relpath(path, Path(args.plot).parent))
            f.write(f'<a href="{relative_path}">{label}</a> &nbsp; ')
        f.write("</p>")
        f.write(window_html)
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
    members = read_members(args.ped)
    member_ids = {m[1] for m in members}
    missing = sorted(member_ids - all_data.keys())
    if missing:
        raise ValueError("Missing coverage input for pedigree samples: " + ", ".join(missing))
    members.extend((NA, s, "unassigned", "0") for s in all_data if s not in member_ids)
    checks = [check_member(m, all_data[m[1]]) for m in members]
    write_tsv(args.chromosomes, CHROM_FIELDS, chromosome_rows(all_data))
    write_tsv(args.sex_checks, CHECK_FIELDS, ([r[k] for k in CHECK_FIELDS] for r in checks))
    write_plot(args, all_data, checks)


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
