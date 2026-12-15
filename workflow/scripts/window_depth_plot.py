"""Render the offline sample-by-chromosome coverage table and its SVG download."""
# Biowulf development instructions are in AGENTS.md at the repository root.

from html import escape


def depth_color(value):
    if value is None:
        return "#e9edef"
    # A shared absolute scale lets the reader compare both statistics across samples.
    weight = min(value / 120, 1)
    light, dark = (242, 248, 250), (79, 163, 172)
    return "#%02x%02x%02x" % tuple(round(a + weight * (b - a)) for a, b in zip(light, dark))


def label(value):
    return "NA" if value is None else format(value, ".8g")


def percent_label(percent):
    if percent is None:
        return "NA"
    if 0 < percent < 0.01:
        return "<0.01%"
    if 99.99 < percent < 100:
        return ">99.99%"
    return f"{percent:.2f}".rstrip("0").rstrip(".") + "%"


def coverage_table(samples, chromosomes):
    """Return a static SVG and an interactive HTML table with matching cells."""
    records = [c for data in samples.values() for c in data.values()]
    has_stats = any(c.eligible_bases is not None or c.median_depth is not None for c in records)
    has_legacy = any(c.eligible_bases is None for c in records)
    has_acgt = any(c.eligible_bases is not None for c in records)
    mixed_territory = has_acgt and has_legacy
    metrics = ("median", "mode") if has_stats else ("mean",)
    default = metrics[0]
    samples_escaped = [escape(sample) for sample in samples]
    html_rows = []
    left, top, row_height = 112, 90, 41
    cell_width = 166 if mixed_territory else 116
    widths = [max(cell_width, 10 * len(sample) + 24) for sample in samples]
    territory = "A/C/G/T bases" if has_acgt else "all measured bases"
    subtitle = f"Uncovered = percentage of {territory} at 0×."
    if mixed_territory:
        subtitle = "Uncovered uses A/C/G/T bases. Legacy cells use all bases."
    width = max(356, left + sum(widths) + 12)
    height = top + len(chromosomes) * row_height + 14
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
           f'viewBox="0 0 {width} {height}" role="img" aria-label="Chromosome coverage table">',
           f'<title>{default.title()} chromosome depth (×)</title>',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="sans-serif" font-size="13" fill="#142536">',
           f'<text x="12" y="29" font-size="21" font-weight="bold">{default.title()} chromosome depth (×)</text>',
           f'<text x="12" y="50" font-size="12">{subtitle}</text>',
           f'<text x="12" y="{top-12}" font-weight="bold">Chromosome</text>']
    x = left
    for sample, w in zip(samples_escaped, widths):
        svg.append(f'<text x="{x+w/2}" y="{top-12}" text-anchor="middle" font-weight="bold">{sample}</text>')
        x += w

    for i, chrom in enumerate(chromosomes):
        chrom_label = escape(chrom)
        y = top + i * row_height
        svg.append(f'<text x="12" y="{y+19}" font-weight="bold">{chrom_label}</text>')
        html_rows.append(f'<tr><th scope="row">{chrom_label}</th>')
        x = left
        for data, w in zip(samples.values(), widths):
            c = data.get(chrom)
            depths = {} if c is None else {"mean": c.depth, "median": c.median_depth, "mode": c.mode_depth}
            depth = depths.get(default)
            color = depth_color(depth)
            percent = c.uncovered_percent if c is not None else None
            title = "Contig absent"
            if c is not None:
                if c.eligible_bases is None:
                    title = f"{c.bases:,} covered out of {c.measured_length:,} measured bases (all bases)"
                else:
                    title = f"{c.bases:,} covered out of {c.eligible_bases:,} A/C/G/T bases"
            uncovered = f"{percent_label(percent)} uncovered"
            if mixed_territory and c is not None and c.eligible_bases is None:
                uncovered += " (all bases)"
            uncovered = escape(uncovered)
            attrs, values = [], []
            if percent is not None:
                attrs.append(f'data-uncovered-percent="{percent}"')
            for metric in metrics:
                v = depths.get(metric)
                if v is not None:
                    attrs.append(f'data-{metric}="{v}"')
                hidden = '' if metric == default else ' hidden'
                values.append(f'<span data-stat="{metric}" style="background-color:{depth_color(v)}"{hidden}>'
                              f'{label(v)}</span>')
            html_rows.append(f'<td {" ".join(attrs)} title="{title}">{"".join(values)}'
                             f'<small class="uncovered">{uncovered}</small></td>')
            svg.append(f'<g><title>{title}</title><rect x="{x}" y="{y}" width="{w-1}" height="{row_height-1}" '
                       f'fill="{color}"/><text x="{x+w/2}" y="{y+17}" text-anchor="middle">{label(depth)}</text>'
                       f'<text x="{x+w/2}" y="{y+32}" font-size="11" text-anchor="middle">{uncovered}</text></g>')
            x += w
        html_rows.append('</tr>')
    svg.append('</g></svg>')
    options = "".join(f'<option value="{m}">{m.title()}</option>' for m in metrics)
    heading = "".join(f'<th scope="col">{s}</th>' for s in samples_escaped)
    regions = {"sampled windows" if c.windows is not None else "whole chromosomes" for c in records}
    measured_region = " or ".join(sorted(regions))
    explanation = (f"Each cell summarizes per-base read depth across {measured_region}. "
                   "Uncovered is the percentage of bases at 0×. ")
    if has_acgt:
        explanation += "Depth and percent uncovered use reference A/C/G/T bases. "
    if has_legacy:
        explanation += "Legacy measurements include all reference bases. "
    if has_stats:
        explanation += "Uncovered bases count as 0× in the median and mode. Tied modes use the lowest depth."
    else:
        explanation += "These archived window totals provide mean depth only."
    html = f"""
<h2>Coverage by chromosome</h2>
<p>{explanation}</p>
<div class="depth-controls">
<label>Depth statistic <select id="depth-statistic">{options}</select></label>
<label>Minimum depth (×) <input id="depth-min" type="number" min="0" step="any" value="0"></label>
<output id="depth-count" aria-live="polite"></output>
</div>
<section><table id="depth-table">
<caption><span id="depth-caption">{default.title()}</span> depth (×) and percent uncovered</caption>
<thead><tr><th scope="col">Chromosome</th>{heading}</tr></thead>
<tbody>{"".join(html_rows)}</tbody></table></section>
"""
    return "\n".join(svg), html + INTERACTION


INTERACTION = """
<script>
(() => {
  const statistic = document.getElementById("depth-statistic");
  const minimum = document.getElementById("depth-min");
  const count = document.getElementById("depth-count");
  const cells = document.querySelectorAll("#depth-table td");

  function update() {
    if (!minimum.validity.valid) {
      count.textContent = "Enter a minimum depth of 0 or greater.";
      return;
    }
    const metric = statistic.value;
    const cutoff = minimum.valueAsNumber || 0;
    let shown = 0;
    let measured = 0;
    for (const cell of cells) {
      const raw = cell.dataset[metric];
      const below = raw !== undefined && Number(raw) < cutoff;
      for (const value of cell.querySelectorAll("[data-stat]")) {
        value.hidden = value.dataset.stat !== metric || below;
      }
      if (raw !== undefined) {
        measured++;
        if (!below) shown++;
      }
    }
    document.getElementById("depth-caption").textContent = statistic.selectedOptions[0].text;
    count.textContent = shown + " of " + measured + " depth values shown";
  }

  statistic.addEventListener("change", update);
  minimum.addEventListener("input", update);
  update();
})();
</script>
"""


def _mosdepth_rows(rows, samples, chromosomes, fields):
    parts = []
    for chrom in chromosomes:
        parts.append(f'<tr><th scope="row">{escape(chrom)}</th>')
        for sample in samples:
            values = rows.get((sample, chrom), {})
            for field in fields:
                raw = values.get(field, "NA")
                if raw == "NA":
                    parts.append("<td>NA</td>")
                    continue
                value = float(raw)
                if field.startswith("acgt_pct_"):
                    parts.append(f'<td data-percent="{escape(raw)}" title="{escape(raw)}%">'
                                 f'{escape(percent_label(value))}</td>')
                else:
                    text = label(value)
                    if field == "acgt_mean_x":
                        text = "<0.01" if 0 < value < 0.01 else f"{value:.2f}".rstrip("0").rstrip(".")
                    parts.append(f'<td data-depth="{escape(raw)}"><span title="{escape(raw)}×">'
                                 f'{escape(text)}</span><span class="below-cutoff" hidden>Below cutoff</span></td>')
        parts.append("</tr>")
    return "".join(parts)


def mosdepth_table(rows, samples, chromosomes):
    """Show the whole-chromosome median first, then the accompanying QC metrics."""
    samples, chromosomes = tuple(samples), tuple(chromosomes)
    metrics = {
        "acgt_mean_x": "Mean (×)",
        "acgt_positive_mode_x": "Mode",
        "acgt_pct_uncovered": "Uncovered (%)",
    }
    if any("acgt_pct_ge20x" in row for row in rows.values()):
        metrics["acgt_pct_ge20x"] = "≥20× (%)"
    width = len(metrics)
    sample_heads = "".join(f'<th scope="col">{escape(sample)}</th>' for sample in samples)
    sample_groups = "".join(f'<th scope="colgroup" colspan="{width}">{escape(sample)}</th>' for sample in samples)
    metric_heads = []
    for field, heading in metrics.items():
        if field == "acgt_positive_mode_x":
            metric_heads.append('<th scope="col" aria-describedby="mosdepth-mode-note">Mode'
                                '<sup><a href="#mosdepth-mode-note" aria-label="Read footnote 1 about mode">1</a></sup></th>')
        else:
            metric_heads.append(f'<th scope="col">{heading}</th>')
    median_rows = _mosdepth_rows(rows, samples, chromosomes, ("acgt_median_x",))
    other_rows = _mosdepth_rows(rows, samples, chromosomes, metrics)
    return f"""<section id="mosdepth-coverage" aria-labelledby="mosdepth-heading">
<style>
#mosdepth-coverage table{{border-collapse:collapse;font-variant-numeric:tabular-nums}}
#mosdepth-coverage caption{{text-align:left;font-size:1.1rem;font-weight:600;padding:.6rem 0}}
#mosdepth-coverage th,#mosdepth-coverage td{{padding:.4rem .55rem;border:1px solid #ccd5da}}
#mosdepth-coverage thead th{{background:#edf2f5;text-align:center}}
#mosdepth-coverage tbody th{{position:sticky;left:0;background:#f6f8fa;text-align:left}}
#mosdepth-coverage td{{text-align:right;white-space:nowrap}}
#mosdepth-table colgroup,#mosdepth-table th[scope=colgroup]{{border-left:2px solid #91a3ad}}
#mosdepth-coverage .below-cutoff{{color:#4c5a62;font-size:.85em}}
#mosdepth-coverage .mosdepth-scroll{{overflow:auto;max-width:100%}}
#mosdepth-min{{width:7em}}
</style>
<h2 id="mosdepth-heading">Whole-chromosome coverage (mosdepth)</h2>
<p>Mean and median include every reference A/C/G/T position, including bases at 0×.</p>
<div id="mosdepth-controls" hidden>
<label>Minimum depth (×) <input id="mosdepth-min" type="number" min="0" step="any" value="0"></label>
<output id="mosdepth-count" aria-live="polite"></output>
</div>
<div class="mosdepth-scroll"><table id="mosdepth-median-table">
<caption>Median depth (×)</caption>
<thead><tr><th scope="col">Chromosome</th>{sample_heads}</tr></thead>
<tbody>{median_rows}</tbody></table></div>
<div class="mosdepth-scroll"><table id="mosdepth-table" aria-describedby="mosdepth-mode-note">
<caption>Other coverage metrics</caption>
<colgroup span="1"></colgroup>{f'<colgroup span="{width}"></colgroup>' * len(samples)}
<thead><tr><th scope="col" rowspan="2">Chromosome</th>{sample_groups}</tr>
<tr>{''.join(metric_heads) * len(samples)}</tr></thead>
<tbody>{other_rows}</tbody></table></div>
<p id="mosdepth-mode-note" role="doc-footnote"><sup>1</sup> <strong>Mode</strong> is the most frequent depth above 0×, in reads per base.
Ties use the lowest depth. Mode is NA when all eligible bases are uncovered.
Uncovered is the percentage of A/C/G/T bases at 0×. NA also marks missing data or a chromosome with no A/C/G/T bases.</p>
{MOSDEPTH_FILTER}</section>"""


MOSDEPTH_FILTER = """
<script>
(() => {
  const minimum = document.getElementById("mosdepth-min");
  const count = document.getElementById("mosdepth-count");
  const depths = document.querySelectorAll("#mosdepth-coverage td[data-depth]");
  function update() {
    if (!minimum.validity.valid) {
      count.textContent = "Enter a minimum depth of 0 or greater.";
      return;
    }
    const cutoff = minimum.valueAsNumber || 0;
    let shown = 0;
    for (const cell of depths) {
      const below = Number(cell.dataset.depth) < cutoff;
      cell.firstElementChild.hidden = below;
      cell.lastElementChild.hidden = !below;
      if (!below) shown++;
    }
    count.textContent = shown + " of " + depths.length + " depth values shown";
  }
  document.getElementById("mosdepth-controls").hidden = false;
  minimum.addEventListener("input", update);
  update();
})();
</script>"""
