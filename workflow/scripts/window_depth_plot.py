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


def coverage_table(samples, chromosomes):
    """Return a static SVG and an interactive HTML table with matching cells."""
    has_stats = any(c.median_depth is not None for data in samples.values() for c in data.values())
    metrics = ("median", "mode") if has_stats else ("mean",)
    default = metrics[0]
    samples_escaped = [escape(sample) for sample in samples]
    html_rows = []
    left, top, row_height = 112, 84, 28
    widths = [max(90, 10 * len(sample) + 24) for sample in samples]
    width = max(356, left + sum(widths) + 12)
    height = top + len(chromosomes) * row_height + 14
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
           f'viewBox="0 0 {width} {height}" role="img" aria-label="Chromosome coverage table">',
           f'<title>{default.title()} chromosome depth (×)</title>',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="sans-serif" font-size="13" fill="#142536">',
           f'<text x="12" y="29" font-size="21" font-weight="bold">{default.title()} chromosome depth (×)</text>',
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
            title = ("Contig absent" if c is None else
                     f"{c.measured_length:,} measured bases · {c.breadth:.1%} covered")
            attrs, values = [], []
            for metric in metrics:
                v = depths.get(metric)
                if v is not None:
                    attrs.append(f'data-{metric}="{v}"')
                hidden = '' if metric == default else ' hidden'
                values.append(f'<span data-stat="{metric}" style="background-color:{depth_color(v)}"{hidden}>'
                              f'{label(v)}</span>')
            html_rows.append(f'<td {" ".join(attrs)} title="{title}">{"".join(values)}</td>')
            svg.append(f'<g><title>{title}</title><rect x="{x}" y="{y}" width="{w-1}" height="{row_height-1}" '
                       f'fill="{color}"/><text x="{x+w/2}" y="{y+19}" text-anchor="middle">{label(depth)}</text></g>')
            x += w
        html_rows.append('</tr>')
    svg.append('</g></svg>')
    options = "".join(f'<option value="{m}">{m.title()}</option>' for m in metrics)
    heading = "".join(f'<th scope="col">{s}</th>' for s in samples_escaped)
    explanation = ("Each cell pools per-base read depths across the sampled windows on that chromosome, "
                   "including uncovered bases at 0×. Tied modes use the lowest depth." if has_stats else
                   "These archived window totals provide mean depth only. Recollect the sampled depths "
                   "to calculate chromosome medians and modes.")
    if has_stats and any(c.median_depth is None for data in samples.values() for c in data.values()):
        explanation += " NA marks an absent contig or a chromosome without pooled depth statistics."
    html = f"""
<h2>Coverage by chromosome</h2>
<p>{explanation}</p>
<div class="depth-controls">
<label>Depth statistic <select id="depth-statistic">{options}</select></label>
<label>Minimum depth (×) <input id="depth-min" type="number" min="0" step="any" value="0"></label>
<output id="depth-count" aria-live="polite"></output>
</div>
<section><table id="depth-table">
<caption><span id="depth-caption">{default.title()}</span> depth (×)</caption>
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
      for (const value of cell.children) {
        value.hidden = value.dataset.stat !== metric || below;
      }
      if (raw !== undefined) {
        measured++;
        if (!below) shown++;
      }
    }
    document.getElementById("depth-caption").textContent = statistic.selectedOptions[0].text;
    count.textContent = shown + " of " + measured + " measured cells shown";
  }

  statistic.addEventListener("change", update);
  minimum.addEventListener("input", update);
  update();
})();
</script>
"""
