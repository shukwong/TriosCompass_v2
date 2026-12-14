"""Offline chromosome-by-position plots of absolute depth in sampled windows."""
# Biowulf development instructions are in AGENTS.md at the repository root.

from html import escape
from math import floor, log10

# Fixed anchors keep depth colors comparable across samples, statistics and filters.
DEPTH_SCALE = (
    (0, "#dce7ec"), (10, "#acdfe0"), (30, "#68bdc2"), (60, "#258d9c"),
    (90, "#235983"), (120, "#50245f"),
)
LEFT, RIGHT, TOP, ROW = 64, 1016, 96, 23
WIDTH = RIGHT + 24


def depth_color(depth):
    for (low, first), (high, last) in zip(DEPTH_SCALE, DEPTH_SCALE[1:]):
        if depth <= high:
            fraction = (depth - low) / (high - low)
            rgb = []
            for i in (1, 3, 5):
                a, b = int(first[i:i+2], 16), int(last[i:i+2], 16)
                rgb.append(round(a + fraction * (b - a)))
            return "#%02x%02x%02x" % tuple(rgb)
    return DEPTH_SCALE[-1][1]


def axis_ticks(start, end):
    """About five readable ticks, including when the reference is very short."""
    target = max(1, (end - start) / 5)
    power = 10 ** floor(log10(target))
    step = next(n for n in (1, 2, 5, 10) if n * power >= target) * power
    return range(((start + step - 1) // step) * step, end + 1, step)


def sample_panel(sample, data, chromosomes, extent, gradient_id, height):
    """Return an independently viewable SVG panel and its default statistic."""
    start, end = extent

    def xpos(position):
        return LEFT + (RIGHT - LEFT) * (position - start) / (end - start)

    bottom = TOP + ROW * (len(chromosomes) - 1)
    unit, divisor = ("Mb", 1_000_000) if end >= 1_000_000 else (
        ("kb", 1_000) if end >= 1_000 else ("bp", 1))
    has_medians = next(w for c in data.values() for w in c.window_depths).median_depth is not None
    metric = "median" if has_medians else "mean"
    sample_text = escape(sample)
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{height}" '
        f'viewBox="0 0 {WIDTH} {height}" role="img" aria-label="{sample_text} sampled window depth">',
        f'<title>{sample_text} — absolute depth by chromosome and genomic position</title>',
        '<rect width="100%" height="100%" fill="white"/>',
        '<g font-family="system-ui,sans-serif" font-size="12" fill="#193342">',
        f'<text x="12" y="25" font-size="19" font-weight="bold">{sample_text} · '
        f'<tspan class="depth-metric">{metric.title()}</tspan> window depth</text>',
        '<text x="12" y="53" font-weight="bold">Depth (×)</text>',
    ]
    ceiling = DEPTH_SCALE[-1][0]
    parts.append(f'<defs><linearGradient id="{gradient_id}">')
    for anchor, color in DEPTH_SCALE:
        parts.append(f'<stop offset="{anchor / ceiling:.4f}" stop-color="{color}"/>')
    parts.append(f'</linearGradient></defs><rect x="90" y="41" width="360" height="10" '
                 f'fill="url(#{gradient_id})"/>')
    for anchor, _ in DEPTH_SCALE:
        x = 90 + 360 * anchor / ceiling
        label = f"≥{anchor}" if anchor == ceiling else str(anchor)
        parts.append(f'<text x="{x:g}" y="66" text-anchor="middle">{label}</text>')
    for tick in axis_ticks(start, end):
        x = xpos(tick)
        parts.append(f'<path d="M{x:.2f},72 V{bottom+10}" stroke="#e2e9ed"/>'
                     f'<text x="{x:.2f}" y="{bottom+30}" text-anchor="middle">{tick/divisor:g}</text>')
    parts.append(f'<text x="{(LEFT+RIGHT)//2}" y="{height-9}" text-anchor="middle">'
                 f'Position on chromosome ({unit})</text>')
    for i, chrom in enumerate(chromosomes):
        y = TOP + i * ROW
        parts.append(f'<text x="{LEFT-12}" y="{y+4}" text-anchor="end" font-weight="bold">{chrom}</text>')
        value = data.get(chrom)
        if value is None:
            parts.append(f'<text x="{LEFT+4}" y="{y+4}" fill="#657581">Contig absent</text>')
            continue
        parts.append(f'<path d="M{LEFT},{y} H{xpos(min(value.length, end)):.2f}" stroke="#bbc9cf"/>')
        for window in value.window_depths:
            point_x = xpos((window.start + window.end) / 2)
            locus = f'{escape(value.reference)}:{window.start+1:,}–{window.end:,}'
            if has_medians:
                depth = window.median_depth
                stats = (f'data-median="{depth}" data-mode="{window.mode_depth}" '
                         f'data-mode-color="{depth_color(window.mode_depth)}"')
                details = f'median {depth:.12g}×, mode {window.mode_depth}×'
            else:
                depth = window.mean_depth
                stats = f'data-mean="{depth}"'
                details = f'mean {depth:.6g}×'
            parts.append(f'<circle class="window" cx="{point_x:.2f}" cy="{y}" r="4" '
                         f'fill="{depth_color(depth)}" stroke="#294654" stroke-width=".45" {stats}>'
                         f'<title>{locus} · {details}</title></circle>')
    parts.append('</g></svg>')
    return "\n".join(parts), metric


def stacked_svg(panels, height):
    """Lay out every sample for the printable SVG download."""
    content = []
    for i, (_, svg, _) in enumerate(panels):
        content.append(f'<g transform="translate(0 {i * height})">{svg}</g>')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{height * len(panels)}" '
            f'viewBox="0 0 {WIDTH} {height * len(panels)}" role="img">'
            '<title>Sampled window depth by chromosome</title>\n' + "\n".join(content) + '\n</svg>')


def window_figure(samples, chromosomes, extent=None):
    """Build the static download and interactive HTML from the same measurements."""
    if extent is None:
        extent = (0, max(c.length for data in samples.values() for c in data.values()))
    height = TOP + ROW * (len(chromosomes) - 1) + 64
    panels = [(sample, *sample_panel(sample, data, chromosomes, extent, f"depth-scale-{i}", height))
              for i, (sample, data) in enumerate(samples.items())]
    static = stacked_svg(panels, height)
    sample_options = "".join(f'<option value="{i}">{escape(name)}</option>'
                             for i, (name, _, _) in enumerate(panels))
    controls = f"""
<h2>Sampled window depth</h2>
<p>Each dot marks the midpoint of one measured window. Hover over a dot for its interval and depth.
The line marks the reference span shown. Uncovered bases count as 0×. When modes tie, the lowest depth is shown.</p>
<div class="depth-controls">
<label>Sample <select id="depth-sample">{sample_options}</select></label>
<label>Window statistic <select id="depth-statistic">
<option value="median">Median</option><option value="mode">Mode</option>
<option value="mean">Mean</option></select></label>
<label>Minimum depth (×) <input id="depth-min" type="number" min="0" step="any" value="0"></label>
<output id="depth-count" aria-live="polite"></output>
</div>
<noscript><p>Enable JavaScript to switch samples or filter windows. The SVG download includes all samples.</p></noscript>
"""
    if any(metric == "mean" for _, _, metric in panels):
        controls += "<p>Samples collected with the older window table provide mean depth only.</p>\n"
    figures = "".join(f'<div class="depth-panel" data-default="{metric}"{"" if i == 0 else " hidden"}>{svg}</div>'
                      for i, (_, svg, metric) in enumerate(panels))
    return static, controls + figures + INTERACTION


INTERACTION = """
<script>
(() => {
  const sample = document.getElementById("depth-sample");
  const statistic = document.getElementById("depth-statistic");
  const minimum = document.getElementById("depth-min");
  const count = document.getElementById("depth-count");
  const panels = Array.from(document.querySelectorAll(".depth-panel"));

  function updateDepth() {
    const panel = panels[sample.selectedIndex];
    const legacy = panel.dataset.default === "mean";
    for (const option of statistic.options) {
      option.disabled = option.hidden = (option.value === "mean") !== legacy;
    }
    if (statistic.selectedOptions[0].disabled) statistic.value = panel.dataset.default;
    panels.forEach(other => { other.hidden = other !== panel; });

    const metric = statistic.value;
    const cutoff = minimum.valueAsNumber;
    if (!minimum.validity.valid) {
      count.textContent = "Enter a minimum depth of 0 or greater.";
      return;
    }
    const windows = panel.querySelectorAll(".window");
    let shown = 0;
    for (const dot of windows) {
      const depth = Number(dot.dataset[metric]);
      const visible = depth >= (Number.isFinite(cutoff) ? cutoff : 0);
      dot.style.display = visible ? "" : "none";
      dot.style.fill = metric === "mode" ? dot.dataset.modeColor : "";
      if (visible) shown++;
    }
    panel.querySelector(".depth-metric").textContent = statistic.selectedOptions[0].text;
    count.textContent = shown.toLocaleString() + " of " + windows.length.toLocaleString() + " windows shown";
  }

  sample.addEventListener("change", updateDepth);
  statistic.addEventListener("change", updateDepth);
  minimum.addEventListener("input", updateDepth);
  updateDepth();
})();
</script>
"""
