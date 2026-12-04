#!/usr/bin/env python3
"""Render measured mtDNA QC without treating unperformed assessments as clean."""
import argparse
import csv
import hashlib
import html
import json
import math
import os
from pathlib import Path
from datetime import datetime, timezone
from urllib.parse import quote, urlsplit

# key, human label, group, display unit. Fractions stay fractions in TSV/JSON.
FIELDS = [
    ('original_read_mean_depth', 'Original read mean depth', 'coverage', '×'),
    ('original_autosomal_median_depth', 'Sampled autosomal median depth', 'coverage', '×'),
    ('final_fragment_mean_depth', 'Final fragment mean depth', 'coverage', '×'),
    ('final_fragment_median_depth', 'Final fragment median depth', 'coverage', '×'),
    ('final_fragment_min_depth', 'Final fragment minimum depth', 'coverage', '×'),
    ('final_fragment_p10_depth', 'Final fragment depth 10th percentile', 'coverage', '×'),
    ('final_fragment_p90_depth', 'Final fragment depth 90th percentile', 'coverage', '×'),
    ('usable_bases', 'Usable rCRS bases', 'coverage', 'bp'),
    ('final_fragment_depth_cv', 'Final depth coefficient of variation', 'coverage', ''),
    ('breadth_ge_100', 'Usable bases ≥100 fragments', 'coverage', '%'),
    ('breadth_ge_500', 'Usable bases ≥500 fragments', 'coverage', '%'),
    ('breadth_ge_1000', 'Usable bases ≥1,000 fragments', 'coverage', '%'),
    ('breadth_ge_3000', 'Usable bases ≥3,000 fragments', 'coverage', '%'),
    ('control_to_noncontrol_depth_ratio', 'Control / non-control depth', 'coverage', 'ratio'),
    ('junction_to_genome_depth_ratio', 'Circular-junction / genome depth', 'coverage', 'ratio'),
    ('mtcn', 'Estimated mtDNA copy number', 'library', ''),
    ('duplicate_fraction', 'Original chrM duplicate records', 'library', '%'),
    ('retained_pair_fraction', 'Original chrM records retained in complete pairs', 'library', '%'),
    ('nuclear_mate_fraction', 'Original chrM records with nuclear mates', 'library', '%'),
    ('mean_mapq', 'Original chrM mean mapping quality', 'library', ''),
    ('mean_baseq', 'Original chrM mean base quality', 'library', ''),
    ('soft_clipped_fraction', 'Original chrM alignments with soft clipping', 'library', '%'),
    ('median_insert_size', 'Original chrM median absolute template length', 'library', 'bp'),
    ('overlapping_disagreement_fraction', 'Overlapping fragment-base disagreements', 'library', '%'),
    ('contamination_mt', 'Measured mtDNA contamination', 'assessments', '%'),
    ('contamination_nuclear', 'Measured nuclear contamination', 'assessments', '%'),
]
EXTERNAL = ('contamination', 'identity', 'haplogroup', 'numt', 'recurrence', 'background', 'empirical_callability', 'replicate_concordance')
TEXT_FIELDS = ('measurement_status', 'family_eligibility', 'family_qc_reasons') + tuple(name + '_status' for name in EXTERNAL)
LABELS = {key: label for key, label, _, _ in FIELDS}
UNITS = {key: unit for key, _, _, unit in FIELDS}
LIMITATIONS = [
    'Original coverage counts reads; final coverage counts usable fragments and excludes discordant overlapping bases. They have different denominators.',
    'Depth breadth and nominal binomial detection power are descriptive. Empirically validated callable bases and detection limits remain unknown until benchmarked.',
    'Technical measurements and existing family eligibility are reported separately. No new technical pass/fail thresholds are assigned by this report.',
    'A high mtDNA copy number can reflect specimen source, including cultured cells. The existing family eligibility gate is preserved.',
    'Unperformed contamination, identity, NUMT, recurrence, background and replicate assessments remain UNKNOWN. A low observed allele fraction is not by itself a clean contamination assessment.',
    'Unperformed haplogroup assessment remains UNKNOWN. A single haplogroup interpretation is unsuitable for the six-donor SMaHT mixture.',
]


def load_json(path):
    with Path(path).open() as handle:
        return json.load(handle, parse_constant=lambda value: (_ for _ in ()).throw(ValueError('Nonfinite JSON value: ' + value)))


def fingerprint(path):
    path = Path(path).resolve()
    return dict(path=str(path), sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def status(value):
    if isinstance(value, dict):
        value = value.get('status')
    return value if value in ('PASS', 'FAIL', 'UNKNOWN') else 'UNKNOWN'


def empty_row():
    return dict({key: None for key, _, _, _ in FIELDS}, measurement_status='NOT_MEASURED',
                family_eligibility='NOT_ASSESSED', family_qc_reasons='',
                **{name + '_status': 'UNKNOWN' for name in EXTERNAL})


def numeric_metrics(metrics):
    if not isinstance(metrics, dict):
        raise ValueError('QC metrics must be a mapping')
    values = {}
    for key, _, _, unit in FIELDS:
        value = metrics.get(key)
        if value is not None:
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
                raise ValueError('QC metric must be a finite nonnegative number or null: ' + key)
            if unit == '%' and value > 1:
                raise ValueError('QC fraction exceeds one: ' + key)
        values[key] = value
    return values


def read_inputs(qc_jsons, family_summaries):
    samples, provenance, family_rows = {}, [], []
    for name in qc_jsons:
        path = Path(name).resolve()
        data = load_json(path)
        if data.get('schema_version') != 1 or data.get('status') != 'complete':
            raise ValueError('QC report requires a complete schema_version=1 result: ' + str(path))
        sample = data.get('sample')
        if not isinstance(sample, str) or not sample.strip() or sample in samples:
            raise ValueError('Missing or duplicate sample in QC JSON: ' + str(sample))
        row = empty_row()
        raw_metrics = dict(data.get('metrics', {}))
        coverage = data.get('coverage', {})
        for key, source_key in [('final_fragment_p10_depth', 'p10_depth'), ('final_fragment_p90_depth', 'p90_depth'), ('usable_bases', 'usable_bases')]:
            raw_metrics.setdefault(key, coverage.get(source_key))
        row.update(numeric_metrics(raw_metrics))
        row['measurement_status'] = 'METRICS_COMPUTED'
        reviews = data.get('external_assessments', {})
        if not isinstance(reviews, dict):
            raise ValueError('external_assessments must be a mapping')
        for key in EXTERNAL:
            alias = {'numt': 'numt_review', 'recurrence': 'recurrence_review', 'background': 'background_model', 'replicate_concordance': 'replicate_reproducibility'}.get(key, key)
            row[key + '_status'] = status(reviews.get(key, reviews.get(alias, reviews.get(key + '_status'))))
        samples[sample] = dict(sample=sample, row=row, details=data, source=path,
                               coverage=path.with_suffix('.coverage.tsv'), variants=path.with_suffix('.variants.tsv'))
        provenance.append(fingerprint(path))
    for name in family_summaries:
        path = Path(name).resolve()
        summary = load_json(path)
        family = summary.get('family')
        if not isinstance(family, str) or not family.strip() or not isinstance(summary.get('sample_qc'), list):
            raise ValueError('Invalid family summary: ' + str(path))
        for sample_qc in summary['sample_qc']:
            sample = sample_qc.get('sample')
            if not isinstance(sample, str) or not sample.strip():
                raise ValueError('Family summary sample ID is missing')
            family_rows.append((family, sample, sample_qc))
        provenance.append(fingerprint(path))
    rows, links = {}, {}
    used = set()
    for family, sample, sample_qc in family_rows:
        label = family + ':' + sample
        if label in rows:
            raise ValueError('Duplicate family/sample row: ' + label)
        base = samples.get(sample)
        row = dict(base['row']) if base else empty_row()
        # Imported evidence supplies original depth and reviewed assessment values,
        # but cannot supply any final-alignment/fragment measurement.
        imported = dict(original_read_mean_depth=sample_qc.get('mt_mean_depth'),
                        original_autosomal_median_depth=sample_qc.get('autosomal_median_depth'),
                        mtcn=sample_qc.get('mtcn'), contamination_mt=sample_qc.get('contamination_mt'),
                        contamination_nuclear=sample_qc.get('contamination_nuclear'))
        checked = numeric_metrics(imported)
        for key in imported:
            if row[key] is None or key in ('contamination_mt', 'contamination_nuclear'):
                row[key] = checked[key]
        qc_pass = sample_qc.get('qc_pass')
        row['family_eligibility'] = 'QUALIFIED' if qc_pass is True else ('NOT_QUALIFIED' if qc_pass is False else 'NOT_ASSESSED')
        reasons = sample_qc.get('qc_reasons', '')
        row['family_qc_reasons'] = ';'.join(map(str, reasons)) if isinstance(reasons, list) else str(reasons)
        for key in ('contamination', 'identity'):
            row[key + '_status'] = status(sample_qc.get(key + '_status'))
        rows[label] = row
        if base:
            links[label] = base
        used.add(sample)
    for sample, base in samples.items():
        if sample not in used:
            if sample in rows:
                raise ValueError('Ambiguous sample/family labels: ' + sample)
            rows[sample] = base['row']
            links[sample] = base
    if not rows:
        raise ValueError('At least one QC result or family sample is required')
    return dict(sorted(rows.items())), links, provenance


def display(value, unit=''):
    if value is None:
        return 'Not measured'
    if isinstance(value, (int, float)):
        if unit == '%':
            return f'{value * 100:,.3f}%'
        return f'{value:,.3f}'.rstrip('0').rstrip('.') + (' ' + unit if unit else '')
    return str(value)


def escaped(value):
    return html.escape(str(value), quote=True)


def table(rows, columns):
    head = '<tr><th>Sample</th>' + ''.join('<th>' + escaped(LABELS.get(key, key.replace('_', ' ').capitalize())) + '</th>' for key in columns) + '</tr>'
    body = ''.join('<tr><th>' + escaped(label) + '</th>' + ''.join('<td>' + escaped(display(row[key], UNITS.get(key, ''))) + '</td>' for key in columns) + '</tr>' for label, row in rows.items())
    return '<div class="scroll"><table><thead>' + head + '</thead><tbody>' + body + '</tbody></table></div>'


def coverage_svg(path):
    if not path.is_file():
        return '<p>Final fragment coverage track not available.</p>'
    points = []
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not {'pos', 'fragment_depth'} <= set(reader.fieldnames or []):
            raise ValueError('Coverage TSV requires pos and fragment_depth: ' + str(path))
        previous = 0
        for row in reader:
            position, depth = int(row['pos']), int(row['fragment_depth'])
            if position <= previous or depth < 0:
                raise ValueError('Invalid or unordered coverage track: ' + str(path))
            previous = position
            if row.get('usable_base', '1').lower() not in ('0', 'false'):
                points.append((position, depth))
    if not points:
        return '<p>Coverage track contains no positions.</p>'
    # Full coordinates are retained in TSV; the plot shows 100-bp means and minima.
    bins = {}
    for position, depth in points:
        bins.setdefault((position - 1) // 100, []).append((position, depth))
    binned = [(sum(p for p, _ in values) / len(values), sum(d for _, d in values) / len(values), min(d for _, d in values)) for _, values in sorted(bins.items())]
    xmax, ymax = max(position for position, _ in points), max(1, max(depth for _, depth in points))
    def poly(index):
        return ' '.join(f'{55 + p / xmax * 900:.2f},{180 - item[index] / ymax * 150:.2f}' for item in binned for p in [item[0]])
    return ('<svg viewBox="0 0 1000 225" role="img" aria-label="Final fragment depth by rCRS position">'
            '<line x1="55" y1="180" x2="955" y2="180" stroke="#738099"/>'
            '<line x1="55" y1="30" x2="55" y2="180" stroke="#738099"/>'
            '<text x="50" y="25">' + escaped(f'{ymax:,}×') + '</text>'
            '<text x="38" y="185">0</text><text x="55" y="202">1</text>'
            '<text x="905" y="202">' + str(xmax) + '</text>'
            '<polyline fill="none" stroke="#3158a4" stroke-width="2" points="' + poly(1) + '"/>'
            '<polyline fill="none" stroke="#c07714" stroke-width="1.5" points="' + poly(2) + '"/>'
            '<text x="350" y="220">rCRS position · blue: 100-bp mean · orange: minimum</text></svg>')


def relative_link(path, output_dir):
    return quote(os.path.relpath(path, output_dir), safe='/')


def record_table(records, columns):
    if not records:
        return '<p>No observations available.</p>'
    head = '<tr>' + ''.join('<th>' + escaped(label) + '</th>' for key, label in columns) + '</tr>'
    body = ''.join('<tr>' + ''.join('<td>' + escaped(display(row.get(key))) + '</td>' for key, _ in columns) + '</tr>' for row in records)
    return '<div class="scroll"><table class="record-table"><thead>' + head + '</thead><tbody>' + body + '</tbody></table></div>'


def benchmark_html(benchmark, output_dir=None):
    if benchmark is None:
        return ''
    audit = benchmark.get('truth_audit', {})
    title = '<h2>SMaHT mixture benchmark</h2>'
    if benchmark.get('status') != 'complete' or not benchmark.get('metrics'):
        return title + '<p><strong>No completed read benchmark is available.</strong> Truth inspection alone does not measure caller accuracy.</p>' + '<pre>' + escaped(json.dumps(benchmark, indent=2, allow_nan=False)) + '</pre>'
    records = []
    for variant_class, tiers in benchmark['metrics'].items():
        for tier, metrics in tiers.items():
            records.append(dict(variant_class=variant_class, tier=tier, **metrics))
    text = title + '<p>Sample: <strong>' + escaped(benchmark.get('sample', 'UNKNOWN')) + '</strong>. This is a per-sample mixture benchmark; it does not measure trio or child-only classification accuracy.</p>'
    text += record_table(records, [('variant_class', 'Variant class'), ('tier', 'Selection tier'), ('truth_alleles', 'Truth alleles'), ('query_alleles', 'Query alleles'), ('tp', 'TP'), ('fp', 'FP'), ('fn', 'FN'), ('precision', 'Precision'), ('recall', 'Recall'), ('f1', 'F1'), ('precision_binomial95', 'Precision 95% interval'), ('recall_binomial95', 'Recall 95% interval')])
    strata = []
    for group in benchmark.get('truth_nominal_hl_strata', []):
        for tier, recall in group.get('recall_by_tier', {}).items():
            strata.append(dict(low=group.get('nominal_hl_min'), high=group.get('nominal_hl_max_exclusive'),
                               truth_alleles=group.get('truth_alleles'), tier=tier, recall=recall))
    text += '<details><summary>Recall by nominal mixture heteroplasmy level</summary>' + record_table(strata,
        [('low', 'Nominal HL lower bound'), ('high', 'Nominal HL upper bound (exclusive)'), ('truth_alleles', 'Truth alleles'), ('tier', 'Selection tier'), ('recall', 'Recall')]) + '</details>'
    if output_dir is not None:
        links = []
        for name, item in benchmark.get('output_files', {}).items():
            if isinstance(item, dict) and item.get('path') and Path(item['path']).is_file():
                links.append('<a href="' + escaped(relative_link(item['path'], output_dir)) + '">' + escaped(name) + '</a>')
        text += '<p>' + ' · '.join(links) + '</p>'
    text += '<p>Truth audit and excluded alleles:</p><pre>' + escaped(json.dumps(audit, indent=2, allow_nan=False)) + '</pre>'
    text += '<p>SNV allele-fraction error against nominal mixture levels:</p>' + record_table([benchmark.get('snv_vaf_vs_nominal', {})], [('measured_truth_alleles', 'Measured truth SNVs'), ('mean_signed_error', 'Mean signed error'), ('mean_absolute_error', 'Mean absolute error'), ('rmse', 'RMSE')])
    text += '<p>Nominal mixture levels may differ from molecular mtDNA fractions. INDEL/MNV comparisons use exact normalized alleles, not haplotype-equivalent matching.</p>'
    text += '<ul>' + ''.join('<li>' + escaped(note) + '</li>' for note in benchmark.get('limitations', [])) + '</ul>'
    return text



def read_external_comparison(path, samples):
    """Validate descriptive external evidence without assigning sample QC status."""
    path = Path(path).resolve()
    data = load_json(path)
    if (not isinstance(data, dict) or type(data.get('schema_version')) is not int
            or data['schema_version'] != 1 or data.get('status') != 'complete'
            or data.get('comparison_type') != 'external_reference_comparison'):
        raise ValueError('External comparison requires a complete schema_version=1 external_reference_comparison')

    def text(value, label):
        if not isinstance(value, str) or not value.strip():
            raise ValueError('External comparison requires nonempty text: ' + label)
        return value

    def records(value, label):
        if not isinstance(value, list) or any(not isinstance(item, dict) for item in value):
            raise ValueError('External comparison requires a list of records: ' + label)
        return value

    def scalar(value):
        if value is None or isinstance(value, str):
            return
        if type(value) in (int, float) and math.isfinite(value):
            return
        raise ValueError('External comparison values must be finite numbers, text or null')

    sample = text(data.get('sample'), 'sample')
    if sample not in samples:
        raise ValueError('External comparison sample is absent from QC/family inputs: ' + sample)
    text(data.get('title'), 'title')
    for key in ('description', 'limitations'):
        values = data.get(key)
        if not isinstance(values, list):
            raise ValueError('External comparison requires a text list: ' + key)
        for value in values:
            text(value, key)
    for item in records(data.get('summary'), 'summary'):
        if set(item) != {'metric', 'value'}:
            raise ValueError('External comparison summary requires metric and value')
        text(item['metric'], 'metric')
        scalar(item['value'])
    for item in records(data.get('tables'), 'tables'):
        text(item.get('title'), 'table title')
        columns = records(item.get('columns'), 'columns')
        if not columns:
            raise ValueError('External comparison table requires columns')
        keys = []
        for column in columns:
            if set(column) != {'key', 'label'}:
                raise ValueError('External comparison columns require key and label')
            keys.append(text(column['key'], 'column key'))
            text(column['label'], 'column label')
        if len(set(keys)) != len(keys):
            raise ValueError('External comparison column keys must be unique')
        for row in records(item.get('rows'), 'rows'):
            if set(row) != set(keys):
                raise ValueError('External comparison row keys must match its columns')
            for value in row.values():
                scalar(value)
    for item in records(data.get('sources'), 'sources'):
        if set(item) != {'label', 'url'}:
            raise ValueError('External comparison sources require label and url')
        text(item['label'], 'source label')
        url = text(item['url'], 'source url')
        parsed = urlsplit(url)
        if (parsed.scheme not in ('http', 'https') or not parsed.netloc
                or parsed.username is not None or parsed.password is not None
                or any(char.isspace() or ord(char) < 32 for char in url)):
            raise ValueError('External comparison source URL must be an absolute http(s) URL without credentials')
    sources = [fingerprint(path)]
    for item in records(data.get('artifacts'), 'artifacts'):
        if set(item) != {'label', 'path'}:
            raise ValueError('External comparison artifacts require label and path')
        text(item['label'], 'artifact label')
        raw_path = text(item['path'], 'artifact path')
        if '://' in raw_path or '\x00' in raw_path:
            raise ValueError('External comparison artifact must be a local file')
        artifact = Path(raw_path)
        artifact = (artifact if artifact.is_absolute() else path.parent / artifact).resolve()
        if not artifact.is_file():
            raise ValueError('External comparison artifact is missing: ' + str(artifact))
        item['path'] = str(artifact)
        sources.append(fingerprint(artifact))
    return data, sources


def external_comparison_html(comparison, output_dir, section_id='external-reference-comparison'):
    if comparison is None:
        return ''
    text = ('<section id="' + escaped(section_id) + '" data-comparison-sample="' + escaped(comparison['sample']) + '"><h2>External reference comparison</h2>'
            '<h3>' + escaped(comparison['title']) + '</h3><p>Sample: <strong>' +
            escaped(comparison['sample']) + '</strong>.</p>'
            '<div class="notice">Consensus sequences and published sites do not establish a complete mtDNA truth set, '
            'a clinical detection limit or trio accuracy. Existing caller filters, QC measurements and family eligibility are unchanged.</div>')
    text += ''.join('<p>' + escaped(value) + '</p>' for value in comparison['description'])
    text += record_table(comparison['summary'], [('metric', 'Comparison measure'), ('value', 'Result')])
    for item in comparison['tables']:
        text += '<h3>' + escaped(item['title']) + '</h3>' + record_table(item['rows'], [(column['key'], column['label']) for column in item['columns']])
    text += '<ul>' + ''.join('<li>' + escaped(value) + '</li>' for value in comparison['limitations']) + '</ul>'
    source_links = ['<a href="' + escaped(item['url']) + '">' + escaped(item['label']) + '</a>' for item in comparison['sources']]
    artifact_links = ['<a href="' + escaped(relative_link(item['path'], output_dir)) + '">' + escaped(item['label']) + '</a>' for item in comparison['artifacts']]
    if source_links:
        text += '<p>Published sources: ' + ' · '.join(source_links) + '</p>'
    if artifact_links:
        text += '<p>Comparison files: ' + ' · '.join(artifact_links) + '</p>'
    return text + '</section>'


def nominal_support_html(details):
    coverage = details.get('coverage', {})
    rows = coverage.get('nominal_binomial_support', [])
    if not rows:
        return ''
    return '<details><summary>Nominal depth-based support (not validated callability)</summary><p>' + escaped(coverage.get('nominal_support_assumptions', 'Independent fragments and no error model. Not a validated detection limit.')) + '</p>' + record_table(rows, [('vaf', 'Assumed VAF (fraction)'), ('min_alt_fragments', 'Minimum ALT fragments'), ('mean_probability', 'Mean sampling probability'), ('fraction_bases_probability_ge_95', 'Fraction of bases with probability ≥0.95')]) + '</details>'


def quality_sensitivity_html(path):
    """Describe measurement changes, without assigning an artifact/PASS label."""
    unavailable = '<p>Base-quality comparison was not measured for this run.</p>'
    if not Path(path).is_file():
        return unavailable
    with Path(path).open() as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        if 'comparison_min_baseq' not in (reader.fieldnames or []):
            return unavailable
        numeric = ('min_baseq', 'comparison_min_baseq', 'depth', 'comparison_depth',
                   'ref_forward', 'ref_reverse', 'alt_forward', 'alt_reverse',
                   'comparison_ref_forward', 'comparison_ref_reverse',
                   'comparison_alt_forward', 'comparison_alt_reverse')
        required = set(numeric) | {'pos', 'ref', 'alt', 'evidence_method', 'source_caller_filters'}
        if not required <= set(reader.fieldnames or []):
            raise ValueError('Incomplete base-quality comparison columns: ' + str(path))
        records = []
        for row in reader:
            values = {}
            for key in numeric:
                try:
                    value = float(row[key])
                except (TypeError, ValueError) as error:
                    raise ValueError('Invalid base-quality comparison count: ' + key) from error
                if not math.isfinite(value) or value < 0 or not value.is_integer():
                    raise ValueError('Invalid base-quality comparison count: ' + key)
                values[key] = int(value)
            if values['comparison_min_baseq'] > values['min_baseq']:
                raise ValueError('Comparison base quality exceeds the final threshold')
            for prefix in ('', 'comparison_'):
                support = sum(values[prefix + key] for key in ('ref_forward', 'ref_reverse', 'alt_forward', 'alt_reverse'))
                if support > values[prefix + 'depth']:
                    raise ValueError('Allele support exceeds comparison depth')
            if row['evidence_method'] != 'fragment_snv':
                continue
            lower_alt = values['comparison_alt_forward'] + values['comparison_alt_reverse']
            final_alt = values['alt_forward'] + values['alt_reverse']
            lower_vaf = lower_alt / values['comparison_depth'] if values['comparison_depth'] else None
            final_vaf = final_alt / values['depth'] if values['depth'] else None
            delta = final_vaf - lower_vaf if lower_vaf is not None and final_vaf is not None else None
            percent = lambda value: display(value, '%')
            records.append(dict(allele=f"{row['pos']} {row['ref']}>{row['alt']}",
                filters=row['source_caller_filters'],
                baseqs=f"{values['comparison_min_baseq']} → {values['min_baseq']}",
                alt_counts=f'{lower_alt:,} → {final_alt:,}',
                alt_strands=f"{values['comparison_alt_forward']:,}/{values['comparison_alt_reverse']:,} → {values['alt_forward']:,}/{values['alt_reverse']:,}",
                ref_strands=f"{values['comparison_ref_forward']:,}/{values['comparison_ref_reverse']:,} → {values['ref_forward']:,}/{values['ref_reverse']:,}",
                vafs=percent(lower_vaf) + ' → ' + percent(final_vaf),
                delta_pp=delta * 100 if delta is not None else None,
                magnitude=abs(delta) if delta is not None else -1))
    records.sort(key=lambda row: (-row['magnitude'], row['allele']))
    return ('<h3>Effect of base-quality selection on allele fractions</h3>'
            '<p>Showing up to 12 SNVs with the largest absolute change among ' + str(len(records)) +
            ' measured SNVs. Each row compares the lower diagnostic cutoff with the configured final cutoff. '
            'The full allele-support table contains all comparisons, including exploratory indels. '
            'Caller filters and reporting thresholds are unchanged.</p>'
            '<p>Unequal removal of reference and alternate observations can change the measured fraction or strand balance. '
            'This is a measurement diagnostic, not an artifact classification or a validated detection limit. '
            'Fragment sets need not be nested: a higher cutoff can resolve a mate disagreement or change the representative strand. '
            'Support ratios in the download may therefore exceed one.</p>' +
            record_table(records[:12], [('allele', 'Allele'), ('filters', 'Caller filters'),
                ('baseqs', 'Base quality'), ('alt_counts', 'ALT fragments'),
                ('alt_strands', 'ALT forward/reverse'), ('ref_strands', 'REF forward/reverse'),
                ('vafs', 'Allele fraction'), ('delta_pp', 'Change (percentage points)')]))


def render_html(rows, links, output_dir, benchmark=None, external_comparison=None):
    comparisons = external_comparison if isinstance(external_comparison, list) else ([external_comparison] if external_comparison is not None else [])
    sections = [benchmark_html(benchmark, output_dir)]
    for index, comparison in enumerate(comparisons, start=1):
        anchor = 'external-reference-comparison' + (f'-{index}' if index > 1 else '')
        sections.append(external_comparison_html(comparison, output_dir, anchor))
    for group, title in [('coverage', 'Coverage and depth breadth'), ('library', 'Read and library measurements'), ('assessments', 'Independent assessments')]:
        columns = [key for key, _, category, _ in FIELDS if category == group]
        if group == 'assessments':
            columns += list(TEXT_FIELDS)
        sections.append('<h2>' + title + '</h2>' + table(rows, columns))
    for label, data in links.items():
        source = data['source']
        paths = [('QC JSON', source), ('Per-base fragment depth', data['coverage']), ('Allele support and bias', data['variants'])]
        anchors = ' · '.join('<a href="' + escaped(relative_link(path, output_dir)) + '">' + escaped(title) + '</a>' for title, path in paths if path.is_file())
        details = data['details']
        sections.append('<details open><summary>' + escaped(label) + '</summary>' + coverage_svg(data['coverage']) + '<p>' + anchors + '</p>' + quality_sensitivity_html(data['variants']) + nominal_support_html(details) +
                        '<details><summary>Measurement definitions and provenance</summary><pre>' + escaped(json.dumps(details, indent=2, allow_nan=False)) + '</pre></details></details>')
    return ('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">'
            '<title>TriosCompass mtDNA QC</title><style>body{font:16px system-ui,sans-serif;margin:2rem auto;padding:0 1.5rem;max-width:1500px;color:#172238;background:#fafbfe}h1{margin-bottom:.4rem}h2{margin-top:2rem}p,li{line-height:1.5}a{color:#174b9f}.scroll{overflow-x:auto;background:white;border:1px solid #d4dce8;border-radius:6px}table{border-collapse:collapse;width:100%;font-size:14px}th,td{text-align:right;padding:10px;border-bottom:1px solid #e3e8f0;white-space:nowrap}th:first-child{text-align:left;position:sticky;left:0;background:#f0f4fa}.record-table th:first-child{position:static}thead{background:#eaf0f8}details{margin-top:1rem;padding:1rem;background:white;border:1px solid #d4dce8;border-radius:6px}summary{cursor:pointer;font-weight:600}svg{width:100%;max-height:280px}svg text{font:12px system-ui;fill:#48576e}pre{white-space:pre-wrap;overflow-wrap:anywhere;font-size:12px}.notice{border-left:4px solid #b67a16;padding:.7rem 1rem;background:#fff8e9}</style>'
            '<h1>TriosCompass mtDNA QC</h1><p>Measured coverage and read evidence, with independent assessments and family eligibility shown separately.</p>'
            '<div class="notice"><strong>Not measured is not a pass.</strong> High depth alone does not validate low-level heteroplasmy detection. This report does not change variant calls or eligibility thresholds.</div>' +
            ''.join(sections) + '<h2>Interpretation</h2><ul>' + ''.join('<li>' + escaped(text) + '</li>' for text in LIMITATIONS) + '</ul></html>')


def build_report(qc_jsons, family_summaries, output_prefix, benchmark_json=None, external_comparison_json=None):
    prefix = Path(output_prefix).absolute()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    rows, links, sources = read_inputs(qc_jsons, family_summaries)
    for value in links.values():
        for key in ('coverage', 'variants'):
            if value[key].is_file():
                sources.append(fingerprint(value[key]))
    # Build before writing so malformed coverage cannot leave a successful HTML.
    benchmark = load_json(benchmark_json) if benchmark_json else None
    if benchmark_json:
        sources.append(fingerprint(benchmark_json))
    comparisons = []
    if external_comparison_json:
        if isinstance(external_comparison_json, (str, os.PathLike)):
            comparison_paths = [external_comparison_json]
        elif isinstance(external_comparison_json, (list, tuple)):
            comparison_paths = list(external_comparison_json)
        else:
            raise ValueError('External comparison input must be a path or a list of paths')
        if any(not isinstance(path, (str, os.PathLike)) for path in comparison_paths):
            raise ValueError('External comparison input must contain only paths')
        resolved = [Path(path).resolve() for path in comparison_paths]
        if len(set(resolved)) != len(resolved):
            raise ValueError('Duplicate external comparison receipt path')
        sample_ids = {item['sample'] for item in links.values()}
        for name in family_summaries:
            sample_ids.update(item['sample'] for item in load_json(name)['sample_qc'])
        for path in resolved:
            comparison, comparison_sources = read_external_comparison(path, sample_ids)
            comparisons.append(comparison)
            sources.extend(comparison_sources)
    report = render_html(rows, links, prefix.parent, benchmark, comparisons)
    headers = {key: dict(title=label + (' (fraction)' if unit == '%' else ''), description=label + (' (fraction 0–1)' if unit == '%' else ''), scale=False, format='{:,.4f}') for key, label, _, unit in FIELDS}
    headers.update({key: dict(title=key.replace('_', ' ').capitalize(), scale=False) for key in TEXT_FIELDS})
    multiqc = dict(id='trioscompass_mtdna_read_qc', section_name='mtDNA read and coverage QC', plot_type='table',
                   description='Final fragment coverage and read measurements. UNKNOWN/NA assessments are not clean results; depth-only support is not a validated detection limit. Existing family eligibility is unchanged.',
                   pconfig=dict(id='trioscompass_mtdna_read_qc_table', title='mtDNA read and coverage QC'), headers=headers, data=rows)
    outputs = dict(html=str(prefix) + '.html', table=str(prefix) + '.tsv', multiqc=str(prefix) + '_mqc.json', provenance=str(prefix) + '.provenance.json')
    Path(outputs['html']).write_text(report)
    with Path(outputs['table']).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['sample'] + [key for key, _, _, _ in FIELDS] + list(TEXT_FIELDS), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for sample, row in rows.items():
            writer.writerow(dict(sample=sample, **{key: 'NA' if value is None else value for key, value in row.items()}))
    Path(outputs['multiqc']).write_text(json.dumps(multiqc, indent=2, allow_nan=False) + '\n')
    record = dict(schema_version=1, status='complete', created_utc=datetime.now(timezone.utc).isoformat(),
                  samples=list(rows), inputs=sources, script=fingerprint(__file__), limitations=LIMITATIONS,
                  outputs={key: fingerprint(path) for key, path in outputs.items() if key != 'provenance'})
    Path(outputs['provenance']).write_text(json.dumps(record, indent=2, allow_nan=False) + '\n')
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--qc-jsons', nargs='+', default=[])
    parser.add_argument('--family-summaries', nargs='+', default=[])
    parser.add_argument('--output-prefix', required=True)
    parser.add_argument('--benchmark-json', help='Optional SMaHT benchmark receipt; unavailable results remain explicitly unavailable')
    parser.add_argument('--external-comparison-json', nargs='+', help='One or more completed descriptive comparisons with external consensus sequences or published sites; does not change QC or calls')
    args = parser.parse_args()
    if not args.qc_jsons and not args.family_summaries:
        parser.error('Provide --qc-jsons and/or --family-summaries')
    result = build_report(args.qc_jsons, args.family_summaries, args.output_prefix, args.benchmark_json, args.external_comparison_json)
    print(json.dumps(dict(status=result['status'], samples=result['samples'])))


if __name__ == '__main__':
    main()
