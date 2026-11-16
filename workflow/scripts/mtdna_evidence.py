#!/usr/bin/env python3
"""Import measured mitochondrial allele counts and calculate simple evidence statistics.

VCFs must contain explicit force-genotyped DP/AD/ADF/ADR measurements. Alleles
must already be normalized against the rCRS reference; this importer preserves
coordinates and does not realign, normalize, or infer reference calls. Statistical
helpers operate on binomial/beta-binomial read counts, not a fitted cohort model.
"""

import argparse
import csv
import gzip
import json
import math
from numbers import Integral, Real
from pathlib import Path
import re
import sys


RCRS_LENGTH = 16569
COLUMNS = (
    "sample", "chrom", "pos", "ref", "alt", "depth", "ref_forward",
    "ref_reverse", "alt_forward", "alt_reverse", "filter", "numt_status",
    "recurrence_status",
)
_COUNT_FIELDS = ("DP", "AD", "ADF", "ADR")
_SEQUENCE = re.compile(r"[ACGTN]+\Z")
_INTEGER = re.compile(r"[0-9]+\Z")


def _counts(alt, depth):
    if any(isinstance(value, bool) or not isinstance(value, Integral)
           for value in (alt, depth)):
        raise ValueError("alt and depth must be nonnegative integers")
    if not 0 <= alt <= depth:
        raise ValueError("counts must satisfy 0 <= alt <= depth")
    return int(alt), int(depth)


def _probability(value, name, *, open_interval=False, exclude_one=False):
    if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite probability")
    if not 0 <= value <= 1 or (open_interval and value == 0) or (
            (open_interval or exclude_one) and value == 1):
        interval = "(0, 1)" if open_interval else "[0, 1)" if exclude_one else "[0, 1]"
        raise ValueError(f"{name} must be in {interval}")
    return float(value)


def binomial_upper_bound(alt, depth, confidence=0.95):
    """One-sided exact Clopper-Pearson upper bound; no depth means unknown.

    This is a binomial sampling bound. It does not correct an observed VAF for
    sequencing error or model overdispersion.
    """
    alt, depth = _counts(alt, depth)
    confidence = _probability(confidence, "confidence", open_interval=True)
    if depth == 0:
        return None
    if alt == depth:
        return 1.0
    from scipy.stats import beta
    return float(beta.ppf(confidence, alt + 1, depth - alt))


def background_pvalue(alt, depth, error_rate, overdispersion):
    """Return P[X >= alt] for specified binomial/beta-binomial background.

    Overdispersion is the beta-binomial intraclass correlation rho, in [0, 1).
    Parameters must be supplied from an independently justified background model.
    A zero-depth observation has no positive evidence and returns 1.
    """
    alt, depth = _counts(alt, depth)
    error_rate = _probability(error_rate, "error_rate")
    overdispersion = _probability(overdispersion, "overdispersion", exclude_one=True)
    if alt == 0 or error_rate == 1:
        return 1.0
    if error_rate == 0:
        return 0.0
    from scipy.stats import binom, betabinom
    if overdispersion == 0:
        result = binom.sf(alt - 1, depth, error_rate)
    else:
        concentration = (1 - overdispersion) / overdispersion
        result = betabinom.sf(
            alt - 1, depth, error_rate * concentration,
            (1 - error_rate) * concentration,
        )
    if not math.isfinite(result):
        raise ValueError("background distribution produced a nonfinite probability")
    return min(1.0, max(0.0, float(result)))


def _parse_count(value, field, context):
    if not _INTEGER.fullmatch(value):
        raise ValueError(f"{context}: {field} must contain nonnegative integers")
    return int(value)


def _filter_value(site_filter, sample_filter):
    values = []
    for value in (site_filter, sample_filter):
        if value is None:
            continue
        if not value:
            raise ValueError("empty FILTER/FT value")
        parts = value.split(";")
        if any(not part or any(c.isspace() for c in part) for part in parts):
            raise ValueError("malformed FILTER/FT value")
        if "PASS" in parts and len(parts) != 1:
            raise ValueError("PASS cannot be combined with FILTER/FT failures")
        values.extend("UNKNOWN" if part == "." else part for part in parts if part != "PASS")
    return ";".join(sorted(set(values))) or "PASS"


def _metadata_fields(value, context):
    """Parse a structured header while preserving commas inside quoted values."""
    if not value.startswith("<") or not value.endswith(">"):
        raise ValueError(f"{context}: malformed contig metadata")
    tokens, current = [], []
    quoted = escaped = False
    for char in value[1:-1]:
        if escaped:
            current.append(char)
            escaped = False
        elif quoted and char == "\\":
            current.append(char)
            escaped = True
        elif char == '"':
            current.append(char)
            quoted = not quoted
        elif char == "," and not quoted:
            tokens.append("".join(current))
            current = []
        else:
            current.append(char)
    if quoted or escaped:
        raise ValueError(f"{context}: unterminated quoted contig metadata")
    tokens.append("".join(current))
    result = {}
    for token in tokens:
        if "=" not in token:
            raise ValueError(f"{context}: malformed contig metadata field")
        key, item = (part.strip() for part in token.split("=", 1))
        if not key or not item or key in result:
            raise ValueError(f"{context}: missing or duplicate contig metadata field")
        if item.startswith('"'):
            try:
                item = json.loads(item)
            except ValueError:
                raise ValueError(f"{context}: malformed quoted contig metadata") from None
            if not isinstance(item, str):
                raise ValueError(f"{context}: contig metadata must be a string")
        elif '"' in item:
            raise ValueError(f"{context}: malformed quoted contig metadata")
        result[key] = item
    if not result.get("ID"):
        raise ValueError(f"{context}: contig metadata requires ID")
    return result


def _check_reference(value, context):
    # GRCh37/b37 can use rCRS. Only explicit identifiers for the incompatible
    # UCSC hg19 mitochondrial reference are rejected here, not generic builds.
    if re.search(r"(?<![A-Za-z0-9])(?:hg19|NC_001807(?:\.\d+)?)(?![A-Za-z0-9])", value, re.I):
        raise ValueError(f"{context}: reference metadata identifies incompatible hg19/NC_001807 mtDNA; realign to rCRS")


def read_vcf(path, contig="chrM"):
    """Return measured allele rows and import counters from one VCF.

    Missing DP or any AD/ADF/ADR value omits that sample-record completely. A
    missing GT does not invalidate explicit count measurements. DP may exceed
    sum(AD), since some reads do not support an enumerated allele.
    """
    if contig not in ("chrM", "MT"):
        raise ValueError("contig must be chrM or MT in rCRS coordinates")
    opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open
    rows = []
    stats = {"records": 0, "omitted_sample_records": 0}
    samples = None
    target_metadata = {}
    with opener(path, "rt", encoding="utf-8") as stream:
        for line_number, line in enumerate(stream, 1):
            context = f"{path}:{line_number}"
            line = line.rstrip("\r\n")
            if line.startswith("##"):
                if samples is not None:
                    raise ValueError(f"{context}: metadata appears after the VCF header")
                if line.startswith("##reference="):
                    _check_reference(line.split("=", 1)[1], context)
                elif line.startswith("##contig="):
                    metadata = _metadata_fields(line.split("=", 1)[1], context)
                    if metadata["ID"] == contig:
                        if "length" in metadata and _parse_count(metadata["length"], "contig length", context) != RCRS_LENGTH:
                            raise ValueError(f"{context}: {contig} length must be {RCRS_LENGTH} for rCRS")
                        for key in ("assembly", "reference", "accession", "URL"):
                            if key in metadata:
                                _check_reference(metadata[key], context)
                        if any(key in target_metadata and target_metadata[key] != item for key, item in metadata.items()):
                            raise ValueError(f"{context}: conflicting duplicate {contig} contig declaration")
                        target_metadata.update(metadata)
                continue
            if line.startswith("#CHROM\t"):
                if samples is not None:
                    raise ValueError(f"{context}: duplicate VCF header")
                header = line.split("\t")
                expected = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
                if header[:8] != expected or (len(header) > 8 and header[8] != "FORMAT"):
                    raise ValueError(f"{context}: malformed VCF header")
                samples = header[9:]
                if len(set(samples)) != len(samples) or any(
                        not sample or any(c.isspace() for c in sample) for sample in samples):
                    raise ValueError(f"{context}: sample IDs must be unique nonempty names")
                continue
            if not line or line.startswith("#"):
                raise ValueError(f"{context}: unexpected empty line or header")
            if samples is None:
                raise ValueError(f"{context}: VCF records precede #CHROM header")
            fields = line.split("\t")
            if not samples or len(fields) != 9 + len(samples):
                raise ValueError(f"{context}: records require FORMAT and one column per sample")
            chrom, pos_text, _, ref, alt_text, _, site_filter, _, format_text = fields[:9]
            if chrom != contig:
                raise ValueError(f"{context}: expected contig {contig}, found {chrom}")
            pos = _parse_count(pos_text, "POS", context)
            alts = alt_text.split(",")
            if not _SEQUENCE.fullmatch(ref) or any(not _SEQUENCE.fullmatch(alt) for alt in alts):
                raise ValueError(f"{context}: only explicit A/C/G/T/N sequence alleles are supported")
            if ref in alts or len(set(alts)) != len(alts):
                raise ValueError(f"{context}: ALT alleles must be distinct and different from REF")
            if pos < 1 or pos + len(ref) - 1 > RCRS_LENGTH:
                raise ValueError(f"{context}: allele reference span lies outside rCRS 1..{RCRS_LENGTH}")
            formats = format_text.split(":")
            if any(not name or name == "." for name in formats) or len(set(formats)) != len(formats):
                raise ValueError(f"{context}: FORMAT keys must be unique and nonempty")
            _filter_value(site_filter, None)
            stats["records"] += 1
            for sample, sample_text in zip(samples, fields[9:]):
                tokens = sample_text.split(":")
                if len(tokens) > len(formats):
                    raise ValueError(f"{context}: sample has more values than FORMAT keys")
                data = dict(zip(formats, tokens + ["."] * (len(formats) - len(tokens))))
                missing = False
                parsed = {}
                for name in _COUNT_FIELDS:
                    value = data.get(name, ".")
                    values = value.split(",")
                    if value == ".":
                        missing = True
                        continue
                    required_length = 1 if name == "DP" else 1 + len(alts)
                    if len(values) != required_length:
                        raise ValueError(f"{context}: {name} must have {required_length} values")
                    parsed[name] = []
                    for token in values:
                        if token == ".":
                            missing = True
                            parsed[name].append(None)
                        else:
                            parsed[name].append(_parse_count(token, name, context))
                if missing:
                    stats["omitted_sample_records"] += 1
                    continue
                depth = parsed["DP"][0]
                ad, forward, reverse = (parsed[name] for name in ("AD", "ADF", "ADR"))
                if any(total != fwd + rev for total, fwd, rev in zip(ad, forward, reverse)):
                    raise ValueError(f"{context}: AD must equal ADF + ADR for each allele")
                if sum(ad) > depth:
                    raise ValueError(f"{context}: total allele counts exceed DP")
                combined_filter = _filter_value(site_filter, data.get("FT"))
                for index, alt in enumerate(alts, 1):
                    rows.append(dict(zip(COLUMNS, (
                        sample, chrom, pos, ref, alt, depth, forward[0], reverse[0],
                        forward[index], reverse[index], combined_filter, "UNKNOWN", "UNKNOWN",
                    ))))
    if samples is None:
        raise ValueError(f"{path}: missing #CHROM header")
    return rows, stats


def import_vcfs(paths, output, contig="chrM"):
    """Validate all sources before writing; deduplicate identical measurements."""
    merged = {}
    stats = {"files": 0, "records": 0, "omitted_sample_records": 0, "duplicate_rows": 0}
    for path in paths:
        rows, current = read_vcf(path, contig)
        stats["files"] += 1
        for name, count in current.items():
            stats[name] += count
        for row in rows:
            key = tuple(row[name] for name in ("sample", "chrom", "pos", "ref", "alt"))
            if key in merged:
                if row != merged[key]:
                    raise ValueError("conflicting duplicate sample/allele measurements across VCF inputs")
                stats["duplicate_rows"] += 1
            merged[key] = row
    if not stats["files"]:
        raise ValueError("at least one VCF input is required")
    with open(output, "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(merged[key] for key in sorted(merged))
    stats["rows"] = len(merged)
    return stats


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    importer = commands.add_parser("import-vcf", help="import explicit DP/AD/ADF/ADR measurements")
    importer.add_argument("--vcf", action="append", required=True, type=Path)
    importer.add_argument("--output", required=True, type=Path)
    importer.add_argument("--contig", default="chrM", choices=("chrM", "MT"))
    args = parser.parse_args(argv)
    try:
        stats = import_vcfs(args.vcf, args.output, args.contig)
    except (ValueError, OSError) as exc:
        parser.exit(2, f"mtdna_evidence: {exc}\n")
    print(json.dumps(stats, sort_keys=True), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
