#!/usr/bin/env python3
"""Conservative mtDNA trio interpretation from explicit, externally prepared evidence.

This module does not align reads, call variants, fit error models, or establish
that a child-only allele is germline. See MTDNA.md for the input contract.
"""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile

from mtdna_evidence import background_pvalue, binomial_upper_bound

VERSION = "0.1.0"
DEFAULTS = dict(discovery_vaf=0.005, reportable_vaf=0.01, denovo_vaf=0.03,
                maternal_max_vaf=0.003, homoplasmy_vaf=0.95,
                transmission_min_vaf=0.03, transmission_max_vaf=0.97,
                min_mtcn=50, max_mtcn=500, reportable_min_mtcn=100,
                max_contamination=0.02, min_depth=100, min_controls=20,
                presence_alpha=1e-6, background_alpha=0.01)
COUNT_FIELDS = ("depth", "ref_forward", "ref_reverse", "alt_forward", "alt_reverse")
KEY_FIELDS = ("chrom", "pos", "ref", "alt")
MASK = {301, 302, 310, 316, 3107, 16182}
HOMOPOLYMERS = ((300, 317), (16180, 16193))


def settings(raw):
    if not isinstance(raw, dict) or set(raw) - set(DEFAULTS):
        raise ValueError("Unknown mtDNA thresholds: " + str(set(raw) - set(DEFAULTS) if isinstance(raw, dict) else raw))
    out = dict(DEFAULTS, **raw)
    for key, value in out.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0:
            raise ValueError("Threshold must be finite and positive: " + key)
        if key in ("min_depth", "min_controls") and not isinstance(value, int):
            raise ValueError("Threshold must be an integer: " + key)
        if ("vaf" in key or "alpha" in key or key == "max_contamination") and value >= 1:
            raise ValueError("Fraction threshold must be below one: " + key)
    if not (out["maternal_max_vaf"] < out["discovery_vaf"] <= out["reportable_vaf"] <= out["denovo_vaf"] < out["homoplasmy_vaf"]):
        raise ValueError("Inconsistent VAF thresholds")
    if not out["transmission_min_vaf"] < out["transmission_max_vaf"]:
        raise ValueError("Invalid maternal transmission window")
    if not out["min_mtcn"] <= out["reportable_min_mtcn"] <= out["max_mtcn"]:
        raise ValueError("Inconsistent mtCN thresholds")
    if not out["presence_alpha"] < out["background_alpha"]:
        raise ValueError("presence_alpha must be below background_alpha")
    return out


def table(path, required):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not set(required) <= set(fields):
            raise ValueError(f"{path}: missing or duplicate columns; required {', '.join(required)}")
        for number, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{number}: invalid column count")
            yield {key: value.strip() for key, value in row.items()}


def integer(value, label):
    if not re.fullmatch(r"[0-9]+", str(value)):
        raise ValueError(label + " must be a nonnegative integer")
    return int(value)


def number(value, label, optional=False):
    if optional and value in (None, "", ".", "NA"):
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        raise ValueError(label + " must be a finite number") from None
    if not math.isfinite(result) or result < 0:
        raise ValueError(label + " must be finite and nonnegative")
    return result


def status(value):
    value = value or "UNKNOWN"
    if value in (".", "NA"):
        value = "UNKNOWN"
    if value not in ("PASS", "FAIL", "UNKNOWN"):
        raise ValueError("Status must be PASS, FAIL, or UNKNOWN: " + value)
    return value


def allele(row):
    chrom, pos, ref, alt = (row[k] for k in KEY_FIELDS)
    pos = integer(pos, "pos")
    if chrom not in ("chrM", "MT") or not 1 <= pos <= 16569:
        raise ValueError("mtDNA evidence must use rCRS chrM/MT coordinates 1..16569")
    if not re.fullmatch(r"[ACGTN]+", ref) or not re.fullmatch(r"[ACGTN]+", alt) or ref == alt:
        raise ValueError("Only explicit, distinct uppercase sequence alleles are supported")
    if pos + len(ref) - 1 > 16569:
        raise ValueError("Reference allele crosses the rCRS coordinate boundary")
    return chrom, pos, ref, alt


def read_pedigree(path, family):
    people = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) != 6:
                raise ValueError("PED records must have six fields")
            if fields[0] != family:
                continue
            if fields[1] in people or not re.fullmatch(r"[A-Za-z0-9_.-]+", fields[1]):
                raise ValueError("Duplicate or unsafe PED sample identifier")
            people[fields[1]] = fields
    children = [p for p in people.values() if p[2] not in ("0", ".") and p[3] not in ("0", ".")]
    if len(people) != 3 or len(children) != 1:
        raise ValueError("mtDNA requires exactly one complete three-person trio per family")
    child = children[0]
    order = [child[2], child[3], child[1]]
    if len(set(order)) != 3 or set(order) != set(people):
        raise ValueError("PED parent IDs must identify distinct members of the same trio")
    return dict(zip(("father", "mother", "child"), order))


def read_counts(path, samples):
    result = {}
    for row in table(path, ("sample", *KEY_FIELDS, *COUNT_FIELDS)):
        if row["sample"] not in samples:
            continue
        key = allele(row)
        counts = {name: integer(row[name], name) for name in COUNT_FIELDS}
        counts["alt_count"] = counts["alt_forward"] + counts["alt_reverse"]
        counts["ref_count"] = counts["ref_forward"] + counts["ref_reverse"]
        if counts["alt_count"] + counts["ref_count"] > counts["depth"]:
            raise ValueError("Reference plus alternate counts exceed depth")
        counts["filter"] = row.get("filter") or "UNKNOWN"
        for name in ("numt_status", "recurrence_status"):
            counts[name] = status(row.get(name))
        sample_key = (row["sample"], key)
        if sample_key in result:
            raise ValueError("Duplicate sample/allele evidence: " + str(sample_key))
        result[sample_key] = counts
    snv_sites = {}
    for (sample, key), counts in result.items():
        chrom, pos, ref, alt = key
        if len(ref) == len(alt) == 1:
            snv_sites.setdefault((sample, chrom, pos, ref), []).append(counts)
    for site, site_counts in snv_sites.items():
        if len({(c["depth"], c["ref_forward"], c["ref_reverse"]) for c in site_counts}) > 1:
            raise ValueError("Inconsistent depth/reference evidence for multiallelic SNV site: " + str(site))
        if sum(c["alt_count"] for c in site_counts) + site_counts[0]["ref_count"] > site_counts[0]["depth"]:
            raise ValueError("Combined alternate SNV counts exceed depth: " + str(site))
    if len({key[1][0] for key in result}) > 1:
        raise ValueError("Do not mix chrM and MT in one evidence table; harmonize upstream")
    return result


def read_qc(path, samples, cfg):
    result = {}
    for row in table(path, ("sample", "mt_mean_depth", "autosomal_median_depth")):
        sample = row["sample"]
        if sample not in samples:
            continue
        if sample in result:
            raise ValueError("Duplicate sample QC: " + sample)
        qc = {"sample": sample}
        for name in ("mt_mean_depth", "autosomal_median_depth", "contamination_mt", "contamination_nuclear"):
            qc[name] = number(row.get(name), name, optional=True)
        for name in ("contamination_mt", "contamination_nuclear"):
            if qc[name] is not None and qc[name] > 1:
                raise ValueError("Contamination must be a fraction in [0,1]")
        qc["mtcn"] = (2 * qc["mt_mean_depth"] / qc["autosomal_median_depth"]
                      if qc["mt_mean_depth"] is not None and qc["autosomal_median_depth"] else None)
        reasons = []
        if qc["mtcn"] is None:
            reasons.append("mtcn_unknown")
        elif not cfg["min_mtcn"] <= qc["mtcn"] <= cfg["max_mtcn"]:
            reasons.append("mtcn_out_of_range")
        for name in ("contamination_mt", "contamination_nuclear"):
            if qc[name] is None:
                reasons.append(name + "_unknown")
            elif qc[name] > cfg["max_contamination"]:
                reasons.append(name + "_high")
        for name in ("contamination_status", "identity_status"):
            qc[name] = status(row.get(name))
            if qc[name] != "PASS":
                reasons.append(name + "_" + qc[name].lower())
        qc["qc_reasons"] = reasons
        qc["qc_pass"] = not reasons
        result[sample] = qc
    if set(result) != set(samples):
        raise ValueError("Missing sample QC rows: " + ", ".join(sorted(set(samples) - set(result))))
    return result


def read_background(path, family):
    result = {}
    if not path:
        return result
    for row in table(path, ("family", *KEY_FIELDS, "error_rate", "overdispersion", "n_controls", "model_status")):
        if row["family"] != family:
            continue
        key = allele(row)
        rate = number(row["error_rate"], "error_rate")
        rho = number(row["overdispersion"], "overdispersion")
        if not 0 < rate < 1 or not 0 <= rho < 1:
            raise ValueError("Background requires 0 < error_rate < 1 and 0 <= overdispersion < 1")
        if key in result:
            raise ValueError("Duplicate background allele for family " + family)
        result[key] = dict(error_rate=rate, overdispersion=rho,
                           n_controls=integer(row["n_controls"], "n_controls"),
                           model_status=status(row["model_status"]))
    return result


def evaluate_counts(counts, model, cfg):
    if counts is None:
        return dict(state="unresolved", vaf=None, upper95=None, pvalue=None, depth=None)
    out = dict(counts, state="unresolved", vaf=None, upper95=None, pvalue=None)
    if not counts["depth"]:
        return out
    out["vaf"] = counts["alt_count"] / counts["depth"]
    out["upper95"] = binomial_upper_bound(counts["alt_count"], counts["depth"])
    if model:
        out["pvalue"] = background_pvalue(counts["alt_count"], counts["depth"], model["error_rate"], model["overdispersion"])
    if counts["depth"] < cfg["min_depth"] or not model:
        return out
    if out["vaf"] >= cfg["discovery_vaf"] and out["pvalue"] <= cfg["presence_alpha"]:
        out["state"] = "present"
    elif out["upper95"] < cfg["discovery_vaf"] and out["pvalue"] >= cfg["background_alpha"]:
        out["state"] = "background"
    return out


def classify(key, evidence, qc, model, cfg):
    usable_model = (model if model and model["model_status"] == "PASS" and model["n_controls"] >= cfg["min_controls"] else None)
    members = {role: evaluate_counts(evidence.get(role), usable_model, cfg) for role in ("father", "mother", "child")}
    state = tuple(members[role]["state"] for role in ("father", "mother", "child"))
    patterns = {
        ("background", "present", "present"): "maternal_transmitted",
        ("background", "background", "present"): "child_only",
        ("background", "present", "background"): "mother_only",
        ("present", "background", "present"): "father_child_shared_suspect",
        ("present", "background", "background"): "father_only",
        ("present", "present", "present"): "shared_all",
        ("present", "present", "background"): "parents_only",
        ("background", "background", "background"): "background_only",
    }
    pattern = patterns.get(state, "unresolved")
    mother, child = members["mother"], members["child"]
    # A near-homoplasmic ALT with measurable minor alleles remains heteroplasmic.
    # Only an effectively fixed ALT can trigger the sequence-identity override.
    for first, other in ((mother, child), (child, mother)):
        if (first["vaf"] is not None and first["vaf"] >= cfg["homoplasmy_vaf"]
                and first["state"] == "present" and other["state"] == "background"
                and binomial_upper_bound(first["depth"] - first["alt_count"], first["depth"]) < cfg["discovery_vaf"]
                and other.get("ref_count", 0) / other["depth"] >= cfg["homoplasmy_vaf"]):
            pattern = "homoplasmic_mismatch"
    chrom, pos, ref, alt = key
    kind = "SNV" if len(ref) == len(alt) == 1 else ("INDEL" if len(ref) != len(alt) else "MNV")
    reasons = []
    if not usable_model:
        reasons.append("background_model_unavailable")
    if any(pos <= site < pos + len(ref) for site in MASK):
        reasons.append("masked_position")
    if any(pos <= end and pos + len(ref) - 1 >= start for start, end in HOMOPOLYMERS):
        reasons.append("homopolymer_region")
    if "N" in ref + alt:
        reasons.append("ambiguous_allele")
    if kind != "SNV":
        reasons.append("non_snv_separate_review")
    for role, values in members.items():
        reasons.extend(role + "_" + reason for reason in qc[role]["qc_reasons"])
        if values["state"] == "unresolved":
            reasons.append(role + "_evidence_unresolved")
        if values.get("filter") != "PASS":
            reasons.append(role + "_caller_filter_not_pass")
        if values["vaf"] is not None and values["vaf"] >= cfg["discovery_vaf"]:
            if not values["alt_forward"] or not values["alt_reverse"]:
                reasons.append(role + "_single_strand")
            for name in ("numt_status", "recurrence_status"):
                if values[name] != "PASS":
                    reasons.append(role + "_" + name + "_" + values[name].lower())
    if pattern in ("father_child_shared_suspect", "homoplasmic_mismatch"):
        reasons.append(pattern)
    biological_qc_pass = not reasons
    maternal_informative = (biological_qc_pass and mother["vaf"] is not None
                            and cfg["transmission_min_vaf"] <= mother["vaf"] <= cfg["transmission_max_vaf"]
                            and pattern in ("maternal_transmitted", "mother_only"))
    if pattern == "child_only":
        if mother["upper95"] is None or mother["upper95"] >= cfg["maternal_max_vaf"]:
            reasons.append("maternal_bound_not_below_limit")
        if child["vaf"] >= cfg["homoplasmy_vaf"]:
            reasons.append("child_homoplasmic")
    endpoint_gates = pattern == "child_only" and not reasons
    candidate = endpoint_gates and child["vaf"] >= cfg["denovo_vaf"]
    sensitivity_05 = endpoint_gates and child["vaf"] >= 0.05
    sensitivity_10 = endpoint_gates and child["vaf"] >= 0.10
    if pattern == "child_only" and child["vaf"] < cfg["denovo_vaf"]:
        reasons.append("child_below_endpoint_vaf")
    reportable = {}
    for role, values in members.items():
        reportable[role] = bool(biological_qc_pass and values["state"] == "present"
                               and cfg["reportable_vaf"] <= values["vaf"] < cfg["homoplasmy_vaf"]
                               and qc[role]["mtcn"] >= cfg["reportable_min_mtcn"])
    return dict(chrom=chrom, pos=pos, ref=ref, alt=alt, variant_class=kind,
                pattern=pattern, members=members, reasons=sorted(set(reasons)),
                child_only_candidate=candidate, sensitivity_05=sensitivity_05,
                sensitivity_10=sensitivity_10,
                maternal_informative=bool(maternal_informative), reportable=reportable,
                background=model, background_usable=bool(usable_model))


def display(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return str(int(value))
    if isinstance(value, float):
        return format(value, ".12g")
    return str(value)


def write_table(path, rows, fields):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({field: display(row.get(field)) for field in fields} for row in rows)


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return dict(path=str(Path(path).resolve()), sha256=h.hexdigest())


def write_vcf(path, rows, people, family):
    contigs = sorted({row["chrom"] for row in rows}) or ["chrM"]
    with open(path, "w") as handle:
        handle.write('##fileformat=VCFv4.3\n##source=TriosCompass_mtDNA_' + VERSION + '\n')
        handle.write('##reference=NC_012920.1\n')
        for contig in contigs:
            handle.write(f'##contig=<ID={contig},length=16569>\n')
        handle.write('##FILTER=<ID=REVIEW,Description="Evidence unavailable or review criteria not met; see REASONS">\n')
        for key, num, typ, description in (
                ("PATTERN", "1", "String", "Observed trio pattern; child_only does not establish germline origin"),
                ("CHILD_ONLY_CANDIDATE", "0", "Flag", "Passes configured candidate endpoint gates; requires validation"),
                ("MB95", "1", "Float", "One-sided 95 percent exact binomial maternal ALT fraction upper bound; not error corrected"),
                ("REASONS", ".", "String", "Evidence and review reasons")):
            handle.write(f'##INFO=<ID={key},Number={num},Type={typ},Description="{description}">\n')
        for key, num, typ, description in (
                ("DP", "1", "Integer", "Filtered total depth including other alleles"),
                ("AD", "R", "Integer", "Reference and this alternate allele counts"),
                ("ADF", "R", "Integer", "Forward reference and alternate counts"),
                ("ADR", "R", "Integer", "Reverse reference and alternate counts"),
                ("AF", "A", "Float", "Alternate count divided by DP")):
            handle.write(f'##FORMAT=<ID={key},Number={num},Type={typ},Description="{description}">\n')
        handle.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *people.values()]) + "\n")
        for row in rows:
            info = ["PATTERN=" + row["pattern"]]
            bound = row["members"]["mother"]["upper95"]
            if bound is not None:
                info.append("MB95=" + display(bound))
            if row["child_only_candidate"]:
                info.append("CHILD_ONLY_CANDIDATE")
            if row["reasons"]:
                info.append("REASONS=" + ",".join(row["reasons"]))
            values = []
            for role in people:
                c = row["members"][role]
                if c["depth"] is None:
                    values.append(".:.:.:.:.")
                else:
                    values.append(":".join([str(c["depth"]), f'{c["ref_count"]},{c["alt_count"]}',
                                           f'{c["ref_forward"]},{c["alt_forward"]}', f'{c["ref_reverse"]},{c["alt_reverse"]}',
                                           display(c["vaf"]) if c["vaf"] is not None else "."]))
            handle.write("\t".join([row["chrom"], str(row["pos"]), ".", row["ref"], row["alt"], ".",
                                    "REVIEW" if row["reasons"] else "PASS", ";".join(info), "DP:AD:ADF:ADR:AF", *values]) + "\n")


def analyze(args):
    cfg = settings(json.loads(args.settings_json))
    people = read_pedigree(args.ped, args.family)
    counts = read_counts(args.counts, people.values())
    qcs = read_qc(args.sample_qc, people.values(), cfg)
    backgrounds = read_background(args.background, args.family)
    keys = sorted({key for sample, key in counts})
    rows = [classify(key, {role: counts.get((sample, key)) for role, sample in people.items()},
                     {role: qcs[sample] for role, sample in people.items()}, backgrounds.get(key), cfg) for key in keys]
    flat = []
    for row in rows:
        item = {k: row[k] for k in ("chrom", "pos", "ref", "alt", "variant_class", "pattern", "child_only_candidate", "sensitivity_05", "sensitivity_10", "maternal_informative")}
        item["family"] = args.family
        item["reasons"] = ";".join(row["reasons"]) or "PASS"
        item["background_usable"] = row["background_usable"]
        for name in ("error_rate", "overdispersion", "n_controls", "model_status"):
            item[name] = row["background"].get(name) if row["background"] else None
        for role, values in row["members"].items():
            item[role + "_sample"] = people[role]
            for name in (*COUNT_FIELDS, "alt_count", "ref_count", "vaf", "upper95", "pvalue", "state", "filter", "numt_status", "recurrence_status"):
                item[role + "_" + name] = values.get(name)
            item[role + "_reportable"] = row["reportable"][role]
        flat.append(item)
    fields = ["family", *KEY_FIELDS, "variant_class", "pattern", "child_only_candidate", "sensitivity_05", "sensitivity_10", "maternal_informative", "reasons", "background_usable", "error_rate", "overdispersion", "n_controls", "model_status"]
    for role in people:
        fields.extend(role + "_" + name for name in ("sample", *COUNT_FIELDS, "alt_count", "ref_count", "vaf", "upper95", "pvalue", "state", "filter", "numt_status", "recurrence_status", "reportable"))
    sample_rows = []
    for role, sample in people.items():
        item = dict(qcs[sample], family=args.family, role=role)
        item["qc_reasons"] = ";".join(item["qc_reasons"]) or "PASS"
        item["reportable_heteroplasmies"] = sum(row["reportable"][role] for row in rows)
        item["homoplasmic_alleles"] = sum(row["members"][role]["vaf"] is not None and row["members"][role]["vaf"] >= cfg["homoplasmy_vaf"] for row in rows)
        sample_rows.append(item)
    summary = dict(schema_version=1, module_version=VERSION, family=args.family, samples=people,
                   thresholds=cfg, allele_count=len(rows), child_only_candidates=sum(row["child_only_candidate"] for row in rows),
                   sensitivity_05=sum(row["sensitivity_05"] for row in rows), sensitivity_10=sum(row["sensitivity_10"] for row in rows),
                   informative_maternal_sites=sum(row["maternal_informative"] for row in rows),
                   review_alleles=sum(bool(row["reasons"]) for row in rows),
                   pattern_counts={p: sum(row["pattern"] == p for row in rows) for p in sorted({row["pattern"] for row in rows})},
                   sample_qc=sample_rows, callable_site_alleles=None,
                   maternal_interval_method="one-sided 95% exact binomial (Clopper-Pearson); not error corrected",
                   limitations=["Imported evidence; raw-read processing and error-model fitting are external.",
                                "Child-only in sampled blood does not establish germline de novo origin.",
                                "Candidate-union evidence cannot establish a callable genome-wide denominator.",
                                "mtCN is a depth ratio and is not corrected for blood-cell composition."],
                   provenance={key: digest(value) for key, value in dict(ped=args.ped, counts=args.counts, sample_qc=args.sample_qc, background=args.background).items() if value})
    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".mtdna-", dir=prefix.parent) as temporary:
        root = Path(temporary)
        write_table(root / "variants.tsv", flat, fields)
        write_table(root / "qc.tsv", sample_rows, list(sample_rows[0]))
        write_vcf(root / "vcf", rows, people, args.family)
        (root / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
        for suffix in ("variants.tsv", "qc.tsv", "vcf", "summary.json"):
            os.replace(root / suffix, str(prefix) + "." + suffix)
    return summary


def aggregate(args):
    summaries = []
    families = set()
    for path in args.summaries:
        with open(path) as handle:
            summary = json.load(handle)
        if summary.get("schema_version") != 1 or summary["family"] in families:
            raise ValueError("Incompatible or duplicate family summary")
        families.add(summary["family"])
        summaries.append(summary)
    rows = []
    multiqc = {}
    for summary in sorted(summaries, key=lambda s: s["family"]):
        for qc in summary["sample_qc"]:
            rows.append(dict(qc, child_only_candidates=summary["child_only_candidates"], review_alleles=summary["review_alleles"]))
            multiqc[summary["family"] + ":" + qc["sample"]] = {k: qc[k] for k in ("mtcn", "qc_pass", "contamination_mt", "contamination_nuclear", "reportable_heteroplasmies", "homoplasmic_alleles")}
    if not rows:
        raise ValueError("At least one family summary is required")
    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    write_table(str(prefix) + ".cohort.tsv", rows, list(rows[0]))
    content = dict(id="trioscompass_mtdna", section_name="mtDNA evidence QC", plot_type="table",
                   description="Imported trio evidence. Child-only candidates require independent validation; counts are not germline mutation rates.", data=multiqc)
    Path(str(prefix) + "_mqc.json").write_text(json.dumps(content, indent=2, allow_nan=False) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    analysis = commands.add_parser("analyze")
    for name in ("ped", "family", "counts", "sample-qc", "output-prefix"):
        analysis.add_argument("--" + name, required=True)
    analysis.add_argument("--background")
    analysis.add_argument("--settings-json", default="{}")
    aggregation = commands.add_parser("aggregate")
    aggregation.add_argument("--summaries", nargs="+", required=True)
    aggregation.add_argument("--output-prefix", required=True)
    args = parser.parse_args(argv)
    try:
        (analyze if args.command == "analyze" else aggregate)(args)
    except (ValueError, OSError, KeyError) as error:
        parser.exit(2, "mtDNA: " + str(error) + "\n")


if __name__ == "__main__":
    main()
