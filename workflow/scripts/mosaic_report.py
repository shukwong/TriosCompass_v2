"""Gather coordinate-sorted mosaic evidence and write a three-sample research VCF."""
import argparse
from collections import Counter, deque
import contextlib
import csv
import gzip
import hashlib
import io
import json
import logging
from pathlib import Path
import tempfile
from urllib.parse import quote

import pysam

from mosaic_snv import (available_mapq, guard_candidate_phase, mean_ratio_interval, normalized_depth_intervals, normalized_depth_ratios,
                        relative_depth_outlier, sample_depth_medians)


ROLES = ("child", "father", "mother")
PARENTAL_ROLES = {"paternal_mosaic": "father", "maternal_mosaic": "mother"}
# NCBI Gene GRCh38 primary assembly intervals (1-based, inclusive).
# SHA-256 is over the uppercase interval sequence without whitespace.
GRCH38_IG = {
    "2": ("IGK", 88857361, 90235368, 242193529,
          "9d5d0d8d56269edba707114badae5d351f4165f325c4f9c87414c815bce2a572"),
    "14": ("IGH", 105586437, 106879844, 107043718,
           "495fa22ac9cf35069beea5c4878ec4437241e650de7dd0ea4d42df8ea925bb2c"),
    "22": ("IGL", 22026076, 22922913, 50818468,
           "ea80fbaa1d86a7238e63e200ad43b137887629c5e99b0ab99ea30b5176be617f"),
}
REL_DP_FIELDS = ("parent_rel_dp", "parent_to_child_dp", "parent_to_other_parent_dp")
CI_FIELDS = ("parent_rel_dp_ci_low", "parent_rel_dp_ci_high")
NORM_DP_FIELDS = ("parent_norm_dp", "parent_norm_to_child_dp", "parent_norm_to_other_parent_dp")
NORM_CI_FIELDS = ("parent_norm_dp_ci_low", "parent_norm_dp_ci_high")
PAIR_CI_FIELDS = ("parent_norm_to_child_dp_ci_low", "parent_norm_to_child_dp_ci_high",
                  "parent_norm_to_other_parent_dp_ci_low", "parent_norm_to_other_parent_dp_ci_high")
PARENT_GATE_REASONS = {"parent_normalized_mean_ci_depth_outlier", "parent_normalized_pairwise_ci_depth_outlier",
                       "parent_normalized_mean_depth_outlier", "parent_normalized_pairwise_depth_outlier",
                       "parent_alt_mapq_unavailable", "parent_alt_mapq_below_minimum"}
CHILD_GATE_REASONS = {"child_alt_mapq_unavailable", "child_alt_mapq_below_minimum"}
CONTEXT_FIELDS = ("parent_cluster", "parent_nearby", "ig_locus", "ig_locus_unverified", *REL_DP_FIELDS, *CI_FIELDS,
                  "parent_depth_outlier", "parent_low_alt_mapq", *NORM_DP_FIELDS, *NORM_CI_FIELDS, *PAIR_CI_FIELDS,
                  "parent_norm_depth_outlier", "parent_norm_pair_outlier", "parent_alt_mapq_unavailable",
                  "child_low_alt_mapq", "child_alt_mapq_unavailable")
CLUSTER_BP = 150
TIERS = {"PASS", "REVIEW", "REJECT"}
UNRESOLVED_FILTERS = {
    "insufficient_or_extreme_depth": ("UNRESOLVED_DEPTH", "Unresolved because of insufficient or extreme trio depth"),
    "conflicting_trio_evidence": ("UNRESOLVED_CONFLICT", "Unresolved because the trio evidence conflicts"),
}
FORMAT = {
    "AD": ("R", "Integer", "Independent reference and alternate fragment counts"),
    "DP": (1, "Integer", "Total A/C/G/T fragment depth"),
    "AMQ": (1, "Float", "Median mapping quality of usable alternate fragments"),
    "RMQ": (1, "Float", "Median mapping quality of usable reference fragments"),
    "OD": (1, "Integer", "Fragments supporting a third allele"),
    "AF": (1, "Float", "Alternate fraction among usable fragments"),
    "CI": (2, "Float", "Lower and upper endpoints of fragment allele fraction interval"),
    "ADFWD": (1, "Integer", "Forward alternate fragments"),
    "ADREV": (1, "Integer", "Reverse alternate fragments"),
}


def verified_ig_loci(reference, status=None):
    loci = {}
    checks = {entry[0]: {} for entry in GRCH38_IG.values()}
    with pysam.FastaFile(str(reference)) as fasta:
        for contig, length in zip(fasta.references, fasta.lengths):
            expected = GRCH38_IG.get(contig.removeprefix("chr"))
            if expected is None:
                continue
            name, start, end, expected_length, digest = expected
            outcome = "length_mismatch"
            if length == expected_length:
                outcome = "sequence_mismatch"
                sequence = fasta.fetch(contig, start - 1, end).upper().encode("ascii")
                if hashlib.sha256(sequence).hexdigest() == digest:
                    loci[contig] = (name, start, end)
                    outcome = "verified"
            checks[name][contig] = outcome
    for name, contigs in checks.items():
        if not contigs:
            contigs["."] = "contig_missing"
        for contig, outcome in contigs.items():
            if outcome != "verified":
                logging.warning("IG annotation unavailable for %s (%s) in %s: %s", name, contig, reference, outcome)
    if status is not None:
        status.update(checks)
    return loci


def create_header(reference, family, sample_ids, ig_loci=()):
    header = pysam.VariantHeader()
    header.add_meta("source", value="TriosCompass_mosaic_snv")
    header.add_meta("family", value=quote(family, safe="._-"))
    header.add_meta("reference", value=str(reference))
    with pysam.FastaFile(str(reference)) as fasta:
        for contig, length in zip(fasta.references, fasta.lengths):
            header.contigs.add(contig, length=length)
    header.filters.add("REVIEW", None, None, "Candidate requiring additional review")
    for name, description in UNRESOLVED_FILTERS.values():
        header.filters.add(name, None, None, description)
    header.info.add("CLASS", 1, "String", "Trio classification")
    header.info.add("REASON", ".", "String", "Reasons for the evidence tier")
    header.info.add("SOURCE", ".", "String", "Discovery routes that nominated this allele")
    header.info.add("M2STATUS", 1, "String", "Raw child Mutect2 allele status: absent, eligible, above_child_af_cutoff, or zero_alt_support")
    header.info.add("M2FILTER", ".", "String", "Filter labels supplied by the input Mutect2 VCF when present; native discovery is unfiltered")
    header.info.add("PARENT_CLUSTER", 0, "Flag",
                    f"Another parental PASS allele in this family lies within {CLUSTER_BP} bp")
    header.info.add("PARENT_NEARBY", 0, "Flag",
                    f"Another parental PASS or REVIEW allele in this family lies within {CLUSTER_BP} bp")
    header.info.add("PARENT_REL_DP", 3, "Float",
                    "Raw carrier fragment DP divided by the mean of the two relatives, child, and opposite parent respectively")
    header.info.add("PARENT_REL_DP_CI", 2, "Float",
                    "Approximate 95% sampling interval for raw carrier to mean relative depth under independent Poisson counts")
    header.info.add("PARENT_DEPTH_OUTLIER", 0, "Flag",
                    "Raw carrier to mean relative fragment depth ratio below 0.7 or above 1.4")
    header.info.add("PARENT_NORM_DP", 3, "Float",
                    "Carrier depth divided by mean-relative, child and opposite-parent depth after dividing each site DP by its own genome-wide autosomal median")
    header.info.add("PARENT_NORM_DP_CI", 2, "Float",
                    "Approximate 95% sampling interval for normalized carrier to mean relative depth, assuming independent Poisson site counts and fixed sample medians")
    header.info.add("PARENT_NORM_PAIR_CI", 4, "Float",
                    "Marginal 95% intervals for normalized carrier/child (low,high) and carrier/opposite parent (low,high)")
    header.info.add("PARENT_NORM_DEPTH_OUTLIER", 0, "Flag", "Normalized mean-relative ratio outside [0.7, 1.4]")
    header.info.add("PARENT_NORM_PAIR_OUTLIER", 0, "Flag", "Either normalized pairwise ratio outside [0.7, 1.4]")
    header.info.add("PARENT_ALT_MAPQ_UNAVAILABLE", 0, "Flag", "No known ALT fragment MAPQ in the transmitting parent")
    header.info.add("PARENT_LOW_ALT_MAPQ", 0, "Flag", "Transmitting parent's median ALT fragment mapping quality below 50")
    header.info.add("CHILD_ALT_MAPQ_UNAVAILABLE", 0, "Flag", "No known child ALT fragment MAPQ at this mosaic candidate")
    header.info.add("CHILD_LOW_ALT_MAPQ", 0, "Flag", "Child's median ALT fragment mapping quality below 50 at this mosaic candidate")
    header.info.add("IG_LOCUS_UNVERIFIED", 0, "Flag",
                    "Position overlaps a nominal GRCh38 IG interval whose length or sequence did not verify on this reference")
    header.info.add("IG_LOCUS", 1, "String", "Overlapping sequence-verified GRCh38 immunoglobulin locus")
    header.add_meta("verified_GRCh38_IG_loci", value=",".join(sorted(ig_loci)) or "none")
    for tag, fields in FORMAT.items():
        header.formats.add(tag, *fields)
    for sample in sample_ids:
        header.add_sample(sample)
    return header


def number(value):
    return None if value in {None, "", ".", "NA", "nan"} else float(value)


def median_mapq(row, role, allele):
    if int(row.get(f"{role}_{allele}", 0)):
        return available_mapq(row.get(f"{role}_{allele}_mapq"))
    return None


def annotate_alt_mapq(row, role, prefix):
    mq = median_mapq(row, role, "alt")
    row[prefix + "_alt_mapq_unavailable"] = int(mq is None)
    if mq is not None:
        row[prefix + "_low_alt_mapq"] = int(mq < 50)


def write_variant(out, row, sample_ids):
    pos = int(row["pos"])
    rec = out.new_record(contig=row["chrom"], start=pos-1, stop=pos,
                         alleles=(row["ref"], row["alt"]))
    rec.filter.add(row["tier"])
    rec.info["CLASS"] = row["classification"]
    for tag in ("IG_LOCUS_UNVERIFIED", "PARENT_CLUSTER", "PARENT_NEARBY", "PARENT_DEPTH_OUTLIER", "PARENT_LOW_ALT_MAPQ",
                "PARENT_NORM_DEPTH_OUTLIER", "PARENT_NORM_PAIR_OUTLIER", "PARENT_ALT_MAPQ_UNAVAILABLE",
                "CHILD_LOW_ALT_MAPQ", "CHILD_ALT_MAPQ_UNAVAILABLE"):
        if row.get(tag.lower()) in (1, "1"):
            rec.info[tag] = True
    if row.get("ig_locus") not in (None, "", "."):
        rec.info["IG_LOCUS"] = row["ig_locus"]
    for tag, fields in (("PARENT_REL_DP", REL_DP_FIELDS), ("PARENT_REL_DP_CI", CI_FIELDS),
                        ("PARENT_NORM_DP", NORM_DP_FIELDS), ("PARENT_NORM_DP_CI", NORM_CI_FIELDS),
                        ("PARENT_NORM_PAIR_CI", PAIR_CI_FIELDS)):
        values = tuple(number(row.get(field)) for field in fields)
        if any(value is not None for value in values):
            rec.info[tag] = values
    reasons = row["reason"].split(",")
    rec.info["REASON"] = reasons
    rec.info["SOURCE"] = row["sources"].split(",")
    if row["tier"] == "REVIEW" and row["classification"] == "unresolved":
        for reason in reasons:
            if reason in UNRESOLVED_FILTERS:
                rec.filter.add(UNRESOLVED_FILTERS[reason][0])
    # Older evidence shards have no raw Mutect2 status. Never infer it from nomination.
    if row.get("mutect_status"):
        rec.info["M2STATUS"] = row["mutect_status"]
    if row.get("mutect_filters") not in (None, "", "."):
        rec.info["M2FILTER"] = [quote(value, safe="._-+|") for value in row["mutect_filters"].split(",")]
    for role, sample in zip(ROLES, sample_ids):
        call = rec.samples[sample]
        call["DP"] = int(row[role + "_dp"])
        call["AD"] = (int(row[role + "_ref"]), int(row[role + "_alt"]))
        call["OD"] = int(row[role + "_other"])
        for allele, tag in (("alt", "AMQ"), ("ref", "RMQ")):
            mq = median_mapq(row, role, allele)
            if mq is not None:
                call[tag] = mq
        if call["DP"] == 0:
            call["AF"] = None
            call["CI"] = (None, None)
        else:
            call["AF"] = number(row[role + "_vaf"])
            call["CI"] = (number(row[role + "_ci_low"]), number(row[role + "_ci_high"]))
        call["ADFWD"] = int(row[role + "_alt_forward"])
        call["ADREV"] = int(row[role + "_alt_reverse"])
    out.write(rec)


def merge_callable(paths, dest, rank):
    """Merge adjoining 0-based half-open depth-eligible intervals; reject overlaps."""
    total = 0
    current = None
    with gzip.open(dest, "wt") as out:
        for path in paths:
            with open(path) as stream:
                for line in stream:
                    name, a, b = line.rstrip().split("\t")
                    start, end = int(a), int(b)
                    if start < 0 or end <= start or name not in rank:
                        raise ValueError(f"Invalid interval in {path}: {line!r}")
                    if current:
                        chrom, lo, hi = current
                        if rank[name] < rank[chrom] or (chrom == name and start < hi):
                            raise ValueError(f"Overlapping or unordered intervals in {path}")
                        if chrom == name and start == hi:
                            current = (chrom, lo, end)
                            total += end - start
                            continue
                        print(chrom, lo, hi, sep="\t", file=out)
                    current = (name, start, end)
                    total += end - start
        if current:
            print(*current, sep="\t", file=out)
    return total


def annotate_parent_clusters(rows):
    """Look ahead across shard boundaries to mark both members of each close pair."""
    pending = deque()
    previous = {}
    for row in rows:
        chrom, pos = row["chrom"], int(row["pos"])
        while pending and (pending[0]["chrom"] != chrom or pos - int(pending[0]["pos"]) > CLUSTER_BP):
            yield pending.popleft()
        row["parent_cluster"] = row["parent_nearby"] = 0
        if row["classification"] in PARENTAL_ROLES and row["tier"] in {"PASS", "REVIEW"}:
            flags = ("parent_nearby", "parent_cluster") if row["tier"] == "PASS" else ("parent_nearby",)
            for flag in flags:
                last = previous.get(flag)
                if last is not None and last["chrom"] == chrom and pos - int(last["pos"]) <= CLUSTER_BP:
                    last[flag] = row[flag] = 1
                previous[flag] = row
            pending.append(row)
        elif pending:
            pending.append(row)
        else:
            yield row
    yield from pending


def annotate_context(row, ig_loci, trio_depth_medians=None):
    """Add evidence for manual review, retaining the classifier's tier and reasons."""
    locus = ig_loci.get(row["chrom"])
    row["ig_locus"] = locus[0] if locus and locus[1] <= int(row["pos"]) <= locus[2] else "."
    expected = GRCH38_IG.get(row["chrom"].removeprefix("chr"))
    row["ig_locus_unverified"] = int(locus is None and expected is not None and expected[1] <= int(row["pos"]) <= expected[2])
    role = PARENTAL_ROLES.get(row["classification"])
    if role is not None or row["classification"] == "child_mosaic":
        annotate_alt_mapq(row, "child", "child")
    if role is None:
        return
    depth = int(row[f"{role}_dp"])
    child = int(row["child_dp"])
    other = int(row["mother_dp" if role == "father" else "father_dp"])
    relatives = child + other
    if child:
        row["parent_to_child_dp"] = depth / child
    if other:
        row["parent_to_other_parent_dp"] = depth / other
    if relatives:
        ratio = 2 * depth / relatives
        row["parent_rel_dp"] = ratio
        row["parent_depth_outlier"] = int(ratio < 0.7 or ratio > 1.4)
        row.update(zip(CI_FIELDS, mean_ratio_interval(depth, relatives, 2)))
    if trio_depth_medians is not None:
        carrier = ROLES.index(role)
        depths = [int(row[r + "_dp"]) for r in ROLES]
        ratios = normalized_depth_ratios(depths, trio_depth_medians, carrier)
        row.update((field, value) for field, value in zip(NORM_DP_FIELDS, ratios) if value is not None)
        if ratios[0] is not None:
            row["parent_norm_depth_outlier"] = int(relative_depth_outlier(ratios[:1]))
        intervals = normalized_depth_intervals(depths, trio_depth_medians, carrier)
        for interval, fields in zip(intervals, (NORM_CI_FIELDS, PAIR_CI_FIELDS[:2], PAIR_CI_FIELDS[2:])):
            if interval is not None:
                row.update(zip(fields, interval))
        if None not in ratios[1:]:
            row["parent_norm_pair_outlier"] = int(relative_depth_outlier(ratios[1:]))
    annotate_alt_mapq(row, role, "parent")


def median_depth(frequencies, total):
    """Median of a nonempty integer depth histogram, including zero depths."""
    left, right = (total - 1) // 2, total // 2
    seen = 0
    for depth, count in sorted(frequencies.items()):
        if seen <= left < seen + count:
            lower = depth
        seen += count
        if seen > right:
            return (lower + depth) / 2


def gather(args, prefix):
    sample_ids = (args.child_id, args.father_id, args.mother_id)
    if len(set(sample_ids)) != 3:
        raise ValueError("Mosaic reporting requires three distinct sample IDs")
    trio_table = getattr(args, "trio_depth_table", None)
    config = json.loads(args.provenance_json) if args.provenance_json else {}
    depth_required = config.get("parent_relative_depth_mode", "off") != "off"
    if depth_required and not trio_table:
        raise ValueError("Enabled parental relative depth gate requires a trio depth table")
    medians = None
    missing_depth_reason = None
    if trio_table:
        try:
            medians = sample_depth_medians(trio_table, sample_ids)
        except (OSError, ValueError) as exc:
            if depth_required:
                raise
            missing_depth_reason = str(exc)
            logging.warning("Normalized parental site depth unavailable: %s", exc)
    ig_status = {}
    ig_loci = verified_ig_loci(args.reference, ig_status)
    header = create_header(args.reference, args.family, sample_ids, [loc[0] for loc in ig_loci.values()])
    rank = {name: i for i, name in enumerate(header.contigs)}
    counts = Counter()
    parent_gate_reasons = Counter()
    child_gate_reasons = Counter()
    phase_guard_reasons = Counter()
    parent_depths = {"father": Counter(), "mother": Counter()}

    def ordered_rows():
        prev = (-1, 0)
        at_site = set()
        for path in args.shards:
            opener = gzip.open if str(path).endswith(".gz") else open
            with opener(path, "rt", newline="") as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                if reader.fieldnames != columns:
                    raise ValueError(f"Evidence schema changed in {path}")
                for row in reader:
                    site = (rank[row["chrom"]], int(row["pos"]))
                    allele = (row["ref"], row["alt"])
                    if site < prev:
                        raise ValueError(f"Shards are out of reference order at {site} in {path}")
                    if site != prev:
                        at_site.clear()
                    if allele in at_site or row["tier"] not in TIERS:
                        raise ValueError(f"Duplicate allele or invalid tier in {path}: {site} {allele}")
                    at_site.add(allele)
                    prev = site
                    for field in prior_context:
                        del row[field]
                    yield row

    first = args.shards[0]
    opener = gzip.open if str(first).endswith(".gz") else open
    with opener(first, "rt", newline="") as stream:
        columns = csv.DictReader(stream, delimiter="\t").fieldnames
    if not columns or not {"chrom", "pos", "ref", "alt", "tier", "classification"} <= set(columns):
        raise ValueError(f"Invalid mosaic evidence header in {first}")
    prior_context = set(columns).intersection(CONTEXT_FIELDS)
    clustered = nearby_pass = 0
    with contextlib.ExitStack() as stack:
        vcf = stack.enter_context(pysam.VariantFile(str(prefix) + ".vcf.gz", "wz", header=header))
        compressed = pysam.BGZFile(str(prefix) + ".evidence.tsv.gz", "wb")
        table = stack.enter_context(io.TextIOWrapper(compressed, encoding="utf-8", newline=""))
        fields = columns + [field for field in CONTEXT_FIELDS if field not in columns]
        writer = csv.DictWriter(table, fields, delimiter="\t", lineterminator="\n", restval=".")
        writer.writeheader()
        for row in annotate_parent_clusters(guard_candidate_phase(ordered_rows())):
            annotate_context(row, ig_loci, medians)
            reasons = row["reason"].split(",")
            parent_gate_reasons.update(PARENT_GATE_REASONS.intersection(reasons))
            child_gate_reasons.update(CHILD_GATE_REASONS.intersection(reasons))
            phase_guard_reasons.update(reason for reason in reasons if reason.startswith("candidate_phase_marker_"))
            writer.writerow(row)
            clustered += row["parent_cluster"]
            if row["tier"] == "PASS":
                nearby_pass += row["parent_nearby"]
            for role, depths in parent_depths.items():
                depths[int(row[role + "_dp"])] += 1
            counts[row["tier"], row["classification"]] += 1
            if row["tier"] != "REJECT":
                write_variant(vcf, row, sample_ids)
    pysam.tabix_index(str(prefix) + ".vcf.gz", preset="vcf", force=True)
    totals = {
        "family": args.family, "roles": dict(zip(ROLES, sample_ids)), "reference": str(args.reference),
        "n_shards": len(args.shards), "total_evidence": sum(counts.values()),
        "clustered_parental_pass": clustered, "parental_pass_near_pass_or_review": nearby_pass,
        "verified_grch38_ig_loci": sorted(loc[0] for loc in ig_loci.values()),
        "grch38_ig_verification": ig_status,
        "trio_depth_table": str(trio_table) if trio_table else None,
        "trio_autosomal_median_depth": dict(zip(sample_ids, medians)) if medians else None,
        "parent_context_review_reasons": dict(sorted(parent_gate_reasons.items())),
        "child_context_review_reasons": dict(sorted(child_gate_reasons.items())),
        "candidate_phase_guard": {
            "scope": "nominated_alleles_in_supplied_shards" if "phase_required_roles" in columns else "unavailable_legacy_shards",
            "review_reasons": dict(sorted(phase_guard_reasons.items())),
        },
        "counts": [{"tier": k[0], "classification": k[1], "count": n}
                   for k, n in sorted(counts.items())],
    }
    with open(str(prefix) + ".parent_fragment_depth.tsv", "w") as output:
        print("sample", "autosomal_median_depth", "candidate_alleles", sep="\t", file=output)
        for role, sample in zip(ROLES[1:], sample_ids[1:]):
            depths = parent_depths[role]
            n = sum(depths.values())
            if n:
                print(sample, median_depth(depths, n), n, sep="\t", file=output)
    if missing_depth_reason:
        totals["trio_depth_unavailable_reason"] = missing_depth_reason
    if args.provenance_json:
        totals["configuration"] = config
    if args.callable_beds:
        totals["coverage_callable_bp"] = merge_callable(args.callable_beds, str(prefix) + ".callable.bed.gz", rank)
        totals["coverage_callable_method"] = "samtools depth --input-fmt-option 'filter=mapq < 255' -s -q20 -Q30 -G0x800; per-person depth 20..200"
    Path(str(prefix) + ".summary.json").write_text(json.dumps(totals, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--family", required=True)
    for role in ROLES:
        parser.add_argument(f"--{role}-id", required=True)
    parser.add_argument("--shards", nargs="+", required=True)
    parser.add_argument("--trio-depth-table", help="Genome-wide QC medians for child, father and mother")
    parser.add_argument("--provenance-json", default="", help="Input paths and effective settings")
    parser.add_argument("--callable-beds", nargs="+", help="Core-ordered, trio depth-eligible BED files")
    parser.add_argument("--output-prefix", required=True, type=Path)
    args = parser.parse_args()
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output_prefix.parent) as stage:
        prefix = Path(stage) / args.output_prefix.name
        gather(args, prefix)
        suffixes = [".evidence.tsv.gz", ".vcf.gz", ".vcf.gz.tbi", ".parent_fragment_depth.tsv"]
        if args.callable_beds:
            suffixes.append(".callable.bed.gz")
        for suffix in [*suffixes, ".summary.json"]:
            Path(str(prefix) + suffix).replace(str(args.output_prefix) + suffix)


if __name__ == "__main__":
    main()
