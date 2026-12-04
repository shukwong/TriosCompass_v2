"""Gather coordinate-sorted mosaic evidence and write a three-sample research VCF."""
import argparse
from collections import Counter
import contextlib
import csv
import gzip
import io
import json
from pathlib import Path
import tempfile
from urllib.parse import quote

import pysam


ROLES = ("child", "father", "mother")
TIERS = {"PASS", "REVIEW", "REJECT"}
UNRESOLVED_FILTERS = {
    "insufficient_or_extreme_depth": ("UNRESOLVED_DEPTH", "Unresolved because of insufficient or extreme trio depth"),
    "conflicting_trio_evidence": ("UNRESOLVED_CONFLICT", "Unresolved because the trio evidence conflicts"),
}
FORMAT = {
    "AD": ("R", "Integer", "Independent reference and alternate fragment counts"),
    "DP": (1, "Integer", "Total A/C/G/T fragment depth"),
    "OD": (1, "Integer", "Fragments supporting a third allele"),
    "AF": (1, "Float", "Alternate fraction among usable fragments"),
    "CI": (2, "Float", "Lower and upper endpoints of fragment allele fraction interval"),
    "ADFWD": (1, "Integer", "Forward alternate fragments"),
    "ADREV": (1, "Integer", "Reverse alternate fragments"),
}


def create_header(reference, family, sample_ids):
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
    for tag, fields in FORMAT.items():
        header.formats.add(tag, *fields)
    for sample in sample_ids:
        header.add_sample(sample)
    return header


def number(value):
    return None if value in {"", ".", "NA", "nan"} else float(value)


def write_variant(out, row, sample_ids):
    pos = int(row["pos"])
    rec = out.new_record(contig=row["chrom"], start=pos-1, stop=pos,
                         alleles=(row["ref"], row["alt"]))
    rec.filter.add(row["tier"])
    rec.info["CLASS"] = row["classification"]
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


def gather(args, prefix):
    sample_ids = (args.child_id, args.father_id, args.mother_id)
    if len(set(sample_ids)) != 3:
        raise ValueError("Mosaic reporting requires three distinct sample IDs")
    header = create_header(args.reference, args.family, sample_ids)
    rank = {name: i for i, name in enumerate(header.contigs)}
    counts = Counter()
    columns = None
    prev = (-1, 0)
    at_site = set()
    with contextlib.ExitStack() as stack:
        vcf = stack.enter_context(pysam.VariantFile(str(prefix) + ".vcf.gz", "wz", header=header))
        compressed = pysam.BGZFile(str(prefix) + ".evidence.tsv.gz", "wb")
        table = stack.enter_context(io.TextIOWrapper(compressed, encoding="utf-8", newline=""))
        for path in args.shards:
            opener = gzip.open if str(path).endswith(".gz") else open
            with opener(path, "rt", newline="") as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                if columns is None:
                    columns = reader.fieldnames
                    if not columns or not {"chrom", "pos", "ref", "alt", "tier", "classification"} <= set(columns):
                        raise ValueError(f"Invalid mosaic evidence header in {path}")
                    writer = csv.DictWriter(table, columns, delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                elif columns != reader.fieldnames:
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
                    writer.writerow(row)
                    counts[row["tier"], row["classification"]] += 1
                    if row["tier"] != "REJECT":
                        write_variant(vcf, row, sample_ids)
    pysam.tabix_index(str(prefix) + ".vcf.gz", preset="vcf", force=True)
    totals = {
        "family": args.family, "roles": dict(zip(ROLES, sample_ids)), "reference": str(args.reference),
        "n_shards": len(args.shards), "total_evidence": sum(counts.values()),
        "counts": [{"tier": k[0], "classification": k[1], "count": n}
                   for k, n in sorted(counts.items())],
    }
    if args.provenance_json:
        totals["configuration"] = json.loads(args.provenance_json)
    if args.callable_beds:
        totals["coverage_callable_bp"] = merge_callable(args.callable_beds, str(prefix) + ".callable.bed.gz", rank)
        totals["coverage_callable_method"] = "samtools depth -s -q20 -Q30 -G0x800; per-person depth 20..200"
    Path(str(prefix) + ".summary.json").write_text(json.dumps(totals, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--family", required=True)
    for role in ROLES:
        parser.add_argument(f"--{role}-id", required=True)
    parser.add_argument("--shards", nargs="+", required=True)
    parser.add_argument("--provenance-json", default="", help="Input paths and effective settings")
    parser.add_argument("--callable-beds", nargs="+", help="Core-ordered, trio depth-eligible BED files")
    parser.add_argument("--output-prefix", required=True, type=Path)
    args = parser.parse_args()
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output_prefix.parent) as stage:
        prefix = Path(stage) / args.output_prefix.name
        gather(args, prefix)
        suffixes = [".evidence.tsv.gz", ".vcf.gz", ".vcf.gz.tbi"]
        if args.callable_beds:
            suffixes.append(".callable.bed.gz")
        for suffix in [*suffixes, ".summary.json"]:
            Path(str(prefix) + suffix).replace(str(args.output_prefix) + suffix)


if __name__ == "__main__":
    main()
