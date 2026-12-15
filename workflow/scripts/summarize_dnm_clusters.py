#!/usr/bin/env python3
"""Summarize clustered and unclustered de novo variants for one trio."""

# Biowulf guidance for running this workflow: https://hpc.nih.gov/AGENTS.md
import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path


SUBSTITUTIONS = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
ORIGINS = ("maternal", "paternal", "mixed", "undetermined")
BASES = frozenset("ACGT")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
DEFAULT_DISTANCE = 46415


def called_alleles(ref, alts, allele_indices):
    """Yield selected concrete SNV and indel alleles."""
    if not ref or not set(ref) <= BASES:
        return
    for token in allele_indices:
        if token in (".", "0"):
            continue
        index = int(token)
        if not 1 <= index <= len(alts):
            raise ValueError(f"GT allele index {index} outside ALT list")
        alt = alts[index - 1]
        if not alt or alt == ref or not set(alt) <= BASES:
            continue
        if len(ref) == len(alt) == 1 or len(ref) != len(alt):
            yield alt


def read_child_calls(path):
    """Read the workflow's single-proband consensus VCF, including BGZF VCF."""
    open_text = gzip.open if path.suffix == ".gz" else open
    child = None
    variants = set()
    with open_text(path, "rt") as vcf:
        for number, line in enumerate(vcf, 1):
            if line.startswith("##"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "#CHROM":
                if len(fields) != 10 or fields[8] != "FORMAT" or not fields[9]:
                    raise ValueError(f"{path}: expected exactly one proband sample")
                child = fields[9]
                continue
            if child is None or len(fields) != 10:
                raise ValueError(f"{path}:{number}: expected a single-sample VCF record after #CHROM")
            chrom, pos, _, ref, alts, _, status, info, fmt, sample = fields
            if status not in ("PASS", "."):
                continue
            try:
                position = int(pos)
                if position < 1:
                    raise ValueError("POS must be positive")
                ref = ref.upper()
                alts = alts.upper().split(",")
                # Slivar can accept a biallelic DNM by likelihood despite a reference GT.
                if len(alts) == 1 and any(
                    child in field[len("denovo="):].split(",")
                    for field in info.split(";") if field.startswith("denovo=")
                ):
                    allele_indices = ("1",)
                else:
                    genotype = sample.split(":")[fmt.split(":").index("GT")]
                    allele_indices = genotype.replace("|", "/").split("/")
                for alt in called_alleles(ref, alts, allele_indices):
                    variants.add((chrom, position, ref, alt))
            except (ValueError, IndexError) as exc:
                raise ValueError(f"{path}:{number}: invalid POS or genotype ({exc})") from exc
    if child is None:
        raise ValueError(f"{path}: missing #CHROM header")
    return child, variants


def read_origins(path):
    """Index the workflow's phasing evidence by exact, allele-specific VariantID."""
    origins = {}
    if path is None:
        return origins
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"VariantID", "ParentalOrigin"} <= set(reader.fieldnames or ()):
            raise ValueError(f"{path}: expected VariantID and ParentalOrigin columns")
        for row in reader:
            chrom, pos, ref, alt = row["VariantID"].rsplit(":", 3)
            origin = row["ParentalOrigin"].strip().lower()
            if origin in ("maternal", "paternal"):
                key = chrom, int(pos), ref.upper(), alt.upper()
                if key in origins and origins[key] != origin:
                    raise ValueError(f"{path}:{reader.line_num}: conflicting origins for {row['VariantID']}")
                origins[key] = origin
    return origins


def neighbor_runs(variants, distance):
    """Split a child's distinct alleles at chromosome changes and gaps over the cutoff."""
    run = []
    for variant in sorted(variants):
        chrom, pos, _, _ = variant
        if run and (run[-1][0] != chrom or pos - run[-1][1] > distance):
            yield run
            run = []
        run.append(variant)
    if run:
        yield run


def write_tables(trio, child, variants, origins, distance, clusters_path, summary_path):
    spectra = {"clustered": Counter(), "unclustered": Counter()}
    cluster_tallies = Counter()
    with clusters_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("trio", "child_id", "cluster_id", "chrom", "pos", "ref", "alt",
                         "variant_origin", "cluster_origin"))
        cluster_number = 0
        for run in neighbor_runs(variants, distance):
            clustered = len(run) >= 2
            if clustered:
                cluster_number += 1
                cluster_id = f"{trio}_{run[0][0]}_{cluster_number}"
                known = {origins[v] for v in run if v in origins}
                origin = "mixed" if len(known) > 1 else next(iter(known), "undetermined")
                cluster_tallies[origin] += 1
            spectrum = spectra["clustered" if clustered else "unclustered"]
            for variant in run:
                if clustered:
                    writer.writerow((trio, child, cluster_id, *variant,
                                     origins.get(variant, "undetermined"), origin))
                _, _, ref, alt = variant
                if len(ref) == len(alt) == 1:
                    if ref in "AG":
                        ref, alt = ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
                    spectrum[f"{ref}>{alt}"] += 1

    with summary_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("trio", "child_id", "group", "distance_bp", "n_snvs", "n_ts", "n_tv", "ts_tv",
                         *SUBSTITUTIONS, "n_clusters", *(f"n_{o}_clusters" for o in ORIGINS)))
        spectra["all"] = spectra["clustered"] + spectra["unclustered"]
        for group in ("all", "clustered", "unclustered"):
            spectrum = spectra[group]
            n_snvs = sum(spectrum.values())
            ts = spectrum["C>T"] + spectrum["T>C"]
            tv = n_snvs - ts
            tallies = cluster_tallies if group != "unclustered" else Counter()
            writer.writerow((trio, child, group, distance, n_snvs, ts, tv, ts / tv if tv else "NA",
                             *(spectrum[s] for s in SUBSTITUTIONS), sum(tallies.values()),
                             *(tallies[o] for o in ORIGINS)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trio", required=True, help="Trio ID from the workflow pedigree")
    parser.add_argument("--variants", type=Path, required=True, help="Single-proband final de novo VCF[.gz]")
    parser.add_argument("--origin", type=Path, help="Per-variant parental origin TSV")
    parser.add_argument("--distance-bp", type=int, default=DEFAULT_DISTANCE,
                        help="Maximum gap in bp between consecutive members (default: %(default)s)")
    parser.add_argument("--clusters", type=Path, required=True, help="Cluster members TSV")
    parser.add_argument("--summary", type=Path, required=True, help="Stratified SNV summary TSV")
    args = parser.parse_args()
    if args.distance_bp < 0:
        parser.error("--distance-bp must be a nonnegative integer")
    child, variants = read_child_calls(args.variants)
    origins = read_origins(args.origin)
    write_tables(args.trio, child, variants, origins, args.distance_bp, args.clusters, args.summary)


if __name__ == "__main__":
    main()
