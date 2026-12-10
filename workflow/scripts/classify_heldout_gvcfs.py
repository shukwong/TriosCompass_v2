"""Compare held-out FP alleles with the original single-sample and joint genotypes."""

import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

import pysam

from calibration_evidence import _bcftools, allele_key
from calibration_gvcf_summary import print_summary
from inspect_heldout_fps import GVCFS, KEY, filename, review_key, rows


BLOCK_ALTS = {".", "<NON_REF>", "<*>"}
PRIORITY = ("explicit_reviewed_alt", "other_alt", "reference_block")
SOURCE_FIELDS = ("pos", "end", "ref", "alt", "gt", "ad", "dp", "min_dp", "gq")
FIELDS = (*KEY, "caller", "role", "sample_id", "record_class", "gt_class",
          *("original_" + f for f in SOURCE_FIELDS), "joint_gt", "joint_ad",
          "source_gvcf", "source_records", "review_provenance")


class Record(NamedTuple):
    chrom: str
    pos: int
    end: int
    ref: str
    alt: str
    gt: str
    ad: str
    dp: str
    min_dp: str
    gq: str


def kept_reviews(results, profile):
    calls = {review_key(r): r["consensus"] for r in rows(results / "decisions.tsv")
             if r["split"] == "heldout" and r["profile"] == profile}
    if not calls:
        raise ValueError(f"No held-out decisions for profile {profile!r}")
    groups = defaultdict(list)
    for row in rows(results / "reviewed_evidence.tsv"):
        if calls.get(review_key(row)) == "1" and row["label"] == "FP" and row["evidence_status"] != "ambiguous":
            trio = (row.get("run_id", ""), row["family_id"], row["child_id"], row["mother_id"], row["father_id"])
            groups[trio].append(row)
    return groups


def search_end(fasta, allele):
    """Rightmost span to inspect for an equivalent representation of a left-normalized allele."""
    chrom, pos, ref, alt = allele
    end = pos + len(ref) - 1
    if fasta.fetch(chrom, pos - 1, end).upper() != ref:
        raise ValueError(f"Reference mismatch for {chrom}:{pos} {ref}>{alt} in {fasta.filename!r}")
    if len(ref) == len(alt):
        return end
    # Shifting one base preserves the edited sequence iff REF and ALT have the same first base.
    # Their new last base is the next reference base. There is no fixed repeat-length cutoff.
    while ref[0] == alt[0]:
        following = fasta.fetch(chrom, end, end + 4096).upper()
        if not following:
            break
        for base in following:
            if ref[0] != alt[0]:
                break
            ref, alt = ref[1:] + base, alt[1:] + base
            end += 1
    return end


def write_regions(path, alleles, fasta):
    intervals = defaultdict(list)
    limits = {a: search_end(fasta, a) for a in alleles}
    for allele, end in limits.items():
        chrom, pos, _, _ = allele
        intervals[chrom].append((pos - 1, end))
    with path.open("w") as out:
        for chrom, spans in intervals.items():
            merged = []
            for start, end in sorted(spans):
                if merged and start <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
                else:
                    merged.append((start, end))
            for start, end in merged:
                print(chrom, start, end, file=out, sep="\t")
    return limits


def original_records(archive, caller, sample, bed):
    folder, suffix = GVCFS[caller]
    plain = archive / folder / f"{filename(sample)}.{suffix}.g.vcf"
    gz = Path(str(plain) + ".gz")
    source = gz if gz.is_file() else plain
    if not source.is_file():
        raise ValueError(f"Missing original single-sample gVCF: checked {gz} and {plain}")
    ids = _bcftools("query", "-l", source).splitlines()
    if ids != [sample]:
        raise ValueError(f"{source}: expected only PED sample {sample!r}, found {ids}")
    indexed = any(Path(str(source) + ext).is_file() for ext in (".tbi", ".csi"))
    select = ("--regions-overlap", "1", "-R") if indexed else ("--targets-overlap", "1", "-T")
    fmt = "%CHROM\t%POS\t%END\t%REF\t%ALT[\t%GT\t%AD\t%DP\t%MIN_DP\t%GQ]\n"
    records = []
    for line in _bcftools("query", "-u", *select, bed, "-f", fmt, source).splitlines():
        chrom, pos, end, *values = line.split("\t")
        records.append(Record(chrom, int(pos), int(end), *values))
    return source, records


def equivalent(fasta, allele, rec, source_alt):
    """Compare the two edited sequences across the union of their reference spans."""
    chrom, pos, ref, alt = allele
    if not re.fullmatch("[ACGTN]+", source_alt) or len(alt) - len(ref) != len(source_alt) - len(rec.ref):
        return False
    lo, hi = min(pos, rec.pos), max(pos + len(ref), rec.pos + len(rec.ref))
    sequence = fasta.fetch(chrom, lo - 1, hi - 1).upper()
    if sequence[rec.pos - lo:rec.pos - lo + len(rec.ref)] != rec.ref.upper():
        raise ValueError(f"Source REF disagrees with FASTA at {chrom}:{rec.pos} ({rec.ref})")
    reviewed = sequence[:pos - lo] + alt + sequence[pos - lo + len(ref):]
    original = sequence[:rec.pos - lo] + source_alt + sequence[rec.pos - lo + len(rec.ref):]
    return original == reviewed


def genotype_class(gt, alts, matching):
    called = {int(i) for i in re.split(r"[/|]", gt) if i != "."}
    if any(i < 0 or i > len(alts) for i in called):
        raise ValueError(f"GT {gt!r} refers to an absent ALT index in {alts}")
    if called & matching:
        return "reviewed_alt"
    if not called:
        return "missing"
    if "." in gt:
        return "partial"
    if called == {0}:
        return "hom_ref"
    if any(alts[i-1] not in BLOCK_ALTS for i in called if i):
        return "other_alt"
    return "symbolic_alt"


def classify(fasta, allele, search_limit, records):
    chrom, pos, ref, _ = allele
    hits = []
    for rec in records:
        if rec.chrom != chrom or rec.end < pos or rec.pos > search_limit:
            continue
        alts = rec.alt.upper().split(",")
        matching = {i for i, alt in enumerate(alts, 1) if equivalent(fasta, allele, rec, alt)}
        if matching:
            kind = "explicit_reviewed_alt"
        elif rec.pos <= pos + len(ref) - 1 and rec.end >= pos:
            kind = "reference_block" if set(alts) <= BLOCK_ALTS else "other_alt"
        else:
            continue
        hits.append(dict(rec._asdict(), record_class=kind, gt_class=genotype_class(rec.gt, alts, matching)))
    selected = []
    for kind in PRIORITY:
        selected = [hit for hit in hits if hit["record_class"] == kind]
        if selected:
            break
    verdicts = {h["gt_class"] for h in selected}
    return dict(record_class=selected[0]["record_class"] if selected else "no_record",
                gt_class=next(iter(verdicts)) if len(verdicts) == 1 else "conflicting" if verdicts else "no_record",
                source_records=json.dumps(hits, separators=(",", ":")),
                **{"original_" + field: " | ".join(str(h[field]) for h in selected) or "." for field in SOURCE_FIELDS})


def inspect(results, profile, ref_override):
    groups = kept_reviews(results, profile)
    metadata = json.loads((results / "run.json").read_text())
    runs = metadata.get("runs", {"": metadata})
    base = Path(metadata.get("working_directory", results))
    output = results / f"heldout_fp_gvcf_classification_{filename(profile)}.tsv"
    classifications = []
    with TemporaryDirectory(dir=results) as tmp:
        bed = Path(tmp) / "regions.bed"
        for (run, family, child, mother, father), reviews in sorted(groups.items()):
            info = runs[run]
            reference = ref_override or base / info["reference"]
            if not Path(str(reference) + ".fai").is_file():
                raise ValueError(f"Missing reference index {reference}.fai. Use --ref-fasta for an indexed copy.")
            with pysam.FastaFile(str(reference)) as fasta:
                limits = write_regions(bed, {allele_key(r) for r in reviews}, fasta)
                for caller in GVCFS:
                    for role, sample in (("child", child), ("father", father), ("mother", mother)):
                        source, records = original_records(base / info["dataset_output"], caller, sample, bed)
                        for review in reviews:
                            row = dict(zip(KEY, review_key(review)), caller=caller, role=role, sample_id=sample,
                                       joint_gt=review[f"{caller}_{role}_GT"], joint_ad=review[f"{caller}_{role}_AD"],
                                       source_gvcf=str(source), review_provenance=review["review_provenance"])
                            allele = allele_key(review)
                            row.update(classify(fasta, allele, limits[allele], records))
                            classifications.append(row)
        pending = Path(tmp) / output.name
        with pending.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(classifications)
        pending.replace(output)
    print_summary(classifications)
    print(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", required=True, help="Evaluated held-out profile, e.g. auto_17")
    parser.add_argument("--results", type=Path, default=Path.cwd(), help="Calibration results directory")
    parser.add_argument("--ref-fasta", type=Path, help="Indexed copy of the calibration FASTA (default: run.json)")
    args = parser.parse_args()
    try:
        inspect(args.results, args.profile, args.ref_fasta)
    except (OSError, KeyError, ValueError) as exc:
        parser.exit(1, f"Could not classify held-out gVCFs: {exc}\n")


if __name__ == "__main__":
    main()
