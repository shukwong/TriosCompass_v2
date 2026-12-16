"""Trace a calibration profile's held-out FPs and optionally extract original trio gVCF records."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


KEY = ("run_id", "family_id", "child_id", "chrom", "pos_1based", "ref", "alt")
GVCFS = {"dv": ("deepvariant_pb", "deepvariant"), "hc": ("gatkhc_pb", "gatk")}


def rows(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def review_key(row):
    return tuple(row.get(field, "") for field in KEY)


def filename(value):
    if not value or value in (".", "..") or Path(value).name != value:
        raise ValueError(f"Invalid filename component: {value!r}")
    return value


def write_origins(results, profile):
    calls = {review_key(r): r["consensus"] == "1" for r in rows(results / "decisions.tsv")
             if r["split"] == "heldout" and r["profile"] == profile}
    if not calls:
        raise ValueError(f"No held-out decisions for profile {profile!r} in decisions.tsv")
    sites = defaultdict(set)
    counts = Counter()
    report = results / f"heldout_fp_origins_{filename(profile)}.tsv"
    with TemporaryDirectory(dir=results) as tmp:
        pending = Path(tmp) / report.name
        with pending.open("w", newline="") as dest:
            writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
            writer.writerow(["result", "family", "child", "chrom", "pos", "ref", "alt",
                             "IGV source @ review file:line", "Remark"])
            for r in rows(results / "reviewed_evidence.tsv"):
                key = review_key(r)
                if key not in calls or r["label"] != "FP" or r["evidence_status"] == "ambiguous":
                    continue
                kept = calls[key]
                origins = json.loads(r["review_provenance"])
                sources = " | ".join(f"{v.get('Source') or '.'} @ {v['source_row']}" for v in origins)
                remarks = " | ".join(v.get("Remark", "") for v in origins)
                writer.writerow(["kept" if kept else "filtered", *key[1:], sources, remarks])
                counts[(r["family_id"], kept)] += 1
                if kept:
                    trio = (key[0], r["family_id"], r["child_id"], r["mother_id"], r["father_id"])
                    sites[trio].add((r["chrom"], int(r["pos_1based"])))
        pending.replace(report)
    print("Family\tReviewed FPs\tKept\tFiltered")
    for family in sorted({key[1] for key in calls}):
        kept, filtered = counts[(family, True)], counts[(family, False)]
        print(family, kept + filtered, kept, filtered, sep="\t")
    print(f"{report}: {sum(counts.values())} reviewed FPs; {sum(n for (_, kept), n in counts.items() if kept)} kept.")
    return sites


def slice_sample(archive, caller, sample, bed, dest):
    directory, suffix = GVCFS[caller]
    plain = archive / directory / f"{filename(sample)}.{suffix}.g.vcf"
    gz = Path(str(plain) + ".gz")
    source = gz if gz.is_file() else plain
    if not source.is_file():
        raise FileNotFoundError(f"Missing original gVCF: {gz} (also checked {plain})")
    sample_ids = subprocess.check_output(["bcftools", "query", "-l", source], text=True).splitlines()
    if sample_ids != [sample]:
        raise ValueError(f"{source}: expected single PED sample {sample!r}, found {sample_ids}")

    # Include reference blocks whose INFO/END covers a site even when POS lies upstream.
    indexed = any(Path(str(source) + ext).is_file() for ext in (".tbi", ".csi"))
    regions = ["--regions-overlap", "1", "-R"] if indexed else ["--targets-overlap", "1", "-T"]
    dest.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest) as tmp:
        output = Path(tmp) / gz.name
        subprocess.run(["bcftools", "view", *regions, bed, "-Oz", "-o", output, source], check=True)
        subprocess.run(["bcftools", "index", "-t", output], check=True)
        if subprocess.check_output(["bcftools", "index", "-n", output], text=True).strip() == "0":
            print(f"{source}: no records overlap the requested sites", file=sys.stderr)
        output.replace(dest / gz.name)
        Path(str(output) + ".tbi").replace(dest / (gz.name + ".tbi"))


def extract_gvcfs(results, profile, sites, callers):
    meta = json.loads((results / "run.json").read_text())
    runs = meta.get("runs", {"": meta})
    run_numbers = {run: i for i, run in enumerate(sorted(runs), 1)}
    root = results / f"heldout_fp_gvcfs_{profile}"
    failed = 0
    for (run, family, child, mother, father), positions in sorted(sites.items()):
        archive = Path(meta.get("working_directory", results)) / runs[run]["dataset_output"]
        dest = root / f"run_{run_numbers[run]}" / filename(family)
        dest.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=dest) as tmp:
            bed = Path(tmp) / "kept.bed"
            bed.write_text("".join(f"{chrom}\t{pos - 1}\t{pos}\n" for chrom, pos in sorted(positions)))
            for caller in dict.fromkeys(callers):
                for role, sample in (("child", child), ("mother", mother), ("father", father)):
                    try:
                        slice_sample(archive, caller, sample, bed, dest / role)
                    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
                        print(f"{family} {role} {caller}: {exc}", file=sys.stderr)
                        failed += 1
    if failed:
        raise ValueError(f"Could not extract {failed} sample/caller gVCF slice(s); see the errors above")
    if sites:
        print(f"Kept-site gVCFs: {root}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", required=True, help="Evaluated held-out profile, e.g. auto_17")
    parser.add_argument("--results", type=Path, default=Path.cwd(), help="Calibration results (default: current directory)")
    parser.add_argument("--gvcf", choices=GVCFS, nargs="+", help="Also extract kept-site gVCFs for dv and/or hc")
    args = parser.parse_args()
    try:
        sites = write_origins(args.results, args.profile)
        if args.gvcf:
            extract_gvcfs(args.results, args.profile, sites, args.gvcf)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"Could not inspect held-out FPs: {exc}\n")


if __name__ == "__main__":
    main()
