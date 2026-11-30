"""Calibrate small de novo variant filters against reviewed family alleles."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import tempfile

import yaml

from calibration_evidence import assembly_id, extract_family, read_reviews
from calibration_profiles import compare_profiles, replay_family, resolve_profiles


def read_yaml(path):
    with open(path, encoding="utf-8") as stream:
        document = yaml.safe_load(stream)
    if not isinstance(document, dict):
        raise ValueError(f"Expected a YAML mapping in {path}")
    return document


def family_inputs(config, family):
    if not family or family in (".", "..") or Path(family).name != family:
        raise ValueError(f"Invalid family identifier {family!r}")
    source = Path(config["output_dir"])
    return {
        "ped": Path(config["ped_dir"]) / f"{family}.ped",
        "dv_vcf": source / "glnexus" / f"{family}.dv_combined.vcf.gz",
        "hc_vcf": source / "gatk_cgp" / f"{family}.cgp_norm.vcf.gz",
        "raw_hc_vcf": source / "gatk_genotype_gvcf_pb" / f"{family}.genotype_gvcf.g.vcf.gz",
        "archive": {
            "dv": source / "slivar" / f"DV_{family}.dnm.vcf.gz",
            "hc": source / "slivar" / f"GATK_{family}.dnm.vcf.gz",
            "consensus": source / "GATK_DV" / f"D_and_G.{family}.dnm.vcf.gz",
        },
    }


def open_output(path):
    # A prior recommendation must never be mistaken for the result of a new run.
    path.mkdir(parents=True, exist_ok=True)
    if any(path.iterdir()):
        raise ValueError(f"Use a new or empty output directory: {path}")
    lock = path / "INCOMPLETE"
    with lock.open("x", encoding="utf-8") as stream:
        stream.write("Calibration started. See the command log if this marker remains.\n")
    return lock


def configure_run(parser):
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--config", help="Effective dataset YAML used for the archived run")
    source.add_argument("--settings-json", help=argparse.SUPPRESS)
    parser.add_argument("--reference-build", help="Build name used in review files (defaults to ref.build)")
    parser.add_argument("--outdir", type=Path, required=True, help="New or empty output directory")


def run_config(args):
    config = read_yaml(args.config) if args.config else json.loads(args.settings_json)
    build = args.reference_build or config["ref"].get("build")
    if not build or not isinstance(build, str):
        raise ValueError("Specify the reference assembly with --reference-build")
    dataset_build = config["ref"].get("build")
    if dataset_build and assembly_id(dataset_build) != assembly_id(build):
        raise ValueError(f"Review build {build!r} differs from configured reference {dataset_build!r}")
    return config, build


def calibrate(args):
    config, build = run_config(args)
    sources = [(p, label) for p, label in (
        (args.reviews, None), (args.tp, "TP"), (args.fp, "FP")) if p]
    if not sources or (args.reviews and (args.tp or args.fp)):
        raise ValueError("Use --reviews, or use --tp and/or --fp for fixed-label lists")
    profiles = resolve_profiles(config["call_dnm"], read_yaml(args.profiles) if args.profiles else {})
    reference = config["ref"]["sequence"]
    interval = config["call_dnm"]["interval"]
    reviews = read_reviews(sources, reference, build)
    families = defaultdict(list)
    for row in reviews:
        families[row["family_id"]].append(row)
    if not families:
        raise ValueError("No review alleles found")
    unknown = set(args.heldout_family) - set(families)
    if unknown:
        raise ValueError(f"Held-out families have no review rows: {sorted(unknown)}")
    inputs = {family: family_inputs(config, family) for family in families}
    for files in inputs.values():
        required = [files[key] for key in ("ped", "dv_vcf", "hc_vcf", "raw_hc_vcf")]
        required.extend(files["archive"].values())
        missing = [str(path) for path in required if not path.is_file()]
        for path in (files["dv_vcf"], files["hc_vcf"]):
            if not any(Path(str(path) + ext).is_file() for ext in (".tbi", ".csi")):
                missing.append(f"{path} (.tbi or .csi index)")
        if missing:
            raise ValueError("Incomplete calibration archive. Missing " + ", ".join(missing))
    lock = open_output(args.outdir)
    metadata = {
        "working_directory": str(Path.cwd()),
        "reference_build": build, "reference": str(reference), "interval": str(interval),
        "dataset_output": str(config["output_dir"]), "ped_dir": str(config["ped_dir"]),
        "review_inputs": sources, "profiles": profiles, "families": sorted(families),
        "heldout_families": args.heldout_family, "min_tp_retention": args.min_tp_retention,
        "min_labels_per_class": args.min_labels_per_class,
        "scope": "full_candidate_pool" if args.full_pool else "reviewed_sites",
    }
    (args.outdir / "run.json").write_text(json.dumps(metadata, indent=2) + "\n")
    rows, replays, archives = [], {}, {}
    with tempfile.TemporaryDirectory(dir=args.outdir, prefix=".replay-") as temporary:
        for family, reviews in families.items():
            files = inputs[family]
            archives[family] = files["archive"]
            work = Path(temporary) / family
            work.mkdir()
            evidence = extract_family(
                reviews, files["ped"], reference, files["dv_vcf"], files["hc_vcf"],
                files["raw_hc_vcf"], work, interval=interval,
            )
            rows.extend(evidence)
            positions = sorted({(r["chrom"], int(r["pos_1based"])) for r in evidence})
            regions = work / "review.bed"
            with regions.open("w") as stream:
                for chrom, pos in positions:
                    stream.write(f"{chrom}\t{pos - 1}\t{pos}\n")
            replays[family] = {}
            for index, (name, profile) in enumerate(profiles.items()):
                replays[family][name] = replay_family(
                    profile, dv_vcf=files["dv_vcf"], hc_vcf=files["hc_vcf"],
                    ped=files["ped"], interval=interval, workdir=work / f"profile-{index}",
                    regions=None if args.full_pool else regions, review_regions=regions,
                )
        compare_profiles(
            rows, profiles, replays, archives, output_dir=args.outdir,
            heldout_families=args.heldout_family, min_tp_retention=args.min_tp_retention,
            min_labels_per_class=args.min_labels_per_class, full_pool=args.full_pool,
        )
    lock.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    configure_run(parser)
    parser.add_argument("--reviews", help="Combined TSV with a label column")
    parser.add_argument("--tp", help="IGV-reviewed true de novo alleles (TSV)")
    parser.add_argument("--fp", help="IGV-reviewed false de novo alleles (TSV)")
    parser.add_argument("--profiles", help="YAML mapping profile names to partial call_dnm settings")
    parser.add_argument("--heldout-family", action="append", default=[], help="Repeat for each validation family")
    parser.add_argument("--min-tp-retention", type=float, default=0.95)
    parser.add_argument("--min-labels-per-class", type=int, default=5)
    parser.add_argument("--full-pool", action="store_true", help="Replay genome-wide and count all candidates per family")
    args = parser.parse_args()
    try:
        calibrate(args)
    except (OSError, ValueError) as error:
        parser.exit(1, f"Calibration failed: {error}\n")


if __name__ == "__main__":
    main()
