"""Calibrate small de novo variant filters against reviewed family alleles."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import tempfile

from calibration_evidence import (assembly_id, extract_family, normalize_reviews, prepare_calibration_masks,
                                  read_review_rows, write_positions_bed)
from calibration_manifest import (apply_ref_dir, archive_files, family_inputs, read_manifest, read_ped_manifest,
                                  read_trio_reviews, read_yaml, route_reviews)
from calibration_profiles import compare_profiles, normalize_fp_targets, replay_family, resolve_profiles, validate_score_options
from calibration_search import learn_profiles
from repeat_bed import optional_repeat_bed


def open_output(path):
    # A prior recommendation must never be mistaken for the result of a new run.
    path.mkdir(parents=True, exist_ok=True)
    if any(path.iterdir()):
        raise ValueError(f"Use a new or empty output directory: {path}")
    lock = path / "INCOMPLETE"
    with lock.open("x", encoding="utf-8") as stream:
        stream.write("Calibration started. See the command log if this marker remains.\n")
    return lock


def configure_run(parser, *, allow_manifest=False):
    source = parser.add_mutually_exclusive_group(required=not allow_manifest)
    source.add_argument("--config", help="Effective dataset YAML used for the archived run")
    source.add_argument("--settings-json", help=argparse.SUPPRESS)
    if allow_manifest:
        source.add_argument("--run-manifest", type=Path, help="TSV of run_id, config and optional workdir and output_dir")
    parser.add_argument("--ref-dir", type=Path, help="Shared directory containing the configured FASTA, its .fai, "
                        "and the callable BED for all trios (filenames from the dataset YAML)")
    parser.add_argument("--reference-build", help="Build name used in review files (defaults to ref.build)")
    parser.add_argument("--outdir", type=Path, required=True, help="New or empty output directory")


def run_config(args):
    config = read_yaml(args.config) if args.config else json.loads(args.settings_json)
    apply_ref_dir(config, getattr(args, "ref_dir", None))
    return config, reference_build(config, args.reference_build)


def reference_build(config, requested):
    build = requested or config["ref"].get("build")
    if not build or not isinstance(build, str):
        raise ValueError("Specify the reference assembly with --reference-build")
    dataset_build = config["ref"].get("build")
    if dataset_build and assembly_id(dataset_build) != assembly_id(build):
        raise ValueError(f"Review build {build!r} differs from configured reference {dataset_build!r}")
    return build


def load_review_inputs(args):
    """Resolve either a self-contained trio manifest or the existing archive/review inputs."""
    sources = [(path, label) for paths, label in (
        (args.reviews, None), (args.tp, "TP"), (args.fp, "FP")) for path in paths]
    metadata = {}
    if args.trio_reviews:
        if sources or args.config or args.settings_json:
            raise ValueError("Use --trio-reviews alone for a PED manifest, or with --run-manifest for an ID mapping")
        metadata["trio_reviews"] = str(args.trio_reviews.absolute())
        if not args.run_manifest:
            files = []
            configs, by_run = read_ped_manifest(args.trio_reviews, files, default_config=args.default_config,
                                                ref_dir=args.ref_dir)
            metadata["manifest_inputs"] = list(dict.fromkeys(files))
            return configs, by_run, metadata
        review_files = []
        raw_rows = read_trio_reviews(args.trio_reviews, review_files)
        sources = [(path, None) for path in review_files]
    else:
        if not (args.config or args.settings_json or args.run_manifest):
            raise ValueError("Specify --config, --run-manifest, or a PED-based --trio-reviews manifest")
        if not sources or (args.reviews and (args.tp or args.fp)):
            raise ValueError("Use --reviews, --tp and/or --fp, or --trio-reviews")
        raw_rows = read_review_rows(sources)
    metadata["review_inputs"] = sources
    if args.run_manifest:
        configs = read_manifest(args.run_manifest, ref_dir=args.ref_dir)
        metadata["run_manifest"] = str(args.run_manifest.absolute())
        return configs, route_reviews(configs, raw_rows), metadata

    config, _ = run_config(args)
    if len({row["run_id"] for row in raw_rows if row.get("run_id")}) > 1:
        raise ValueError("Reviews with multiple run IDs require --run-manifest")
    return {None: config}, {None: raw_rows}, metadata


def print_fp_target_results(report):
    def retained(row, prefix, label):
        count = row[f"{prefix}_{label}"]
        kept = row[f"{prefix}_{label}_retained"]
        fraction = row[f"{prefix}_{label}_fraction"]
        percent = "n/a" if fraction is None else f"{fraction:.1%}"
        return f"kept {kept}/{count} reviewed {label}s ({percent})"

    rows = report["fp_targets"]
    print("Held-out families:", ", ".join(report["heldout_families"]))
    if rows[0]["fp_ceiling_only"]:
        print(f"FP targets maximize tuning TPs under each ceiling. TP retention benchmark: {report['min_tp_retention']:.1%}")
    baseline = [retained(rows[0], "baseline_heldout", label) for label in ("TP", "FP")]
    print("baseline:", "; ".join(baseline))
    for row in rows:
        target = f"FP < {row['fp_target'] * 100:.12g}%"
        if row["profile"] is None:
            print(f"{target}: {row['status']}")
        else:
            counts = [retained(row, "heldout", label) for label in ("TP", "FP")]
            print(f"{target}, {row['profile']}: {'; '.join(counts)} [{row['status']}]")


def calibrate(args):
    validate_score_options(args.min_tp_retention, args.min_labels_per_class)
    fp_targets = normalize_fp_targets(args.max_fp_retention)
    if args.fp_ceiling_only and not fp_targets:
        raise ValueError("--fp-ceiling-only requires --max-fp-retention")
    if fp_targets and not args.auto_search:
        raise ValueError("--max-fp-retention requires --auto-search")
    heldout = set(args.heldout_family)
    if args.auto_search and not heldout:
        raise ValueError("--auto-search requires at least one --heldout-family for independent validation")
    configs, by_run, input_metadata = load_review_inputs(args)
    overrides = read_yaml(args.profiles) if args.profiles else {}
    builds = {run: reference_build(configs[run], args.reference_build) for run in by_run}
    if len({assembly_id(build) for build in builds.values()}) > 1:
        raise ValueError(f"Cannot pool different reference builds: {builds}")
    profiles_by_run = {run: resolve_profiles(configs[run]["call_dnm"], overrides) for run in by_run}
    comparison_bed = args.exclude_regions_bed.resolve() if args.exclude_regions_bed else None
    if comparison_bed and "bed_only" in overrides:
        raise ValueError("Profile name 'bed_only' is reserved when comparing an exclusion BED")
    original_beds = {}
    for run in by_run:
        bed = optional_repeat_bed(configs[run]["call_dnm"].get("exclude_regions_bed"))
        original_beds[run] = bed.resolve() if bed is not None else None
    active_beds = {run: comparison_bed or original for run, original in original_beds.items()}
    common_beds = set(active_beds.values())
    # An overlay of numeric cutoffs leaves each dataset's own mask in place
    # when there is no single BED shared by all runs.
    common_bed = next(iter(common_beds)) if len(common_beds) == 1 else None
    use_child_strand = args.child_strand_bias or any(
        "child_strand_bias" in profile["hc"] for profiles in profiles_by_run.values() for profile in profiles.values()
    )
    first_profiles = next(iter(profiles_by_run.values()))
    for name in overrides:
        for run, profiles in profiles_by_run.items():
            if profiles[name] != first_profiles[name]:
                raise ValueError(f"Profile {name!r} resolves to different cutoffs across runs (including {run!r}). "
                                 "Specify the differing cutoff values explicitly to define one pooled profile.")

    for run, bed in original_beds.items():
        if bed is not None:
            profiles_by_run[run]["baseline"]["exclude_regions_bed"] = str(bed)

    units = []
    provenance = {}
    for run, raw in by_run.items():
        cfg = configs[run]
        reference = cfg["ref"]["sequence"]
        families = defaultdict(list)
        for row in normalize_reviews(raw, reference, builds[run]):
            if run is not None:
                row["run_id"] = run
            families[row["family_id"]].append(row)
        ped_files = {}
        for family, reviews in families.items():
            files = family_inputs(cfg, family, child=reviews[0]["child_id"] if use_child_strand else None)
            ped_files[family] = str(files["ped"])
            missing = [str(path) for path in archive_files(files) if not path.is_file()]
            if missing:
                raise ValueError(f"Incomplete calibration archive for {family!r} in {cfg['output_dir']}: "
                                 + ", ".join(missing))
            units.append((run, family, reviews, files))
        provenance[run] = {
            "reference_build": builds[run], "reference": str(reference), "interval": str(cfg["call_dnm"]["interval"]),
            "dataset_output": str(cfg["output_dir"]), "ped_files": ped_files,
            "families": sorted(families), "profiles": profiles_by_run[run],
        }
        if original_beds[run]:
            provenance[run]["exclude_regions_bed"] = str(original_beds[run])
        if "ped_files" not in cfg:
            provenance[run]["ped_dir"] = str(cfg["ped_dir"])
        if run is not None:
            provenance[run].update(config=cfg["config_path"], workdir=cfg["workdir"])

    all_families = {family for _, family, _, _ in units}
    unknown = heldout - all_families
    if unknown:
        raise ValueError(f"Held-out families have no review rows: {sorted(unknown)}")
    if heldout == all_families:
        raise ValueError("Reserve at least one reviewed family for tuning")
    lock = open_output(args.outdir)
    metadata = {
        **input_metadata, "working_directory": str(Path.cwd()), "families": sorted(all_families),
        "heldout_families": args.heldout_family, "min_tp_retention": args.min_tp_retention,
        "min_labels_per_class": args.min_labels_per_class,
        "scope": "full_candidate_pool" if args.full_pool else "reviewed_sites",
    }
    pooled = None not in by_run
    if pooled:
        metadata["runs"] = provenance
    else:
        metadata.update(provenance[None])
    if comparison_bed:
        metadata["comparison_exclude_regions_bed"] = str(comparison_bed)
    if use_child_strand:
        metadata["child_strand_sources"] = [
            {"run_id": run, "family_id": family, "child_gvcf": str(files["child_gvcf"])}
            for run, family, _, files in units
        ]
    if args.auto_search:
        metadata["search_file"] = "search.json"
    if fp_targets:
        metadata["max_fp_retention"] = fp_targets
        metadata["fp_ceiling_only"] = args.fp_ceiling_only
    (args.outdir / "run.json").write_text(json.dumps(metadata, indent=2) + "\n")
    rows, replay_inputs, archives, baselines = [], {}, {}, {}
    with tempfile.TemporaryDirectory(dir=args.outdir, prefix=".replay-") as temporary:
        masks = prepare_calibration_masks(
            [*original_beds.values(), comparison_bed],
            ((r["chrom"], int(r["pos_1based"])) for _, _, reviews, _ in units for r in reviews),
            Path(temporary),
        )
        unit_masks = {}
        for i, (run, family, reviews, files) in enumerate(units):
            unit = (run, family) if pooled else family
            archives[unit] = files["archive"]
            baselines[unit] = profiles_by_run[run]["baseline"]
            reference = configs[run]["ref"]["sequence"]
            interval = configs[run]["call_dnm"]["interval"]
            work = Path(temporary) / str(i)
            work.mkdir()
            evidence = extract_family(
                reviews, files["ped"], reference, files["dv_vcf"], files["hc_vcf"],
                files["raw_hc_vcf"], work, interval=interval, child_gvcf=files.get("child_gvcf"),
            )
            original = masks[original_beds[run]]
            active = masks[active_beds[run]]
            unit_masks[unit] = (original, active)
            if len(masks) > 1:
                for row in evidence:
                    anchor = (row["chrom"], int(row["pos_1based"]))
                    row["original_excluded_region"] = int(anchor in original.reviewed_positions)
                    row["excluded_region"] = int(anchor in active.reviewed_positions)
            rows.extend(evidence)
            positions = {(r["chrom"], int(r["pos_1based"])) for r in evidence}
            regions = work / "review.bed"
            write_positions_bed(regions, positions)
            replay_inputs[unit] = dict(dv_vcf=files["dv_vcf"], hc_vcf=files["hc_vcf"], ped=files["ped"],
                                       interval=interval, review_regions=regions, child_gvcf=files.get("child_gvcf"),
                                       child=reviews[0]["child_id"], reference=reference)

        profiles = dict(first_profiles)
        if comparison_bed:
            profiles["bed_only"] = {"exclude_regions_bed": str(comparison_bed)}
        if args.auto_search:
            tuning = [row for row in rows if row["family_id"] not in heldout]
            tuning_runs = {row.get("run_id") for row in tuning}
            candidates, details = learn_profiles(
                tuning, {run: profiles_by_run[run]["baseline"] for run in tuning_runs},
                min_tp_retention=args.min_tp_retention, fp_targets=fp_targets, fp_ceiling_only=args.fp_ceiling_only,
                child_strand_bias=args.child_strand_bias,
            )
            profiles.update(candidates)
            search = dict(details, tuning_families=sorted(all_families - heldout), candidate_profiles=candidates)
            if common_bed:
                search["exclude_regions_bed"] = str(common_bed)
            (args.outdir / "search.json").write_text(json.dumps(search, indent=2, allow_nan=False) + "\n")

        if common_bed:
            for name in profiles:
                if name != "baseline":
                    profiles[name] = dict(profiles[name], exclude_regions_bed=str(common_bed))
        profile_index = {name: index for index, name in enumerate(profiles)}
        comparison_baseline = "bed_only" if comparison_bed else "baseline"

        def replay(unit, name, full_pool):
            inputs = replay_inputs[unit]
            review_bed = inputs["review_regions"]
            profile = baselines[unit] if name in ("baseline", comparison_baseline) else profiles[name]
            original, active = unit_masks[unit]
            mask = original if name == "baseline" else active
            scope = "genome" if full_pool else "sites"
            return replay_family(profile, **inputs, regions=None if full_pool else review_bed,
                                 exclude_regions_bed=mask.full_bed if full_pool else mask.review_bed,
                                 workdir=review_bed.parent / scope / str(profile_index[name]))

        report = compare_profiles(
            rows, profiles, replay, archives, output_dir=args.outdir,
            baselines=baselines if pooled else None,
            heldout_families=heldout, min_tp_retention=args.min_tp_retention,
            min_labels_per_class=args.min_labels_per_class, full_pool=args.full_pool, auto_search=args.auto_search,
            fp_targets=fp_targets, fp_ceiling_only=args.fp_ceiling_only, comparison_baseline=comparison_baseline,
        )
    lock.unlink()
    if fp_targets:
        print_fp_target_results(report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    configure_run(parser, allow_manifest=True)
    parser.add_argument("--default-config", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--trio-reviews", type=Path,
                        help="TSV with analysis_dir and review_tsv to use the shipped defaults, ped/*.ped and output/. "
                             "Explicit ped/review_tsv/config rows are also supported. With --run-manifest, "
                             "use the run_id/family_id/child_id/review_tsv mapping.")
    parser.add_argument("--reviews", action="append", default=[], help="Combined TSV with a label column")
    parser.add_argument("--tp", action="append", default=[], help="IGV-reviewed true de novo alleles (TSV)")
    parser.add_argument("--fp", action="append", default=[], help="IGV-reviewed false de novo alleles (TSV)")
    candidates = parser.add_mutually_exclusive_group()
    candidates.add_argument("--profiles", help="YAML mapping profile names to partial call_dnm settings")
    candidates.add_argument("--auto-search", action="store_true",
                            help="Learn candidate cutoffs from tuning TP/FP reviews and validate on --heldout-family")
    parser.add_argument("--heldout-family", metavar="FAMILY_ID", nargs="+", action="extend", default=[],
                        help="One or more PED family IDs to reserve for validation. May be repeated.")
    parser.add_argument("--child-strand-bias", action="store_true",
                        help="Read strand counts from each child's indexed HC gVCF into reviewed evidence. "
                             "With --auto-search, also evaluate child FS, SOR and ALT reads on each strand.")
    parser.add_argument("--exclude-regions-bed", type=Path, metavar="BED",
                        help="Use this BED in place of each original run's exclusion BED for candidate profiles. "
                             "Compare original numeric cutoffs plus this BED (bed_only) with the original run.")
    parser.add_argument("--min-tp-retention", type=float, default=0.95)
    parser.add_argument("--max-fp-retention", metavar="FRACTION", type=float, nargs="+", action="extend", default=[],
                        help="With --auto-search, select a profile per strict FP retention limit on tuning families "
                             "(e.g. 0.40 0.30), then report each on held-out families.")
    parser.add_argument("--fp-ceiling-only", action="store_true",
                        help="For each --max-fp-retention target, keep the most tuning TPs under the FP ceiling "
                             "even below --min-tp-retention. The primary recommendation still requires the TP floor.")
    parser.add_argument("--min-labels-per-class", type=int, default=5)
    parser.add_argument("--full-pool", action="store_true", help="Replay genome-wide and count all candidates per family")
    args = parser.parse_args()
    try:
        calibrate(args)
    except (OSError, EOFError, ValueError) as error:
        parser.exit(1, f"Calibration failed: {error}\n")


if __name__ == "__main__":
    main()
