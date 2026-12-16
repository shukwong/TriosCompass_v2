"""Optional cohort calibration using archived or workflow-produced family callsets."""
import json
import sys
from pathlib import Path

_cal_helpers = [workflow.source_path("../scripts/" + name) for name in (
    "calibration_evidence.py", "calibration_manifest.py", "calibration_profiles.py", "calibration_search.py", "dnm_filter.py", "child_strand_bias.py")]
sys.path.insert(0, os.path.dirname(_cal_helpers[0]))
from calibration_evidence import read_review_rows
from calibration_manifest import (apply_ref_dir, archive_files, family_inputs, read_manifest, read_ped_manifest,
                                  read_trio_reviews, read_yaml, route_reviews)
from calibration_profiles import normalize_fp_targets, resolve_profiles

_cal = config["calibration"]
_cal_dir = output_dir + "/calibration"
_cal_manifest = _cal.get("run_manifest")
if "run_manifest" in _cal and (not isinstance(_cal_manifest, str) or not _cal_manifest.strip()):
    raise ValueError("calibration.run_manifest must be a TSV path")
_cal_trio_reviews = _cal.get("trio_reviews")
if "trio_reviews" in _cal and (not isinstance(_cal_trio_reviews, str) or not _cal_trio_reviews.strip()):
    raise ValueError("calibration.trio_reviews must be a TSV path")
_cal_ped_manifest = bool(_cal_trio_reviews and not _cal_manifest)
if (_cal_manifest or _cal_trio_reviews) and "source_dir" in _cal:
    raise ValueError("Use calibration.source_dir only for a single run without a manifest")
if sum(map(bool, (_cal_trio_reviews, _cal.get("reviews"), _cal.get("tp") or _cal.get("fp")))) != 1:
    raise ValueError("Specify one review source: calibration.trio_reviews, calibration.reviews, "
                     "or calibration.tp and/or calibration.fp")

_cal_labels = []
_cal_args = []
_cal_ref_dir = _cal.get("ref_dir")
if "ref_dir" in _cal:
    if not isinstance(_cal_ref_dir, str) or not _cal_ref_dir.strip():
        raise ValueError("calibration.ref_dir must be a directory path")
    _cal_ref_dir = str(Path(_cal_ref_dir).absolute())
    _cal_args.extend(["--ref-dir", _cal_ref_dir])
for _key, _label in (("reviews", None), ("tp", "TP"), ("fp", "FP")):
    _paths = _cal.get(_key)
    if _paths is None or _paths == "":
        continue
    if isinstance(_paths, str):
        _paths = [_paths]
    if not isinstance(_paths, list) or not all(isinstance(p, str) and p.strip() for p in _paths):
        raise ValueError("Calibration review inputs must be TSV paths or lists of paths")
    for _path in _paths:
        _cal_labels.append((_path, _label))
        _cal_args.extend(["--" + _key, _path])
_cal_files = [p for p, _ in _cal_labels]
if _cal.get("profiles"):
    if not isinstance(_cal["profiles"], str) or not _cal["profiles"].strip():
        raise ValueError("calibration.profiles must be a YAML path")
    _cal_files.append(_cal["profiles"])
    _cal_args.extend(["--profiles", _cal["profiles"]])
_cal_heldout = _cal.get("heldout_families", [])
if not isinstance(_cal_heldout, list) or not all(isinstance(f, str) and f.strip() for f in _cal_heldout):
    raise ValueError("calibration.heldout_families must be a list of family IDs")
_cal_auto_search = _cal.get("auto_search", False)
if not isinstance(_cal_auto_search, bool):
    raise ValueError("calibration.auto_search must be true or false")
if _cal_auto_search:
    if _cal.get("profiles"):
        raise ValueError("Set only one of calibration.auto_search and calibration.profiles")
    if not _cal_heldout:
        raise ValueError("calibration.auto_search requires calibration.heldout_families")
    _cal_args.append("--auto-search")
_cal_fp_targets = normalize_fp_targets(_cal.get("max_fp_retention", []))
if _cal_fp_targets:
    if not _cal_auto_search:
        raise ValueError("calibration.max_fp_retention requires calibration.auto_search")
    _cal_args.extend(["--max-fp-retention", *map(str, _cal_fp_targets)])
_cal_fp_ceiling_only = _cal.get("fp_ceiling_only", False)
if not isinstance(_cal_fp_ceiling_only, bool):
    raise ValueError("calibration.fp_ceiling_only must be true or false")
if _cal_fp_ceiling_only:
    if not _cal_fp_targets:
        raise ValueError("calibration.fp_ceiling_only requires calibration.max_fp_retention")
    _cal_args.append("--fp-ceiling-only")
if not isinstance(_cal.get("full_pool", False), bool):
    raise ValueError("calibration.full_pool must be true or false")
for _family in _cal_heldout:
    _cal_args.extend(["--heldout-family", _family])
if _cal.get("reference_build"):
    _cal_args.extend(["--reference-build", _cal["reference_build"]])
if _cal.get("full_pool"):
    _cal_args.append("--full-pool")
_cal_args.extend(["--min-tp-retention", str(_cal.get("min_tp_retention", 0.95)),
                  "--min-labels-per-class", str(_cal.get("min_labels_per_class", 5))])

if _cal_trio_reviews:
    _cal_files.append(_cal_trio_reviews)
    _cal_args.extend(["--trio-reviews", _cal_trio_reviews])
if _cal_ped_manifest:
    # Snakemake copies the Python helpers to its source cache. Keep the default
    # configuration anchored to the checkout for both DAG inputs and job replay.
    _cal_default_config = str((Path(workflow.basedir).parent / "config" / "config.yaml").resolve())
    _cal_runs, _cal_grouped = read_ped_manifest(_cal_trio_reviews, input_files=_cal_files,
                                               default_config=_cal_default_config, ref_dir=_cal_ref_dir)
    _cal_source_args = ["--default-config", _cal_default_config] if _cal_default_config in _cal_files else []
elif _cal_manifest:
    _cal_rows = (read_trio_reviews(_cal_trio_reviews, review_files=_cal_files)
                 if _cal_trio_reviews else read_review_rows(_cal_labels))
    _cal_runs = read_manifest(_cal_manifest, ref_dir=_cal_ref_dir)
    _cal_grouped = route_reviews(_cal_runs, _cal_rows)
    _cal_files.extend([_cal_manifest, *[run["config_path"] for run in _cal_runs.values()]])
    _cal_source_args = ["--run-manifest", _cal_manifest]
else:
    _cal_rows = read_review_rows(_cal_labels)
    _cal_settings = {"ped_dir": config["ped_dir"], "ref": dict(config["ref"]), "call_dnm": dict(config["call_dnm"]),
                     "output_dir": _cal.get("source_dir", output_dir)}
    if _cal_ref_dir:
        apply_ref_dir(_cal_settings, _cal_ref_dir)
    _cal_unknown = {r["family_id"] for r in _cal_rows} - set(fam_ids)
    if _cal_unknown:
        raise ValueError(f"Review families absent from configured pedigrees: {sorted(_cal_unknown)}")
    _cal_runs = {None: _cal_settings}
    _cal_grouped = {None: _cal_rows}
    _cal_source_args = ["--settings-json", json.dumps(_cal_settings, allow_nan=False)]

_cal_child_strand = _cal.get("child_strand_bias", False)
if not isinstance(_cal_child_strand, bool):
    raise ValueError("calibration.child_strand_bias must be true or false")
if _cal_child_strand:
    _cal_args.append("--child-strand-bias")
_cal_overrides = read_yaml(_cal["profiles"]) if _cal.get("profiles") else {}
_cal_use_strand = _cal_child_strand or any(
    "child_strand_bias" in profile["hc"] for run_id in _cal_grouped
    for profile in resolve_profiles(_cal_runs[run_id]["call_dnm"], _cal_overrides).values()
)

_cal_source_stats = []
_cal_colocated = []
for _run_id, _rows in _cal_grouped.items():
    _run = _cal_runs[_run_id]
    _ref = _run["ref"]["sequence"]
    _cal_files.extend([_ref, _ref + ".fai", _run["call_dnm"]["interval"]])
    for _fam in sorted({row["family_id"] for row in _rows}):
        _child = next(row["child_id"] for row in _rows if row["family_id"] == _fam) if _cal_use_strand else None
        _inputs = family_inputs(_run, _fam, child=_child)
        _cal_files.append(str(_inputs["ped"]))
        _vcfs = [p for p in archive_files(_inputs) if p != _inputs["ped"]]
        _missing = [p for p in _vcfs if not p.is_file()]
        _has_vcfs = all(p.is_file() for p in _vcfs if p.name.endswith(".vcf.gz"))
        if _missing and (_cal_manifest or _cal_ped_manifest or "source_dir" in _cal or _has_vcfs):
            raise ValueError("Incomplete calibration archive. Missing " + ", ".join(map(str, _missing)))
        # An audit alone must preserve saved decisions. Combined runs need the
        # exact paths used by the producing rules, even for absolute manifest paths.
        if not _missing and Path(_run["output_dir"]).resolve() == Path(output_dir).resolve():
            for _path in _vcfs:
                _cal_colocated.append(str(Path(output_dir) / _path.relative_to(_run["output_dir"])))
                _stat = _path.stat()
                _cal_source_stats.append((str(_path), _stat.st_size, _stat.st_mtime_ns))
        else:
            _cal_files.extend(map(str, _vcfs))

# Snakemake can replace a directory output on rerun. Never put a review,
# manifest, reference, or contributing archive inside that output directory.
_cal_destination = Path(_cal_dir).resolve()
_cal_protected = _cal_files + [p for p, _, _ in _cal_source_stats]
for _run in _cal_runs.values():
    _cal_protected.extend([_run["output_dir"], _run["ref"]["sequence"], _run["call_dnm"]["interval"]])
    if not _cal_ped_manifest:
        _cal_protected.append(_run["ped_dir"])
for _path in _cal_protected:
    if (Path(os.path.abspath(_path)).is_relative_to(Path(os.path.abspath(_cal_dir))) or
            Path(_path).resolve().is_relative_to(_cal_destination)):
        raise ValueError(f"Calibration input {_path} is inside the calibration output directory {_cal_dir}")


def _calibration_call_inputs(wildcards):
    if not _cal_colocated:
        return []
    # Snakemake 7 exposes the resolved targets when it evaluates input functions.
    # Include implicit all, explicit rule/file combinations and cluster jobs.
    dag = workflow.persistence.dag
    names = {rule.name for rule in dag.targetrules} | dag.target_jobs_rules
    audit_only = names <= {"calibrate_small_variants"} and all(
        Path(target).resolve() == _cal_destination for target in dag.targetfiles
    )
    return [] if audit_only else list(dict.fromkeys(_cal_colocated))


rule calibrate_small_variants:
    input:
        sources=list(dict.fromkeys(_cal_files)),
        calls=_calibration_call_inputs,
        driver=workflow.source_path("../scripts/calibrate_small_variants.py"),
        helpers=_cal_helpers
    output:
        results=directory(_cal_dir)
    params:
        source_args=lambda w: _cal_source_args,
        args=_cal_args,
        archive_stats=lambda w, input: [] if input.calls else _cal_source_stats
    resources:
        mem_mb=4000,
        runtime=240
    conda:
        "../envs/calibration.yaml"
    container:
        tc_container("calibration")
    log:
        output_dir + "/logs/calibration.log"
    shell:
        "python {input.driver:q} {params.source_args:q} "
        "--outdir {output.results:q} {params.args:q} > {log:q} 2>&1"

optional_output.append(_cal_dir)
