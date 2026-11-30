"""Optional cohort calibration using archived or workflow-produced family callsets."""
import csv
import json

_cal = config["calibration"]
_cal_source = _cal.get("source_dir", output_dir)
_cal_dir = output_dir + "/calibration"
_cal_reviews = _cal.get("reviews")
_cal_tp = _cal.get("tp")
_cal_fp = _cal.get("fp")
if bool(_cal_reviews) == bool(_cal_tp or _cal_fp):
    raise ValueError("Specify calibration.reviews or calibration.tp and/or calibration.fp")
_cal_inputs = [(flag, value) for flag, value in (
    ("--reviews", _cal_reviews), ("--tp", _cal_tp), ("--fp", _cal_fp), ("--profiles", _cal.get("profiles"))
) if value]
for _flag, _value in _cal_inputs:
    if not isinstance(_value, str) or not _value.strip():
        raise ValueError("Calibration review and profile inputs must be file paths")
_cal_heldout = _cal.get("heldout_families", [])
if not isinstance(_cal_heldout, list) or not all(isinstance(f, str) for f in _cal_heldout):
    raise ValueError("calibration.heldout_families must be a list of family IDs")
if not isinstance(_cal.get("full_pool", False), bool):
    raise ValueError("calibration.full_pool must be true or false")
_cal_args = [token for pair in _cal_inputs for token in pair]
for _family in _cal_heldout:
    _cal_args.extend(["--heldout-family", _family])
if _cal.get("reference_build"):
    _cal_args.extend(["--reference-build", _cal["reference_build"]])
if _cal.get("full_pool"):
    _cal_args.append("--full-pool")
_cal_args.extend(["--min-tp-retention", str(_cal.get("min_tp_retention", 0.95)),
                  "--min-labels-per-class", str(_cal.get("min_labels_per_class", 5))])
_cal_settings = {key: config[key] for key in ("ped_dir", "ref", "call_dnm")}
_cal_settings["output_dir"] = _cal_source

# The curated review lists identify which families need archived calls.
def calibration_family_inputs():
    families_reviewed = set()
    for flag, filename in _cal_inputs:
        if flag == "--profiles":
            continue
        with open(filename, encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            if "family_id" not in (reader.fieldnames or []):
                raise ValueError(f"Missing family_id in {filename}")
            families_reviewed.update(row["family_id"].strip() for row in reader)
    unknown = families_reviewed - set(fam_ids)
    if unknown:
        raise ValueError(f"Review families absent from configured pedigrees: {sorted(unknown)}")
    peds, calls = [], []
    for fam in sorted(families_reviewed):
        peds.append(os.path.join(config["ped_dir"], fam + ".ped"))
        for template in ("glnexus/{fam}.dv_combined.vcf.gz", "gatk_cgp/{fam}.cgp_norm.vcf.gz",
                         "gatk_genotype_gvcf_pb/{fam}.genotype_gvcf.g.vcf.gz", "slivar/DV_{fam}.dnm.vcf.gz",
                         "slivar/GATK_{fam}.dnm.vcf.gz", "GATK_DV/D_and_G.{fam}.dnm.vcf.gz"):
            path = os.path.join(_cal_source, template.format(fam=fam))
            calls.append(path)
            if template.startswith(("glnexus/", "gatk_cgp/")):
                index = next((path + ext for ext in (".tbi", ".csi") if os.path.isfile(path + ext)), path + ".tbi")
                calls.append(index)
    return peds, calls


_cal_peds, _cal_calls = calibration_family_inputs()
_cal_same_output = os.path.realpath(_cal_source) == os.path.realpath(output_dir)
_cal_missing_calls = [p for p in _cal_calls if not os.path.isfile(p)]
_cal_all_vcfs_exist = all(os.path.isfile(p) for p in _cal_calls if p.endswith(".vcf.gz"))
if ("source_dir" in _cal or _cal_all_vcfs_exist) and _cal_missing_calls:
    raise ValueError("Incomplete calibration archive. Missing " + ", ".join(_cal_missing_calls))
# In an existing run the saved decisions are the comparison standard. Do not
# let Snakemake regenerate them (e.g. because the production rule code changed).
# Track their paths, sizes and modification times as params for cache invalidation.
_cal_freeze_archive = _cal_same_output and not _cal_missing_calls
_cal_source_stats = [(p, os.stat(p).st_size, os.stat(p).st_mtime_ns) for p in _cal_calls] if _cal_freeze_archive else []


rule calibrate_small_variants:
    input:
        labels=[p for _, p in _cal_inputs],
        pedigrees=_cal_peds,
        family_files=[] if _cal_freeze_archive else _cal_calls,
        reference=genome,
        fai=genome_fai,
        interval=config["call_dnm"]["interval"],
        driver=workflow.source_path("../scripts/calibrate_small_variants.py"),
        helpers=[workflow.source_path("../scripts/" + name) for name in
                 ("calibration_evidence.py", "calibration_profiles.py", "dnm_filter.py")]
    output:
        results=directory(_cal_dir)
    params:
        settings_json=lambda w: json.dumps(_cal_settings, allow_nan=False),
        args=_cal_args,
        archive_stats=lambda w: _cal_source_stats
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
        "python {input.driver:q} --settings-json {params.settings_json:q} "
        "--outdir {output.results:q} {params.args:q} > {log:q} 2>&1"

optional_output.append(_cal_dir)
