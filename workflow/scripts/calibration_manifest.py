"""Resolve run-specific trio archives for pooled variant calibration."""

import csv
from pathlib import Path

import yaml

from calibration_evidence import iter_review_tsv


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


def archive_files(files):
    """List all required sources, accepting TBI or CSI for normalized caller VCFs."""
    required = [files[key] for key in ("ped", "dv_vcf", "hc_vcf", "raw_hc_vcf")]
    required.extend(files["archive"].values())
    for path in (files["dv_vcf"], files["hc_vcf"]):
        tbi, csi = (Path(str(path) + ext) for ext in (".tbi", ".csi"))
        required.append(csi if not tbi.is_file() and csi.is_file() else tbi)
    return required


def read_manifest(path):
    """Load dataset paths from each run's workdir and archive overrides from the manifest."""
    path = Path(path).absolute()
    runs = {}
    roots = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        if not {"run_id", "config"} <= set(fields) or len(fields) != len(set(fields)):
            raise ValueError(f"{path}: expected unique TSV columns including run_id and config")
        unexpected = set(fields) - {"run_id", "config", "workdir", "output_dir"}
        if unexpected:
            raise ValueError(f"{path}: unsupported manifest columns {sorted(unexpected)}")
        for row in reader:
            where = f"{path}:{reader.line_num}"
            if None in row or None in row.values():
                raise ValueError(f"{where}: row length differs from header")
            row = {k: v.strip() for k, v in row.items()}
            run_id = row["run_id"]
            if not run_id or not row["config"] or run_id in runs:
                raise ValueError(f"{where}: expected a unique run_id and a config path, got {run_id!r}")
            config_path = path.parent / row["config"]
            workdir = path.parent / row["workdir"] if row.get("workdir") else config_path.parent
            config = read_yaml(config_path)
            if row.get("output_dir"):
                config["output_dir"] = str(path.parent / row["output_dir"])
            try:
                for mapping, key in ((config, "output_dir"), (config, "ped_dir"),
                                     (config["ref"], "sequence"), (config["call_dnm"], "interval")):
                    value = mapping[key]
                    if not isinstance(value, str) or not value.strip():
                        raise ValueError(f"{where}: {config_path} requires a nonempty {key}")
                    mapping[key] = str(workdir / value)
            except (KeyError, TypeError) as exc:
                raise ValueError(f"{where}: incomplete archived dataset config {config_path}: {exc}") from exc
            archive = Path(config["output_dir"]).resolve()
            if archive in roots:
                raise ValueError(f"{where}: runs {run_id!r} and {roots[archive]!r} point to the same archive {archive}")
            roots[archive] = run_id
            config["config_path"] = str(config_path)
            config["workdir"] = str(workdir)
            runs[run_id] = config
    if not runs:
        raise ValueError(f"{path}: no runs in manifest")
    return runs


def read_trio_reviews(path, review_files=None):
    """Attach manifest IDs to each trio's original IGV sheet before allele matching."""
    path = Path(path).absolute()
    labels = {"true": "TP", "false": "FP", "": "unreviewed"}
    rows = []
    required = ("run_id", "family_id", "child_id", "review_tsv")
    for entry, where in iter_review_tsv(path, required):
        for key in required:
            if not entry[key]:
                raise ValueError(f"{where}: {key} is required")
        sheet = path.parent / entry["review_tsv"]
        if review_files is not None:
            review_files.append(str(sheet))
        for record, source_row in iter_review_tsv(sheet, ("chr", "pos", "ref", "alt", "Remark")):
            remark = record["Remark"].lower()
            if remark not in labels:
                raise ValueError(f"{source_row}: expected TRUE, FALSE, or blank in Remark, got {record['Remark']!r}")
            rows.append({
                "run_id": entry["run_id"], "family_id": entry["family_id"], "child_id": entry["child_id"],
                "chrom": record["chr"], "pos_1based": record["pos"], "ref": record["ref"], "alt": record["alt"],
                "label": labels[remark], "source_row": source_row, "Remark": record["Remark"],
                "IGV_result": record.get("IGV_result", ""), "Source": record.get("Source", ""),
            })
    if not rows:
        raise ValueError(f"{path}: the trio review inputs contain no alleles")
    return rows


def resolve_run(runs, family_id, explicit_run_id, where):
    """Resolve a family to an archive without using shared pedigree directories for inference."""
    if explicit_run_id:
        if explicit_run_id not in runs:
            raise ValueError(f"{where}: unknown run_id {explicit_run_id!r}")
        return explicit_run_id
    matches = []
    for run_id, config in runs.items():
        files = family_inputs(config, family_id)
        candidates = [files["dv_vcf"], files["hc_vcf"], files["raw_hc_vcf"], *files["archive"].values()]
        if any(p.is_file() for p in candidates):
            matches.append(run_id)
    if not matches:
        raise ValueError(f"{where}: no manifest archive found for family {family_id!r}")
    if len(matches) > 1:
        raise ValueError(f"{where}: ambiguous family {family_id!r} in runs {matches}; supply a run_id in the review")
    return matches[0]


def route_reviews(runs, rows):
    """Group review rows before normalizing or deduplicating alleles in each run."""
    by_run = {}
    resolved = {}
    for row in rows:
        key = row["family_id"], row.get("run_id", "")
        if key not in resolved:
            resolved[key] = resolve_run(runs, *key, row["source_row"])
        run_id = resolved[key]
        by_run.setdefault(run_id, []).append(dict(row, run_id=run_id))
    return by_run
