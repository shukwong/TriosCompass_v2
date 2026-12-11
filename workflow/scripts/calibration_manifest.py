"""Resolve run-specific trio archives for pooled variant calibration."""

import csv
from pathlib import Path
import re

import yaml

from calibration_evidence import assembly_id, iter_review_tsv, ped_trio_identity
from repeat_bed import optional_repeat_bed


def read_yaml(path):
    with open(path, encoding="utf-8") as stream:
        document = yaml.safe_load(stream)
    if not isinstance(document, dict):
        raise ValueError(f"Expected a YAML mapping in {path}")
    return document


def family_inputs(config, family, child=None):
    if not family or family in (".", "..") or Path(family).name != family:
        raise ValueError(f"Invalid family identifier {family!r}")
    source = Path(config["output_dir"])
    ped = Path(config["ped_files"][family]) if "ped_files" in config else Path(config["ped_dir"]) / f"{family}.ped"
    files = {
        "ped": ped,
        "dv_vcf": source / "glnexus" / f"{family}.dv_combined.vcf.gz",
        "hc_vcf": source / "gatk_cgp" / f"{family}.cgp_norm.vcf.gz",
        "raw_hc_vcf": source / "gatk_genotype_gvcf_pb" / f"{family}.genotype_gvcf.g.vcf.gz",
        "archive": {
            "dv": source / "slivar" / f"DV_{family}.dnm.vcf.gz",
            "hc": source / "slivar" / f"GATK_{family}.dnm.vcf.gz",
            "consensus": source / "GATK_DV" / f"D_and_G.{family}.dnm.vcf.gz",
        },
    }
    if child is not None:
        if not child or child in (".", "..") or Path(child).name != child:
            raise ValueError(f"Invalid child identifier {child!r}")
        files["child_gvcf"] = source / "gatkhc_pb" / f"{child}.gatk.g.vcf.gz"
    return files


def archive_files(files):
    """List all required sources, accepting TBI or CSI for normalized caller VCFs."""
    required = [files[key] for key in ("ped", "dv_vcf", "hc_vcf", "raw_hc_vcf")]
    required.extend(files["archive"].values())
    indexed = [files["dv_vcf"], files["hc_vcf"]]
    if "child_gvcf" in files:
        required.append(files["child_gvcf"])
        indexed.append(files["child_gvcf"])
    for path in indexed:
        tbi, csi = (Path(str(path) + ext) for ext in (".tbi", ".csi"))
        required.append(csi if not tbi.is_file() and csi.is_file() else tbi)
    return required


def apply_ref_dir(config, ref_dir):
    """Use one shared directory for the configured FASTA, its adjacent index, and callable BED."""
    if ref_dir is None:
        return
    directory = Path(ref_dir).resolve()
    for section, key in (("ref", "sequence"), ("call_dnm", "interval")):
        value = config[section][key]
        if not isinstance(value, str) or not value.strip() or not Path(value).name:
            raise ValueError(f"Expected a filename in {section}.{key} when using --ref-dir")
        # Keep the configured filename, including when it is a symlink with an adjacent .fai.
        config[section][key] = str(directory / Path(value).name)


def _archive_config(directory, row, where, *, explicit_ped, ref_dir):
    config_path = directory / row["config"]
    workdir = directory / row["workdir"] if row.get("workdir") else config_path.parent
    config = read_yaml(config_path)
    if row.get("output_dir"):
        config["output_dir"] = str(directory / row["output_dir"])
    try:
        paths = [(config, "output_dir")]
        if ref_dir is None:
            paths.extend(((config["ref"], "sequence"), (config["call_dnm"], "interval")))
        else:
            apply_ref_dir(config, ref_dir)
        if optional_repeat_bed(config["call_dnm"].get("exclude_regions_bed")) is not None:
            paths.append((config["call_dnm"], "exclude_regions_bed"))
        if explicit_ped:
            config.pop("ped_dir", None)
        else:
            paths.append((config, "ped_dir"))
        for mapping, key in paths:
            value = mapping[key]
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"{where}: {config_path} requires a nonempty {key}")
            target = workdir / value
            mapping[key] = str(target.resolve() if explicit_ped else target)
    except (KeyError, TypeError) as exc:
        raise ValueError(f"{where}: incomplete archived dataset config {config_path}: {exc}") from exc
    config["config_path"] = str(config_path)
    config["workdir"] = str(workdir)
    return config


def read_manifest(path, *, ref_dir=None):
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
            config = _archive_config(path.parent, row, where, explicit_ped=False, ref_dir=ref_dir)
            archive = Path(config["output_dir"]).resolve()
            if archive in roots:
                raise ValueError(f"{where}: runs {run_id!r} and {roots[archive]!r} point to the same archive {archive}")
            roots[archive] = run_id
            runs[run_id] = config
    if not runs:
        raise ValueError(f"{path}: no runs in manifest")
    return runs


_IGV_VERDICT = re.compile(r"\b(?:estimated_true|true|false)\b")
_IGV_LABELS = {"true": "TP", "estimated_true": "TP", "false": "FP"}


def _igv_verdict_text(value, source_row):
    """Return text outside balanced review annotations, preserving word boundaries."""
    outside = []
    expected_closers = []
    for char in value:
        if char in "([":
            expected_closers.append(")" if char == "(" else "]")
            outside.append(" ")
        elif char in ")]":
            if not expected_closers or expected_closers.pop() != char:
                raise ValueError(f"{source_row}: unmatched bracket {char!r} in IGV_result {value!r}")
        elif not expected_closers:
            outside.append(char)
    if expected_closers:
        raise ValueError(f"{source_row}: missing closing bracket {expected_closers[-1]!r} in IGV_result {value!r}")
    return "".join(outside).strip()


def _igv_label(value, source_row):
    text = _igv_verdict_text(value, source_row)
    if not text:
        return "unreviewed"
    labels = {_IGV_LABELS[token] for token in _IGV_VERDICT.findall(text.lower())}
    if not labels:
        raise ValueError(f"{source_row}: expected TRUE, Estimated_TRUE, FALSE, or blank in IGV_result, got {value!r}")
    if len(labels) > 1:
        raise ValueError(f"{source_row}: IGV_result {value!r} contains both TRUE and FALSE outside brackets. "
                         "Resolve the verdict in this row before rerunning calibration.")
    return labels.pop()


def _sheet_reviews(sheet, run, family, child):
    for record, source_row in iter_review_tsv(sheet, ("chr", "pos", "ref", "alt", "IGV_result")):
        yield {
            "run_id": run, "family_id": family, "child_id": child,
            "chrom": record["chr"], "pos_1based": record["pos"], "ref": record["ref"], "alt": record["alt"],
            "label": _igv_label(record["IGV_result"], source_row), "source_row": source_row,
            "IGV_result": record["IGV_result"],
            "Remark": record.get("Remark", ""), "Source": record.get("Source", ""),
        }


def read_trio_reviews(path, review_files=None):
    """Attach manifest IDs to each trio's original IGV sheet before allele matching."""
    path = Path(path).absolute()
    rows = []
    required = ("run_id", "family_id", "child_id", "review_tsv")
    for entry, where in iter_review_tsv(path, required):
        for key in required:
            if not entry[key]:
                raise ValueError(f"{where}: {key} is required")
        sheet = path.parent / entry["review_tsv"]
        if review_files is not None:
            review_files.append(str(sheet))
        rows.extend(_sheet_reviews(sheet, entry["run_id"], entry["family_id"], entry["child_id"]))
    if not rows:
        raise ValueError(f"{path}: the trio review inputs contain no alleles")
    return rows


def _apply_analysis_defaults(directory, row, where, default_config):
    """Fill omitted paths for one analysis without modifying its archived files."""
    analysis = directory / row["analysis_dir"]
    row["workdir"] = row.get("workdir") or str(analysis)
    row["output_dir"] = row.get("output_dir") or str(analysis / "output")
    row["config"] = row.get("config") or str(default_config)
    if not row.get("ped"):
        ped_dir = analysis / "ped"
        legacy_dir = analysis / "peds"
        if not ped_dir.exists() and legacy_dir.is_dir():
            ped_dir = legacy_dir
        matches = sorted(p for p in ped_dir.glob("*.ped") if p.is_file())
        if len(matches) != 1:
            raise ValueError(f"{where}: expected one *.ped file in {ped_dir}, found {len(matches)}; "
                             "specify the intended file in the ped column")
        row["ped"] = str(matches[0])


def read_ped_manifest(path, input_files=None, *, default_config=None, ref_dir=None):
    """Group native review sheets by archive, deriving family and child from each PED."""
    path = Path(path).absolute()
    # Snakemake runs cached scripts and supplies the default YAML from the workflow checkout.
    if default_config is None:
        default_config = Path(__file__).resolve().parents[2] / "config" / "config.yaml"
    configs, by_run = {}, {}
    for row, where in iter_review_tsv(path, ("review_tsv",)):
        if not row["review_tsv"]:
            raise ValueError(f"{where}: review_tsv is required")
        if row.get("analysis_dir"):
            _apply_analysis_defaults(path.parent, row, where, default_config)
        elif not row.get("ped") or not row.get("config"):
            raise ValueError(f"{where}: specify analysis_dir or both ped and config")
        config = _archive_config(path.parent, row, where, explicit_ped=True, ref_dir=ref_dir)
        archive = str(Path(config["output_dir"]).resolve())
        ped = path.parent / row["ped"]
        sheet = path.parent / row["review_tsv"]
        family, child = ped_trio_identity(ped)
        if archive in configs:
            prior = configs[archive]
            if (prior["call_dnm"] != config["call_dnm"] or
                    prior["ref"]["sequence"] != config["ref"]["sequence"] or
                    assembly_id(str(prior["ref"].get("build") or "")) != assembly_id(str(config["ref"].get("build") or ""))):
                raise ValueError(f"{where}: conflicting calibration settings for archive {archive}")
        else:
            config["ped_files"] = {}
            configs[archive] = config
        peds = configs[archive]["ped_files"]
        if family in peds and Path(peds[family]).resolve() != ped.resolve():
            raise ValueError(f"{where}: different PED files for family {family!r} in archive {archive}")
        peds[family] = str(ped)
        if input_files is not None:
            input_files.extend((config["config_path"], str(ped), str(sheet)))
        for review in _sheet_reviews(sheet, archive, family, child):
            by_run.setdefault(archive, []).append(review)
    if not by_run:
        raise ValueError(f"{path}: the trio review inputs contain no alleles")
    return configs, by_run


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
