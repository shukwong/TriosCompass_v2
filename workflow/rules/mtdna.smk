"""Optional mitochondrial trio analysis from explicit allele evidence."""
import json

_mtdna_allowed = {"enable", "counts", "sample_qc", "background", "thresholds",
                  "mem_mb", "runtime_minutes"}
_mtdna_unknown = set(_mtdna_config) - _mtdna_allowed
if _mtdna_unknown:
    raise ValueError("Unknown mtdna options: " + ", ".join(sorted(_mtdna_unknown)))
for _mtdna_key in ("counts", "sample_qc"):
    if not isinstance(_mtdna_config.get(_mtdna_key), str) or not _mtdna_config[_mtdna_key].strip():
        raise ValueError("mtdna." + _mtdna_key + " must be a nonempty TSV path when enabled")
_mtdna_background = _mtdna_config.get("background", "")
if not isinstance(_mtdna_background, str):
    raise ValueError("mtdna.background must be a TSV path or an empty string")
if _mtdna_background and not _mtdna_background.strip():
    raise ValueError("mtdna.background must not contain only whitespace")
_mtdna_thresholds = _mtdna_config.get("thresholds", {})
if not isinstance(_mtdna_thresholds, dict):
    raise ValueError("mtdna.thresholds must be a configuration mapping")
_mtdna_threshold_keys = {
    "discovery_vaf", "reportable_vaf", "denovo_vaf", "maternal_max_vaf",
    "homoplasmy_vaf", "transmission_min_vaf", "transmission_max_vaf",
    "min_mtcn", "max_mtcn", "reportable_min_mtcn", "max_contamination",
    "min_depth", "min_controls", "presence_alpha", "background_alpha",
}
if set(_mtdna_thresholds) - _mtdna_threshold_keys:
    raise ValueError("Unknown mtdna thresholds: " + ", ".join(sorted(set(_mtdna_thresholds) - _mtdna_threshold_keys)))
for _mtdna_key, _mtdna_default in (("mem_mb", 2000), ("runtime_minutes", 60)):
    _mtdna_value = _mtdna_config.get(_mtdna_key, _mtdna_default)
    if isinstance(_mtdna_value, bool) or not isinstance(_mtdna_value, int) or _mtdna_value < 1:
        raise ValueError("mtdna." + _mtdna_key + " must be a positive integer")
if not fam_ids:
    raise ValueError("mtdna requires at least one complete family PED")
_mtdna_prefix = output_dir + "/mtdna/families/{fam}"
_mtdna_cohort_prefix = output_dir + "/mtdna/mtdna"
_mtdna_image = tc_container("mtdna")


rule mtdna_family:
    input:
        counts=_mtdna_config["counts"],
        qc=_mtdna_config["sample_qc"],
        background=[_mtdna_background] if _mtdna_background else [],
        ped=config["ped_dir"] + "/{fam}.ped",
        helper=workflow.source_path("../scripts/mtdna.py"),
        statistics=workflow.source_path("../scripts/mtdna_evidence.py")
    output:
        variants=report(_mtdna_prefix + ".variants.tsv",
                        caption="../report/mtdna.rst", category="Mitochondrial DNA",
                        subcategory="Trio evidence", labels={"Family": "{fam}"}),
        vcf=_mtdna_prefix + ".vcf",
        summary=_mtdna_prefix + ".summary.json",
        qc=_mtdna_prefix + ".qc.tsv"
    params:
        prefix=output_dir + "/mtdna/families/{fam}",
        background_args=["--background", _mtdna_background] if _mtdna_background else [],
        settings=json.dumps(_mtdna_thresholds, allow_nan=False)
    threads: 1
    resources:
        mem_mb=_mtdna_config.get("mem_mb", 2000),
        runtime=_mtdna_config.get("runtime_minutes", 60)
    log:
        output_dir + "/logs/mtdna/{fam}.log"
    conda:
        "../envs/mtdna.yaml"
    container:
        _mtdna_image
    shell:
        """
        python {input.helper:q} analyze --ped {input.ped:q} --family {wildcards.fam:q} \
            --counts {input.counts:q} --sample-qc {input.qc:q} {params.background_args:q} \
            --settings-json {params.settings:q} --output-prefix {params.prefix:q} > {log:q} 2>&1
        """


rule mtdna_cohort:
    input:
        summaries=expand(output_dir + "/mtdna/families/{fam}.summary.json", fam=fam_ids),
        helper=workflow.source_path("../scripts/mtdna.py"),
        statistics=workflow.source_path("../scripts/mtdna_evidence.py")
    output:
        table=report(_mtdna_cohort_prefix + ".cohort.tsv",
                     caption="../report/mtdna.rst", category="Mitochondrial DNA",
                     subcategory="Cohort summary"),
        multiqc=_mtdna_cohort_prefix + "_mqc.json"
    params:
        prefix=_mtdna_cohort_prefix
    threads: 1
    resources:
        mem_mb=_mtdna_config.get("mem_mb", 2000),
        runtime=_mtdna_config.get("runtime_minutes", 60)
    log:
        output_dir + "/logs/mtdna/cohort.log"
    conda:
        "../envs/mtdna.yaml"
    container:
        _mtdna_image
    shell:
        """
        python {input.helper:q} aggregate --summaries {input.summaries:q} \
            --output-prefix {params.prefix:q} > {log:q} 2>&1
        """


_mtdna_outputs = expand(output_dir + "/mtdna/families/{fam}.{suffix}",
                       fam=fam_ids, suffix=["variants.tsv", "vcf", "summary.json", "qc.tsv"])
_mtdna_outputs += [_mtdna_cohort_prefix + ".cohort.tsv", _mtdna_cohort_prefix + "_mqc.json"]

rule mtdna_all:
    input:
        _mtdna_outputs

optional_output.extend(_mtdna_outputs)
qc_output.append(_mtdna_cohort_prefix + "_mqc.json")
