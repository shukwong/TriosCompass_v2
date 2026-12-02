"""Optional mitochondrial trio analysis from imported evidence or aligned reads."""
import json
import math

_mtdna_allowed = {"enable", "mode", "counts", "sample_qc", "background", "thresholds",
                  "mem_mb", "runtime_minutes", "calling"}
_mtdna_unknown = set(_mtdna_config) - _mtdna_allowed
if _mtdna_unknown:
    raise ValueError("Unknown mtdna options: " + ", ".join(sorted(_mtdna_unknown)))
_mtdna_mode = _mtdna_config.get("mode", "evidence")
if _mtdna_mode not in ("evidence", "bam"):
    raise ValueError("mtdna.mode must be evidence or bam")
for _mtdna_key in ("counts", "sample_qc"):
    if _mtdna_mode == "evidence":
        if not isinstance(_mtdna_config.get(_mtdna_key), str) or not _mtdna_config[_mtdna_key].strip():
            raise ValueError("mtdna." + _mtdna_key + " must be a nonempty TSV path when enabled")
    elif _mtdna_config.get(_mtdna_key, "") not in ("", None):
        raise ValueError("mtdna." + _mtdna_key + " must be omitted in bam mode; evidence is generated")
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
_mtdna_default_mem = 6000 if _mtdna_mode == "bam" else 2000
_mtdna_default_runtime = 240 if _mtdna_mode == "bam" else 60
for _mtdna_key, _mtdna_default in (("mem_mb", _mtdna_default_mem), ("runtime_minutes", _mtdna_default_runtime)):
    _mtdna_value = _mtdna_config.get(_mtdna_key, _mtdna_default)
    if isinstance(_mtdna_value, bool) or not isinstance(_mtdna_value, int) or _mtdna_value < 1:
        raise ValueError("mtdna." + _mtdna_key + " must be a positive integer")
_mtdna_calling = _mtdna_config.get("calling", {})
if not isinstance(_mtdna_calling, dict):
    raise ValueError("mtdna.calling must be a configuration mapping")
_mtdna_calling_defaults = {
    "contig": "chrM", "shift": 8000, "threads": 2, "java_heap_mb": 3000,
    "min_mapq": 20, "min_baseq": 30, "assembly_min_baseq": 10, "autosomal_windows": 10,
    "autosomal_window_size": 1000, "self_reference": True, "filter_min_allele_fraction": 0,
}
_mtdna_command_defaults = {name: [name] for name in ("bwa", "samtools", "bcftools", "gatk")}
if set(_mtdna_calling) - set(_mtdna_calling_defaults) - {"commands", "discovery_vaf"}:
    raise ValueError("Unknown mtdna.calling options: " + ", ".join(sorted(set(_mtdna_calling) - set(_mtdna_calling_defaults) - {"commands", "discovery_vaf"})))
_mtdna_calling = dict(_mtdna_calling)
_mtdna_vaf = _mtdna_calling.get("filter_min_allele_fraction", _mtdna_calling_defaults["filter_min_allele_fraction"])
if isinstance(_mtdna_vaf, bool) or not isinstance(_mtdna_vaf, (int, float)) or not math.isfinite(_mtdna_vaf) or not 0 <= _mtdna_vaf < 0.95:
    raise ValueError("mtdna.calling.filter_min_allele_fraction must be a finite fraction >= zero and < 0.95")
if "discovery_vaf" in _mtdna_calling:
    # Preserve explicitly configured legacy caller filtering, independently of
    # the biological discovery tier in mtdna.thresholds.
    _mtdna_legacy_vaf = _mtdna_calling.pop("discovery_vaf")
    if isinstance(_mtdna_legacy_vaf, bool) or not isinstance(_mtdna_legacy_vaf, (int, float)) or not math.isfinite(_mtdna_legacy_vaf) or not 0 < _mtdna_legacy_vaf < 0.95:
        raise ValueError("mtdna.calling.discovery_vaf must be a finite fraction between zero and 0.95")
    if "filter_min_allele_fraction" in _mtdna_calling and _mtdna_vaf != _mtdna_legacy_vaf:
        raise ValueError("mtdna.calling.discovery_vaf conflicts with filter_min_allele_fraction")
    _mtdna_calling["filter_min_allele_fraction"] = _mtdna_legacy_vaf
_mtdna_calling = dict(_mtdna_calling_defaults, **_mtdna_calling)
if _mtdna_calling["contig"] not in ("chrM", "MT"):
    raise ValueError("mtdna.calling.contig must be chrM or MT")
for _mtdna_key in ("shift", "threads", "java_heap_mb", "autosomal_windows", "autosomal_window_size", "min_mapq", "min_baseq", "assembly_min_baseq"):
    _mtdna_value = _mtdna_calling[_mtdna_key]
    _mtdna_minimum = 0 if _mtdna_key in ("min_mapq", "min_baseq", "assembly_min_baseq") else 1
    if isinstance(_mtdna_value, bool) or not isinstance(_mtdna_value, int) or _mtdna_value < _mtdna_minimum:
        raise ValueError("mtdna.calling." + _mtdna_key + " must be an integer >= " + str(_mtdna_minimum))
if _mtdna_calling["shift"] != 8000:
    raise ValueError("mtdna.calling.shift must be 8000 for the implemented control-region split")
if _mtdna_calling["java_heap_mb"] < 512:
    raise ValueError("mtdna.calling.java_heap_mb must be at least 512")
if _mtdna_calling["min_mapq"] > 255 or _mtdna_calling["min_baseq"] > 93 or _mtdna_calling["assembly_min_baseq"] > 93:
    raise ValueError("mtdna.calling mapping/base quality thresholds are out of range")
if not isinstance(_mtdna_calling["self_reference"], bool):
    raise ValueError("mtdna.calling.self_reference must be true or false")
_mtdna_commands = _mtdna_calling.get("commands", {})
if not isinstance(_mtdna_commands, dict) or set(_mtdna_commands) - set(_mtdna_command_defaults):
    raise ValueError("mtdna.calling.commands must map supported tool names to argv lists")
_mtdna_commands = dict(_mtdna_command_defaults, **_mtdna_commands)
for _mtdna_name, _mtdna_command in _mtdna_commands.items():
    if not isinstance(_mtdna_command, list) or not _mtdna_command or any(not isinstance(token, str) or not token or any(char in token for char in "\0\r\n") for token in _mtdna_command):
        raise ValueError("mtdna.calling.commands." + _mtdna_name + " must be a nonempty argv list")
    if TC_CONTAINER_ONLY and _mtdna_command != _mtdna_command_defaults[_mtdna_name]:
        raise ValueError("Container-only mtDNA calling requires native default tool commands inside containers.mtdna")
_mtdna_calling["commands"] = _mtdna_commands
if _mtdna_mode == "bam" and _mtdna_calling["java_heap_mb"] >= _mtdna_config.get("mem_mb", _mtdna_default_mem):
    raise ValueError("mtdna.calling.java_heap_mb must be less than mtdna.mem_mb")


def mtdna_calling_settings(wildcards, threads):
    # Snakemake can downscale requested threads to available --cores.
    return json.dumps(dict(_mtdna_calling, threads=threads), allow_nan=False)


if not fam_ids:
    raise ValueError("mtdna requires at least one complete family PED")
_mtdna_prefix = output_dir + "/mtdna/families/{fam}"
_mtdna_cohort_prefix = output_dir + "/mtdna/mtdna"
_mtdna_image = tc_container("mtdna")

_mtdna_evidence_prefix = output_dir + "/mtdna/evidence/{fam}"
if _mtdna_mode == "bam":
    rule mtdna_call_sample:
        input:
            bam=lambda w: get_bam(w.subj),
            reference=genome,
            fai=genome_fai,
            helper=workflow.source_path("../scripts/mtdna_call.py"),
            analysis=workflow.source_path("../scripts/mtdna.py"),
            reads=workflow.source_path("../scripts/mtdna_reads.py"),
            pileup=workflow.source_path("../scripts/mtdna_pileup.py"),
            statistics=workflow.source_path("../scripts/mtdna_evidence.py")
        output:
            directory(output_dir + "/mtdna/calling/{subj}")
        params:
            settings=mtdna_calling_settings
        threads:
            _mtdna_calling["threads"]
        resources:
            mem_mb=_mtdna_config.get("mem_mb", _mtdna_default_mem),
            runtime=_mtdna_config.get("runtime_minutes", _mtdna_default_runtime)
        log:
            output_dir + "/logs/mtdna/calling/{subj}.log"
        conda:
            "../envs/mtdna.yaml"
        container:
            _mtdna_image
        shell:
            """
            python {input.helper:q} run --bam {input.bam:q} --reference {input.reference:q} \
                --sample {wildcards.subj:q} --output-dir {output:q} \
                --settings-json {params.settings:q} > {log:q} 2>&1
            """


    rule mtdna_prepare_family:
        input:
            sample_dirs=lambda w: [output_dir + "/mtdna/calling/" + person.id for person in families[w.fam]],
            ped=config["ped_dir"] + "/{fam}.ped",
            helper=workflow.source_path("../scripts/mtdna_call.py"),
            analysis=workflow.source_path("../scripts/mtdna.py"),
            reads=workflow.source_path("../scripts/mtdna_reads.py"),
            pileup=workflow.source_path("../scripts/mtdna_pileup.py"),
            statistics=workflow.source_path("../scripts/mtdna_evidence.py")
        output:
            counts=_mtdna_evidence_prefix + ".counts.tsv",
            qc=_mtdna_evidence_prefix + ".sample_qc.tsv",
            diagnostics=_mtdna_evidence_prefix + ".diagnostics.json",
            union=_mtdna_evidence_prefix + ".union.vcf"
        params:
            prefix=_mtdna_evidence_prefix,
            settings=mtdna_calling_settings
        threads: 1
        resources:
            mem_mb=_mtdna_config.get("mem_mb", _mtdna_default_mem),
            runtime=_mtdna_config.get("runtime_minutes", _mtdna_default_runtime)
        log:
            output_dir + "/logs/mtdna/evidence/{fam}.log"
        conda:
            "../envs/mtdna.yaml"
        container:
            _mtdna_image
        shell:
            """
            python {input.helper:q} family --ped {input.ped:q} --family {wildcards.fam:q} \
                --sample-dirs {input.sample_dirs:q} --output-prefix {params.prefix:q} \
                --settings-json {params.settings:q} > {log:q} 2>&1
            """


    rule mtdna_sample_read_qc:
        input:
            call_dir=output_dir + "/mtdna/calling/{subj}",
            helper=workflow.source_path("../scripts/mtdna_qc.py"),
            reads=workflow.source_path("../scripts/mtdna_reads.py"),
            pileup=workflow.source_path("../scripts/mtdna_pileup.py")
        output:
            json=output_dir + "/mtdna/qc/samples/{subj}.json",
            coverage=output_dir + "/mtdna/qc/samples/{subj}.coverage.tsv",
            variants=output_dir + "/mtdna/qc/samples/{subj}.variants.tsv"
        params:
            manifest=lambda w: output_dir + "/mtdna/calling/" + w.subj + "/call.json",
            prefix=output_dir + "/mtdna/qc/samples/{subj}"
        threads: 1
        resources:
            mem_mb=_mtdna_config.get("mem_mb", _mtdna_default_mem),
            runtime=_mtdna_config.get("runtime_minutes", _mtdna_default_runtime)
        log:
            output_dir + "/logs/mtdna/qc/{subj}.log"
        conda:
            "../envs/mtdna.yaml"
        container:
            _mtdna_image
        shell:
            """
            python {input.helper:q} --manifest {params.manifest:q} \
                --output-prefix {params.prefix:q} > {log:q} 2>&1
            """


rule mtdna_family:
    input:
        counts=_mtdna_evidence_prefix + ".counts.tsv" if _mtdna_mode == "bam" else _mtdna_config["counts"],
        qc=_mtdna_evidence_prefix + ".sample_qc.tsv" if _mtdna_mode == "bam" else _mtdna_config["sample_qc"],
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
        mem_mb=_mtdna_config.get("mem_mb", _mtdna_default_mem),
        runtime=_mtdna_config.get("runtime_minutes", _mtdna_default_runtime)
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
        mem_mb=_mtdna_config.get("mem_mb", _mtdna_default_mem),
        runtime=_mtdna_config.get("runtime_minutes", _mtdna_default_runtime)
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


_mtdna_qc_prefix = output_dir + "/mtdna/qc/mtdna_qc"

rule mtdna_qc_report:
    input:
        qc=expand(output_dir + "/mtdna/qc/samples/{subj}.json", subj=sorted(final_subjs)) if _mtdna_mode == "bam" else [],
        coverage=expand(output_dir + "/mtdna/qc/samples/{subj}.coverage.tsv", subj=sorted(final_subjs)) if _mtdna_mode == "bam" else [],
        variants=expand(output_dir + "/mtdna/qc/samples/{subj}.variants.tsv", subj=sorted(final_subjs)) if _mtdna_mode == "bam" else [],
        summaries=expand(output_dir + "/mtdna/families/{fam}.summary.json", fam=fam_ids),
        helper=workflow.source_path("../scripts/mtdna_qc_report.py")
    output:
        html=report(_mtdna_qc_prefix + ".html", caption="../report/mtdna.rst", category="Mitochondrial DNA", subcategory="Read and coverage QC"),
        table=_mtdna_qc_prefix + ".tsv",
        multiqc=_mtdna_qc_prefix + "_mqc.json",
        provenance=_mtdna_qc_prefix + ".provenance.json"
    params:
        prefix=_mtdna_qc_prefix,
        qc_args=["--qc-jsons"] + expand(output_dir + "/mtdna/qc/samples/{subj}.json", subj=sorted(final_subjs)) if _mtdna_mode == "bam" else []
    threads: 1
    resources:
        mem_mb=1000,
        runtime=15
    log:
        output_dir + "/logs/mtdna/qc/report.log"
    conda:
        "../envs/mtdna.yaml"
    container:
        _mtdna_image
    shell:
        """
        python {input.helper:q} {params.qc_args:q} --family-summaries {input.summaries:q} \
            --output-prefix {params.prefix:q} > {log:q} 2>&1
        """


_mtdna_outputs = expand(output_dir + "/mtdna/families/{fam}.{suffix}",
                       fam=fam_ids, suffix=["variants.tsv", "vcf", "summary.json", "qc.tsv"])
_mtdna_outputs += [_mtdna_cohort_prefix + ".cohort.tsv", _mtdna_cohort_prefix + "_mqc.json"]
_mtdna_outputs += [_mtdna_qc_prefix + suffix for suffix in (".html", ".tsv", "_mqc.json", ".provenance.json")]
if _mtdna_mode == "bam":
    _mtdna_outputs += expand(output_dir + "/mtdna/calling/{subj}", subj=sorted(final_subjs))
    _mtdna_outputs += expand(output_dir + "/mtdna/evidence/{fam}.{suffix}",
                             fam=fam_ids, suffix=["counts.tsv", "sample_qc.tsv", "diagnostics.json", "union.vcf"])

rule mtdna_all:
    input:
        _mtdna_outputs

optional_output.extend(_mtdna_outputs)
qc_output.extend([_mtdna_cohort_prefix + "_mqc.json", _mtdna_qc_prefix + "_mqc.json"])
