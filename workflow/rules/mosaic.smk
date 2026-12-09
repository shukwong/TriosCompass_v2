"""Opt-in discovery of child and transmitted parental mosaic SNVs."""

import json
import math
import sys
sys.path.insert(0, os.path.dirname(workflow.source_path("../scripts/mosaic_regions.py")))
from mosaic_regions import region as mosaic_region, shards as mosaic_regions

_mosaic_allowed = {"enable", "shard_bp", "mutect_vcf", "dv_vcf", "hc_vcf", "callable_mask", "error_rate", "het_rho",
                   "min_child_alt", "max_parental_alt", "require_parent_phase", "max_parent_depth_ratio",
                   "parent_depth_table", "min_parent_balance_z", "trio_depth_table", "parent_relative_depth_mode",
                   "min_parent_alt_mapq", "min_child_alt_mapq", "igv_report"}
if set(_mosaic) - _mosaic_allowed:
    raise ValueError("Unknown mosaic options: " + ", ".join(sorted(set(_mosaic) - _mosaic_allowed)))
_mosaic_bp = _mosaic.get("shard_bp", 10000000)
if type(_mosaic_bp) is not int or _mosaic_bp < 1:
    raise ValueError("mosaic.shard_bp must be a positive integer")
_mosaic_mask = _mosaic.get("callable_mask", True)
if not isinstance(_mosaic_mask, bool):
    raise ValueError("mosaic.callable_mask must be a boolean")
_mosaic_igv = _mosaic.get("igv_report", True)
if not isinstance(_mosaic_igv, bool):
    raise ValueError("mosaic.igv_report must be a boolean")
_mosaic_error = _mosaic.get("error_rate", 0.001)
_mosaic_rho = _mosaic.get("het_rho", 0.005)
for _key, _value in (("error_rate", _mosaic_error), ("het_rho", _mosaic_rho)):
    if (type(_value) not in (int, float) or not math.isfinite(_value) or not 0 <= _value < 1
            or (_key == "error_rate" and not 0 < _value < 0.5)):
        raise ValueError(f"Invalid mosaic.{_key}")
_mosaic_pass = {
    "min_child_alt": _mosaic.get("min_child_alt", 4),
    "max_parental_alt": _mosaic.get("max_parental_alt", 1),
    "require_parent_phase": _mosaic.get("require_parent_phase", False),
    "max_parent_depth_ratio": _mosaic.get("max_parent_depth_ratio"),
    "min_parent_balance_z": _mosaic.get("min_parent_balance_z"),
    "parent_depth_table": _mosaic.get("parent_depth_table"),
    "trio_depth_table": _mosaic.get("trio_depth_table"),
    "parent_relative_depth_mode": _mosaic.get("parent_relative_depth_mode", "off"),
    "min_parent_alt_mapq": _mosaic.get("min_parent_alt_mapq"),
    "min_child_alt_mapq": _mosaic.get("min_child_alt_mapq"),
}
if type(_mosaic_pass["min_child_alt"]) is not int or not 4 <= _mosaic_pass["min_child_alt"] <= 200:
    raise ValueError("mosaic.min_child_alt must be an integer from 4 to 200")
if type(_mosaic_pass["max_parental_alt"]) is not int or _mosaic_pass["max_parental_alt"] not in (0, 1):
    raise ValueError("mosaic.max_parental_alt must be 0 or 1")
if type(_mosaic_pass["require_parent_phase"]) is not bool:
    raise ValueError("mosaic.require_parent_phase must be a boolean")
_mosaic_pass_args = ["--min-child-alt", str(_mosaic_pass["min_child_alt"]),
                     "--max-parental-alt", str(_mosaic_pass["max_parental_alt"])]
_mosaic_relative_mode = _mosaic_pass["parent_relative_depth_mode"]
if _mosaic_relative_mode not in ("off", "mean", "pairwise", "mean_ci", "pairwise_ci"):
    raise ValueError("mosaic.parent_relative_depth_mode must be off, mean, pairwise, mean_ci or pairwise_ci")
if _mosaic_relative_mode != "off":
    _mosaic_pass_args.extend(["--parent-relative-depth-mode", _mosaic_relative_mode])
for _option in ("min_parent_alt_mapq", "min_child_alt_mapq"):
    _mosaic_alt_mq = _mosaic_pass[_option]
    if _mosaic_alt_mq is not None:
        if type(_mosaic_alt_mq) is not int or not 0 <= _mosaic_alt_mq <= 254:
            raise ValueError(f"mosaic.{_option} must be an integer between 0 and 254")
        _mosaic_pass_args.extend(["--" + _option.replace("_", "-"), str(_mosaic_alt_mq)])
_mosaic_trio_table = _mosaic_pass["trio_depth_table"]
if _mosaic_trio_table is not None:
    if not isinstance(_mosaic_trio_table, str) or not _mosaic_trio_table.strip():
        raise ValueError("mosaic.trio_depth_table must be a path to the three-sample coverage QC TSV")
elif _coverage_settings.get("enable", True):
    _mosaic_trio_table = str(rules.chromosome_coverage_report.output.sex_checks)
    _mosaic_pass["trio_depth_table"] = _mosaic_trio_table
elif _mosaic_relative_mode != "off":
    raise ValueError("Set mosaic.trio_depth_table or enable chromosome coverage QC for parental relative depth gating")
if _mosaic_pass["require_parent_phase"]:
    _mosaic_pass_args.append("--require-parent-phase")
for _option in ("min_parent_balance_z", "max_parent_depth_ratio"):
    _value = _mosaic_pass[_option]
    if _value is not None:
        if (type(_value) not in (float, int) or not math.isfinite(_value) or _value < 0
                or (_option == "max_parent_depth_ratio" and _value == 0)):
            raise ValueError(f"Invalid mosaic.{_option}")
        _mosaic_pass_args.extend(["--" + _option.replace("_", "-"), str(_value)])
_mosaic_depth_table = _mosaic_pass["parent_depth_table"]
if _mosaic_depth_table is not None:
    if not isinstance(_mosaic_depth_table, str) or not _mosaic_depth_table.strip():
        raise ValueError("mosaic.parent_depth_table must be a path to the per-sample autosomal depth TSV")
    if _mosaic_pass["max_parent_depth_ratio"] is None:
        raise ValueError("mosaic.parent_depth_table requires mosaic.max_parent_depth_ratio")
elif _mosaic_pass["max_parent_depth_ratio"] is not None:
    if not _coverage_settings.get("enable", True):
        raise ValueError("Set mosaic.parent_depth_table or enable chromosome coverage QC for max_parent_depth_ratio")
    _mosaic_depth_table = str(rules.chromosome_coverage_report.output.sex_checks)
    _mosaic_pass["parent_depth_table"] = _mosaic_depth_table
if not fam_ids:
    raise ValueError("mosaic requires at least one complete family PED")
_mosaic_root = output_dir + "/mosaic"
_mosaic_family = _mosaic_root + "/families/{fam}"
_mosaic_evidence = _mosaic_root + "/shards/{fam}/{shard}.tsv.gz"
_mosaic_coverage = _mosaic_root + "/depth/{fam}/{shard}.bed"
_mosaic_local_m2 = _mosaic_root + "/discovery/{fam}/{shard}.vcf.gz"
_mosaic_vcf = {
    "mutect": _mosaic.get("mutect_vcf", _mosaic_local_m2),
    "dv": _mosaic.get("dv_vcf", output_dir + "/glnexus/{fam}.dv_combined.vcf.gz"),
    "hc": _mosaic.get("hc_vcf", output_dir + "/gatk_genotype_gvcf_pb/{fam}.genotype_gvcf.g.vcf.gz"),
}
for _source, _template in _mosaic_vcf.items():
    if not isinstance(_template, str) or not _template.strip():
        raise ValueError(f"mosaic.{_source}_vcf must name an indexed VCF path or template")
    try:
        _template.format(fam="FAMILY", shard="chr1.1.10000000")
    except (KeyError, ValueError, IndexError) as exc:
        raise ValueError(f"Invalid mosaic.{_source}_vcf template") from exc

_mosaic_image = tc_container("mosaic", config.get("containers", {}).get("whatshap"))
_mosaic_python_env = "../envs/mosaic.yaml"
_mosaic_region_script = workflow.source_path("../scripts/mosaic_regions.py")
_mosaic_model_script = workflow.source_path("../scripts/mosaic_snv.py")
_mosaic_report_script = workflow.source_path("../scripts/mosaic_report.py")


def _mosaic_idx(sample):
    bam = str(get_bam(sample))
    ext = ".crai" if bam.lower().endswith(".cram") else ".bai"
    # Index for a generated BAM is tracked independently of any untracked
    # sidecar created by the alignment or RG correction tool.
    if not config["fastq_input"]["enable"] and not config["bam_input"]["reset_RG"]:
        for candidate in (bam + ext, os.path.splitext(bam)[0] + ext):
            if os.path.isfile(candidate) and os.path.getsize(candidate):
                return candidate
    return _mosaic_root + "/indexes/" + sample + ext


def _mosaic_roles(w):
    father, mother, child = families[w.fam]
    return [child.id, father.id, mother.id]


def _mosaic_bams(w):
    return [get_bam(sample) for sample in _mosaic_roles(w)]


def _mosaic_indexes(w):
    return [_mosaic_idx(sample) for sample in _mosaic_roles(w)]


def _mosaic_path(w, source):
    return _mosaic_vcf[source].format(fam=w.fam, shard=w.shard)


def _mosaic_vindex(w, source):
    vcf = _mosaic_path(w, source)
    if os.path.isfile(vcf + ".csi") and not os.path.isfile(vcf + ".tbi"):
        return vcf + ".csi"
    return vcf + ".tbi"


# Most projects already have the FASTA index. When it must be generated,
# checkpoint expansion waits for the effective reference dictionary.
if os.path.isfile(genome_fai):
    _mosaic_ids = list(mosaic_regions(genome_fai, _mosaic_bp))

    def _mosaic_shard_ids():
        return _mosaic_ids
else:
    checkpoint mosaic_reference_shards:
        input: fai=genome_fai, helper=_mosaic_region_script
        output: _mosaic_root + "/reference.shards.txt"
        conda: _mosaic_python_env
        container: _mosaic_image
        params: size=_mosaic_bp
        shell: "python {input.helper:q} {input.fai:q} {params.size} > {output:q}"

    def _mosaic_shard_ids():
        with open(checkpoints.mosaic_reference_shards.get().output[0]) as handle:
            return [line.strip() for line in handle if line.strip()]


rule mosaic_index:
    input: bam=get_bam_by_subj
    output: _mosaic_root + "/indexes/{subj}.{kind,bai|crai}"
    conda: "../envs/samtools.yaml"
    container: tc_container("samtools", "docker://euformatics/samtools:1.19.2")
    resources: mem_mb=1000, runtime=240
    shell: "samtools index -o {output:q} {input.bam:q}"


if "mutect_vcf" not in _mosaic:
    rule mosaic_discover_child:
        input:
            bam=get_child_bam_by_family,
            idx=lambda w: _mosaic_idx(CHILD_DICT[w.fam]),
            ref=genome, fai=genome_fai, dictionary=genome_dict,
            gate=chromosome_coverage_gate
        output: vcf=_mosaic_local_m2, tbi=_mosaic_local_m2 + ".tbi", stats=_mosaic_local_m2 + ".stats"
        params:
            region=lambda w: mosaic_region(w.shard),
            heap=_gatk_java_heap_mb,
            conda_active="true" if workflow.use_conda else "false"
        threads: 2
        resources: mem_mb=6000, runtime=720
        conda: "../envs/gatk4.yaml"
        container: tc_container("gatk4")
        log: output_dir + "/logs/mosaic/mutect/{fam}/{shard}.log"
        shell:
            """
            unset JAVA_TOOL_OPTIONS _JAVA_OPTIONS JDK_JAVA_OPTIONS
            gatk_cmd=gatk
            if {params.conda_active}; then
                : "${{CONDA_PREFIX:?The GATK Conda environment must be activated}}"
                export JAVA_HOME="$CONDA_PREFIX" PATH="$CONDA_PREFIX/bin:$PATH"
                gatk_cmd="$CONDA_PREFIX/bin/gatk"
            fi
            "$gatk_cmd" --java-options "-Xmx{params.heap}m -XX:ActiveProcessorCount={threads}" Mutect2 \
                -R {input.ref:q} -I {input.bam:q} --read-index {input.idx:q} -L {params.region:q} \
                --interval-padding 100 --native-pair-hmm-threads {threads} -O {output.vcf:q} > {log:q} 2>&1
            """


rule mosaic_classify:
    input:
        script=_mosaic_model_script, ref=genome, fai=genome_fai, gate=chromosome_coverage_gate,
        bams=_mosaic_bams, indexes=_mosaic_indexes,
        depth_table=[_mosaic_depth_table] if _mosaic_depth_table is not None else [],
        trio_table=[_mosaic_trio_table] if _mosaic_relative_mode != "off" else [],
        mutect=lambda w: _mosaic_path(w, "mutect"), m2_index=lambda w: _mosaic_vindex(w, "mutect"),
        dv=lambda w: _mosaic_path(w, "dv"), dv_index=lambda w: _mosaic_vindex(w, "dv"),
        hc=lambda w: _mosaic_path(w, "hc"), hc_index=lambda w: _mosaic_vindex(w, "hc")
    output: _mosaic_evidence
    params:
        roles=_mosaic_roles, region=lambda w: mosaic_region(w.shard), rho=_mosaic_rho, error=_mosaic_error,
        pass_args=_mosaic_pass_args,
        depth_args=lambda w, input: ["--parent-depth-table", *input.depth_table] if input.depth_table else [],
        trio_args=lambda w, input: ["--trio-depth-table", *input.trio_table] if input.trio_table else []
    resources: mem_mb=3000, runtime=480
    conda: _mosaic_python_env
    container: _mosaic_image
    log: output_dir + "/logs/mosaic/classify/{fam}/{shard}.log"
    shell:
        """
        python {input.script:q} --region {params.region:q} --reference {input.ref:q} \
            --child-id {params.roles[0]:q} --father-id {params.roles[1]:q} --mother-id {params.roles[2]:q} \
            --child-bam {input.bams[0]:q} --father-bam {input.bams[1]:q} --mother-bam {input.bams[2]:q} \
            --child-index {input.indexes[0]:q} --father-index {input.indexes[1]:q} --mother-index {input.indexes[2]:q} \
            --mutect {input.mutect:q} --dv {input.dv:q} --hc {input.hc:q} --het-rho {params.rho} --error-rate {params.error} \
            {params.pass_args:q} {params.depth_args:q} {params.trio_args:q} --output {output:q} > {log:q} 2>&1
        """


if _mosaic_mask:
    rule mosaic_callable:
        input:
            gate=chromosome_coverage_gate, ref=genome, fai=genome_fai,
            bams=_mosaic_bams, indexes=_mosaic_indexes,
            reducer=workflow.source_path("../scripts/mosaic_callable.awk")
        output: _mosaic_coverage
        params: region=lambda w: mosaic_region(w.shard)
        resources: mem_mb=1000, runtime=240
        conda: "../envs/samtools.yaml"
        container: tc_container("samtools", "docker://euformatics/samtools:1.19.2")
        shell:
            "samtools depth --reference {input.ref:q} --input-fmt-option 'filter=mapq < 255' "
            "-s -q 20 -Q 30 -G 0x800 -r {params.region:q} "
            "-X {input.bams:q} {input.indexes:q} | awk -f {input.reducer:q} > {output:q}"


_mosaic_suffixes = [".vcf.gz", ".vcf.gz.tbi", ".evidence.tsv.gz", ".parent_fragment_depth.tsv", ".summary.json"]
if _mosaic_mask:
    _mosaic_suffixes.append(".callable.bed.gz")

rule mosaic_family:
    input:
        shards=lambda w: expand(_mosaic_evidence, fam=w.fam, shard=_mosaic_shard_ids()),
        beds=lambda w: expand(_mosaic_coverage, fam=w.fam, shard=_mosaic_shard_ids()) if _mosaic_mask else [],
        script=_mosaic_report_script, model=_mosaic_model_script, ref=genome, fai=genome_fai,
        trio_table=[_mosaic_trio_table] if _mosaic_trio_table else []
    output:
        multiext(_mosaic_family, *_mosaic_suffixes)
    params:
        roles=_mosaic_roles, prefix=_mosaic_family,
        provenance=lambda w: json.dumps({"family_bams": dict(zip(("child", "father", "mother"), _mosaic_bams(w))),
                                         "candidate_vcfs": _mosaic_vcf, "shard_bp": _mosaic_bp,
                                         "error_rate": _mosaic_error, "het_rho": _mosaic_rho, **_mosaic_pass}),
        trio_args=lambda w, input: ["--trio-depth-table", *input.trio_table] if input.trio_table else [],
        coverage=lambda w, input: ["--callable-beds", *input.beds] if input.beds else []
    resources: mem_mb=3000, runtime=240
    conda: _mosaic_python_env
    container: _mosaic_image
    shell:
        """
        python {input.script:q} --reference {input.ref:q} --family {wildcards.fam:q} \
            --child-id {params.roles[0]:q} --father-id {params.roles[1]:q} --mother-id {params.roles[2]:q} \
            --output-prefix {params.prefix:q} --provenance-json {params.provenance:q} --shards {input.shards:q} {params.coverage:q} {params.trio_args:q}
        """


_mosaic_outputs = expand(_mosaic_family + "{suffix}", fam=fam_ids, suffix=_mosaic_suffixes)

if _mosaic_igv:
    _mosaic_transmitted = _mosaic_family + ".transmitted_parental_mosaic"
    _mosaic_igv_js = config.get("igv_reports", {}).get("igv_js") or workflow.source_path("../resources/igv/igv-3.5.2.min.js.gz")

    rule mosaic_parental_igv_report:
        input:
            vcf=_mosaic_family + ".vcf.gz", tbi=_mosaic_family + ".vcf.gz.tbi",
            ref=genome, fai=genome_fai, bams=_mosaic_bams, indexes=_mosaic_indexes,
            helper=workflow.source_path("../scripts/mosaic_igv_report.py"),
            igv_js=_mosaic_igv_js, igv_license=workflow.source_path("../resources/igv/LICENSE.txt")
        output:
            variants=_mosaic_transmitted + ".tsv",
            html=report(_mosaic_transmitted + ".igv.html", category="Nuclear mosaic SNVs",
                        subcategory="Transmitted parental candidates",
                        labels={"Family": "{fam}", "File type": "Interactive HTML"})
        params: samples=_mosaic_roles
        resources: mem_mb=4000, runtime=240
        conda: "../envs/igv-reports.yaml"
        container: tc_container("igv-reports")
        log: output_dir + "/logs/mosaic/igv/{fam}.log"
        shell:
            """
            python {input.helper:q} --family {wildcards.fam:q} --vcf {input.vcf:q} --reference {input.ref:q} \
                --samples {params.samples:q} --bams {input.bams:q} --indexes {input.indexes:q} \
                --igv-js {input.igv_js:q} --igv-license {input.igv_license:q} \
                --variants-tsv {output.variants:q} --output {output.html:q} > {log:q} 2>&1
            """

    _mosaic_outputs.extend(expand(_mosaic_transmitted + "{suffix}", fam=fam_ids, suffix=[".tsv", ".igv.html"]))

rule mosaic_all:
    input: _mosaic_outputs

optional_output.extend(_mosaic_outputs)
