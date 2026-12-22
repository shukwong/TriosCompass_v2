import sys

sys.path.insert(0, os.path.dirname(workflow.source_path("../scripts/dnm_filter.py")))
from dnm_filter import child_strand_expression, dnm_expression

_repeat_helper = workflow.source_path("../scripts/repeat_bed.py")
sys.path.insert(0, os.path.dirname(_repeat_helper))
from repeat_bed import optional_repeat_bed

_repeat_source = optional_repeat_bed(config["call_dnm"].get("exclude_regions_bed"))
_repeat_bed = []
if _repeat_source is not None:
    rule prepare_dnm_repeat_bed:
        input:
            source=str(_repeat_source),
            helper=_repeat_helper
        output:
            bed=output_dir + "/slivar/intervals/exclude_regions.bed"
        conda: "../envs/calibration.yaml"
        container: tc_container("calibration")
        shell: "python {input.helper:q} {input.source:q} {output.bed:q}"

    _repeat_bed = [rules.prepare_dnm_repeat_bed.output.bed]

_slivar_dnm = """
    slivar expr --vcf {input.vcf:q} --ped {input.ped:q} --pass-only \\
        --out-vcf {output.vcf:q} --trio {params.expression:q}
"""
_compress_dnm = """
    bgzip -c {output.vcf:q} > {output.tmp:q}
    tabix -f {output.tmp:q}
    repeat_bed=({input.repeat_bed:q})
    repeat_targets=()
    if (( ${{#repeat_bed[@]}} )); then
        if [[ ! -f "${{repeat_bed[0]}}" || ! -r "${{repeat_bed[0]}}" ]]; then
            echo "Cannot read prepared exclusion BED: ${{repeat_bed[0]}}" >&2
            exit 1
        fi
        if [[ -s "${{repeat_bed[0]}}" ]]; then
            repeat_targets=(--targets-overlap 0 -T "^${{repeat_bed[0]}}")
        fi
    fi
    bcftools view -R {input.interval:q} "${{repeat_targets[@]}}" {output.tmp:q} -Oz -o {output.gz:q}
    tabix -f {output.gz:q}
"""
_strand_enabled = "child_strand_bias" in config["call_dnm"]["hc"]
_strand_expression = child_strand_expression(config["call_dnm"]["hc"])


rule call_dnm_dv:
    input:
        coverage_qc=chromosome_coverage_gate,
        vcf = output_dir +"/glnexus/{fam}.dv_combined.vcf.gz",
        ped = config["ped_dir"]+"/{fam}.ped",
        interval= config["call_dnm"]["interval"],
        repeat_bed=_repeat_bed
    output:
        vcf= output_dir +"/slivar/DV_{fam}.dnm.vcf",
        tmp = temp(output_dir +"/slivar/DV_{fam}.tmp.vcf.gz"),
        gz = output_dir +"/slivar/DV_{fam}.dnm.vcf.gz"
    benchmark:
        output_dir +"/benchmark/slivar/DV_{fam}.tsv"
    params:
        expression=dnm_expression(config["call_dnm"], "dv")
    conda: "../envs/slivar.yaml"
    container: tc_container("slivar")
    shell: _slivar_dnm + _compress_dnm

### Call dnm from gatk
if _strand_enabled:
    rule gatk_dnm_strand_candidates:
        input:
            coverage_qc=chromosome_coverage_gate,
            vcf=output_dir + "/gatk_cgp/{fam}.cgp_norm.vcf.gz",
            ped=config["ped_dir"] + "/{fam}.ped"
        output:
            vcf=temp(output_dir + "/slivar/{fam}.pre_strand.vcf")
        params:
            expression=dnm_expression(config["call_dnm"], "hc")
        conda: "../envs/slivar.yaml"
        container: tc_container("slivar")
        shell: _slivar_dnm

    rule call_dnm_gatk:
        input:
            coverage_qc=chromosome_coverage_gate,
            vcf=rules.gatk_dnm_strand_candidates.output.vcf,
            gvcf=lambda w: f"{output_dir}/gatkhc_pb/{CHILD_DICT[w.fam]}.gatk.g.vcf.gz",
            tbi=lambda w: f"{output_dir}/gatkhc_pb/{CHILD_DICT[w.fam]}.gatk.g.vcf.gz.tbi",
            ref=genome,
            fai=genome_fai,
            interval=config["call_dnm"]["interval"],
            repeat_bed=_repeat_bed,
            helper=workflow.source_path("../scripts/child_strand_bias.py")
        output:
            vcf=output_dir + "/slivar/GATK_{fam}.dnm.vcf",
            tmp=temp(output_dir + "/slivar/GATK_{fam}.tmp.vcf.gz"),
            gz=output_dir + "/slivar/GATK_{fam}.dnm.vcf.gz",
            tbi=output_dir + "/slivar/GATK_{fam}.dnm.vcf.gz.tbi"
        params:
            child=lambda w: CHILD_DICT[w.fam],
            filters=["-i", _strand_expression] if _strand_expression else []
        conda: "../envs/calibration.yaml"
        container: tc_container("calibration")
        benchmark:
            output_dir + "/benchmark/slivar/GATK_{fam}.tsv"
        shell:
            """
            python {input.helper:q} --input {input.vcf:q} --output - \\
                --gvcf {input.gvcf:q} --child {params.child:q} --reference {input.ref:q} | \\
                bcftools view {params.filters:q} -Ov -o {output.vcf:q}
            """ + _compress_dnm
else:
    use rule call_dnm_dv as call_dnm_gatk with:
        input:
            coverage_qc=chromosome_coverage_gate,
            vcf=output_dir+"/gatk_cgp/{fam}.cgp_norm.vcf.gz",
            ped = config["ped_dir"]+"/{fam}.ped",
            interval= config["call_dnm"]["interval"],
            repeat_bed=_repeat_bed
        output:
           vcf= output_dir +"/slivar/GATK_{fam}.dnm.vcf",
           tmp = temp(output_dir +"/slivar/GATK_{fam}.tmp.vcf.gz"),
           gz = output_dir +"/slivar/GATK_{fam}.dnm.vcf.gz"
        params:
            expression=dnm_expression(config["call_dnm"], "hc")
        benchmark:
            output_dir +"/benchmark/slivar/GATK_{fam}.tsv"

rule merge_DV_GATK:
    input: 
        DV=output_dir +"/slivar/DV_{fam}.dnm.vcf.gz",
        GATK=output_dir +"/slivar/GATK_{fam}.dnm.vcf.gz"
    output:
        gz=output_dir +"/GATK_DV/{fam}.merge.dnm.vcf.gz",
        tbi=output_dir +"/GATK_DV/{fam}.merge.dnm.vcf.gz.tbi",
        both=output_dir +"/GATK_DV/D_and_G.{fam}.dnm.vcf.gz",
        both_index=output_dir + "/GATK_DV/D_and_G.{fam}.dnm.vcf.gz.tbi",
        one=output_dir +"/GATK_DV/D_or_G.{fam}.dnm.vcf.gz"
    conda: "../envs/bcftools.yaml"
    container: tc_container("bcftools")
    shell: """
        # Some bcftools builds crash when both inputs are header-only.
        merge_args=()
        if [[ "$(bcftools index -n {input.DV:q})" == 0 && "$(bcftools index -n {input.GATK:q})" == 0 ]]; then
            merge_args=(--print-header)
        fi
        bcftools merge "${{merge_args[@]}}" --force-samples --threads 2 -m none {input.DV:q} {input.GATK:q} -Oz -o {output.gz:q}
        tabix -f {output.gz}
        bcftools filter -i "N_MISSING == 0" -Oz -o {output.both} {output.gz}
        bcftools filter -i "N_MISSING > 0" -Oz -o {output.one} {output.gz}
        tabix -f {output.both}
        tabix -f {output.one}
    """

### generate vcf file of the proband
rule dnm_vcf:
    input:
        both=output_dir + "/GATK_DV/D_and_G.{fam}.dnm.vcf.gz",
        both_index=([output_dir + "/GATK_DV/D_and_G.{fam}.dnm.vcf.gz.tbi"] if _strand_enabled else []),
        hc=([output_dir + "/slivar/GATK_{fam}.dnm.vcf.gz"] if _strand_enabled else []),
        hc_index=([output_dir + "/slivar/GATK_{fam}.dnm.vcf.gz.tbi"] if _strand_enabled else [])
    output: 
        report(
            output_dir +"/dnm_vcf/{fam}.dnm.vcf.gz",
            caption="../report/dnm.rst",
            category="De novo mutations",
            subcategory="Prediction",
            labels={
                "Family": "{fam}",
                "File type": "VCF.gz",
                "Desc": "DNMs"
            }
        )
    conda: "../envs/bcftools.yaml"
    container: tc_container("bcftools")
    params: 
        proband = lambda w: CHILD_DICT[w.fam],
        # bcftools merge puts the HC sample in the second set of trio columns.
        # Copy its SB into the child-only report, which uses the DV genotype column.
        copy_sb=lambda w, input: (["-c", "FORMAT/SB", "--pair-logic", "exact", "-a", *input.hc]
                                  if _strand_enabled else [])
    shell: """
        copy_sb=({params.copy_sb:q})
        if [[ ${{#copy_sb[@]}} -gt 0 && "$(bcftools index -n {input.both:q})" == 0 ]]; then
            copy_sb=()
        fi
        bcftools annotate "${{copy_sb[@]}}" -x ID -I +"%CHROM:%POS:%REF:%ALT" {input.both:q} -Ou | \\
            bcftools view -s {params.proband:q} -Oz -o {output:q}
        tabix -f -p vcf {output:q}
    """

rule dnm_vcf_summary:
    container: tc_container("utility")
    input:
        expand(output_dir +"/dnm_vcf/{fam}.dnm.vcf.gz", fam=fam_ids)
    output:
        report(
            output_dir + "/dnm_vcf_summary/DNM_summary.txt",
            category="De novo mutations",
            subcategory="Summary",
            labels={
                "Desc": "Count of DNMs",    
                "File type": "txt",
            }
        )
    shell: """
        (echo -e "TrioID\tDNM_Cnt" && ls {input} | parallel --jobs {threads} 'id=$(basename {{/}} .dnm.vcf.gz);cnt=$(zgrep -v "^#" {{}} |wc -l); echo -e "$id\t$cnt" ')  > {output}
    """


_cluster_reports = config["call_dnm"].get("cluster_reports", True)
if not isinstance(_cluster_reports, bool):
    raise ValueError("call_dnm.cluster_reports must be true or false")

_cluster_distance_bp = config["call_dnm"].get("cluster_distance_bp", 46415)
if type(_cluster_distance_bp) is not int or _cluster_distance_bp < 0:
    raise ValueError("call_dnm.cluster_distance_bp must be a non-negative integer")

_cluster_members = output_dir + "/dnm_vcf_summary/{fam}.dnm_clusters.tsv"
_cluster_summary = output_dir + "/dnm_vcf_summary/{fam}.dnm_snv_summary.tsv"
dnm_cluster_outputs = expand([_cluster_members, _cluster_summary], fam=fam_ids)


rule summarize_dnm_clusters:
    input:
        variants=output_dir + "/dnm_vcf/{fam}.dnm.vcf.gz",
        origin=([output_dir + "/phase_DNMs/{fam}.parental_origin.tab"]
                if config["phasing"]["enable"] else []),
        summarizer=workflow.source_path("../scripts/summarize_dnm_clusters.py")
    output:
        clusters=report(_cluster_members, category="De novo mutations", subcategory="Summary",
                        labels={"Family": "{fam}", "Desc": "Cluster members"}),
        summary=report(_cluster_summary, category="De novo mutations", subcategory="Summary",
                       labels={"Family": "{fam}", "Desc": "SNV substitution counts and Ts/Tv"})
    params:
        distance=_cluster_distance_bp,
        origin_flag="--origin" if config["phasing"]["enable"] else ""
    container: tc_container("utility", "docker://python:3.11-slim")
    shell:
        "python3 {input.summarizer:q} --variants {input.variants:q} --trio {wildcards.fam:q} "
        "--distance-bp {params.distance} {params.origin_flag} {input.origin:q} "
        "--clusters {output.clusters:q} --summary {output.summary:q}"


rule dnm_cluster_summaries:
    input: dnm_cluster_outputs


if _cluster_reports:
    optional_output.extend(dnm_cluster_outputs)
