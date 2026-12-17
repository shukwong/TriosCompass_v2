# Compute the heap at execution time. A checkpoint-dependent gather worker
# can see a lower resource cap when inspecting the completed caller jobs.
# Storing that cap in params would invalidate their outputs.
_gatk_setup = """
        mem_mb={resources.mem_mb}
        if (( mem_mb < 512 )); then
            echo 'GATK requires at least 512 MB of memory' >&2
            exit 1
        fi
        reserve_mb=$((mem_mb / 5))
        if (( reserve_mb < 256 )); then reserve_mb=256; fi
        if (( reserve_mb > 4096 )); then reserve_mb=4096; fi
        java_heap_mb=$((mem_mb - reserve_mb))
        unset JAVA_TOOL_OPTIONS _JAVA_OPTIONS JDK_JAVA_OPTIONS
        gatk_cmd=gatk
        if {params.use_conda}; then
            : "${{CONDA_PREFIX:?The GATK Conda environment must be activated}}"
            export PATH="$CONDA_PREFIX/bin:$PATH"
            export JAVA_HOME="$CONDA_PREFIX"
            gatk_cmd="$CONDA_PREFIX/bin/gatk"
        fi
        hash -r
"""

_hc_gvcf = output_dir + "/gatkhc_pb/{subj}.gatk.g.vcf"
_hc_outputs = {"gvcf": _hc_gvcf, "gz": _hc_gvcf + ".gz", "tbi": _hc_gvcf + ".gz.tbi"}
_genotyped_vcf = output_dir + "/gatk_genotype_gvcf_pb/{fam}.genotype_gvcf.g.vcf"
_hc_scatter = small_variant_scatter("gatk_hc")

if _hc_scatter:
    _hc_sample_job = "gatkhc_cpu_chrom"
    _hc_combine_job = "gatk_combine_gvcf_chrom"
    _hc_genotype_job = "gatk_genotype_gvcf_cpu_chrom"
    _hc_sample_gz = output_dir + "/gatkhc_cpu_chrom/{chrom}/{subj}.g.vcf.gz"
    _hc_combine_gz = output_dir + "/gatk_combine_gvcf_chrom/{fam}/{chrom}.g.vcf.gz"
    _hc_genotype_gz = output_dir + "/gatk_genotype_gvcf_cpu_chrom/{fam}/{chrom}.vcf.gz"
    _hc_cpu_outputs = {"gz": _hc_sample_gz, "tbi": _hc_sample_gz + ".tbi"}
    _hc_genotype_outputs = {"gz": temp(_hc_genotype_gz), "tbi": temp(_hc_genotype_gz + ".tbi")}
    _hc_sample_benchmark = "{subj}/{chrom}.tsv"
    _hc_family_benchmark = "{fam}/{chrom}.tsv"
    _hc_interval_input = {"bed": scatter_bed}
    _hc_intervals = lambda w, input: ["-L", input.bed]
else:
    _hc_sample_job = "gatkhc_cpu"
    _hc_combine_job = "gatk_combine_gvcf"
    _hc_genotype_job = "gatk_genotype_gvcf_cpu"
    _hc_sample_gz = _hc_outputs["gz"]
    _hc_combine_gz = output_dir + "/gatk_combine_gvcf/{fam}.combine_gvcf.g.vcf.gz"
    _hc_cpu_outputs = _hc_outputs
    _hc_genotype_outputs = {"vcf": _genotyped_vcf, "gz": _genotyped_vcf + ".gz", "tbi": _genotyped_vcf + ".gz.tbi"}
    _hc_sample_benchmark = "{subj}.tsv"
    _hc_family_benchmark = "{fam}.tsv"
    _hc_interval_input = {}
    _hc_intervals = contig_options("-L")


def _hc_family_call_inputs(w):
    vcfs = [_hc_sample_gz.format(subj=person.id, **w) for person in families[w.fam]]
    return {"vcfs": vcfs, "tbis": [vcf + ".tbi" for vcf in vcfs]}


if caller_backend("gatk_hc") == "cpu":
    rule gatkhc_cpu:
        name: _hc_sample_job
        input:
            **small_variant_alignment_inputs("gatk_hc"),
            **_hc_interval_input,
            ref=genome,
            fai=genome_fai,
            ref_dict=genome_dict
        output: **_hc_cpu_outputs
        threads: config["threads"].get("gatkhc_cpu", 4)
        resources: mem_mb=16000
        conda: "../envs/gatk4.yaml"
        container: tc_container("gatk4")
        benchmark:
            os.path.join(output_dir, "benchmark", _hc_sample_job, _hc_sample_benchmark)
        params:
            intervals=_mq60_call_options("gatk_hc", _hc_intervals),
            use_conda="true" if workflow.use_conda else "false"
        shell:
            _gatk_setup + """
            "$gatk_cmd" --java-options "-Xmx${{java_heap_mb}}m -XX:ActiveProcessorCount={threads}" HaplotypeCaller \
                -R {input.ref:q} -I {input.bam:q} -ERC GVCF -A StrandBiasBySample \
                --native-pair-hmm-threads {threads} {params.intervals:q} \
                --create-output-variant-index true -O {output.gz:q}
            """ + ("" if _hc_scatter else "gzip -dc {output.gz:q} > {output.gvcf:q}")

else:
    rule gatkhc_pb:
        input:
            **small_variant_alignment_inputs("gatk_hc"),
            ref=genome,
            ref_dict=genome_dict
        output: **_hc_outputs
        threads: config["threads"]["gatkhc_pb"]
        resources:
            gpu=1
        conda: "../envs/tabix.yaml"
        params:
            intervals = contig_options("-L"),
            singularity_cmd = tc_parabricks(),
            bgzip_cmd = tc_exec("tabix", "bgzip"),
            tabix_cmd = tc_exec("tabix", "tabix")
        benchmark:
            output_dir +"/benchmark/gatkhc_pb/{subj}.tsv"
        shell: """
            {params.singularity_cmd} \
            pbrun haplotypecaller \
                --gvcf \
                --ref {input.ref:q} \
                --in-bam {input.bam:q} {params.intervals:q} \
                --out-variants {output.gvcf:q}
            {params.bgzip_cmd} -c {output.gvcf:q} > {output.gz:q}
            {params.tabix_cmd} {output.gz:q}
        """

rule gatk_combine_gvcf:
    name: _hc_combine_job
    input:
        unpack(_hc_family_call_inputs),
        coverage_qc=chromosome_coverage_gate,
        **_hc_interval_input,
        ref=genome,
        fai=genome_fai,
        ref_dict=genome_dict
    output:
        gvcf=_hc_combine_gz,
        tbi=_hc_combine_gz + ".tbi"
    threads: 1 if _hc_scatter else config["threads"]["gatk_combine_gvcf"]
    resources:
        mem_mb=16000
    conda: "../envs/gatk4.yaml"
    container: tc_container("gatk4")
    benchmark:
        os.path.join(output_dir, "benchmark", _hc_combine_job, _hc_family_benchmark)
    params:
        variants=lambda w, input: [arg for vcf in input.vcfs for arg in ("-V", vcf)],
        intervals=_hc_intervals if _hc_scatter else [],
        use_conda="true" if workflow.use_conda else "false"
    shell:
        _gatk_setup + """
        "$gatk_cmd" --java-options "-Xmx${{java_heap_mb}}m -XX:ActiveProcessorCount={threads}" CombineGVCFs \
            {params.variants:q} \
            -R {input.ref:q} {params.intervals:q} \
            --create-output-variant-index true -O {output.gvcf:q}
    """

if caller_backend("gatk_hc") == "cpu":
    rule gatk_genotype_gvcf_cpu:
        name: _hc_genotype_job
        input:
            coverage_qc=chromosome_coverage_gate,
            **_hc_interval_input,
            gvcf=_hc_combine_gz,
            tbi=_hc_combine_gz + ".tbi",
            ref=genome,
            fai=genome_fai,
            ref_dict=genome_dict
        output: **_hc_genotype_outputs
        threads: 1
        resources: mem_mb=16000
        conda: "../envs/gatk4.yaml"
        container: tc_container("gatk4")
        benchmark:
            os.path.join(output_dir, "benchmark", _hc_genotype_job, _hc_family_benchmark)
        params:
            intervals=_hc_intervals,
            use_conda="true" if workflow.use_conda else "false"
        shell:
            _gatk_setup + """
            "$gatk_cmd" --java-options "-Xmx${{java_heap_mb}}m -XX:ActiveProcessorCount={threads}" GenotypeGVCFs \
                -R {input.ref:q} -V {input.gvcf:q} {params.intervals:q} \
                --create-output-variant-index true -O {output.gz:q}
            """ + ("" if _hc_scatter else "gzip -dc {output.gz:q} > {output.vcf:q}")

else:
    rule gatk_genotype_gvcf_pb:
        input:
            coverage_qc=chromosome_coverage_gate,
            gvcf=output_dir+"/gatk_combine_gvcf/{fam}.combine_gvcf.g.vcf.gz",
            ref=genome
        output:
            vcf=_genotyped_vcf,
            gz=_genotyped_vcf + ".gz",
        threads: config["threads"]["gatk_genotype_gvcf_pb"]
        resources:
            gpu=1
        conda: "../envs/tabix.yaml"
        benchmark:
            output_dir + "/benchmark/gatk_genotype_gvcf_pb/{fam}.tsv"
        params:
            singularity_cmd = tc_parabricks(),
            bgzip_cmd = tc_exec("tabix", "bgzip"),
            tabix_cmd = tc_exec("tabix", "tabix")
        shell: """
            {params.singularity_cmd} \
            pbrun genotypegvcf \
                --in-gvcf {input.gvcf} \
                --ref {input.ref} \
                --out-vcf {output.vcf}
            {params.bgzip_cmd} -@ {threads} -c {output.vcf}> {output.gz} && \
            {params.tabix_cmd} {output.gz}
        """

# drop CalculateGenotypePosteriors completely
# gatk CalculateGenotypePosteriors \
        #     -V {input.gvcf} \
        #     -O {output.gvcf} 
        #     -ped {input.ped} --skip-population-priors


if config["gatk_hc"]["gatk_hard_filter"]["enable"]:
    rule gatk_cgp:
        input: 
            gvcf=output_dir+"/gatk_genotype_gvcf_pb/{fam}.genotype_gvcf.g.vcf.gz",
            # ped=config["ped_dir"]+"/{fam}.ped",
            ref=genome
        output: 
            # gvcf=output_dir+"/gatk_cgp/{fam}.cgp.g.vcf.gz",
            vcf=output_dir+"/gatk_cgp/{fam}.cgp_norm.vcf.gz",
            tbi=output_dir+"/gatk_cgp/{fam}.cgp_norm.vcf.gz.tbi",
        threads: config["threads"]["gatk_cgp"]
        conda: "../envs/bcftools.yaml"
        container: tc_container("bcftools")
        benchmark:
            output_dir + "/benchmark/gatk_cgp/{fam}.tsv"
        params: filter=config["gatk_hc"]["gatk_hard_filter"]["filter"]
        resources: 
        shell: """
            bcftools norm -f {input.ref} -m -  {input.gvcf} | bcftools view -i'ALT!="*"' | bcftools filter -i '{params.filter}' -Oz -o {output.vcf}
            tabix -p vcf {output.vcf}
        """

else: 
    rule gatk_cgp:
        input: 
            gvcf=output_dir+"/gatk_genotype_gvcf_pb/{fam}.genotype_gvcf.g.vcf.gz",
            ped=config["ped_dir"]+"/{fam}.ped",
            ref=genome
        output: 
            vcf=output_dir+"/gatk_cgp/{fam}.cgp_norm.vcf.gz",
            tbi=output_dir+"/gatk_cgp/{fam}.cgp_norm.vcf.gz.tbi",
        threads: config["threads"]["gatk_cgp"]
        conda: "../envs/bcftools.yaml"
        container: tc_container("bcftools")
        benchmark:
            output_dir + "/benchmark/gatk_cgp/{fam}.tsv"
        resources: 
        shell: """
            bcftools norm -f {input.ref} -m -  {input.gvcf} | bcftools view -i'ALT!="*"' -Oz -o {output.vcf}
            tabix -p vcf {output.vcf}
        """
