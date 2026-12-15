import uuid

_dv_gvcf = output_dir + "/deepvariant_pb/{subj}.deepvariant.g.vcf"
_dv_outputs = {"gvcf": _dv_gvcf, "gz": _dv_gvcf + ".gz", "tbi": _dv_gvcf + ".gz.tbi"}

if caller_backend("deepvariant") == "cpu":
    rule deepvariant_cpu:
        input:
            **small_variant_alignment_inputs("deepvariant"),
            ref=genome,
            fai=genome_fai
        output: **_dv_outputs
        threads: config["threads"]["deepvariant_cpu"]
        resources: mem_mb=32000
        benchmark: output_dir + "/benchmark/deepvariant_cpu/{subj}.tsv"
        container: tc_container("deepvariant_cpu")
        params:
            regions=["--regions", " ".join(calling_contigs)] if calling_contigs else []
        shell:
            """
            scratch=$(dirname {output.gz:q})
            if [[ -n "${{SLURM_JOB_ID:-}}" && -d "/lscratch/$SLURM_JOB_ID" ]]; then
                scratch="/lscratch/$SLURM_JOB_ID"
            elif [[ -n "${{TMPDIR:-}}" && "$TMPDIR" != /tmp ]]; then
                scratch="$TMPDIR"
            fi
            work=$(mktemp -d "$scratch/deepvariant.XXXXXXXX")
            trap 'rm -rf -- "$work"' EXIT
            export TMPDIR="$work" CUDA_VISIBLE_DEVICES=""
            export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
            export TF_NUM_INTRAOP_THREADS={threads} TF_NUM_INTEROP_THREADS=1
            run_deepvariant --model_type WGS --ref {input.ref:q} --reads {input.bam:q} \
                --num_shards {threads} {params.regions:q} --novcf_stats_report \
                --intermediate_results_dir "$work" --output_vcf "$work/variants.vcf" \
                --output_gvcf {output.gz:q}
            gzip -dc {output.gz:q} > {output.gvcf:q}
            """
else:
    rule deepvariant_pb:
        input:
            **small_variant_alignment_inputs("deepvariant"),
            ref=genome
        output: **_dv_outputs
        threads: config["threads"]["deepvariant_pb"]
        resources: gpu=1
        benchmark: output_dir + "/benchmark/deepvariant_pb/{subj}.tsv"
        conda: "../envs/tabix.yaml"
        params:
            intervals=contig_options("-L"),
            singularity_cmd=tc_parabricks(),
            bgzip_cmd=tc_exec("tabix", "bgzip"),
            tabix_cmd=tc_exec("tabix", "tabix")
        shell:
            """
            {params.singularity_cmd} pbrun deepvariant --gvcf \
                --ref {input.ref:q} --in-bam {input.bam:q} {params.intervals:q} \
                --out-variants {output.gvcf:q}
            {params.bgzip_cmd} -c {output.gvcf:q} > {output.gz:q}
            {params.tabix_cmd} {output.gz:q}
            """

rule glnexus_dv: 
    input:
        gvcf=lambda w: expand(output_dir +"/deepvariant_pb/{id}.deepvariant.g.vcf.gz", id=[person.id for person in families[w.fam]]),
        tbi=lambda w: expand(output_dir +"/deepvariant_pb/{id}.deepvariant.g.vcf.gz.tbi", id=[person.id for person in families[w.fam]]),
        ref=genome
    output:
        vcf = output_dir +"/glnexus/{fam}.dv_combined.vcf.gz",
        tbi = output_dir +"/glnexus/{fam}.dv_combined.vcf.gz.tbi"
    threads: config["threads"]["glnexus_dv"]
    benchmark:
        output_dir +"/benchmark/glnexus_dv/dv_{fam}.tsv"
    conda: "../envs/glnexus.yaml"
    container: tc_container("glnexus")
    params: 
        tempdir=temp(directory(output_dir +"/glnexus/GLnexus.DB_{}")).format(uuid.uuid4()),
        config=config["deepvariant"]["glnexus_config"] 
    shell: """
        glnexus_cli -t {threads} --config {params.config} --dir {params.tempdir} {input.gvcf} |  bcftools norm -f {input.ref} -m - -O z -o {output.vcf} 
        tabix -p vcf {output.vcf}
        rm -fr {params.tempdir}
    """
