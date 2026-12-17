_dv_gvcf = output_dir + "/deepvariant_pb/{subj}.deepvariant.g.vcf"
_dv_outputs = {"gvcf": _dv_gvcf, "gz": _dv_gvcf + ".gz", "tbi": _dv_gvcf + ".gz.tbi"}
_dv_scatter = small_variant_scatter("deepvariant")
# GLnexus uses each basename as a dataset ID; the trio needs three distinct names.
_dv_shard = output_dir + "/deepvariant_cpu_chrom/{chrom}/{subj}.g.vcf.gz"

if caller_backend("deepvariant") == "cpu":
    _dv_inputs = small_variant_alignment_inputs("deepvariant")
    if _dv_scatter:
        _dv_inputs["bed"] = scatter_bed
        _dv_cpu_outputs = {"gz": _dv_shard, "tbi": _dv_shard + ".tbi"}
        _dv_benchmark = output_dir + "/benchmark/deepvariant_cpu_chrom/{subj}/{chrom}.tsv"
        _dv_regions = lambda w, input: ["--regions", input.bed]
        _dv_plain_output = ""
    else:
        _dv_cpu_outputs = _dv_outputs
        _dv_benchmark = output_dir + "/benchmark/deepvariant_cpu/{subj}.tsv"
        _dv_regions = ["--regions", " ".join(calling_contigs)] if calling_contigs else []
        _dv_plain_output = "gzip -dc {output.gz:q} > {output.gvcf:q}"

    rule deepvariant_cpu:
        name: "deepvariant_cpu_chrom" if _dv_scatter else "deepvariant_cpu"
        input:
            **_dv_inputs,
            ref=genome,
            fai=genome_fai,
            # Snakemake's source cache under the host home may be hidden inside the container.
            check_contigs=os.path.join(workflow.basedir, "scripts", "deepvariant_contigs.py")
        output: **_dv_cpu_outputs
        threads: config["threads"]["deepvariant_cpu"]
        resources: mem_mb=32000
        benchmark: _dv_benchmark
        container: tc_container("deepvariant_cpu")
        params:
            regions=_mq60_call_options("deepvariant", _dv_regions),
            expected_file=lambda w, input: input.bed if _dv_scatter else input.fai,
            requested=[] if _dv_scatter else calling_contigs,
            # Empty gVCFs otherwise share the sample name "default" in GLnexus.
            sample=["--sample_name", "{subj}"]
        shell:
            """
            # Check the post-call validator before spending time on the caller.
            if [[ ! -f {input.check_contigs:q} || ! -r {input.check_contigs:q} ]]; then
                echo "DeepVariant container cannot read the contig checker:" {input.check_contigs:q} >&2
                exit 1
            fi
            for tool in python3 tabix; do
                if ! command -v "$tool" >/dev/null; then
                    echo "DeepVariant contig check requires $tool in the container" >&2
                    exit 1
                fi
            done
            # Verify every read group before assigning the pedigree ID.
            if ! samtools view -H {input.bam:q} | EXPECTED_SM={wildcards.subj:q} awk -F '\\t' '
                $1 == "@RG" {{
                    groups++
                    samples = 0
                    for (i = 2; i <= NF; i++) {{
                        if ($i ~ /^SM:/) {{
                            samples++
                            if ($i != "SM:" ENVIRON["EXPECTED_SM"]) bad = 1
                        }}
                    }}
                    if (samples != 1) bad = 1
                }}
                END {{ exit (!groups || bad) }}'; then
                printf 'Alignment read-group sample must match pedigree sample %s\\n' {wildcards.subj:q} >&2
                exit 1
            fi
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
                --num_shards {threads} {params.regions:q} {params.sample:q} --novcf_stats_report \
                --intermediate_results_dir "$work" --output_vcf "$work/variants.vcf" \
                --output_gvcf {output.gz:q}
            python3 {input.check_contigs:q} {output.gz:q} {params.expected_file:q} {params.requested:q}
            """ + _dv_plain_output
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

def _dv_joint_inputs(w):
    pattern = _dv_shard if _dv_scatter else _dv_gvcf + ".gz"
    gvcfs = [pattern.format(subj=person.id, **w) for person in families[w.fam]]
    return {"gvcf": gvcfs, "tbi": [path + ".tbi" for path in gvcfs]}


if _dv_scatter:
    _dv_joint_vcf = output_dir + "/glnexus_dv_chrom/{fam}/{chrom}.vcf.gz"
    _dv_joint_outputs = {"vcf": temp(_dv_joint_vcf), "tbi": temp(_dv_joint_vcf + ".tbi")}
    _dv_joint_benchmark = output_dir + "/benchmark/glnexus_dv_chrom/{fam}/{chrom}.tsv"
else:
    _dv_joint_vcf = output_dir + "/glnexus/{fam}.dv_combined.vcf.gz"
    _dv_joint_outputs = {"vcf": _dv_joint_vcf, "tbi": _dv_joint_vcf + ".tbi"}
    _dv_joint_benchmark = output_dir + "/benchmark/glnexus_dv/dv_{fam}.tsv"


rule glnexus_dv:
    name: "glnexus_dv_chrom" if _dv_scatter else "glnexus_dv"
    input:
        unpack(_dv_joint_inputs),
        coverage_qc=chromosome_coverage_gate,
        ref=genome,
        bed=scatter_bed if _dv_scatter else []
    output: **_dv_joint_outputs
    threads: config["threads"]["glnexus_dv"]
    benchmark: _dv_joint_benchmark
    conda: "../envs/glnexus.yaml"
    container: tc_container("glnexus")
    params:
        regions=lambda w, input: ["--bed", input.bed] if _dv_scatter else [],
        config=config["deepvariant"]["glnexus_config"]
    shell:
        """
        work=$(mktemp -d "$(dirname {output.vcf:q})/glnexus.XXXXXXXX")
        trap 'rm -rf -- "$work"' EXIT
        glnexus_cli -t {threads} --config {params.config:q} {params.regions:q} \
            --dir "$work/db" {input.gvcf:q} | bcftools norm -f {input.ref:q} -m - -Oz -o {output.vcf:q}
        tabix -p vcf {output.vcf:q}
        """
