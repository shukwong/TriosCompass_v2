_mq60_bam = os.path.join(output_dir, "mq60", "{subj}.bam")


def small_variant_alignment_inputs(caller):
    enabled = config[caller].get("mq60_only", False)
    if not isinstance(enabled, bool):
        raise ValueError(f"{caller}.mq60_only must be true or false")
    inputs = {"coverage_qc": chromosome_coverage_gate}
    if enabled:
        inputs.update(bam=_mq60_bam, bai=_mq60_bam + ".bai")
    else:
        inputs["bam"] = get_bam_by_subj
    return inputs


rule small_variant_mq60_bam:
    input:
        alignment=get_bam_by_subj,
        idx=alignment_index if calling_contigs else [],
        coverage_qc=chromosome_coverage_gate,
        ref=genome,
        fai=genome_fai
    output:
        bam=temp(_mq60_bam),
        bai=temp(_mq60_bam + ".bai")
    threads: config["threads"].get("small_variant_mq60_bam", 4)
    params:
        # Visit contigs in header order so the BAM can be indexed as it is written.
        multi_region=["-M", "-X"] if calling_contigs else [],
        contigs=calling_contigs
    conda: "../envs/samtools.yaml"
    container: None if workflow.use_conda else tc_container("samtools", "docker://euformatics/samtools:1.19.2")
    shell:
        """
        idx={input.idx:q}
        if [[ -n "$idx" && ( ! -s "$idx" || "$idx" -ot {input.alignment:q} ) ]]; then
            echo "Regional MQ60 input index is empty or older than the alignment: $idx" >&2
            exit 1
        fi
        samtools view --no-PG -@ $(({threads} - 1)) -T {input.ref:q} -b -e 'mapq == 60' \
            {params.multi_region} --write-index -o {output.bam:q}##idx##{output.bai:q} \
            {input.alignment:q} {input.idx:q} {params.contigs:q}
        """
