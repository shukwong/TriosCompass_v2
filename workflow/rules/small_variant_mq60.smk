# Keep the proper-pair input distinct from older MAPQ-only intermediates,
# including when a temporary BAM has been deleted but its calls remain.
_mq60_bam = os.path.join(output_dir, "mq60", "proper_pairs", "{subj}.bam")


def _mq60_mode(caller):
    enabled = config[caller].get("mq60_only", False)
    if not isinstance(enabled, bool):
        raise ValueError(f"{caller}.mq60_only must be true or false")
    mode = config[caller].get("mq60_mode", "bam")
    if mode not in ("bam", "native"):
        raise ValueError(f"{caller}.mq60_mode must be bam or native")
    if not enabled:
        return None
    if mode == "native" and caller_backend(caller) != "cpu":
        raise ValueError(f"{caller}.mq60_mode native requires {caller}.backend: cpu")
    return mode


def _mq60_call_options(caller, regions):
    # Keep the existing list-valued parameter and shell command for unfiltered
    # runs. Adding even an empty parameter invalidates archived Snakemake calls.
    if _mq60_mode(caller) != "native":
        return regions
    flags = {
        # DeepVariant make_examples supports a minimum only.
        "deepvariant": ["--make_examples_extra_args=min_mapping_quality=60"],
        "gatk_hc": ["--minimum-mapping-quality", "60", "--maximum-mapping-quality", "60"],
    }[caller]
    # Scatter rules resolve the chromosome BED from the job's inputs.
    if callable(regions):
        return lambda w, input: regions(w, input) + flags
    return regions + flags


def small_variant_alignment_inputs(caller):
    inputs = {"coverage_qc": chromosome_coverage_gate}
    if _mq60_mode(caller) == "bam":
        inputs.update(bam=_mq60_bam, bai=_mq60_bam + ".bai")
    else:
        inputs["bam"] = get_bam_by_subj
    return inputs


def _mq60_source_index(w):
    bam = get_bam_by_subj(w)
    if not os.path.isfile(bam):
        # An archived alignment has no current sidecar to discover. Compare
        # the original selection without substituting a generated .idx path.
        # The BAM itself is still a required input for every actual rebuild.
        previous = workflow.persistence.input(_mq60_bam.format(subj=w.subj)) or []
        if bam in previous:
            for path in _alignment_sidecars(bam):
                if path in previous:
                    return path
    return alignment_index(w)


rule small_variant_mq60_bam:
    input:
        alignment=get_bam_by_subj,
        idx=_mq60_source_index if calling_contigs else [],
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
        contigs=calling_contigs,
        # Only the supplied sidecars may be older. A generated .idx must be current.
        tolerance_ns=lambda w, input: _index_tolerance_ns if input.idx in _alignment_sidecars(input.alignment) else 0
    conda: "../envs/samtools.yaml"
    container: None if workflow.use_conda else tc_container("samtools", "docker://euformatics/samtools:1.19.2")
    shell:
        """
        idx={input.idx:q}
        if [[ -n "$idx" && ( ! -f "$idx" || ! -s "$idx" ) ]]; then
            echo "Regional MQ60 input index is missing or empty: $idx" >&2
            exit 1
        fi
        if [[ -n "$idx" && "$idx" -ot {input.alignment:q} ]]; then
            # Recheck the actual files on the worker, including subsecond mtimes.
            if [[ {params.tolerance_ns} == 0 ]]; then
                echo "Regional MQ60 input index is older than the alignment: $idx" >&2
                exit 1
            fi
            bam_ns=$(date -r {input.alignment:q} +%s%N)
            idx_ns=$(date -r "$idx" +%s%N)
            if [[ ! $bam_ns =~ ^[0-9]+$ || ! $idx_ns =~ ^[0-9]+$ ]] ||
               (( 10#$bam_ns - 10#$idx_ns > {params.tolerance_ns} )); then
                echo "Regional MQ60 index mtime is outside the configured tolerance: $idx" >&2
                exit 1
            fi
        fi
        # Require PAIRED and PROPER_PAIR. Reject UNMAP and MUNMAP.
        samtools view --no-PG -@ $(({threads} - 1)) -T {input.ref:q} -b -f 3 -F 12 -e 'mapq == 60' \
            {params.multi_region} --write-index -o {output.bam:q}##idx##{output.bai:q} \
            {input.alignment:q} {input.idx:q} {params.contigs:q}
        """
