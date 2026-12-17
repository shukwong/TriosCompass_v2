"""Share one current alignment index between regional MQ60 selection and coverage QC."""

# Keep generated indexes in the results, including on read-only inputs (BIOWULF_AGENTS.md).
_alignment_indexes = output_dir + "/chromosome_coverage/indexes"
_index_tolerance_seconds = config.get("bam_input", {}).get("index_mtime_tolerance_seconds", 0)
if type(_index_tolerance_seconds) is not int or _index_tolerance_seconds < 0:
    raise ValueError("bam_input.index_mtime_tolerance_seconds must be a nonnegative integer")
_index_tolerance_ns = _index_tolerance_seconds * 1_000_000_000


def _alignment_sidecars(bam):
    extensions = [".crai"] if bam.lower().endswith(".cram") else [".csi", ".bai"]
    return [base + ext for ext in extensions for base in (bam, os.path.splitext(bam)[0])]


def alignment_index(w):
    bam = get_bam_by_subj(w)
    if not config["fastq_input"]["enable"] and not config["bam_input"]["reset_RG"]:
        # An older index can silently omit reads added to a replacement BAM or CRAM.
        indexes = [p for p in _alignment_sidecars(bam) if os.path.isfile(p) and os.path.getsize(p) > 0]
        if indexes and os.path.isfile(bam):
            newest = max(indexes, key=lambda p: os.stat(p).st_mtime_ns)
            if os.stat(bam).st_mtime_ns - os.stat(newest).st_mtime_ns <= _index_tolerance_ns:
                return newest
    return _alignment_indexes + "/" + w.subj + ".idx"


# Keep the original rule and path so existing coverage outputs can be reused.
rule chromosome_coverage_index:
    input: bam=get_bam_by_subj
    output: _alignment_indexes + "/{subj}.idx"
    params: candidates=lambda w: _alignment_sidecars(get_bam_by_subj(w))
    resources: mem_mb=1024, runtime=1440
    conda: None if workflow.use_singularity else "../envs/samtools.yaml"
    container: tc_container("samtools", "docker://euformatics/samtools:1.19.2")
    shell:
        # Some aligners produce a sidecar as part of writing the new alignment.
        # Otherwise create an index in the results, even for read-only source BAMs.
        "for idx in {params.candidates:q}; do "
        "  if [[ -s \"$idx\" && ! \"$idx\" -ot {input.bam:q} ]]; then cp -- \"$idx\" {output:q}; exit 0; fi; "
        "done; samtools index -c {input.bam:q} {output:q}"
