# These legacy consumers accept indexed BAM. Other callers use the primary alignment.
_compat_dir = config.get("bam_input", {}).get("compatibility_dir", output_dir + "/cram_compatibility")
_compat_bam = os.path.join(_compat_dir, "{subj}.bam")


def _bam_for_legacy_tool(sample, alignment):
    if str(alignment).lower().endswith(".cram"):
        bam = _compat_bam.format(subj=sample)
        return bam, [bam + ".bai"]
    return alignment, []


def legacy_sample_inputs(w):
    bam, indexes = _bam_for_legacy_tool(w.subj, get_bam_by_subj(w))
    return {"bam": bam, "bam_indexes": indexes}


def legacy_trio_inputs(w):
    bams, indexes = [], []
    for person in families[w.fam]:
        bam, index = _bam_for_legacy_tool(person.id, get_bam(person.id))
        bams.append(bam)
        indexes.extend(index)
    return {"bams": bams, "bam_indexes": indexes}


rule decode_compatibility_bam:
    input:
        alignment=get_bam_by_subj,
        ref=genome
    output:
        bam=temp(_compat_bam),
        bai=temp(_compat_bam + ".bai")
    threads: config.get("threads", {}).get("decode_compatibility_bam", 4)
    params:
        workers=lambda w, threads: max(0, threads - 1)
    container: tc_container("samtools", "docker://euformatics/samtools:1.19.2")
    shell:
        """
        samtools view -@ {params.workers} --no-PG -T {input.ref:q} -b -o {output.bam:q} {input.alignment:q}
        samtools index -@ {params.workers} {output.bam:q} {output.bai:q}
        """
