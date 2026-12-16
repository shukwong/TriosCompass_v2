# Shared per-sample Manta and per-trio smoove discovery.
EXCLUDE_BED = config["dnSV"].get("exclude_bed") or config["dnSV"].get("GraphTyper2+smoove", {}).get("exclude_bed")
if not EXCLUDE_BED:
    raise ValueError("Set dnSV.exclude_bed (or the legacy GraphTyper2+smoove.exclude_bed)")

# Only declare indexes inside workflow-owned BAM directories. External
# alignments are read-only and keep the index selected beside the BAM.
_sv_generated_bams = config["fastq_input"]["enable"] or config["bam_input"]["reset_RG"]
if _sv_integration_enabled and _sv_generated_bams:
    _sv_alignment_dir = "fq2bam" if config["fastq_input"]["enable"] else "fixed-rg"

    rule sv_bam_index:
        input: bam=get_bam_by_subj
        output: output_dir + "/" + _sv_alignment_dir + "/{subj}.bam.bai"
        resources: mem_mb=1024, runtime=1440
        conda: None if workflow.use_singularity else "../envs/samtools.yaml"
        container: tc_container("samtools", "docker://euformatics/samtools:1.19.2")
        shell:
            """
            tmp=$(mktemp {output:q}.tmp.XXXXXX)
            trap 'rm -f -- "$tmp"' EXIT
            samtools index -b {input.bam:q} "$tmp"
            mv -- "$tmp" {output:q}
            """


# Manta and Smoove infer index paths instead of accepting a sidecar argument.
# If several indexes exist or the index lives beside a symlink target, expose
# only the selected pair, without writing to the source directory.
_sv_discovery_pairs = {}
_sv_discovery_links = {}
if _sv_integration_enabled and not _sv_generated_bams:
    import sys
    from pathlib import Path
    sys.path.insert(0, os.path.dirname(workflow.source_path("../scripts/alignment_indexes.py")))
    from alignment_indexes import current_index as _sv_current_index

    _sv_link_dir = output_dir + "/sv_integration/.discovery"
    for _sample in final_subjs:
        _bam = Path(get_bam(_sample))
        _idx = _sv_current_index(_bam) if _bam.is_file() else None
        if not _idx:
            raise ValueError(f"Integrated discovery requires a current BAM index for {_sample}: {_bam}")
        _sv_adjacent_sidecars = [p.absolute() for ext in (".bai", ".csi")
                     for p in (Path(str(_bam) + ext), _bam.with_suffix(ext)) if p.is_file()]
        if _sv_adjacent_sidecars == [Path(_idx)]:
            _sv_discovery_pairs[_sample] = (str(_bam), _idx)
        else:
            _ext = Path(_idx).suffix
            _alias = f"{_sv_link_dir}/{_ext[1:]}/{_sample}.bam"
            _sv_discovery_pairs[_sample] = (_alias, _alias + _ext)
            _sv_discovery_links[_sample] = (str(_bam), _idx)

    if _sv_discovery_links:
        rule sv_discovery_links:
            input:
                bam=lambda w: _sv_discovery_links[w.subj][0],
                index=lambda w: _sv_discovery_links[w.subj][1]
            output:
                bam=_sv_link_dir + "/{ext,bai|csi}/{subj}.bam",
                index=_sv_link_dir + "/{ext,bai|csi}/{subj}.bam.{ext}"
            params:
                source=lambda w, input: os.path.realpath(input.bam),
                sidecar=lambda w, input: os.path.realpath(input.index)
            container: tc_container("utility", "docker://python:3.11-slim")
            shell:
                """
                ln -s -- {params.source:q} {output.bam:q}
                ln -s -- {params.sidecar:q} {output.index:q}
                """


def _sv_discovery_pair(sample):
    if sample in _sv_discovery_pairs:
        return _sv_discovery_pairs[sample]
    bam = get_bam(sample)
    return bam, bam + ".bai" if _sv_integration_enabled else None


def _sv_discovery_sources(wildcards, input):
    return tuple(os.path.realpath(path) for path in input)


rule manta_create_run_script:
    input:
        coverage_qc=chromosome_coverage_gate,
        bam=lambda w: _sv_discovery_pair(w.subj)[0],
        bam_index=lambda w: [_sv_discovery_pair(w.subj)[1]] if _sv_integration_enabled else [],
        ref = genome,
        fai = genome_fai
    output:
        output_dir + '/manta/{subj}/runWorkflow.py',
        output_dir + '/manta/{subj}/runWorkflow.py.config.pickle'
    params:
        resolved_inputs=_sv_discovery_sources,
        prefix = output_dir + '/manta/{subj}'
    singularity: tc_container("manta", "docker://szarate/manta:v1.6.0")
    shell:
        'configManta.py \
            --bam {input.bam:q} \
            --referenceFasta {input.ref:q} \
            --runDir {params.prefix:q}'

rule manta_call:
    input:
        coverage_qc=chromosome_coverage_gate,
        cmd = output_dir + '/manta/{sample}/runWorkflow.py',
        pickle = output_dir + '/manta/{sample}/runWorkflow.py.config.pickle'
    output:
        multiext(output_dir + '/manta/{sample}/results/variants/', 'candidateSmallIndels.vcf.gz','candidateSmallIndels.vcf.gz.tbi', 'candidateSV.vcf.gz', 'candidateSV.vcf.gz.tbi','diploidSV.vcf.gz','diploidSV.vcf.gz.tbi'),
        multiext(output_dir + '/manta/{sample}/results/stats/',
        'alignmentStatsSummary.txt', 'svCandidateGenerationStats.tsv','svCandidateGenerationStats.xml','svLocusGraphStats.tsv')
    threads: config["threads"]["manta_call"]
    benchmark:
        "benchmarks/manta_call/{sample}.tsv"
    singularity: tc_container("manta", "docker://szarate/manta:v1.6.0")
    shell:
        '{input.cmd:q} -m local -j {threads}'

# Each trio needs a separate directory for smoove's intermediate files.
rule smoove:
    input:
        coverage_qc=chromosome_coverage_gate,
        bams=lambda w: [_sv_discovery_pair(p.id)[0] for p in families[w.fam]],
        bam_indexes=lambda w: [_sv_discovery_pair(p.id)[1] for p in families[w.fam]] if _sv_integration_enabled else [],
        exclude_bed = EXCLUDE_BED,
        ref = genome,
        fai = genome_fai
    output:
        vcf = output_dir + "/smoove/{fam}/{fam}-smoove.genotyped.vcf.gz",
        csi = output_dir + "/smoove/{fam}/{fam}-smoove.genotyped.vcf.gz.csi"
    threads: config["threads"]["smoove"]
    resources:
        runtime="24h",
        mem_mb=100000
    benchmark:
        "benchmarks/smoove/{fam}.tsv"
    params:
        resolved_inputs=_sv_discovery_sources,
        prefix = "{fam}",
        out_dir =  output_dir + "/smoove/{fam}"
    container: tc_container("smoove", "docker://brentp/smoove")
    shell: """
        smoove call -x --name {params.prefix:q} -o {params.out_dir:q} --exclude {input.exclude_bed:q} --fasta {input.ref:q} -p {threads} --genotype {input.bams:q}
    """
