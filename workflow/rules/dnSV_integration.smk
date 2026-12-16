"""Integrate unfiltered discovery records separately for each pedigree trio."""
_sv_keys = {"enable", "max_distance", "min_gq", "regions", "threads", "mem_mb", "runtime_minutes"}
if set(_sv_integration) - _sv_keys:
    raise ValueError("Unknown sv_integration options: " + ", ".join(sorted(set(_sv_integration) - _sv_keys)))
if not fam_ids:
    raise ValueError("sv_integration requires at least one complete trio")


def _sv_int(key, default, minimum=1):
    value = _sv_integration.get(key, default)
    if type(value) is not int or value < minimum:
        raise ValueError(f"sv_integration.{key} must be an integer >= {minimum}")
    return value


_sv_distance = _sv_int("max_distance", 100)
_sv_gq = _sv_int("min_gq", 20, 0)
_sv_threads = _sv_int("threads", 2)
_sv_memory = _sv_int("mem_mb", 32000)
_sv_runtime = _sv_int("runtime_minutes", 4320)
_sv_regions = _sv_integration.get("regions", [])
import re
_sv_region_pattern = re.compile(r"chr(?:[1-9]|1[0-9]|2[0-2])(?::[1-9][0-9]*-[1-9][0-9]*)?")
if not isinstance(_sv_regions, list) or any(not isinstance(r, str) or not _sv_region_pattern.fullmatch(r)
                                            for r in _sv_regions):
    raise ValueError("sv_integration.regions must list autosomes or intervals such as chr22:1-10000")
_sv_windows = []
for _region in _sv_regions:
    _chrom, _, _bounds = _region.partition(":")
    _start, _end = map(int, _bounds.split("-")) if _bounds else (1, float("inf"))
    if _end < _start:
        raise ValueError(f"Reversed sv_integration.regions interval: {_region}")
    _sv_windows.append((_chrom, _start, _end))
_sv_windows.sort()
for _prev, _cur in zip(_sv_windows, _sv_windows[1:]):
    if _prev[0] == _cur[0] and _cur[1] <= _prev[2]:
        raise ValueError(f"Overlapping sv_integration.regions on {_cur[0]}")
_sv_prefix = output_dir + "/sv_integration/{fam}/"
_sv_image = tc_container("sv_integration")
# A supplied image already contains the toolchain. Mixed Conda/Singularity
# profiles should never try to create a second environment inside it.
_sv_env = None if workflow.use_singularity and _sv_image else "../envs/sv-integration.yaml"


def _sv_samples(w):
    return [person.id for person in families[w.fam]]


def _sv_manta_inputs(w):
    # SVimmer may have collapsed competing alleles. Keep each original file.
    return [output_dir + f"/manta/{sample}/results/variants/diploidSV.vcf.gz"
            for sample in _sv_samples(w)]


rule sv_catalog:
    input:
        coverage_qc=chromosome_coverage_gate,
        helper=workflow.source_path("../scripts/sv_catalog.py"),
        identity=workflow.source_path("../scripts/sv_identity.py"),
        manta=_sv_manta_inputs,
        smoove=output_dir + "/smoove/{fam}/{fam}-smoove.genotyped.vcf.gz",
        rufus=output_dir + "/rufus/{fam}.rufus.vcf",
        ref=genome, fai=genome_fai
    output:
        alleles=_sv_prefix + "alleles.tsv",
        sites=_sv_prefix + "sites.vcf.gz",
        tbi=_sv_prefix + "sites.vcf.gz.tbi"
    params:
        samples=_sv_samples,
        distance=_sv_distance
    resources: mem_mb=16000, runtime=720
    conda: _sv_env
    container: _sv_image
    log: output_dir + "/logs/sv_integration/{fam}.catalog.log"
    shell:
        """
        python {input.helper:q} --manta {input.manta:q} --smoove {input.smoove:q} \
            --rufus {input.rufus:q} --samples {params.samples:q} --reference {input.ref:q} \
            --max-distance {params.distance} --output {output.alleles:q} --sites {output.sites:q} \
            > {log:q} 2>&1
        """


rule sv_genotype:
    input:
        coverage_qc=chromosome_coverage_gate,
        helper=workflow.source_path("../scripts/sv_genotype.py"),
        index_helper=_rufus_index_helper,
        sites=rules.sv_catalog.output.sites,
        tbi=rules.sv_catalog.output.tbi,
        bams=get_bams_by_family,
        indexes=_rufus_external_indexes,
        ref=genome, fai=genome_fai
    output:
        calls=_sv_prefix + "calls.vcf.gz",
        tbi=_sv_prefix + "calls.vcf.gz.tbi"
    params:
        samples=_sv_samples,
        regions=["--regions", *_sv_regions] if _sv_regions else [],
        index_args=lambda w, input: ["--indexes", *input.indexes] if len(input.indexes) == 3 else [],
        resolved=lambda w, input: tuple(os.path.realpath(p) for p in (
            *input.bams, *input.indexes, input.ref, input.fai))
    threads: _sv_threads
    resources: mem_mb=_sv_memory, runtime=_sv_runtime
    conda: _sv_env
    container: _sv_image
    log: output_dir + "/logs/sv_integration/{fam}.genotype.log"
    shell:
        """
        python {input.helper:q} --sites {input.sites:q} --reference {input.ref:q} \
            --bams {input.bams:q} {params.index_args:q} --samples {params.samples:q} \
            --threads {threads} --output {output.calls:q} {params.regions:q} \
            > {log:q} 2>&1
        """


rule sv_evidence:
    input:
        coverage_qc=chromosome_coverage_gate,
        helper=workflow.source_path("../scripts/sv_evidence.py"),
        identity=workflow.source_path("../scripts/sv_identity.py"),
        alleles=rules.sv_catalog.output.alleles,
        calls=rules.sv_genotype.output.calls,
        tbi=rules.sv_genotype.output.tbi
    output:
        evidence=report(_sv_prefix + "report.tsv", category="Integrated trio SVs", subcategory="Evidence"),
        candidates=report(_sv_prefix + "candidates.vcf", category="Integrated trio SVs", subcategory="Candidates")
    params:
        samples=_sv_samples,
        min_gq=_sv_gq,
        regions=["--regions", *_sv_regions] if _sv_regions else []
    resources: mem_mb=8000, runtime=240
    conda: _sv_env
    container: _sv_image
    log: output_dir + "/logs/sv_integration/{fam}.evidence.log"
    shell:
        """
        python {input.helper:q} --alleles {input.alleles:q} --calls {input.calls:q} \
            --samples {params.samples:q} --min-gq {params.min_gq} {params.regions:q} \
            --output {output.evidence:q} --vcf {output.candidates:q} > {log:q} 2>&1
        """


_sv_results = expand(_sv_prefix + "{name}", fam=fam_ids, name=["report.tsv", "candidates.vcf"])


rule sv_integration_all:
    input: _sv_results


optional_output.extend(_sv_results)
