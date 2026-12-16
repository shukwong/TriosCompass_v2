import json
import sys

_rufus_index_helper = workflow.source_path("../scripts/alignment_indexes.py")
sys.path.insert(0, os.path.dirname(_rufus_index_helper))
from alignment_indexes import current_index as _rufus_current_index


def _rufus_bam_indexes(bams):
    # A stable BAM may have an independently versioned index. Track declared
    # sidecars in both the DAG and the staging command in pedigree order.
    indexes = []
    for bam in bams:
        if os.path.isfile(bam):
            index = _rufus_current_index(bam)
            if index is not None:
                indexes.append(index)
    return indexes


def _rufus_external_indexes(w):
    if config["fastq_input"]["enable"] or config["bam_input"]["reset_RG"]:
        return [bam + ".bai" for bam in get_bams_by_family(w)] if _sv_integration_enabled else []
    return _rufus_bam_indexes(get_bams_by_family(w))


_rufus_config = config.get("rufus", {})
_rufus_work = _rufus_config.get("work_dir", output_dir + "/rufus/work")
_rufus_image = tc_container("rufus")
if _rufus_image and _rufus_config.get("container"):
    raise ValueError("Use containers.rufus for the entire rule or rufus.container for the caller, not both")


def _rufus_protect_inputs():
    # Snakemake removes existing outputs, logs and benchmarks before the
    # helper can validate them. Check all families, including source aliases.
    from pathlib import Path
    destinations = [Path(output_dir, "rufus", "rufus_summary.tsv")]
    for family in fam_ids:
        destinations.extend((Path(output_dir, "rufus", family + ".rufus.vcf"),
                             Path(output_dir, "logs", "rufus", family + ".log"),
                             Path(output_dir, "benchmark", "rufus", family + ".tsv")))
        if _sv_integration_enabled:
            dest = Path(output_dir, "sv_integration", family)
            destinations.extend(dest / name for name in (
                "alleles.tsv", "sites.vcf.gz", "sites.vcf.gz.tbi", "calls.vcf.gz",
                "calls.vcf.gz.tbi", "report.tsv", "candidates.vcf"))
            destinations.extend(Path(output_dir, "logs", "sv_integration", f"{family}.{step}.log")
                                for step in ("catalog", "genotype", "evidence"))
    if _sv_integration_enabled and _sv_generated_bams:
        destinations.extend(Path(get_bam(sample) + ".bai") for sample in final_subjs)
    label = "RUFUS or integrated SV" if _sv_integration_enabled else "RUFUS"
    paths, inodes = set(), set()
    for path in destinations:
        paths.update((path.parent.resolve() / path.name, path.resolve()))
        if path.exists():
            info = path.stat()
            inodes.add((info.st_dev, info.st_ino))

    # Alias symlink destinations must not occupy an input pathname. Do not
    # follow their final component here: valid links resolve to the input.
    if _sv_integration_enabled:
        for sample in _sv_discovery_links:
            for alias in _sv_discovery_pairs[sample]:
                target = Path(alias)
                paths.add(target.parent.resolve() / target.name)

    def check(source):
        path = Path(source).expanduser()
        if path.resolve() in paths or path.parent.resolve() / path.name in paths:
            raise ValueError(f"{label} output, log or benchmark would overwrite input {source}")
        if inodes and path.exists():
            info = path.stat()
            if (info.st_dev, info.st_ino) in inodes:
                raise ValueError(f"{label} output, log or benchmark would overwrite input {source}")

    for source in (*workflow.configfiles, pep.config_file, *ped_files, genome, genome_fai,
                   _rufus_index_helper, workflow.source_path("../scripts/run_rufus.py")):
        check(source)
    if _sv_integration_enabled:
        check(EXCLUDE_BED)
        for helper in ("sv_catalog.py", "sv_genotype.py", "sv_evidence.py", "sv_identity.py"):
            check(workflow.source_path("../scripts/" + helper))
    for suffix in (".amb", ".ann", ".bwt", ".pac", ".sa"):
        check(genome + suffix)
    for key in ("sample_table", "subsample_table"):
        tables = pep.config.get(key, [])
        for table in tables if isinstance(tables, list) else [tables]:
            if table:
                check(table)
    for column in (("R1", "R2") if config["fastq_input"]["enable"] else ("BAM",)):
        for source in samples[column]:
            check(source)
            if column == "BAM":
                path = Path(source)
                for base in {path, path.resolve()}:
                    for ext in ((".crai",) if path.suffix.lower() == ".cram" else (".bai", ".csi")):
                        for index in (Path(str(base) + ext), base.with_suffix(ext)):
                            if os.path.lexists(index):
                                check(index)


_rufus_protect_inputs()


rule run_rufus:
    input:
        coverage_qc=chromosome_coverage_gate,
        bams=get_bams_by_family,
        indexes=_rufus_external_indexes,
        ped=config["ped_dir"] + "/{fam}.ped",
        ref=genome,
        fai=genome_fai,
        bwa=multiext(genome, ".amb", ".ann", ".bwt", ".pac", ".sa"),
        index_helper=_rufus_index_helper,
        helper=workflow.source_path("../scripts/run_rufus.py")
    output:
        vcf=report(
            output_dir + "/rufus/{fam}.rufus.vcf",
            caption="../report/dnSV_rufus.rst",
            category="RUFUS variants",
            subcategory="Calls",
            labels={"Family": "{fam}", "File type": "VCF"}
        )
    params:
        samples=lambda w: [person.id for person in families[w.fam]],
        resolved_inputs=lambda w, input: tuple(os.path.realpath(p) for p in (
            *input.bams, *input.indexes, input.ped, input.ref, input.fai, *input.bwa)),
        index_args=lambda w, input: ["--indexes", *input.indexes] if len(input.indexes) == len(input.bams) else [],
        settings=json.dumps(_rufus_config),
        work_dir=_rufus_work
    threads:
        _rufus_config.get("threads", config.get("threads", {}).get("rufus", 24))
    resources:
        mem_mb=_rufus_config.get("mem_mb", 256000),
        runtime=_rufus_config.get("runtime_minutes", 5760)
    log:
        output_dir + "/logs/rufus/{fam}.log"
    benchmark:
        output_dir + "/benchmark/rufus/{fam}.tsv"
    container:
        _rufus_image
    shell:
        """
        python {input.helper:q} run \
            --ped {input.ped:q} --family {wildcards.fam:q} \
            --samples {params.samples:q} --bams {input.bams:q} {params.index_args:q} \
            --reference {input.ref:q} --threads {threads} \
            --settings-json {params.settings:q} \
            --work-dir {params.work_dir:q} --output {output.vcf:q} > {log:q} 2>&1
        """


rule rufus_summary:
    input:
        vcfs=expand(output_dir + "/rufus/{fam}.rufus.vcf", fam=fam_ids),
        index_helper=_rufus_index_helper,
        helper=workflow.source_path("../scripts/run_rufus.py")
    output:
        report(
            output_dir + "/rufus/rufus_summary.tsv",
            caption="../report/dnSV_rufus.rst",
            category="RUFUS variants",
            subcategory="Record counts"
        )
    params:
        families=fam_ids
    threads: 1
    resources:
        mem_mb=1000,
        runtime=30
    container:
        tc_container("utility")
    shell:
        """
        python {input.helper:q} summary \
            --families {params.families:q} --vcfs {input.vcfs:q} --output {output:q}
        """


if _rufus_config.get("enable", False):
    optional_output.append(expand(output_dir + "/rufus/{fam}.rufus.vcf", fam=fam_ids))
    optional_output.append(output_dir + "/rufus/rufus_summary.tsv")
