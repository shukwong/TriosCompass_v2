from functools import lru_cache
import sys

sys.path.insert(0, os.path.dirname(workflow.source_path("../scripts/small_variant_intervals.py")))
from small_variant_intervals import chromosome_groups, fasta_group_names


_scatter_config = config.get("small_variants", {})
if not isinstance(_scatter_config, dict):
    raise ValueError("small_variants must be a configuration mapping")
_scatter_enabled = _scatter_config.get("scatter_by_chromosome", False)
if not isinstance(_scatter_enabled, bool):
    raise ValueError("small_variants.scatter_by_chromosome must be true or false")


def small_variant_scatter(caller):
    return _scatter_enabled and caller_backend(caller) == "cpu"


if _scatter_enabled and not any(small_variant_scatter(c) for c in ("gatk_hc", "deepvariant")):
    raise ValueError("small_variants.scatter_by_chromosome requires at least one CPU caller")


if _scatter_enabled:
    # Keep the checkpoint off ordinary caller inputs so their workers stay isolated.
    localrules: small_variant_scatter_index

    checkpoint small_variant_scatter_index:
        input: fai=genome_fai
        output: output_dir + "/small_variant_intervals/reference.fai"
        container: tc_container("utility")
        shell: "cp {input.fai:q} {output:q}"


@lru_cache(maxsize=1)
def _index_needs_build(dag):
    # genome_faidx has just one external input (the FASTA). Plan that rule
    # alone so Snakemake applies its own mtime, checksum and provenance checks
    # before we read the index. No jobs are executed by DAG.init().
    from snakemake.dag import DAG

    faidx = workflow.get_rule("genome_faidx")
    if faidx not in dag.rules:  # a worker restricted to its assigned rule
        return False
    plan = DAG(
        workflow, rules=[faidx], targetrules=[faidx], targetfiles=set(),
        dryrun=dag.dryrun, forcerules=dag.forcerules, forcefiles=dag.forcefiles,
        force_incomplete=dag.force_incomplete, ignore_incomplete=dag.ignore_incomplete,
    )
    if not os.path.isfile(genome) and os.path.isfile(genome_fai):
        # A gather can use an existing index after the FASTA is archived.
        # Register the single leaf without traversing its missing input, but
        # retain Snakemake's force, incomplete and provenance checks.
        job = plan.rule2job(faidx)
        plan.targetjobs.add(job)
        plan.dependencies[job] = {}
        plan.check_incomplete()
        plan.update_needrun()
        if plan.needrun(job):
            raise ValueError(f"Cannot rebuild {genome_fai} without the reference FASTA {genome}")
        return False
    plan.init()
    return any(plan.needrun_jobs())


@lru_cache(maxsize=1)
def _needs_initial_shards(dag):
    # Decide once, before this run starts creating its own job markers.
    if dag.untilrules or dag.untilfiles or dag.omitrules or dag.omitfiles:
        return True
    if dag.ignore_incomplete:
        return False
    # Snakemake 7 stores interrupted jobs under its persistence directory.
    # A failed overwrite can retain successful checksums, so even a rebuilt
    # index need not invalidate its shard. Check for markers without decoding
    # paths or enumerating the full metadata tree.
    with os.scandir(os.path.join(workflow.persistence.path, "incomplete")) as markers:
        return next(markers, None) is not None


@lru_cache(maxsize=1)
def _scatter_names():
    # Snakemake 7 checks incomplete outputs and applies --until/--omit-from
    # only on the initial DAG. Expose all shards then if the index is ready.
    dag = workflow.persistence.dag
    discovery = checkpoints.small_variant_scatter_index
    if not os.path.isfile(genome_fai):
        # An old checkpoint copy can otherwise hide a missing intermediate.
        dag.forcefiles.add(genome_fai)
    if (discovery.rule.name in dag.omitrules
            or not dag.omitfiles.isdisjoint(discovery.rule.output)):
        # Keep this dependency visible so --omit-from can prune the gather
        # and its consumers before we expand any chromosome jobs.
        discovery.get()
    if _index_needs_build(dag):
        if _needs_initial_shards(dag):
            # A checkpoint would hide jobs from the initial checks. Read only
            # the names from the FASTA, never from the index being replaced.
            return fasta_group_names(genome, calling_contigs)
        discovery.get()
    groups = chromosome_groups(genome_fai, calling_contigs)
    if not os.path.isfile(genome):
        # A prebuilt BED may have no Snakemake metadata. The same shard name
        # can cover different auxiliary contigs under a new calling_contigs.
        for chrom, contigs in groups.items():
            path = scatter_bed.format(chrom=chrom)
            if os.path.isfile(path):
                with open(path) as bed:
                    if bed.read() != "".join(f"{name}\t0\t{length}\n" for name, length in contigs):
                        raise ValueError(f"Restore {genome} to rebuild {path} for the requested contigs")
    return tuple(groups)


def _check_existing_shards(paths):
    from snakemake.common import Mode
    from snakemake.dag import DAG

    if workflow.mode in (Mode.cluster, Mode.subprocess):
        return  # The controller already checked these inputs before dispatch.

    class ArchivedDAG(DAG):
        def collect_potential_dependencies(self, job, known_producers):
            # Snakemake normally drops a producer if its FASTA is unavailable
            # and its output exists. Keep every producer in this read-only
            # plan, skipping only unavailable external leaves. job.input still
            # contains their paths for comparison with recorded inputs.
            for dep in super().collect_potential_dependencies(job, known_producers):
                if dep.jobs or dep.file.exists:
                    yield dep

    dag = workflow.persistence.dag
    plan = ArchivedDAG(
        workflow, rules=workflow.rules, targetfiles=set(paths), targetrules=set(),
        dryrun=True, forcerules=dag.forcerules, forcefiles=dag.forcefiles,
        force_incomplete=dag.force_incomplete, ignore_incomplete=dag.ignore_incomplete,
    )
    plan.init()
    # Check omissions against the full graph before any selection can prune
    # upstream jobs. A sample caller can sit several steps behind a trio VCF.
    for job in plan.jobs:
        if dag.in_omitfrom(job):
            raise ValueError(f"Restore {genome} to apply --omit-from to {job.rule.name}")
        if plan.needrun(job):
            raise ValueError(
                f"Cannot reuse chromosome files. Restore {genome} to rerun "
                f"{job.rule.name} ({plan.reason(job)})"
            )
        # Even with --rerun-triggers mtime, do not label unfiltered calls
        # as MQ60 or reuse a different set of reference intervals.
        triggers = workflow.rerun_triggers
        if (("input" not in triggers and any(workflow.persistence.input_changed(job)))
                or ("params" not in triggers and any(workflow.persistence.params_changed(job)))):
            raise ValueError(f"Restore {genome} to rerun {job.rule.name} with changed inputs or parameters")


def ordered_shards(pattern):
    def inputs(wildcards):
        paths = [pattern.format(chrom=chrom, **dict(wildcards.items()))
                 for chrom in _scatter_names()]
        if not os.path.isfile(genome):
            _check_existing_shards(paths)
        return paths
    return inputs


scatter_bed = output_dir + "/small_variant_intervals/{chrom}.bed"
if _scatter_enabled:
    localrules: small_variant_scatter_interval

    rule small_variant_scatter_interval:
        input: fai=genome_fai
        output: bed=scatter_bed
        params: contigs=calling_contigs
        container: tc_container("utility")
        script: "../scripts/small_variant_intervals.py"


# Each shard contains whole contigs and has the same sample columns. Concat
# preserves gVCF reference blocks (END) and symbolic alleles without re-genotyping.
_concat_chromosomes = """
    bcftools concat -Oz -o {output.gz:q} {input.vcfs:q}
    tabix -f -p vcf {output.gz:q}
"""
# The DNM workflow reads compressed files. Materialize the legacy plain
# paths only when explicitly requested, without rerunning the gather.
_uncompress_gather = "gzip -dc {input.gz:q} > {output.plain:q}"

if small_variant_scatter("deepvariant"):
    rule deepvariant_trio_gather:
        input:
            coverage_qc=chromosome_coverage_gate,
            vcfs=ordered_shards(output_dir + "/glnexus_dv_chrom/{fam}/{chrom}.vcf.gz")
        output:
            gz=output_dir + "/glnexus/{fam}.dv_combined.vcf.gz",
            tbi=output_dir + "/glnexus/{fam}.dv_combined.vcf.gz.tbi"
        conda: "../envs/bcftools.yaml"
        container: tc_container("bcftools")
        shell: _concat_chromosomes

    rule deepvariant_cpu_gather:
        input:
            coverage_qc=chromosome_coverage_gate,
            vcfs=ordered_shards(output_dir + "/deepvariant_cpu_chrom/{chrom}/{subj}.g.vcf.gz")
        output:
            gz=output_dir + "/deepvariant_pb/{subj}.deepvariant.g.vcf.gz",
            tbi=output_dir + "/deepvariant_pb/{subj}.deepvariant.g.vcf.gz.tbi"
        conda: "../envs/bcftools.yaml"
        container: tc_container("bcftools")
        shell: _concat_chromosomes

    rule deepvariant_cpu_plain_gvcf:
        input: gz=rules.deepvariant_cpu_gather.output.gz
        output: plain=output_dir + "/deepvariant_pb/{subj}.deepvariant.g.vcf"
        conda: "../envs/bcftools.yaml"
        container: tc_container("bcftools")
        shell: _uncompress_gather

if small_variant_scatter("gatk_hc"):
    rule gatk_trio_gather:
        input:
            coverage_qc=chromosome_coverage_gate,
            vcfs=ordered_shards(output_dir + "/gatk_genotype_gvcf_cpu_chrom/{fam}/{chrom}.vcf.gz")
        output:
            gz=output_dir + "/gatk_genotype_gvcf_pb/{fam}.genotype_gvcf.g.vcf.gz",
            tbi=output_dir + "/gatk_genotype_gvcf_pb/{fam}.genotype_gvcf.g.vcf.gz.tbi"
        conda: "../envs/bcftools.yaml"
        container: tc_container("bcftools")
        shell: _concat_chromosomes

    rule gatk_trio_plain_vcf:
        input: gz=rules.gatk_trio_gather.output.gz
        output: plain=output_dir + "/gatk_genotype_gvcf_pb/{fam}.genotype_gvcf.g.vcf"
        conda: "../envs/bcftools.yaml"
        container: tc_container("bcftools")
        shell: _uncompress_gather

    rule gatk_combined_gvcf_gather:
        input:
            coverage_qc=chromosome_coverage_gate,
            vcfs=ordered_shards(output_dir + "/gatk_combine_gvcf_chrom/{fam}/{chrom}.g.vcf.gz")
        output:
            gz=output_dir + "/gatk_combine_gvcf/{fam}.combine_gvcf.g.vcf.gz",
            tbi=output_dir + "/gatk_combine_gvcf/{fam}.combine_gvcf.g.vcf.gz.tbi"
        conda: "../envs/bcftools.yaml"
        container: tc_container("bcftools")
        shell: _concat_chromosomes

    rule gatkhc_cpu_gather:
        input:
            coverage_qc=chromosome_coverage_gate,
            vcfs=ordered_shards(output_dir + "/gatkhc_cpu_chrom/{chrom}/{subj}.g.vcf.gz")
        output:
            gz=output_dir + "/gatkhc_pb/{subj}.gatk.g.vcf.gz",
            tbi=output_dir + "/gatkhc_pb/{subj}.gatk.g.vcf.gz.tbi"
        conda: "../envs/bcftools.yaml"
        container: tc_container("bcftools")
        shell: _concat_chromosomes

    rule gatkhc_cpu_plain_gvcf:
        input: gz=rules.gatkhc_cpu_gather.output.gz
        output: plain=output_dir + "/gatkhc_pb/{subj}.gatk.g.vcf"
        conda: "../envs/bcftools.yaml"
        container: tc_container("bcftools")
        shell: _uncompress_gather
