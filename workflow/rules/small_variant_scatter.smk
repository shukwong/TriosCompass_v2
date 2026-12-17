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


def _interval_index(wildcards):
    # A missing FASTA can make Snakemake treat its index as an external
    # input. Check the producer even for a directly targeted BED or copy.
    if not os.path.isfile(genome):
        try:
            if not os.path.isfile(genome_fai) or _index_needs_build(workflow.persistence.dag):
                raise ValueError(f"Cannot rebuild {genome_fai}")
        except ValueError as error:
            raise FileNotFoundError(f"Reference FASTA unavailable ({genome}). {error}") from error
    return genome_fai


if _scatter_enabled:
    # Keep the checkpoint off ordinary caller inputs so their workers stay isolated.
    localrules: small_variant_scatter_index

    checkpoint small_variant_scatter_index:
        input: fai=_interval_index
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
    if faidx not in dag.rules and os.path.isfile(genome):
        return False  # a worker restricted to its assigned rule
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
    return _has_incomplete_markers(dag)


@lru_cache(maxsize=1)
def _has_incomplete_markers(dag):
    if dag.ignore_incomplete:
        return False
    # Snakemake 7 stores interrupted jobs under its persistence directory.
    # A failed overwrite can retain successful checksums, so even a rebuilt
    # index need not invalidate its shard. Check for markers without decoding
    # paths or enumerating the full metadata tree.
    with os.scandir(os.path.join(workflow.persistence.path, "incomplete")) as markers:
        return next(markers, None) is not None


def _until_only(dag, names):
    # Snakemake expands input functions before pruning jobs for --until.
    # A downstream boundary in the same request must keep its full checks.
    if not (dag.untilrules or dag.untilfiles):
        return False
    return dag.untilrules <= names and all(
        any(workflow.get_rule(name).is_producer(path) for name in names)
        for path in dag.untilfiles
    )


@lru_cache(maxsize=1)
def _until_reference_only(dag):
    return _until_only(dag, {"genome_faidx", "small_variant_scatter_index", "small_variant_scatter_interval"})


def _bed_matches(path, contigs):
    # BED annotations and the final newline do not affect the intervals.
    with open(path) as bed:
        rows = [line.split()[:3] for line in bed if line.strip() and not line.startswith("#")]
    return rows == [[name, "0", str(length)] for name, length in contigs]


def _checkpoint_omitted(dag):
    discovery = checkpoints.small_variant_scatter_index.rule
    return discovery.name in dag.omitrules or not dag.omitfiles.isdisjoint(discovery.output)


@lru_cache(maxsize=1)
def _scatter_names():
    # Snakemake 7 checks incomplete outputs and applies --until/--omit-from
    # only on the initial DAG. Expose all shards then if the index is ready.
    dag = workflow.persistence.dag
    discovery = checkpoints.small_variant_scatter_index
    if not os.path.isfile(genome_fai):
        # An old checkpoint copy can otherwise hide a missing intermediate.
        dag.forcefiles.add(genome_fai)
    if _checkpoint_omitted(dag):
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
    if not os.path.isfile(genome) and not _until_reference_only(dag):
        # A prebuilt BED may have no Snakemake metadata. The same shard name
        # can cover different auxiliary contigs under a new calling_contigs.
        for chrom, contigs in groups.items():
            path = scatter_bed.format(chrom=chrom)
            if os.path.isfile(path) and not _bed_matches(path, contigs):
                raise ValueError(f"Restore {genome} to rebuild {path} for the requested contigs")
    return tuple(groups)


_small_variant_alignment_rules = {
    "small_variant_mq60_bam",
    "deepvariant_cpu", "deepvariant_cpu_chrom", "deepvariant_pb",
    "gatkhc_cpu", "gatkhc_cpu_chrom", "gatkhc_pb",
}


def _missing_source_bam(wildcards):
    # An upstream BAM can be archived independently of the reference FASTA.
    # Inspect just the selected family or sample, before read-group replacement.
    samples = ([wildcards.subj] if "subj" in wildcards.keys()
               else [person.id for person in families[wildcards.fam]])
    if config["fastq_input"]["enable"]:
        # If the mapped BAM is gone, the plan must also check its FASTQs.
        return any(not os.path.isfile(get_bam(sample)) for sample in samples)
    alignments = globals().get("sample_bam_dict", {})
    return any(sample in alignments and not os.path.isfile(alignments[sample]) for sample in samples)


def _check_call_jobs(paths, archived, excluded, wildcards, *, explicit=False):
    from snakemake.common import Mode
    from snakemake.dag import DAG

    if not paths or workflow.mode in (Mode.cluster, Mode.subprocess):
        return  # Only the controller checks selected inputs before dispatch.

    dag = workflow.persistence.dag
    triggers = workflow.rerun_triggers
    check_settings = not {"input", "params"}.issubset(triggers)
    check_cache = archived or bool(excluded) or check_settings or _missing_source_bam(wildcards)
    if not check_cache and not _has_incomplete_markers(dag):
        return

    missing_sources = []

    class CallDAG(DAG):
        def collect_potential_dependencies(self, job, known_producers):
            # Snakemake normally drops a producer if its FASTA is unavailable
            # and its output exists. Keep every producer in this read-only
            # plan, skipping only unavailable external leaves. job.input still
            # contains their paths for comparison with recorded inputs.
            for dep in super().collect_potential_dependencies(job, known_producers):
                if dep.jobs or dep.file.exists:
                    yield dep
                else:
                    missing_sources.append((job, dep.file))

    plan = CallDAG(
        workflow, rules=workflow.rules, targetfiles=set(), targetrules=set(),
        dryrun=True, forcerules=dag.forcerules, forcefiles=dag.forcefiles,
        force_incomplete=dag.force_incomplete, ignore_incomplete=dag.ignore_incomplete,
    )
    for path in paths:
        job = plan.update(plan.file2jobs(path), file=path)
        plan.targetjobs.add(job)
        # A cached downstream result can outlive temp() trio VCFs. Still
        # inspect their ancestors, but leave actual file needs to Snakemake.
        if explicit or path not in job.temp_output:
            plan.targetfiles.add(path)

    if check_settings and not archived:
        # A native threshold changes no filenames. For calls feeding a trio,
        # retain input/parameter checks even under --rerun-triggers mtime.
        # Add the same reruns to the validation and actual controller DAGs.
        for job in plan.jobs:
            if job.rule.name in _small_variant_alignment_rules and _settings_changed(job, triggers):
                plan.forcefiles.update(job.output)
                dag.forcefiles.update(job.output)

    if _has_incomplete_markers(dag):
        # Snakemake 7 only checks markers for files that exist. A failed
        # overwrite can remove every output before producing the first one.
        persistence = workflow.persistence
        for job in plan.jobs:
            for output in job.output:
                if not output.exists and persistence._exists_record(persistence._incomplete_path, output):
                    if excluded and job.rule not in dag.rules:
                        raise FileNotFoundError(
                            f"Interrupted {job.rule.name} ({output}). Remove --allowed-rules to retry"
                        )
                    if archived:
                        raise ValueError(f"Restore {genome} to retry interrupted {job.rule.name} ({output})")
                    if not dag.force_incomplete:
                        raise FileNotFoundError(f"Interrupted output {output}. Retry with --rerun-incomplete")
                    dag.forcefiles.add(output)
                    plan.forcefiles.add(output)

    if not check_cache and not missing_sources:
        return
    # Match DAG.init() when comparing saved software environments. These
    # calls register the environment definitions without installing anything.
    plan.check_incomplete()
    plan.update_container_imgs()
    plan.update_conda_envs()
    plan.update_needrun()
    # The full plan can see producers that --allowed-rules hides from
    # the controller. Only require the stages that actually need to run.
    if excluded:
        blocked = sorted({job.rule.name for job in plan.needrun_jobs()} & excluded)
        if blocked:
            raise FileNotFoundError(
                f"Cannot refresh {paths[0]}. Remove --allowed-rules or include {' '.join(blocked)}"
            )
    if not archived:
        # Snakemake can discard a producer with missing inputs and fall
        # back to a stale combined gVCF. Only a job that must run needs
        # its original sources. Current calls may outlive the source BAM.
        for job, source in missing_sources:
            if plan.needrun(job):
                raise FileNotFoundError(f"Restore {source} to rerun {job.rule.name}")
        return

    # Check omissions against the full graph before any selection can prune
    # upstream jobs. Report the root cause before any downstream reruns.
    for job in reversed(plan.jobs):
        if dag.in_omitfrom(job):
            raise ValueError(f"Restore {genome} to apply --omit-from to {job.rule.name}")
        if plan.needrun(job):
            reason = plan.reason(job)
            # GLnexus has already normalized each chromosome. Only concat
            # and tabix remain, and neither needs the FASTA. Check every
            # ancestor as usual, including any forced or interrupted job.
            can_gather = (
                job.rule.name == "deepvariant_trio_gather"
                and not reason.forced
                and (reason.missing_output or reason.updated_input)
                and all(f.exists for f in job.input)
            )
            if not can_gather:
                raise ValueError(
                    f"Cannot reuse cached calls. Restore {genome} to rerun "
                    f"{job.rule.name} ({reason})"
                )
        # Even with --rerun-triggers mtime, do not label unfiltered calls
        # as MQ60 or reuse a different set of reference intervals.
        if _settings_changed(job, triggers):
            raise ValueError(f"Restore {genome} to rerun {job.rule.name} with changed inputs or parameters")


def _settings_changed(job, triggers):
    return (("input" not in triggers and any(workflow.persistence.input_changed(job)))
            or ("params" not in triggers and any(workflow.persistence.params_changed(job))))


def _caller_until_inputs(dag, fam, caller):
    # Snakemake 7 evaluates the DNM input before pruning jobs for --until.
    # Only bypass normalization when every stop is upstream and --omit-from
    # cannot reselect downstream jobs. Keep excluded producers out of the plan.
    if not (dag.untilfiles or dag.untilrules) or dag.omitrules or dag.omitfiles:
        return None
    shared = {"genome_faidx", "genome_dict", "small_variant_scatter_index",
              "small_variant_scatter_interval"}
    stages = {
        "gatk_hc": {"gatk_trio_gather", _hc_sample_job, _hc_combine_job, _hc_genotype_job,
                    "gatkhc_pb", "gatk_genotype_gvcf_pb"},
        "deepvariant": {"deepvariant_trio_gather", "deepvariant_cpu", "deepvariant_cpu_chrom",
                        "deepvariant_pb", "glnexus_dv", "glnexus_dv_chrom"},
    }
    available = {rule.name for rule in dag.rules}
    if not _until_only(dag, available & shared.union(*stages.values())):
        return None

    # Snakemake visits both branches of a merged DNM target before pruning
    # to --until. Check just this caller's stops and any shared reference jobs.
    allowed = available & (shared | stages[caller])
    paths = sorted(p for p in dag.untilfiles
                   if any(workflow.get_rule(name).is_producer(p) for name in allowed))
    for name in sorted(dag.untilrules & allowed):
        producer = workflow.get_rule(name)
        values = {"fam": fam}
        if "subj" in producer.wildcard_names:
            values["subj"] = [person.id for person in families[fam]]
        if "chrom" in producer.wildcard_names:
            values["chrom"] = _scatter_names()
        # A rule stop requests every product, including compressed copies
        # and indexes. Strip Snakemake's temp() flags before expansion.
        paths.extend(expand([str(output) for output in producer.output], **values))
    return list(dict.fromkeys(paths))


def _checked_call_inputs(pattern, *, caller=None, scatter=True):
    shards = caller is None

    def inputs(wildcards):
        from snakemake.exceptions import RuleException, WorkflowError

        dag = workflow.persistence.dag
        archived = not os.path.isfile(genome)
        # An excluded intermediate (e.g. CombineGVCFs) can hide a failed
        # child even when both the child and the requested rule are allowed.
        excluded = {r.name for r in workflow.rules if r not in dag.rules}
        try:
            # Scope recovery even without --allowed-rules. An interrupted
            # chromosome outside --until must not require its source BAM.
            if not archived and caller:
                selected = _caller_until_inputs(dag, wildcards.fam, caller)
                if selected is not None:
                    _check_call_jobs(selected, archived, excluded, wildcards, explicit=True)
                    # Snakemake 7 determines required jobs before applying
                    # --until. A cached DNM can otherwise mask a missing
                    # product of a wildcard rule, especially with mtime only.
                    dag.forcefiles.update(path for path in selected if not os.path.exists(path))
                    return selected

            if not scatter:
                path = pattern.format(**dict(wildcards.items()))
                _check_call_jobs([path], archived, excluded, wildcards)
                return path

            if archived and _until_reference_only(dag):
                # In Snakemake 7, --omit-from can add the gather back as a
                # target *after* --until prunes it. Never let that job run
                # with reference-only inputs and replace existing calls.
                if dag.omitrules or dag.omitfiles:
                    raise ValueError("Use reference-only --until separately from --omit-from")
                _interval_index(wildcards)
                # Concrete boundaries are already targets. The wildcard
                # interval rule needs the list of BEDs to expand.
                if "small_variant_scatter_interval" in dag.untilrules:
                    return [scatter_bed.format(chrom=chrom) for chrom in _scatter_names()]
                return []

            if (archived and caller == "gatk_hc" and "gatk_trio_gather" not in excluded
                    and not (dag.omitrules or dag.omitfiles)
                    and _until_only(dag, {"gatk_trio_gather"})):
                # Concrete files are already targets. A rule boundary needs
                # a family gather dependency, without expanding gatk_cgp.
                # Keep the full checks if --omit-from could reselect jobs.
                if "gatk_trio_gather" in dag.untilrules:
                    return workflow.get_rule("gatk_trio_gather").output.gz.format(fam=wildcards.fam)
                return []

            if shards:
                paths = [pattern.format(chrom=chrom, **dict(wildcards.items()))
                         for chrom in _scatter_names()]
            else:
                # The normalized VCF can outlive a failed gather, or predate
                # a new trio call. Start at the actual input to slivar so
                # both stages and their incomplete records are checked.
                if archived and _checkpoint_omitted(dag):
                    raise ValueError("Cannot reuse cached calls with the scatter checkpoint omitted")
                paths = [pattern.format(**dict(wildcards.items()))]
            _check_call_jobs(paths, archived, excluded, wildcards)
            return paths if shards else paths[0]
        except (ValueError, RuleException, WorkflowError) as error:
            if not archived:
                raise
            # Snakemake 7 can discard a producer with an input-function
            # error when a downstream file already exists (e.g. gatk_cgp).
            # Report the unavailable FASTA as a missing file so the error
            # propagates even through a cached normalized VCF.
            raise FileNotFoundError(f"Reference FASTA unavailable ({genome}). {error}") from error
    return inputs


def ordered_shards(pattern):
    return _checked_call_inputs(pattern)


def dnm_call_input(caller, pattern):
    return _checked_call_inputs(pattern, caller=caller, scatter=small_variant_scatter(caller))


scatter_bed = output_dir + "/small_variant_intervals/{chrom}.bed"
if _scatter_enabled:
    localrules: small_variant_scatter_interval

    rule small_variant_scatter_interval:
        input: fai=_interval_index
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
