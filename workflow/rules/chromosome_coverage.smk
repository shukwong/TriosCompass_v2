"""Post-alignment chromosome coverage report and pre-calling parental checks."""
_coverage_settings = config.get("bam_qc", {}).get("chromosome_coverage", {})
if not isinstance(_coverage_settings, dict) or not isinstance(_coverage_settings.get("enable", True), bool):
    raise ValueError("bam_qc.chromosome_coverage must be a mapping with a boolean enable flag")

chromosome_coverage_gate = list(onyx_gate)
if _coverage_settings.get("enable", True):
    _coverage_method = _coverage_settings.get("method", "mosdepth")
    if _coverage_method not in ("mosdepth", "bedcov", "whole"):
        raise ValueError("bam_qc.chromosome_coverage.method must be mosdepth, bedcov or whole")
    _coverage_reference_bases = _coverage_settings.get("reference_bases", "acgt" if _coverage_method == "mosdepth" else "all")
    if _coverage_reference_bases not in ("all", "acgt"):
        raise ValueError("bam_qc.chromosome_coverage.reference_bases must be all or acgt")
    if _coverage_method == "mosdepth" and _coverage_reference_bases != "acgt":
        raise ValueError("mosdepth chromosome coverage requires reference_bases: acgt")
    _coverage_mosdepth = _coverage_settings.get("mosdepth_table")
    if _coverage_mosdepth is not None:
        if not isinstance(_coverage_mosdepth, str) or not _coverage_mosdepth.strip():
            raise ValueError("bam_qc.chromosome_coverage.mosdepth_table must be a TSV path")
        if _coverage_method != "whole" or _coverage_reference_bases != "acgt":
            raise ValueError("mosdepth_table requires method: whole and reference_bases: acgt")
    _coverage_mem = _coverage_settings.get("mem_mb", 1024 if _coverage_method == "bedcov" else 4096)
    _coverage_time = _coverage_settings.get("runtime_minutes", 60 if _coverage_method == "bedcov" else 1440)
    for _key, _value in (("mem_mb", _coverage_mem), ("runtime_minutes", _coverage_time)):
        if type(_value) is not int or _value <= 0:
            raise ValueError("bam_qc.chromosome_coverage." + _key + " must be a positive integer")
    _coverage_dir = output_dir + "/chromosome_coverage"
    _coverage_samples = sorted(subjs)
    _coverage_script = workflow.source_path("../scripts/chromosome_coverage.py")
    _coverage_python = tc_container("utility", "docker://python:3.11-slim")
    _coverage_samtools = tc_container("samtools", "docker://euformatics/samtools:1.19.2")
    # Both input links can move to older files without changing their names.
    # Record the resolved pair for reruns, or just the BAM for unindexed jobs.
    _coverage_alignment_params = {}
    _coverage_external_sv = (_sv_integration_enabled and not config["fastq_input"]["enable"]
                             and not config["bam_input"]["reset_RG"])
    if _coverage_external_sv:
        def _coverage_sources(w, input):
            paths = (input.bam, input.idx) if hasattr(input, "idx") else (input.bam,)
            return tuple(os.path.realpath(path) for path in paths)

        _coverage_alignment_params["resolved"] = _coverage_sources

    if _coverage_method != "whole" or _coverage_reference_bases == "acgt":
        def _sidecars(bam):
            extensions = [".crai"] if bam.lower().endswith(".cram") else [".csi", ".bai"]
            return [base + ext for ext in extensions for base in (bam, os.path.splitext(bam)[0])]

        def _coverage_index(w):
            bam = get_bam_by_subj(w)
            if _sv_integration_enabled:
                if not _coverage_external_sv:
                    return bam + ".bai"
                # Use the original index even when discovery stages a symlink pair.
                if w.subj in _sv_discovery_pairs:
                    return _sv_discovery_links.get(w.subj, _sv_discovery_pairs[w.subj])[1]
                # QC also covers manifest samples with no pedigree.
                current = _sv_current_index(bam) if os.path.isfile(bam) else None
                if current:
                    return current
            elif not config["fastq_input"]["enable"] and not config["bam_input"]["reset_RG"]:
                # An older index can silently omit reads added to a replacement BAM or CRAM.
                indexes = [p for p in _sidecars(bam) if os.path.isfile(p) and os.path.getsize(p) > 0]
                if indexes and os.path.isfile(bam):
                    newest = max(indexes, key=lambda p: os.stat(p).st_mtime_ns)
                    if os.stat(newest).st_mtime_ns >= os.stat(bam).st_mtime_ns:
                        return newest
            return _coverage_dir + "/indexes/" + w.subj + ".idx"

        rule chromosome_coverage_index:
            input: bam=get_bam_by_subj
            output: _coverage_dir + "/indexes/{subj}.idx"
            params:
                # Do not copy sidecars rejected by the integrated selector.
                candidates=[] if _coverage_external_sv else lambda w: _sidecars(get_bam_by_subj(w)),
                **_coverage_alignment_params
            resources: mem_mb=1024, runtime=1440
            conda: None if workflow.use_singularity else "../envs/samtools.yaml"
            container: _coverage_samtools
            shell:
                # Some aligners produce a sidecar as part of writing the new alignment.
                # Otherwise create an index in the results, even for read-only source BAMs.
                "for idx in {params.candidates:q}; do "
                "  if [[ -s \"$idx\" && ! \"$idx\" -ot {input.bam:q} ]]; then cp -- \"$idx\" {output:q}; exit 0; fi; "
                "done; samtools index -c {input.bam:q} {output:q}"

    if _coverage_method == "mosdepth":
        _coverage_threads = _coverage_settings.get("threads", 4)
        if type(_coverage_threads) is not int or _coverage_threads <= 0:
            raise ValueError("bam_qc.chromosome_coverage.threads must be a positive integer")
        _native_dir = _coverage_dir + "/mosdepth/{subj}"
        _native_prefix = _native_dir + "/{subj}"
        _native_helper = workflow.source_path("../scripts/chromosome_mosdepth_inputs.py")
        _native_container = tc_container("mosdepth", "docker://quay.io/biocontainers/tmb:1.3.0--pyh5e36f6f_0")

        rule chromosome_mosdepth_reference:
            input: script=_native_helper, ref=genome, fai=genome_fai
            output:
                bed=_coverage_dir + "/mosdepth/reference.acgt.bed",
                territory=_coverage_dir + "/mosdepth/reference.territory.tsv"
            resources: mem_mb=512, runtime=60
            container: _coverage_python
            shell: "python3 {input.script:q} reference {input.ref:q} {input.fai:q} {output.bed:q} {output.territory:q}"

        rule chromosome_mosdepth_header:
            input: bam=get_bam_by_subj, ref=genome
            output: temp(_native_dir + "/header.sam")
            params: **_coverage_alignment_params
            resources: mem_mb=256, runtime=10
            conda: None if workflow.use_singularity else "../envs/samtools.yaml"
            container: _coverage_samtools
            shell: "samtools quickcheck {input.bam:q} && samtools view -H --reference {input.ref:q} {input.bam:q} > {output:q}"

        rule chromosome_coverage:
            input:
                script=_native_helper,
                bam=get_bam_by_subj, idx=_coverage_index, ref=genome,
                header=rules.chromosome_mosdepth_header.output[0],
                refbed=rules.chromosome_mosdepth_reference.output.bed,
                refterritory=rules.chromosome_mosdepth_reference.output.territory
            output:
                summary=_native_prefix + ".mosdepth.summary.txt",
                dist=_native_prefix + ".mosdepth.region.dist.txt",
                global_dist=_native_prefix + ".mosdepth.global.dist.txt",
                regions=_native_prefix + ".regions.bed.gz",
                regions_index=_native_prefix + ".regions.bed.gz.csi",
                bed=_native_dir + "/eligible.bed", territory=_native_dir + "/territory.tsv"
            params:
                prefix=_native_prefix,
                decompress=lambda wildcards, threads: threads - 1,
                **_coverage_alignment_params
            threads: _coverage_threads
            resources: mem_mb=_coverage_mem, runtime=_coverage_time
            benchmark: output_dir + "/benchmark/chromosome_coverage/{subj}.tsv"
            conda: None if workflow.use_singularity else "../envs/mosdepth.yaml"
            container: _native_container
            shell:
                "python3 {input.script:q} sample {input.header:q} {input.refbed:q} {input.refterritory:q} "
                "{output.bed:q} {output.territory:q} && python3 {input.script:q} measure "
                "{input.bam:q} {input.idx:q} {input.ref:q} {output.bed:q} {params.prefix:q} {params.decompress}"

        rule chromosome_coverage_mosdepth_metrics:
            input:
                script=workflow.source_path("../scripts/chromosome_mosdepth.py"), helper=_native_helper,
                bam=get_bam_by_subj, idx=_coverage_index, ref=genome,
                summary=rules.chromosome_coverage.output.summary,
                dist=rules.chromosome_coverage.output.dist,
                global_dist=rules.chromosome_coverage.output.global_dist,
                regions=rules.chromosome_coverage.output.regions,
                regions_index=rules.chromosome_coverage.output.regions_index,
                bed=rules.chromosome_coverage.output.bed, territory=rules.chromosome_coverage.output.territory
            output: _coverage_dir + "/samples/mosdepth/{subj}.tsv"
            params: decompress=lambda wildcards, threads: threads - 1, **_coverage_alignment_params
            threads: _coverage_threads
            resources: mem_mb=_coverage_mem, runtime=_coverage_time
            conda: None if workflow.use_singularity else "../envs/mosdepth.yaml"
            container: _native_container
            shell:
                "python3 {input.helper:q} with-index {input.bam:q} {input.idx:q} "
                "python3 {input.script:q} --summary {input.summary:q} --distribution {input.dist:q} "
                "--territory {input.territory:q} --bed {input.bed:q} --regions {input.regions:q} "
                "--fasta {input.ref:q} --threads {params.decompress} --output {output:q} --alignment"

        _coverage_sample_output = rules.chromosome_coverage_mosdepth_metrics.output[0]
    elif _coverage_method == "bedcov" or _coverage_reference_bases == "acgt":
        _acgt_mode = {"whole": "whole_acgt", "bedcov": "bedcov_windows_acgt"}[_coverage_method]
        _collector_args = [_acgt_mode] if _coverage_reference_bases == "acgt" else []

        rule chromosome_coverage:
            input:
                measure=workflow.source_path("../scripts/chromosome_bedcov.sh"),
                reducer=workflow.source_path("../scripts/chromosome_acgt_depth.awk"),
                bam=get_bam_by_subj, idx=_coverage_index, ref=genome, fai=genome_fai
            output: _coverage_dir + "/samples/" + (_acgt_mode if _collector_args else "bedcov") + "/{subj}.tsv"
            params: mode=_collector_args, **_coverage_alignment_params
            resources: mem_mb=_coverage_mem, runtime=_coverage_time
            benchmark: output_dir + "/benchmark/chromosome_coverage/{subj}.tsv"
            conda: None if workflow.use_singularity else "../envs/samtools.yaml"
            container: _coverage_samtools
            shell: "bash {input.measure:q} {input.bam:q} {input.idx:q} {input.ref:q} {input.fai:q} {output:q} {params.mode:q}"
    else:
        rule chromosome_coverage:
            input: bam=get_bam_by_subj, ref=genome, fai=genome_fai
            output: _coverage_dir + "/samples/{subj}.tsv"
            params: **_coverage_alignment_params
            resources: mem_mb=_coverage_mem, runtime=_coverage_time
            benchmark: output_dir + "/benchmark/chromosome_coverage/{subj}.tsv"
            conda: None if workflow.use_singularity else "../envs/samtools.yaml"
            container: _coverage_samtools
            shell:
                "samtools quickcheck {input.bam:q} && samtools coverage --reference {input.ref:q} "
                "-q 20 -Q 0 --ff 0xF04 -d 0 -o {output:q} {input.bam:q}"

    if _coverage_method != "mosdepth":
        _coverage_sample_output = rules.chromosome_coverage.output[0]

    rule chromosome_coverage_report:
        input:
            script=_coverage_script,
            window_plot=workflow.source_path("../scripts/window_depth_plot.py"),
            coverage=expand(_coverage_sample_output, subj=_coverage_samples),
            peds=ped_files,
            mosdepth=[] if _coverage_mosdepth is None else [_coverage_mosdepth],
            reader=workflow.source_path("../scripts/trio_pedigree.py")
        output:
            chromosomes=_coverage_dir + "/chromosomes.tsv",
            sex_checks=_coverage_dir + "/sex_checks.tsv",
            plot=report(_coverage_dir + "/coverage.html", category="Quality control")
        params:
            samples=_coverage_samples,
            mosdepth_flag="--mosdepth-table" if _coverage_mosdepth is not None else ""
        container: _coverage_python
        shell:
            "python3 {input.script:q} report --coverage {input.coverage:q} --samples {params.samples:q} "
            "--ped {input.peds:q} --chromosomes {output.chromosomes:q} "
            "--sex-checks {output.sex_checks:q} --plot {output.plot:q} "
            "{params.mosdepth_flag} {input.mosdepth:q}"

    rule parental_sex_gate:
        input:
            script=_coverage_script,
            reader=workflow.source_path("../scripts/trio_pedigree.py"),
            checks=rules.chromosome_coverage_report.output.sex_checks, peds=ped_files,
            fastq=onyx_gate
        output: _coverage_dir + "/parental_sex.pass"
        container: _coverage_python
        shell: "python3 {input.script:q} gate --ped {input.peds:q} --sex-checks {input.checks:q} --output {output:q}"

    rule chromosome_coverage_qc:
        input: rules.chromosome_coverage_report.output

    chromosome_coverage_gate.append(rules.parental_sex_gate.output[0])
    optional_output.extend(rules.chromosome_coverage_report.output)
    optional_output.append(rules.parental_sex_gate.output[0])
else:
    if onyx_gate:
        rule parental_sex_gate:
            input: onyx_gate
    else:
        for _family, (_father, _mother, _child) in families.items():
            if _father.sex == "2" or _mother.sex == "1":
                raise ValueError(f"{_family}: recorded parental sex conflicts with the PED parent role")
