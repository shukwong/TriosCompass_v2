"""Post-alignment chromosome depth, heatmap and pre-calling parental checks."""
_coverage_settings = config.get("bam_qc", {}).get("chromosome_coverage", {})
if not isinstance(_coverage_settings, dict) or not isinstance(_coverage_settings.get("enable", True), bool):
    raise ValueError("bam_qc.chromosome_coverage must be a mapping with a boolean enable flag")

chromosome_coverage_gate = list(onyx_gate)
if _coverage_settings.get("enable", True):
    _coverage_method = _coverage_settings.get("method", "bedcov")
    if _coverage_method not in ("bedcov", "whole"):
        raise ValueError("bam_qc.chromosome_coverage.method must be bedcov or whole")
    _coverage_reference_bases = _coverage_settings.get("reference_bases", "all")
    if _coverage_reference_bases not in ("all", "acgt"):
        raise ValueError("bam_qc.chromosome_coverage.reference_bases must be all or acgt")
    _coverage_mosdepth = _coverage_settings.get("mosdepth_table")
    if _coverage_mosdepth is not None:
        if not isinstance(_coverage_mosdepth, str) or not _coverage_mosdepth.strip():
            raise ValueError("bam_qc.chromosome_coverage.mosdepth_table must be a TSV path")
        if _coverage_method != "whole" or _coverage_reference_bases != "acgt":
            raise ValueError("mosdepth_table requires method: whole and reference_bases: acgt")
    _acgt_mode = {"whole": "whole_acgt", "bedcov": "bedcov_windows_acgt"}[_coverage_method]
    _collector_args = [_acgt_mode] if _coverage_reference_bases == "acgt" else []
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
    if _coverage_method == "bedcov" or _collector_args:
        def _sidecars(bam):
            extensions = [".crai"] if bam.lower().endswith(".cram") else [".csi", ".bai"]
            return [base + ext for ext in extensions for base in (bam, os.path.splitext(bam)[0])]

        def _coverage_index(w):
            bam = get_bam_by_subj(w)
            if not config["fastq_input"]["enable"] and not config["bam_input"]["reset_RG"]:
                # Archives may preserve index and alignment with different copy times.
                # Prefer the most recently updated usable sidecar. HTSlib emits its
                # usual warning if an external index predates the alignment.
                indexes = [p for p in _sidecars(bam) if os.path.isfile(p) and os.path.getsize(p) > 0]
                if indexes:
                    return max(indexes, key=os.path.getmtime)
            return _coverage_dir + "/indexes/" + w.subj + ".idx"

        rule chromosome_coverage_index:
            input: bam=get_bam_by_subj
            output: _coverage_dir + "/indexes/{subj}.idx"
            params: candidates=lambda w: _sidecars(get_bam_by_subj(w))
            resources: mem_mb=1024, runtime=1440
            conda: None if workflow.use_singularity else "../envs/samtools.yaml"
            container: _coverage_samtools
            shell:
                # Some aligners produce a sidecar as part of writing the new alignment.
                # Otherwise create an index in the results, even for read-only source BAMs.
                "for idx in {params.candidates:q}; do "
                "  if [[ -s \"$idx\" && ! \"$idx\" -ot {input.bam:q} ]]; then cp -- \"$idx\" {output:q}; exit 0; fi; "
                "done; samtools index -c {input.bam:q} {output:q}"

        rule chromosome_coverage:
            input:
                measure=workflow.source_path("../scripts/chromosome_bedcov.sh"),
                reducer=workflow.source_path("../scripts/chromosome_acgt_depth.awk"),
                bam=get_bam_by_subj, idx=_coverage_index, ref=genome, fai=genome_fai
            output: _coverage_dir + "/samples/" + (_acgt_mode if _collector_args else "bedcov") + "/{subj}.tsv"
            params: mode=_collector_args
            resources: mem_mb=_coverage_mem, runtime=_coverage_time
            benchmark: output_dir + "/benchmark/chromosome_coverage/{subj}.tsv"
            conda: None if workflow.use_singularity else "../envs/samtools.yaml"
            container: _coverage_samtools
            shell: "bash {input.measure:q} {input.bam:q} {input.idx:q} {input.ref:q} {input.fai:q} {output:q} {params.mode:q}"
    else:
        rule chromosome_coverage:
            input: bam=get_bam_by_subj, ref=genome, fai=genome_fai
            output: _coverage_dir + "/samples/{subj}.tsv"
            resources: mem_mb=_coverage_mem, runtime=_coverage_time
            benchmark: output_dir + "/benchmark/chromosome_coverage/{subj}.tsv"
            conda: None if workflow.use_singularity else "../envs/samtools.yaml"
            container: _coverage_samtools
            shell:
                "samtools quickcheck {input.bam:q} && samtools coverage --reference {input.ref:q} "
                "-q 20 -Q 0 --ff 0xF04 -d 0 -o {output:q} {input.bam:q}"

    rule chromosome_coverage_report:
        input:
            script=_coverage_script,
            window_plot=workflow.source_path("../scripts/window_depth_plot.py"),
            coverage=expand(rules.chromosome_coverage.output[0], subj=_coverage_samples),
            peds=ped_files,
            mosdepth=[] if _coverage_mosdepth is None else [_coverage_mosdepth],
            reader=workflow.source_path("../scripts/trio_pedigree.py")
        output:
            chromosomes=_coverage_dir + "/chromosomes.tsv",
            sex_checks=_coverage_dir + "/sex_checks.tsv",
            plot=report(_coverage_dir + "/coverage.html", category="Quality control"),
            heatmap=_coverage_dir + "/coverage_heatmap.svg"
        params:
            samples=_coverage_samples,
            mosdepth_flag="--mosdepth-table" if _coverage_mosdepth is not None else ""
        container: _coverage_python
        shell:
            "python3 {input.script:q} report --coverage {input.coverage:q} --samples {params.samples:q} "
            "--ped {input.peds:q} --chromosomes {output.chromosomes:q} "
            "--sex-checks {output.sex_checks:q} --plot {output.plot:q} --heatmap {output.heatmap:q} "
            "{params.mosdepth_flag} {input.mosdepth:q}"

    rule parental_sex_gate:
        input:
            script=_coverage_script,
            reader=workflow.source_path("../scripts/trio_pedigree.py"),
            checks=rules.chromosome_coverage_report.output.sex_checks,
            fastq=onyx_gate
        output: _coverage_dir + "/parental_sex.pass"
        container: _coverage_python
        shell: "python3 {input.script:q} gate --sex-checks {input.checks:q} --output {output:q}"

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
