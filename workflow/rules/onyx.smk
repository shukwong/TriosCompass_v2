"""Gate raw-read analysis with the human ONYX X/Y marker preset."""
_onyx_report = workflow.source_path("../scripts/parental_fastq_checks.py")
sys.path.insert(0, os.path.dirname(_onyx_report))
from parental_fastq_checks import manifest_reads, paired_reads
from trio_pedigree import read_members

_onyx = config["fastq_input"].get("onyx", {})
if not isinstance(_onyx, dict) or type(_onyx.get("enable", True)) is not bool:
    raise ValueError("fastq_input.onyx must be a mapping with a boolean enable flag")
_onyx_manifest = _onyx.get("manifest")
onyx_gate = []
if _onyx.get("enable", True) and (config["fastq_input"]["enable"] or _onyx_manifest):
    if _onyx_manifest and config["fastq_input"]["enable"]:
        raise ValueError("FASTQ mode uses the alignment PEP for ONYX. Supply onyx.manifest only for BAM input.")
    _onyx_reads = (manifest_reads(_onyx_manifest) if _onyx_manifest else
                   paired_reads(samples[["SAMPLE_ID", "R1", "R2"]].to_dict("records")))
    _onyx_samples = sorted({sample for _, sample, _, _ in read_members(ped_files)})
    _onyx_missing = set(_onyx_samples) - _onyx_reads.keys()
    if _onyx_missing:
        raise ValueError("Missing ONYX FASTQs for pedigree samples: " + ", ".join(sorted(_onyx_missing)))
    _onyx_pairs = _onyx.get("pairs", 50000)
    if type(_onyx_pairs) is not int or _onyx_pairs < 1000:
        raise ValueError("fastq_input.onyx.pairs must be an integer of at least 1000")
    _onyx_dir = output_dir + "/onyx"
    _onyx_script = workflow.source_path("../scripts/onyx_fastq.py")
    _onyx_python = tc_container("utility", "docker://python:3.11-slim")
    _onyx_db = _onyx.get("database")
    if _onyx_db:
        # Track the actual reference files so replacing a configured preset invalidates prior calls.
        _onyx_reference = [os.path.join(_onyx_db, f) for f in ["build_info.json"] +
                           [f"kmc/k33/{which}_kmers.kmc_{ext}" for which in ("hom", "het")
                            for ext in ("pre", "suf")]]
    else:
        _onyx_db = _onyx_dir + "/database/human_hg38_k33_v1"
        rule onyx_database:
            input: script=_onyx_script
            output: directory(_onyx_db)
            container: _onyx_python
            shell: "python3 {input.script:q} prepare-db --output {output:q}"
        _onyx_reference = [rules.onyx_database.output[0]]

    rule onyx_classify:
        input:
            script=_onyx_script,
            db=_onyx_reference,
            r1=lambda w: [p[0] for p in _onyx_reads[w.subj]],
            r2=lambda w: [p[1] for p in _onyx_reads[w.subj]]
        output: _onyx_dir + "/samples/{subj}.tsv"
        params: db=_onyx_db, pairs=_onyx_pairs
        threads: 1
        resources: mem_mb=3072, runtime=30
        benchmark: output_dir + "/benchmark/onyx/{subj}.tsv"
        conda: None if workflow.use_singularity else "../envs/onyx.yaml"
        container: tc_container("onyx", "docker://quay.io/biocontainers/onyx:0.0.1--pyh106432d_0")
        shell:
            "python3 {input.script:q} classify --sample {wildcards.subj:q} --database {params.db:q} "
            "--r1 {input.r1:q} --r2 {input.r2:q} --pairs {params.pairs} --output {output:q}"

    rule onyx_sex_report:
        input:
            script=_onyx_report,
            reader=workflow.source_path("../scripts/trio_pedigree.py"),
            results=expand(rules.onyx_classify.output[0], subj=_onyx_samples),
            peds=ped_files
        output: _onyx_dir + "/sex_checks.tsv"
        container: _onyx_python
        shell:
            "python3 {input.script:q} report --results {input.results:q} --ped {input.peds:q} --output {output:q}"

    rule onyx_parental_sex_gate:
        input:
            script=_onyx_report, reader=workflow.source_path("../scripts/trio_pedigree.py"),
            checks=rules.onyx_sex_report.output[0], peds=ped_files
        output: _onyx_dir + "/parental_sex.pass"
        container: _onyx_python
        shell: "python3 {input.script:q} gate --ped {input.peds:q} --checks {input.checks:q} --output {output:q}"

    onyx_gate = [rules.onyx_parental_sex_gate.output[0]]
    optional_output.extend([rules.onyx_sex_report.output[0], *onyx_gate])
