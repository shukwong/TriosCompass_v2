#!/usr/bin/env python3
"""Indexed BAM/CRAM to mitochondrial candidate and family read evidence.

Calls both linearizations of rCRS, then repeats with a coordinate-preserving,
homoplasmic-SNV self-reference. Indel self-reference changes are not applied.
Imported cohort error models and validated contamination/NUMT assessments remain
necessary for qualified child-only endpoints in mtdna.py.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time

import pysam

from mtdna import read_pedigree, write_table
from mtdna_reads import prepare_reads, rotate_sequence, validate_rcrs, write_reference
from mtdna_pileup import (load_candidates, merge_candidates, write_candidates_vcf,
                          count_sample_candidates, COLUMNS, CONTROL_END, CONTROL_START)

DEFAULTS = dict(contig="chrM", shift=8000, threads=2, java_heap_mb=3000,
                min_mapq=20, min_baseq=30, assembly_min_baseq=10, autosomal_windows=10,
                autosomal_window_size=1000, self_reference=True, filter_min_allele_fraction=0.0)
TOOLS = {name: [name] for name in ("bwa", "samtools", "bcftools", "gatk")}


def configuration(raw):
    if not isinstance(raw, dict) or set(raw) - (set(DEFAULTS) | {"commands", "discovery_vaf"}):
        raise ValueError("Unknown mtDNA calling settings")
    raw = dict(raw)
    if "discovery_vaf" in raw:
        legacy = raw.pop("discovery_vaf")
        if isinstance(legacy, bool) or not isinstance(legacy, (int, float)) or not math.isfinite(legacy) or not 0 < legacy < 0.95:
            raise ValueError("Legacy calling.discovery_vaf must lie strictly between 0 and 0.95")
        if "filter_min_allele_fraction" in raw and raw["filter_min_allele_fraction"] != legacy:
            raise ValueError("Conflicting calling.discovery_vaf and filter_min_allele_fraction")
        raw["filter_min_allele_fraction"] = legacy
    settings = dict(DEFAULTS, **raw)
    if settings["contig"] not in ("chrM", "MT") or settings["shift"] != 8000:
        raise ValueError("BAM calling requires chrM/MT and shift=8000")
    if not isinstance(settings["self_reference"], bool):
        raise ValueError("self_reference must be boolean")
    for key in ("shift", "threads", "java_heap_mb", "min_mapq", "min_baseq", "assembly_min_baseq", "autosomal_windows", "autosomal_window_size"):
        value = settings[key]
        if isinstance(value, bool) or not isinstance(value, int) or value < (0 if key in ("min_mapq", "min_baseq", "assembly_min_baseq") else 1):
            raise ValueError(key + " must be an appropriate nonnegative/positive integer")
    if settings["min_mapq"] > 255 or settings["min_baseq"] > 93 or settings["assembly_min_baseq"] > 93:
        raise ValueError("Read quality threshold outside SAM range")
    if settings["java_heap_mb"] < 512:
        raise ValueError("java_heap_mb must be at least 512")
    value = settings["filter_min_allele_fraction"]
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or not 0 <= value < 0.95:
        raise ValueError("filter_min_allele_fraction must be finite, >= 0 and < 0.95")
    commands = raw.get("commands", {})
    if not isinstance(commands, dict) or set(commands) - set(TOOLS):
        raise ValueError("commands must contain only bwa/samtools/bcftools/gatk argv prefixes")
    settings["commands"] = dict(TOOLS, **commands)
    for key, command in settings["commands"].items():
        if not isinstance(command, list) or not command or any(not isinstance(x, str) or not x or '\0' in x or '\n' in x or '\r' in x for x in command):
            raise ValueError("commands." + key + " must be a nonempty argv list")
    return settings


def manifest_configuration(settings):
    """Recover effective settings of manifests written before threshold separation."""
    required = set(DEFAULTS) - {"threads", "java_heap_mb", "assembly_min_baseq", "filter_min_allele_fraction"}
    if not isinstance(settings, dict) or required - set(settings):
        raise ValueError("Saved calling manifest is missing scientific settings")
    if not {"filter_min_allele_fraction", "discovery_vaf"} & set(settings):
        raise ValueError("Saved calling manifest is missing its allele-fraction filter setting")
    historical = dict(settings)
    if "assembly_min_baseq" not in historical:
        historical["assembly_min_baseq"] = historical["min_baseq"]
    return configuration(historical)


def dump(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    os.replace(temporary, path)


def fingerprint(path, full=False):
    path = Path(path)
    info = path.stat()
    record = dict(path=str(path.absolute()), size=info.st_size, mtime_ns=info.st_mtime_ns)
    if full:
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
        record["sha256"] = digest.hexdigest()
    return record


class Runner:
    def __init__(self, directory, settings):
        self.root = Path(directory)
        self.logs = self.root / "logs"
        self.logs.mkdir(parents=True, exist_ok=True)
        self.settings = settings
        self.history = []
        self.env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        for variable in ("JAVA_TOOL_OPTIONS", "_JAVA_OPTIONS", "JDK_JAVA_OPTIONS"):
            self.env.pop(variable, None)

    def run(self, tool, arguments, label, stdout=None):
        command = [*self.settings["commands"][tool], *map(str, arguments)]
        record = dict(label=label, command=command, started=datetime.now(timezone.utc).isoformat(),
                      stdout=str(stdout) if stdout else None, log=str(self.logs / (label + ".log")))
        start = time.monotonic()
        try:
            with open(record["log"], "w") as log:
                log.write("argv=" + json.dumps(command) + "\n")
                log.flush()
                if stdout:
                    with open(stdout, "w") as out:
                        result = subprocess.run(command, stdout=out, stderr=log, env=self.env, cwd=self.root, check=False)
                else:
                    result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=self.env, cwd=self.root, check=False)
            record["returncode"] = result.returncode
        except OSError as error:
            record["error"] = str(error)
            raise
        finally:
            record["elapsed_seconds"] = round(time.monotonic() - start, 3)
            self.history.append(record)
            dump(self.root / "commands.json", self.history)
        if result.returncode:
            raise RuntimeError(f"{label} failed (exit {result.returncode}); see {record['log']}")

    def gatk(self, arguments, label):
        options = (f"-Xms256m -Xmx{self.settings['java_heap_mb']}m -XX:+UseSerialGC "
                   f"-XX:ActiveProcessorCount={self.settings['threads']}")
        self.run("gatk", ["--java-options", options, *arguments], label)


def alignment_and_calls(runner, sequence, r1, r2, sample, stage, nuclear_depth):
    cfg = runner.settings
    stage_dir = runner.root / stage
    stage_dir.mkdir(exist_ok=True)
    outputs = {}
    for orientation, rotation in (("standard", 0), ("shifted", cfg["shift"])):
        prefix = stage_dir / orientation
        fasta = prefix.with_suffix(".fa")
        calling_sequence = rotate_sequence(sequence, rotation) if rotation else sequence
        write_reference(calling_sequence, fasta, cfg["contig"])
        runner.run("samtools", ["faidx", fasta], stage + "_" + orientation + "_faidx")
        prefix.with_suffix(".dict").write_text("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:" + cfg["contig"] +
            "\tLN:" + str(len(sequence)) + "\tM5:" + hashlib.md5(calling_sequence.encode()).hexdigest() + "\n")
        runner.run("bwa", ["index", fasta], stage + "_" + orientation + "_index")
        sam, bam = prefix.with_suffix(".sam"), prefix.with_suffix(".bam")
        read_group = "@RG\\tID:" + sample + "\\tSM:" + sample + "\\tLB:" + sample + "\\tPL:ILLUMINA"
        runner.run("bwa", ["mem", "-K", "1000000", "-t", cfg["threads"], "-R", read_group, fasta, r1, r2],
                   stage + "_" + orientation + "_align", stdout=sam)
        runner.run("samtools", ["sort", "-@", max(0, cfg["threads"] - 1), "-m", "256M", "-o", bam, sam],
                   stage + "_" + orientation + "_sort")
        runner.run("samtools", ["index", bam], stage + "_" + orientation + "_bam_index")
        raw, filtered, final = (Path(str(prefix) + suffix) for suffix in (".raw.vcf.gz", ".filtered.vcf.gz", ".numt.vcf.gz"))
        f1r2 = Path(str(prefix) + ".f1r2.tar.gz")
        priors = Path(str(prefix) + ".orientation.tar.gz")
        # Call only the region owned by this linearization. The control region
        # is contiguous after rotation; all rCRS bases are covered exactly once.
        start, end = ((CONTROL_END + 1, CONTROL_START - 1) if not rotation else
                      (CONTROL_START - rotation, len(sequence) + CONTROL_END - rotation))
        interval = f"{cfg['contig']}:{start}-{end}"
        # GATK splits reads at bases below this assembly threshold. Keeping it
        # separate from final evidence BQ avoids discarding entire graph paths.
        runner.gatk(["Mutect2", "-R", fasta, "-I", bam, "-O", raw, "-L", interval, "--mitochondria-mode", "true",
                     "--max-reads-per-alignment-start", "0", "--max-mnp-distance", "0",
                     "--minimum-mapping-quality", cfg["min_mapq"], "--min-base-quality-score", cfg["assembly_min_baseq"],
                     "--native-pair-hmm-threads", cfg["threads"], "--f1r2-tar-gz", f1r2],
                    stage + "_" + orientation + "_mutect2")
        runner.gatk(["LearnReadOrientationModel", "-I", f1r2, "-O", priors], stage + "_" + orientation + "_orientation")
        # Candidate artifact filtering uses GATK's likelihood-derived AF;
        # final quantitative/reporting thresholds use separately counted fragments.
        runner.gatk(["FilterMutectCalls", "-R", fasta, "-V", raw, "-O", filtered, "--stats", str(raw) + ".stats",
                     "--mitochondria-mode", "true", "--max-alt-allele-count", "4",
                     "--min-allele-fraction", cfg["filter_min_allele_fraction"], "--ob-priors", priors],
                    stage + "_" + orientation + "_filter")
        # GATK >=4.1.7 moved this option out of FilterMutectCalls.
        runner.gatk(["NuMTFilterTool", "-R", fasta, "-V", filtered, "-O", final,
                     "--autosomal-coverage", nuclear_depth], stage + "_" + orientation + "_numt")
        outputs[orientation] = dict(reference=str(fasta), bam=str(bam), vcf=str(final), rotation=rotation, interval=interval)
    return outputs


def stage_candidates(outputs, original, sample, stage):
    records, rejected = [], []
    for orientation, product in outputs.items():
        with pysam.FastaFile(product["reference"]) as reference:
            contig = reference.references[0]
            sequence = reference.fetch(contig)
        found, skipped = load_candidates(product["vcf"], original, sequence, sample=sample,
                                         shift=product["rotation"], control_only=orientation == "shifted", contig=contig)
        for variant in found:
            for source in variant["sources"]:
                source["stage"] = stage
        records.extend(found)
        rejected.extend(skipped)
    return records, rejected


def self_sequence(original, candidates, sample):
    changes = {}
    skipped = []
    for record in candidates:
        own = [s for s in record["sources"] if s["sample"] == sample]
        confident = any(s.get("af") is not None and (s["af"] >= 0.95 or math.isclose(s["af"], 0.95, rel_tol=0, abs_tol=2e-8)) and s.get("filters") == ["PASS"] for s in own)
        if not confident:
            continue
        if len(record["ref"]) != 1 or len(record["alt"]) != 1 or "N" in record["ref"] + record["alt"]:
            skipped.append({k: record[k] for k in ("pos", "ref", "alt")})
            continue
        position = record["pos"]
        if original[position - 1] != record["ref"]:
            raise ValueError("Self-reference candidate REF disagrees with rCRS")
        if position in changes and changes[position] != record["alt"]:
            raise ValueError("Conflicting homoplasmic self-reference SNVs")
        changes[position] = record["alt"]
    sequence = list(original)
    for position, alt in changes.items():
        sequence[position - 1] = alt
    return "".join(sequence), dict(applied_snvs=[dict(pos=p, ref=original[p-1], alt=a) for p,a in sorted(changes.items())],
                                  excluded_homoplasmic_non_snvs=skipped, coordinates_preserved=True)


def call_sample(args):
    cfg = configuration(json.loads(args.settings_json))
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.sample):
        raise ValueError("Sample ID must contain only letters, digits, underscore, dot or hyphen")
    root = Path(args.output_dir).absolute()
    root.mkdir(parents=True, exist_ok=True)
    status_path = root / "call.json"
    record = dict(schema_version=1, status="running", sample=args.sample, settings=cfg,
                  started=datetime.now(timezone.utc).isoformat())
    dump(status_path, record)
    try:
        record["input_bam"] = fingerprint(args.bam)
        record["input_reference"] = fingerprint(args.reference)
        with pysam.FastaFile(args.reference) as reference:
            original = reference.fetch(cfg["contig"]).upper()
        record["reference_md5"] = validate_rcrs(original)
        rcrs = write_reference(original, root / "rcrs.fa", cfg["contig"])
        pysam.faidx(str(rcrs))
        extraction = prepare_reads(args.bam, args.reference, args.sample, root / "reads", contig=cfg["contig"],
                                   min_mapq=cfg["min_mapq"], min_baseq=cfg["min_baseq"],
                                   windows_per_autosome=cfg["autosomal_windows"], window_size=cfg["autosomal_window_size"])
        record["extraction"] = extraction
        depth = extraction["qc"]["autosomal_median_depth"]
        if depth is None or depth <= 0:
            raise ValueError("A positive sampled autosomal median depth is required for NUMT filtering")
        runner = Runner(root, cfg)
        first = alignment_and_calls(runner, original, extraction["paths"]["r1"], extraction["paths"]["r2"],
                                    args.sample, "first", depth)
        candidates, rejected = stage_candidates(first, original, args.sample, "first")
        final = first
        self_info = dict(applied_snvs=[], excluded_homoplasmic_non_snvs=[], enabled=cfg["self_reference"])
        stages = dict(first=first)
        if cfg["self_reference"]:
            sequence, self_info = self_sequence(original, merge_candidates(candidates), args.sample)
            self_info["enabled"] = True
            final = alignment_and_calls(runner, sequence, extraction["paths"]["r1"], extraction["paths"]["r2"],
                                        args.sample, "self", depth)
            more, skipped = stage_candidates(final, original, args.sample, "self")
            candidates.extend(more)
            rejected.extend(skipped)
            stages["self"] = final
        candidates = merge_candidates(candidates)
        write_candidates_vcf(candidates, root / "candidates.vcf", contig=cfg["contig"])
        # Check normalized candidate REF bases with an independent HTS implementation.
        runner.run("bcftools", ["norm", "--check-ref", "e", "-f", rcrs, "-Ov", "-o", root / "candidates.checked.vcf",
                                root / "candidates.vcf"], "candidate_reference_check")
        dump(root / "candidates.json", candidates)
        dump(root / "readqc.json", extraction["qc"])
        record.update(status="complete", reference=str(rcrs), stages=stages, final_alignments=final,
                      candidates=str(root / "candidates.json"), candidate_vcf=str(root / "candidates.vcf"),
                      candidate_count=len(candidates), rejected_candidates=rejected, self_reference=self_info,
                      finished=datetime.now(timezone.utc).isoformat(),
                      limitations=["Self-reference applies homoplasmic SNVs only; indel coordinate edits are not implemented.",
                                   "NUMT filtering is an annotation, not a complete contamination/NUMT work-up.",
                                   "Autosomal depth is an explicitly sampled estimate."])
        record["source"] = {p.name: fingerprint(p, True) for p in (Path(__file__), Path(__file__).with_name("mtdna_reads.py"), Path(__file__).with_name("mtdna_pileup.py"))}
        dump(status_path, record)
    except Exception as error:
        record.update(status="failed", error=str(error), failed=datetime.now(timezone.utc).isoformat())
        dump(status_path, record)
        raise
    return record


def family_diagnostics(rows, people, minimum_depth):
    by_key = {}
    for row in rows:
        key = tuple(row[k] for k in ("chrom", "pos", "ref", "alt"))
        by_key.setdefault(key, {})[row["sample"]] = row
    mismatch = {"mother_child": [], "father_child": []}
    father_sites = []
    observed = {}
    for key, samples in by_key.items():
        values = {}
        for role, name in people.items():
            r = samples[name]
            n = r["depth"]
            values[role] = (r["alt_forward"] + r["alt_reverse"]) / n if n >= minimum_depth else None
        if all(v is not None for v in values.values()):
            label = "+".join(role for role,v in values.items() if v >= 0.005) or "background_tier"
            observed[label] = observed.get(label, 0) + 1
        if len(key[2]) == len(key[3]) == 1:
            for parent in ("mother", "father"):
                a,b = values[parent], values["child"]
                if a is not None and b is not None and ((a >= .95 and b <= .005) or (b >= .95 and a <= .005)):
                    mismatch[parent + "_child"].append(dict(zip(("chrom", "pos", "ref", "alt"),key)))
            if values["father"] is not None and values["mother"] is not None and values["father"] >= .95 and values["mother"] <= .005:
                father_sites.append(samples)
    pooled = {}
    for role in ("mother", "child"):
        valid = [site[people[role]] for site in father_sites if site[people[role]]["depth"] >= minimum_depth]
        alt = sum(r["alt_forward"] + r["alt_reverse"] for r in valid)
        depth = sum(r["depth"] for r in valid)
        pooled[role] = dict(diagnostic_site_count=len(valid), alt_count=alt, depth=depth,
                            raw_diagnostic_allele_fraction=alt/depth if depth else None)
    return dict(observed_vaf_patterns=observed, near_homoplasmic_discordant_candidates=mismatch,
                paternal_diagnostic_alleles=pooled,
                interpretation="Descriptive candidate-union diagnostics, not calibrated contamination, identity, or inheritance tests.")


def prepare_family(args):
    requested = json.loads(args.settings_json)
    cfg = configuration(requested)
    people = read_pedigree(args.ped, args.family)
    manifests = {}
    candidates = []
    original = None
    for directory in args.sample_dirs:
        path = Path(directory) / "call.json"
        record = json.loads(path.read_text())
        if record.get("status") != "complete" or record.get("schema_version") != 1:
            raise ValueError("Sample calling is incomplete: " + str(path))
        sample = record["sample"]
        if sample in manifests or sample not in people.values():
            raise ValueError("Sample directories must match each trio member exactly once")
        observed = manifest_configuration(record["settings"])
        if not manifests:
            # Family counting may consume historical calls without silently
            # reinterpreting their assembly or caller-AF thresholds as new defaults.
            if "assembly_min_baseq" not in requested:
                cfg["assembly_min_baseq"] = observed["assembly_min_baseq"]
            if not {"filter_min_allele_fraction", "discovery_vaf"} & set(requested):
                cfg["filter_min_allele_fraction"] = observed["filter_min_allele_fraction"]
        # Thread/command prefixes affect execution, not allele coordinates; all
        # effective scientific and reference settings must agree for a family.
        scientific = set(DEFAULTS) - {"threads", "java_heap_mb"}
        if any(observed[k] != cfg[k] for k in scientific):
            raise ValueError("Family calling settings disagree")
        with pysam.FastaFile(record["reference"]) as reference:
            sequence = reference.fetch(cfg["contig"])
        validate_rcrs(sequence)
        if original is not None and original != sequence:
            raise ValueError("Family rCRS references disagree")
        original = sequence
        manifests[sample] = record
        candidates.extend(json.loads(Path(record["candidates"]).read_text()))
    if set(manifests) != set(people.values()):
        raise ValueError("Missing trio sample calling directory")
    candidates = merge_candidates(candidates)
    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    rows, qc = [], []
    for role, sample in people.items():
        record = manifests[sample]
        final = record["final_alignments"]
        rows.extend(count_sample_candidates(sample, candidates, final["standard"]["bam"], final["shifted"]["bam"],
                                            contig=cfg["contig"], shift=cfg["shift"], min_mapq=cfg["min_mapq"], min_baseq=cfg["min_baseq"]))
        depth = record["extraction"]["qc"]
        qc.append(dict(sample=sample, mt_mean_depth=depth["mt_mean_depth"], autosomal_median_depth=depth["autosomal_median_depth"],
                       contamination_mt=None, contamination_nuclear=None, contamination_status="UNKNOWN", identity_status="UNKNOWN"))
    fields = list(COLUMNS)
    write_table(str(prefix) + ".counts.tsv", rows, fields)
    write_table(str(prefix) + ".sample_qc.tsv", qc, list(qc[0]))
    write_candidates_vcf(candidates, str(prefix) + ".union.vcf", contig=cfg["contig"])
    diagnostics = family_diagnostics(rows, people, 100)
    diagnostics.update(schema_version=1, family=args.family, samples=people, candidate_alleles=len(candidates),
                       evidence_rows=len(rows), settings=cfg, cohort_background_available=False,
                       source_manifests=[fingerprint(Path(d)/"call.json",True) for d in args.sample_dirs],
                       note="Contamination and full identity assessments remain UNKNOWN; no unrelated controls were inferred from trio relatives.")
    dump(str(prefix) + ".diagnostics.json", diagnostics)
    return diagnostics


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    sample = commands.add_parser("run")
    for name in ("bam", "reference", "sample", "output-dir"):
        sample.add_argument("--" + name, required=True)
    sample.add_argument("--settings-json", default="{}")
    family = commands.add_parser("family")
    for name in ("ped", "family", "output-prefix"):
        family.add_argument("--" + name, required=True)
    family.add_argument("--sample-dirs", nargs="+", required=True)
    family.add_argument("--settings-json", default="{}")
    args = parser.parse_args(argv)
    try:
        result = call_sample(args) if args.action == "run" else prepare_family(args)
    except (ValueError, OSError, RuntimeError, KeyError) as error:
        parser.exit(2, "mtDNA calling: " + str(error) + "\n")
    print(json.dumps({k:result[k] for k in ("sample", "status", "candidate_count", "family", "candidate_alleles", "evidence_rows") if k in result}))


if __name__ == "__main__":
    main()
