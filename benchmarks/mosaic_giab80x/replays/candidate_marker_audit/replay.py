"""Measure exact marker alleles in the eight spike blocks and the complete previous z5 shortlist."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile

import pysam

HERE = Path(__file__).resolve().parent
REPLAYS = HERE.parent
sys.path.insert(0, str(REPLAYS))
from check_parent_z5 import CLASS, CORES, DEPTH, SAMPLES, key, sha
from run_marker_regions import CALLER, VCFS
sys.path.insert(0, str(CALLER.parent))
import mosaic_snv as caller

REGIONAL = REPLAYS / "marker_gq_support/regions_default/manifest.json"
GENOME = REPLAYS / "genome/followup_default/manifest.json"
BASE = REPLAYS / "marker_gq_support"
OUTPUTS = ("genome_z5", "regions_default", "regions_z5")


def records(path):
    with gzip.open(path, "rt") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def intervals(targets):
    """Merge the inclusive 150 bp halos around all previously passing alleles."""
    merged = []
    for chrom, pos in sorted({(r["chrom"], int(r["pos"])) for r in targets},
                             key=lambda x: (int(x[0].removeprefix("chr")), x[1])):
        if merged and chrom == merged[-1][0] and pos - 150 <= merged[-1][2] + 1:
            merged[-1][2] = max(merged[-1][2], pos + 150)
        else:
            merged.append([chrom, max(1, pos - 150), pos + 150])
    return merged


def genome_jobs(args, manifest):
    # Only a previous PASS can be demoted. Measure all nominations in its entire marker window.
    previous = BASE / "genome_z5"
    parent_pass = [r for r in records(previous / "evidence.tsv.gz")
                   if r["classification"] in CLASS.values() and r["tier"] == "PASS"]
    used = {}
    published = json.loads((previous / "manifest.json").read_text())
    archive = json.loads(GENOME.read_text())["inputs"]
    for item in archive["bams"]:
        path = args.bam_dir / item["name"]
        if path.stat().st_size != item["bytes"] or sha(Path(str(path) + ".bai")) != item["index_sha256"]:
            raise ValueError(f"Genome BAM/index differs: {path.name}")
    for path in (args.dv, args.hc):
        if sha(path) != archive["joint_vcf_sha256"][path.name]:
            raise ValueError(f"Genome joint VCF differs: {path.name}")
    manifest["genome_bams"] = archive["bams"]
    manifest["genome_joint_vcf_sha256"] = archive["joint_vcf_sha256"]
    manifest["genome_screen_evidence_sha256"] = sha(previous / "evidence.tsv.gz")
    if manifest["genome_screen_evidence_sha256"] != published["result_sha256"]:
        raise ValueError("Previously deposited 391-allele evidence changed")

    cores = []
    for line in CORES.read_text().splitlines():
        core, region = line.split()
        chrom, bounds = region.split(":")
        start, end = map(int, bounds.split("-"))
        cores.append((chrom, start, end, core))
    jobs = []
    for chrom, left, right in intervals(parent_pass):
        for contig, begin, end, name in cores:
            if contig != chrom or end < left or begin > right:
                continue
            path = args.mutect_dir / (name + ".vcf.gz")
            if path.name not in used:
                used[path.name] = sha(path)
                if used[path.name] != published["mutect_core_sha256"][path.name]:
                    raise ValueError(f"Genome Mutect2 VCF differs: {path.name}")
            jobs.append((chrom, max(left, begin), min(right, end), path))
    manifest["genome_mutect_core_sha256"] = used
    return jobs


def write_evidence(path, rows):
    with gzip.GzipFile(path, "wb", mtime=0) as compressed, io.TextIOWrapper(compressed, newline="") as out:
        writer = csv.DictWriter(out, fieldnames=caller.HEADER, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def measure(args):
    if args.output.exists():
        raise FileExistsError(f"Choose a new output directory: {args.output}")
    archive = json.loads(REGIONAL.read_text())
    manifest = dict(python=sys.version.split()[0], pysam=pysam.__version__, classifier_sha256=sha(CALLER),
                    replay_input_sha256={}, regions_1based={}, output_sha256={})
    # These are the exact edited BAMs, discovery VCFs, indexes and reference in the prior replay.
    for name, expected in archive["input_sha256"].items():
        if sha(args.spike_dir / name) != expected:
            raise ValueError(f"Regional input differs: {name}")
    manifest["regional_input_sha256"] = archive["input_sha256"]
    for name, path, digest in (("reference", args.reference, archive["reference_sha256"]),
                               ("reference_fai", Path(str(args.reference) + ".fai"), archive["reference_fai_sha256"]),
                               ("parent_qc", DEPTH, json.loads((BASE / "genome_z5/manifest.json").read_text())["depth_table_sha256"])):
        if sha(path) != digest:
            raise ValueError(f"Input differs: {name}")
        manifest["replay_input_sha256"][name] = digest
    genome = genome_jobs(args, manifest)
    spike = []
    for line in (args.spike_dir / "blocks.bed").read_text().splitlines():
        chrom, begin, end = line.split()
        spike.append((chrom, int(begin) + 1, int(end), args.spike_dir / VCFS["mutect"]))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as temporary:
        result = Path(temporary) / "result"
        result.mkdir()
        for label in OUTPUTS:
            original = label == "genome_z5"
            options = dict(reference=str(args.reference),
                           dv=str(args.dv if original else args.spike_dir / VCFS["dv"]),
                           hc=str(args.hc if original else args.spike_dir / VCFS["hc"]))
            for role, sample in SAMPLES.items():
                options.update({role + "_id": sample, role + "_index": None,
                                role + "_bam": str(args.bam_dir / (sample + "_80X.bam")
                                                 if original else args.spike_dir / (role + ".bam"))})
            if label.endswith("z5"):
                options.update(parent_depth_table=str(DEPTH), max_parent_depth_ratio=1.5, min_parent_balance_z=5)
            measured, regions = [], []
            for chrom, start, end, m2 in genome if original else spike:
                region = f"{chrom}:{start}-{end}"
                regions.append(region)
                with io.StringIO() as stream:
                    caller.run(argparse.Namespace(**options, region=region, mutect=str(m2), handle=stream))
                    stream.seek(0)
                    measured.extend(csv.DictReader(stream, delimiter="\t"))
            # Reconcile neighbors even if the owning Mutect2 core splits a genomic window.
            if len({key(r) for r in measured}) != len(measured):
                raise ValueError(f"Duplicate measured allele in {label}")
            path = result / (label + ".tsv.gz")
            write_evidence(path, caller.guard_candidate_phase(iter(measured)))
            manifest["regions_1based"][label] = regions
            manifest["output_sha256"][path.name] = sha(path)
            print(f"{label}: {len(measured)} nominated alleles in {len(regions)} windows", flush=True)
        if sha(CALLER) != manifest["classifier_sha256"]:
            raise ValueError("Production caller changed during measurement")
        (result / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        result.rename(args.output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "spike-dir", "bam-dir", "mutect-dir", "dv", "hc", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    measure(parser.parse_args())
