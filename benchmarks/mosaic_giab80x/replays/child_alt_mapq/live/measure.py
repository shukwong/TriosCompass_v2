"""Run paired production caller and family-report CLIs on original GIAB inputs."""
import argparse
import gzip
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPLAYS = HERE.parents[1]
sys.path.insert(0, str(REPLAYS / "candidate_marker_audit/child_truth"))
from check import GENOME, TRUTH, jobs, read, sha, verify_mutect
from check_parent_z5 import CALLER, CORES, DEPTH, SAMPLES

QUERIES = GENOME.parent / "child/child_queries.tsv.gz"
PRIOR = REPLAYS / "candidate_marker_audit/live/genome_z5.tsv.gz"
QC = REPLAYS / "coverage_gates/trio_qc.tsv"
REPORT = CALLER.with_name("mosaic_report.py")
PARENT_CLASSES = ("maternal_mosaic", "paternal_mosaic")
KINDS = ("child", "parent")
PROFILES = ("off", "child50")
PINNED_INPUTS = (GENOME, QUERIES, CORES, TRUTH, PRIOR, DEPTH, QC,
                 REPLAYS / "candidate_marker_audit/child_truth/evidence.tsv.gz",
                 REPLAYS / "candidate_marker_audit/live/manifest.json", REPLAYS.parent / "parental/truth.tsv")
KEY = ("chrom", "pos", "ref", "alt")
CODES = {"mosaic_snv.py": "2d5b173b857afe9fd6fe8897659639361124b141134449e58795c93ae68c125a",
         "mosaic_report.py": "01f2ca7e942a56c6dea82170221f579952023cd3a63fd3d4dae2b09ae2dc19eb"}


def profile_flags(kind, profile):
    flags = ["--min-child-alt-mapq", "50"] if profile == "child50" else []
    if kind == "parent":
        flags += ["--max-parent-depth-ratio", "1.5", "--parent-depth-table", str(DEPTH),
                  "--min-parent-balance-z", "5"]
    return flags


def profile_metadata():
    options = {}
    for kind in KINDS:
        for profile in PROFILES:
            flags = profile_flags(kind, profile)
            options[kind + "_" + profile] = [str(DEPTH.relative_to(REPLAYS.parent)) if f == str(DEPTH) else f
                                               for f in flags]
    return dict(caller_profile_flags=options, family_report_options=["--family", "GIAB", "--trio-depth-table", QC.name],
                bam_identity="original compressed BAM sizes plus SHA-256 of BAI files; see genome input manifest")


def targets():
    truth = read(TRUTH)
    fps = [r for r in read(QUERIES) if r["tier"] == "PASS" and r["assessment"].endswith("_FP")]
    parents = [r for r in read(PRIOR) if r["tier"] == "PASS" and r["classification"] in PARENT_CLASSES]
    if (len(truth), len(fps), len(parents)) != (85, 108, 16):
        raise ValueError("Unexpected GIAB target set")
    return {"child": truth + fps, "parent": parents}


def verified_inputs(args):
    source = json.loads(GENOME.read_text())["inputs"]
    truth = json.loads((REPLAYS / "candidate_marker_audit/child_truth/manifest.json").read_text())
    if sha(args.truth_vcf) != truth["truth_vcf_sha256"]:
        raise ValueError("Unexpected GIAB mosaic truth VCF")
    with gzip.open(args.truth_vcf, "rt") as f:
        exact = {tuple(line.split("\t")[i] for i in (0, 1, 3, 4)) for line in f if not line.startswith("#")}
    if exact != {tuple(r[k] for k in KEY) for r in read(TRUTH)}:
        raise ValueError("Truth set differs from GIAB v1.1")
    for p, digest in [(args.reference, truth["reference_sha256"]),
                      (Path(str(args.reference) + ".fai"), source["reference_fai_sha256"])]:
        if sha(p) != digest:
            raise ValueError(f"Reference mismatch {p}")
    for path in (args.dv, args.hc):
        if sha(path) != source["joint_vcf_sha256"][path.name]:
            raise ValueError(f"Joint VCF mismatch {path}")
    for item in source["bams"]:
        path = args.bam_dir / item["name"]
        if path.stat().st_size != item["bytes"] or sha(Path(str(path) + ".bai")) != item["index_sha256"]:
            raise ValueError(f"BAM size or index digest differs for {path.name}")
    return verify_mutect(args.mutect_dir, source)


def measure(args):
    from pysam import __version__ as pysam_version
    source = [args.source_dir / name for name in CODES]
    if any(sha(p) != CODES[p.name] for p in source):
        raise ValueError("Supply the measured caller and reporter using --source-dir")
    print("Checking the source VCFs, BAM sizes and indexes, FASTA and 300 discovery cores", flush=True)
    cores = verified_inputs(args)
    args.output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output) as temp:
        work = Path(temp).resolve()
        for path in [*source, QC]:
            shutil.copy(path, work / path.name)
        # Give the VCF header and family summary portable, meaningful filenames.
        for suffix in ("", ".fai"):
            (work / (args.reference.name + suffix)).symlink_to(Path(str(args.reference) + suffix).resolve())
        manifest = dict(python=sys.version.split()[0], pysam=pysam_version,
                        code_sha256={p.name: sha(work / p.name) for p in source}, **profile_metadata(),
                        packaged_input_sha256={str(p.relative_to(REPLAYS.parent)): sha(p) for p in PINNED_INPUTS},
                        truth_vcf_sha256=sha(args.truth_vcf), region_cores={}, used_mutect_sha256={},
                        reference_sha256=sha(args.reference), output_sha256={})
        ids = [v for role, sample in SAMPLES.items() for v in ("--" + role + "-id", sample)]
        bams = [v for role, sample in SAMPLES.items() for v in ("--" + role + "-bam", str(args.bam_dir / (sample + "_80X.bam")))]
        for kind, sites in targets().items():
            windows = jobs(sites)
            manifest["region_cores"][kind] = [[f"{c}:{a}-{b}", n] for c, a, b, n in windows]
            for profile in PROFILES:
                label = kind + "_" + profile
                shards = []
                flags = profile_flags(kind, profile)
                for i, (chrom, left, right, name) in enumerate(windows, 1):
                    region = f"{chrom}:{left}-{right}"
                    path = work / f"shard{i}.tsv"
                    vc = name + ".vcf.gz"
                    manifest["used_mutect_sha256"][vc] = cores[vc]
                    subprocess.run([sys.executable, CALLER.name, "--region", region, "--reference", args.reference.name,
                                    "--dv", str(args.dv), "--hc", str(args.hc),
                                    "--mutect", str(args.mutect_dir / vc), *ids, *bams, *flags, "--output", str(path)],
                                   cwd=work, check=True)
                    shards.append(str(path))
                    if i % 40 == 0:
                        print(f"{label}: {i}/{len(windows)} windows", flush=True)
                subprocess.run([sys.executable, REPORT.name, "--family", "GIAB", "--reference", args.reference.name,
                                *ids, "--trio-depth-table", QC.name, "--shards", *shards, "--output-prefix", label],
                               cwd=work, check=True)
                for suffix in (".evidence.tsv.gz", ".vcf.gz", ".vcf.gz.tbi", ".summary.json"):
                    p = work / (label + suffix)
                    manifest["output_sha256"][p.name] = sha(p)
                print(f"{label}: gathered {len(windows)} windows", flush=True)
        if manifest["code_sha256"] != CODES or any(sha(work / n) != h for n, h in CODES.items()):
            raise ValueError("Production code changed during measurement")
        for name in manifest["output_sha256"]:
            (work / name).replace(args.output / name)
        (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("reference", "truth-vcf", "dv", "hc", "mutect-dir", "bam-dir"):
        parser.add_argument("--" + arg, type=lambda x: Path(x).resolve(), required=True)
    parser.add_argument("--source-dir", type=Path, default=CALLER.parent, help="Exact caller and reporter used by the deposit")
    parser.add_argument("--output", type=Path, default=HERE)
    measure(parser.parse_args())
