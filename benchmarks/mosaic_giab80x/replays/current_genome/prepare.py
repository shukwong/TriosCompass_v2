"""Verify the GIAB benchmark inputs and freeze the source, coordinates and run configuration."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

from run import PROFILES

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
ROOT = BENCH.parents[1]
sys.path.insert(0, str(HERE.parent))
from check_parent_z5 import CORES, sha, verify_mutect

COMMIT = "f0e15ba00fc20154b18218f01b6093cf676755a9"
SOURCES = {
    "mosaic_snv.py": ("workflow/scripts/mosaic_snv.py", "2d5b173b857afe9fd6fe8897659639361124b141134449e58795c93ae68c125a"),
    "mosaic_report.py": ("workflow/scripts/mosaic_report.py", "01f2ca7e942a56c6dea82170221f579952023cd3a63fd3d4dae2b09ae2dc19eb"),
    "mosaic_callable.awk": ("workflow/scripts/mosaic_callable.awk", "823edea1d8884701b2f6ddfdbab3448a0525545897aae727cea9d41343f0bcd5"),
    "score_child.py": ("benchmarks/mosaic_giab80x/rebenchmark/score_child.py", "5ea73253c606fadaa769bb20173eace74e5df9bdf5b7d37c4108a839e935caf1"),
}


def plan():
    pieces = []
    dense_cores = {"chr1.120000001.130000000", "chr3.90000001.100000000", "chr16.40000001.50000000"}
    for i, line in enumerate(CORES.read_text().splitlines()):
        core, region = line.split()
        chrom, extent = region.split(":")
        left, right = map(int, extent.split("-"))
        dense = core in dense_cores
        step = 4 * 65_536 if dense else right - left + 1
        for j, start in enumerate(range(left, right + 1, step)):
            pieces.append(dict(core=core, idx=i, region=f"{chrom}:{start}-{min(start + step - 1, right)}",
                               name=f"{core}.{j:03d}", dense=dense))
    return pieces


def input_receipt(dest):
    cfg = json.loads((dest / "run.json").read_text())
    archive = json.loads((HERE.parent / "genome/followup_default/manifest.json").read_text())["inputs"]
    if json.loads((dest / "plan.json").read_text()) != plan() or sha(Path(cfg["cores"])) != archive["cores_sha256"]:
        raise ValueError("Core coverage or dense subinterval plan differs")
    if cfg["commit"] != COMMIT or cfg["samples"] != [item["sample"] for item in archive["bams"]]:
        raise ValueError("Unexpected family or measured source revision")
    for item in archive["bams"]:
        bam = Path(cfg["bam_dir"]) / item["name"]
        if bam.stat().st_size != item["bytes"] or sha(Path(str(bam) + ".bai")) != item["index_sha256"]:
            raise ValueError(f"BAM identity mismatch: {bam.name}")
    for k in ("hc", "dv"):
        vcf = Path(cfg[k])
        if sha(vcf) != archive["joint_vcf_sha256"][vcf.name]:
            raise ValueError(f"Unexpected joint VCF {vcf.name}")
    workflow = Path(cfg["workflow_output"])
    for k, rel in (("dv", "glnexus/GIAB.dv_combined.vcf.gz"),
                   ("hc", "gatk_genotype_gvcf_pb/GIAB.genotype_gvcf.g.vcf.gz")):
        scorer_file = workflow / rel
        if not scorer_file.samefile(cfg[k]) and sha(scorer_file) != archive["joint_vcf_sha256"][scorer_file.name]:
            raise ValueError(f"Native scorer would use a different {k} input")
    digests = verify_mutect(Path(cfg["mutect_dir"]), archive)
    ref = Path(cfg["reference"])
    ref_sha = json.loads((HERE.parent / "candidate_marker_audit/live/manifest.json").read_text())["replay_input_sha256"]["reference"]
    if sha(ref) != ref_sha or sha(Path(str(ref) + ".fai")) != archive["reference_fai_sha256"]:
        raise ValueError("Reference or index differs")
    truth = {}
    for line in (BENCH / "rebenchmark/truth.md5").read_text().splitlines():
        md5, name = line.split()
        path = Path(cfg["truth"]) / Path(name).name
        if name == "HG002_GRCh38_MosaicSNVv1.1.vcf.gz.tbi" and not path.exists():
            continue  # the scorer streams this small truth VCF without an index
        if hashlib.md5(path.read_bytes()).hexdigest() != md5:
            raise ValueError(f"Unexpected GIAB release file: {name}")
        truth[path.name] = sha(path)
    source_hashes = {k: sha(dest / "frozen" / k) for k in SOURCES}
    if source_hashes != {k: pair[1] for k, pair in SOURCES.items()} or sha(HERE / "run.py") != sha(dest / "frozen/run.py"):
        raise ValueError("Measured caller, reporter, coverage reducer, scorer or runner differs")
    qc = HERE.parent / "coverage_gates/trio_qc.tsv"
    if sha(Path(cfg["qc"])) != sha(qc):
        raise ValueError("Trio chromosome-coverage depths differ")
    baseline = Path(cfg["workflow_output"]) / "dnm_vcf/GIAB.dnm.vcf.gz"
    dnm = {path.name: sha(path) for path in (baseline, Path(str(baseline) + ".tbi"))}
    joint_indexes = {path.name: sha(path) for path in (Path(cfg["dv"] + ".tbi"), Path(cfg["hc"] + ".tbi"))}
    mutect_indexes = hashlib.sha256()
    for name in sorted(digests):
        idx = Path(cfg["mutect_dir"]) / (name + ".tbi")
        mutect_indexes.update(f"{sha(idx)}  {idx.name}\n".encode())
    return dict(commit=COMMIT, sources=source_hashes, runner_sha256=sha(HERE / "run.py"),
                python=sys.version.split()[0], pysam=__import__("pysam").__version__,
                samtools=subprocess.check_output([cfg["samtools"], "--version-only"], text=True).strip(),
                bams=archive["bams"], joint_vcf_sha256=archive["joint_vcf_sha256"],
                mutect_files=len(digests), mutect_checksum_list_sha256=archive["mutect_checksum_list_sha256"],
                dnm_consensus_sha256=dnm, joint_index_sha256=joint_indexes,
                mutect_index_checksum_list_sha256=mutect_indexes.hexdigest(), reference_sha256=ref_sha, reference_index_sha256=archive["reference_fai_sha256"],
                truth_sha256=truth, qc_sha256=sha(qc), cores_sha256=sha(CORES),
                cores=300, measurement_pieces=len(plan()), profiles=PROFILES)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True, type=Path)
    ap.add_argument("--verify-existing", action="store_true")
    for arg in ("reference", "bam-dir", "mutect-dir", "dv", "hc", "truth", "workflow-output", "samtools"):
        ap.add_argument("--" + arg, type=Path)
    args = ap.parse_args()
    dest = args.run.resolve()
    if not args.verify_existing:
        required = ("reference", "bam_dir", "mutect_dir", "dv", "hc", "truth", "workflow_output", "samtools")
        if any(getattr(args, k) is None for k in required):
            ap.error("Supply the reference, BAM and discovery inputs, truth directory, workflow output, and samtools")
        dest.mkdir(parents=True, exist_ok=False)
        for profile in PROFILES:
            (dest / "shards" / profile).mkdir(parents=True)
        for subdir in ("frozen", "masks", "results"):
            (dest / subdir).mkdir()
        cfg = {k: str(getattr(args, k).resolve()) for k in required}
        cfg.update(commit=COMMIT, cores=str(CORES), qc=str(HERE.parent / "coverage_gates/trio_qc.tsv"),
                   samples=["HG002_NA24385_son", "HG003_NA24149_father", "HG004_NA24143_mother"])
        (dest / "run.json").write_text(json.dumps(cfg, indent=2) + "\n")
        (dest / "plan.json").write_text(json.dumps(plan(), indent=2) + "\n")
        for name, (path, digest) in SOURCES.items():
            current = ROOT / path
            if sha(current) == digest:
                shutil.copy(current, dest / "frozen" / name)
            else:
                (dest / "frozen" / name).write_bytes(subprocess.check_output(["git", "show", f"{COMMIT}:{path}"], cwd=ROOT))
        shutil.copy(HERE / "run.py", dest / "frozen/run.py")
    receipt = input_receipt(dest)
    (dest / "inputs.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(f"Verified {receipt['cores']} cores, {receipt['measurement_pieces']} pieces, trio sources and GIAB inputs.")


if __name__ == "__main__":
    main()
