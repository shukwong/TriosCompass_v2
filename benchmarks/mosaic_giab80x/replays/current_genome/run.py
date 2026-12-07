"""Run a current production BAM classification, callable mask, or family gather and child score."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

PROFILES = {
    "default": {},
    "z5": {"min_parent_balance_z": 5, "max_parent_depth_ratio": 1.5},
    "z5_both50": {"min_parent_balance_z": 5, "max_parent_depth_ratio": 1.5,
                  "min_child_alt_mapq": 50, "min_parent_alt_mapq": 50},
}
ROLES = ("child", "father", "mother")


def run(cfg, dest, mode, index, profile):
    scripts = dest / "frozen"
    cores = [s.split() for s in Path(cfg["cores"]).read_text().splitlines()]
    plan = json.loads((dest / "plan.json").read_text())
    samples = cfg["samples"]
    bams = [str(Path(cfg["bam_dir"]) / (s + "_80X.bam")) for s in samples]
    ids = [arg for role, sample in zip(ROLES, samples) for arg in ("--" + role + "-id", sample)]
    if mode == "piece":
        piece = plan[index]
        for label, options in PROFILES.items():
            cmd = [sys.executable, str(scripts / "mosaic_snv.py"), "--reference", cfg["reference"],
                   "--region", piece["region"], "--mutect", str(Path(cfg["mutect_dir"]) / (piece["core"] + ".vcf.gz")),
                   "--dv", cfg["dv"], "--hc", cfg["hc"], *ids]
            for role, bam in zip(ROLES, bams):
                cmd += ["--" + role + "-bam", bam]
            for key, value in options.items():
                cmd += ["--" + key.replace("_", "-"), str(value)]
            if "max_parent_depth_ratio" in options:
                cmd += ["--parent-depth-table", cfg["qc"]]
            output = dest / "shards" / label / (piece["name"] + ".tsv.gz")
            subprocess.run([*cmd, "--output", str(output)], check=True)
        return
    if mode == "mask":
        core, region = cores[index]
        cmd = [cfg["samtools"], "depth", "--reference", cfg["reference"],
               "--input-fmt-option", "filter=mapq < 255", "-s", "-q", "20", "-Q", "30", "-G", "0x800",
               "-r", region, "-X", *bams, *(bam + ".bai" for bam in bams)]
        target = dest / "masks" / (core + ".bed")
        temporary = target.with_suffix(".partial")
        with temporary.open("w") as out, subprocess.Popen(cmd, stdout=subprocess.PIPE) as depth:
            try:
                subprocess.run(["awk", "-f", str(scripts / "mosaic_callable.awk")],
                               stdin=depth.stdout, stdout=out, check=True)
            finally:
                depth.stdout.close()
        if depth.returncode:
            raise RuntimeError(f"samtools depth failed for {region}: {depth.returncode}")
        temporary.replace(target)
        return

    output = dest / "results" / profile
    output.mkdir(parents=True, exist_ok=True)
    shards = [str(dest / "shards" / profile / (p["name"] + ".tsv.gz")) for p in plan]
    beds = [str(dest / "masks" / (c + ".bed")) for c, _ in cores]
    config = {"revision": cfg["commit"], "profile": profile, "options": PROFILES[profile],
              "discovery": "Original 300 Mutect2 cores and two GIAB 80x joint genotypes"}
    subprocess.run([sys.executable, str(scripts / "mosaic_report.py"), "--reference", cfg["reference"],
                    "--family", "GIAB", *ids, "--trio-depth-table", cfg["qc"], "--provenance-json",
                    json.dumps(config), "--output-prefix", str(output / "GIAB"), "--shards", *shards,
                    "--callable-beds", *beds], check=True)
    subprocess.run([sys.executable, str(scripts / "score_child.py"), "--workflow-output", cfg["workflow_output"],
                    "--truth-dir", cfg["truth"], "--out", str(output / "child"), "--discovery-dir",
                    cfg["mutect_dir"], "--mosaic-prefix", str(output / "GIAB"), "--shards", cfg["cores"]], check=True)
    (output / "finished").write_text(cfg["commit"] + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=("piece", "mask", "gather"))
    ap.add_argument("--run", required=True, type=Path)
    ap.add_argument("--index", type=int, default=int(os.environ.get("SLURM_ARRAY_TASK_ID", 0)))
    ap.add_argument("--profile", choices=PROFILES)
    args = ap.parse_args()
    if args.mode == "gather" and args.profile is None:
        ap.error("--profile is required for gather")
    run(json.loads((args.run / "run.json").read_text()), args.run, args.mode, args.index, args.profile)
