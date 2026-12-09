"""Reclassify the eight GIAB spike-in regions from the edited BAMs and upstream VCFs."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import pysam


HERE = Path(__file__).resolve().parent
CALLER = HERE.parents[2] / "workflow/scripts/mosaic_snv.py"
SCORER = HERE.parent / "rebenchmark/spike_score.py"
DEPTH = HERE / "regions/parent_qc_depth.tsv"
SAMPLES = {"child": "HG002_NA24385_son", "father": "HG003_NA24149_father", "mother": "HG004_NA24143_mother"}
VCFS = {"dv": "family.dv.vcf.gz", "hc": "family.hc.vcf.gz", "mutect": "child.mutect.vcf.gz"}


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


def run(inputs, reference, output, profile, *, min_child_alt_mapq=None):
    if output.exists():
        raise FileExistsError(f"Choose a new output directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as temporary:
        work = Path(temporary)
        result = work / "result"
        result.mkdir()
        classified = work / "classified"
        classified.mkdir()
        names = ["blocks.bed", "truth.tsv"]
        common = []
        for role, sample in SAMPLES.items():
            names.extend([f"{role}.bam", f"{role}.bam.bai"])
            common.extend([f"--{role}-id", sample, f"--{role}-bam", f"{role}.bam"])
        for option, name in VCFS.items():
            names.extend([name, name + ".tbi"])
            common.extend(["--" + option, name])
        for name in names:
            (work / name).symlink_to((inputs / name).resolve(strict=True))
        overrides = []
        if profile == "z5":
            (work / DEPTH.name).symlink_to(DEPTH)
            overrides = ["--min-parent-balance-z", "5", "--max-parent-depth-ratio", "1.5",
                         "--parent-depth-table", DEPTH.name]
        if min_child_alt_mapq is not None:
            overrides.extend(["--min-child-alt-mapq", str(min_child_alt_mapq)])
        blocks = [line.split() for line in (work / "blocks.bed").read_text().splitlines()]
        for chrom, start, end in blocks:
            subprocess.run([sys.executable, CALLER, "--reference", reference, *common, *overrides,
                            "--region", f"{chrom}:{int(start) + 1}-{end}",
                            "--output", classified / (chrom + ".tsv.gz")], cwd=work, check=True)
        # Score only after the region-wide calls from all eight blocks are complete.
        subprocess.run([sys.executable, SCORER, work, "--output-dir", result], check=True)
        with gzip.GzipFile(result / "evidence.tsv.gz", "wb", mtime=0) as out:
            for i, (chrom, _, _) in enumerate(blocks):
                with gzip.open(classified / (chrom + ".tsv.gz"), "rb") as handle:
                    if i:
                        next(handle)
                    shutil.copyfileobj(handle, out)
        with (result / "per_site.tsv").open("rb") as raw, gzip.GzipFile(result / "per_site.tsv.gz", "wb", mtime=0) as out:
            shutil.copyfileobj(raw, out)
        (result / "per_site.tsv").unlink()
        inputs_sha = {name: digest(work / name) for name in names}
        if profile == "z5":
            inputs_sha[DEPTH.name] = digest(DEPTH)
        manifest = {
            "profile": profile, "classifier_overrides": overrides, "sample_ids": SAMPLES,
            "classifier_sha256": digest(CALLER), "scorer_sha256": digest(SCORER),
            "python": sys.version.split()[0], "pysam": pysam.__version__,
            "reference": reference.name, "reference_sha256": digest(reference),
            "reference_fai_sha256": digest(Path(str(reference) + ".fai")),
            "input_sha256": inputs_sha,
            "result_sha256": {path.name: digest(path) for path in sorted(result.iterdir())},
        }
        (result / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        result.rename(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path, help="Completed spike_call.sh input and run directory")
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--profile", required=True, choices=["default", "z5"])
    parser.add_argument("--min-child-alt-mapq", type=int, help="Optional child ALT fragment median MAPQ floor")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    run(args.inputs.resolve(), args.reference.resolve(), args.output.resolve(), args.profile,
        min_child_alt_mapq=args.min_child_alt_mapq)
