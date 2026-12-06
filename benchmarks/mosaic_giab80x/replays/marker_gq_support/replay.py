"""Replay a benchmark with the GQ-rule change isolated on the 16cdf41 baseline."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
from types import ModuleType

HERE = Path(__file__).resolve().parent
BASE = "16cdf41cc2dbc0104d7bed4a1487813642663fe5"
CALLER = "workflow/scripts/mosaic_snv.py"
SHA = "04059bb59bdc65b14c7ee1bd7453442690d24c35abc25859c9a8a7c20b604579"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    region = commands.add_parser("regions")
    region.add_argument("--inputs", required=True, type=Path)
    region.add_argument("--reference", required=True, type=Path)
    region.add_argument("--profile", required=True, choices=("default", "z5"))
    region.add_argument("--output", required=True, type=Path)
    genome = commands.add_parser("genome")
    for name in ("reference", "bam-dir", "mutect-dir", "dv", "hc", "output"):
        genome.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()

    # The historical classifier hash isolates the marker change from concurrent
    # updates to per-read filtering and optional reporting gates.
    repo = HERE.parents[3]
    if args.mode == "regions":
        drivers = (HERE.parent.parent / "rebenchmark/spike_score.py",)
    else:
        drivers = (HERE.parent / "check_parent_z5.py",)
    for script in drivers:
        relative = str(script.relative_to(repo))
        historical = subprocess.check_output(["git", "show", f"{BASE}:{relative}"], cwd=repo)
        if script.read_bytes() != historical:
            raise ValueError(f"Reproduction requires the {BASE[:7]} version of {relative}")
    sys.path.insert(0, str(HERE.parent))
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "mosaic_snv.py"
        original = subprocess.check_output(["git", "show", f"{BASE}:{CALLER}"], cwd=repo)
        path.write_bytes(original)
        subprocess.run(["patch", "--silent", str(path), "-i", str(HERE / "marker.patch")], check=True)
        if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
            raise ValueError("Frozen marker-only classifier checksum differs")
        if args.mode == "regions":
            # The current regional runner accepts additional gates. Load the driver
            # from this assay's pinned commit, retaining its repository-relative data paths.
            driver = HERE.parent / "run_marker_regions.py"
            source = subprocess.check_output(["git", "show", f"{BASE}:{driver.relative_to(repo)}"], cwd=repo)
            regions = ModuleType("historical_regions")
            regions.__file__ = str(driver)
            exec(compile(source, str(driver), "exec"), regions.__dict__)
            regions.CALLER = path
            regions.run(args.inputs.resolve(), args.reference.resolve(), args.output.resolve(), args.profile)
        else:
            import check_parent_z5 as genome_z5

            genome_z5.CALLER = path
            total, selected = genome_z5.screen()
            print(f"Screened {total} candidates, remeasuring {len(selected)} alleles", flush=True)
            print(genome_z5.remeasure(args, total, selected), flush=True)


if __name__ == "__main__":
    main()
