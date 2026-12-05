"""Run both production CLIs across the eight edited regions and verify the archived calls."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import score

sys.path.insert(0, str(score.REPLAYS))
from run_marker_regions import CALLER, SAMPLES, VCFS, digest

CODE_COMMIT = "851b4d8b4edaebef166f18e85e6c1d0647922b0e"
CODE_DIGESTS = {
    "classifier_sha256": "7e5828d4c3281e7273ddd9ed9605f9ee5fc2ac827458775f28288f23434d9369",
    "reporter_sha256": "899e98b89778bef99e500485954ef8666ca77698c3179fb6266318def18c502e",
}
QC = HERE.parent / "trio_qc.tsv"
ARCHIVE = score.REPLAYS / "regions/marker_veto_z5/manifest.json"
BASELINE = score.REPLAYS / "marker_gq_support/regions_z5/evidence.tsv.gz"
FLAGS = ["--min-parent-balance-z", "5", "--max-parent-depth-ratio", "1.5", "--parent-depth-table", QC.name,
         "--parent-relative-depth-mode", "pairwise", "--min-parent-alt-mapq", "50", "--trio-depth-table", QC.name]
OUT = "GIAB"
SUFFIXES = (".vcf.gz", ".vcf.gz.tbi", ".evidence.tsv.gz", ".summary.json", ".parent_fragment_depth.tsv")


def measure(inputs, reference, output):
    if output.exists():
        raise FileExistsError(f"Choose a new output directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    archive = json.loads(ARCHIVE.read_text())
    expected = archive["input_sha256"]
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        work = Path(tmp).resolve()
        result = work / "results"
        result.mkdir()
        # Run both programs from the same historical snapshot, including the
        # reporter's local import of mosaic_snv. Keep the offline checker usable
        # in shallow checkouts by pinning the two source digests above.
        for name, field in (("mosaic_snv.py", "classifier_sha256"), ("mosaic_report.py", "reporter_sha256")):
            source = CALLER.with_name(name)
            pinned = work / name
            if digest(source) == CODE_DIGESTS[field]:
                pinned.write_bytes(source.read_bytes())
            else:
                pinned.write_bytes(subprocess.check_output(
                    ["git", "show", f"{CODE_COMMIT}:workflow/scripts/{name}"], cwd=HERE))
            if digest(pinned) != CODE_DIGESTS[field]:
                raise ValueError(f"Source differs from the pinned benchmark code: {name}")
        for name, sha in expected.items():
            if name == "parent_qc_depth.tsv":
                continue
            source = inputs / name
            if digest(source) != sha:
                raise ValueError(f"Changed regional input: {source}")
            (work / name).symlink_to(source.resolve())
        for source, key in ((reference, "reference_sha256"), (Path(str(reference) + ".fai"), "reference_fai_sha256")):
            if digest(source) != archive[key]:
                raise ValueError(f"Changed benchmark reference: {source}")
            (work / source.name).symlink_to(source.resolve())
        (work / QC.name).symlink_to(QC)
        common = ["--reference", reference.name]
        for role, sample in SAMPLES.items():
            common.extend([f"--{role}-id", sample])
        reads = []
        for role in SAMPLES:
            reads.extend([f"--{role}-bam", role + ".bam"])
        for tag, name in VCFS.items():
            reads.extend(["--" + tag, name])
        shards = []
        blocks = (work / "blocks.bed").read_text().splitlines()
        for line in blocks:
            chrom, begin, end = line.split()
            region = f"{chrom}:{int(begin)+1}-{end}"
            shard = f"{chrom}.{begin}.{end}.tsv.gz"
            subprocess.run([sys.executable, work / "mosaic_snv.py", *common, *reads, *FLAGS, "--region", region,
                            "--output", shard], check=True, cwd=work)
            shards.append(shard)
        configuration = {"min_parent_balance_z": 5, "max_parent_depth_ratio": 1.5,
                         "parent_relative_depth_mode": "pairwise", "min_parent_alt_mapq": 50}
        subprocess.run([sys.executable, work / "mosaic_report.py", *common, "--family", OUT, "--shards", *shards,
                        "--trio-depth-table", QC.name, "--provenance-json", json.dumps(configuration),
                        "--output-prefix", result / OUT], check=True, cwd=work)
        manifest = {
            "code_commit": CODE_COMMIT, **CODE_DIGESTS,
            "classifier_overrides": FLAGS, "sample_ids": SAMPLES,
            "reference": reference.name, "reference_sha256": archive["reference_sha256"],
            "reference_fai_sha256": archive["reference_fai_sha256"],
            "input_sha256": {**{k: v for k, v in expected.items() if k != "parent_qc_depth.tsv"}, QC.name: digest(QC)},
            "regions_bed": blocks, "python": sys.version.split()[0], "pysam": pysam.__version__,
            "output_sha256": {OUT + suffix: digest(result / (OUT + suffix)) for suffix in SUFFIXES},
        }
        (result / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        result.rename(output)


def check(output):
    manifest = json.loads((output / "manifest.json").read_text())
    if manifest.get("code_commit") != CODE_COMMIT or any(manifest.get(k) != v for k, v in CODE_DIGESTS.items()):
        raise ValueError("Recorded caller or reporter identity differs from the pinned benchmark code")
    archive = json.loads(ARCHIVE.read_text())
    expected_inputs = {k: v for k, v in archive["input_sha256"].items() if k != "parent_qc_depth.tsv"}
    if (manifest["input_sha256"] != {**expected_inputs, QC.name: digest(QC)} or
            any(manifest[k] != archive[k] for k in ("reference_sha256", "reference_fai_sha256")) or
            manifest["classifier_overrides"] != FLAGS or manifest["sample_ids"] != SAMPLES):
        raise ValueError("Input identity or classifier profile differs")
    for suffix in SUFFIXES:
        name = OUT + suffix
        if digest(output / name) != manifest["output_sha256"][name]:
            raise ValueError(f"Changed live output: {name}")
    medians = score.caller.sample_depth_medians(QC, score.SAMPLES)
    options = dict(score.profiles(medians))["qc_pairwise_amq50"]
    measured = score.rows(output / (OUT + ".evidence.tsv.gz"))
    baseline = score.rows(BASELINE)
    keys = [score.key(r) for r in measured]
    if len(keys) != len(set(keys)) or keys != [score.key(r) for r in baseline]:
        raise ValueError("Live allele keys differ from the ungated marker replay")
    tally, reasons, expected_calls = Counter(), Counter(), {}
    for row, previous in zip(measured, baseline):
        allele = score.key(row)
        trio = score.people(previous)
        if score.people(row) != trio:
            raise ValueError(f"Fragment evidence used for classification differs at {allele}")
        expected = score.caller.classify(trio, **options)
        label, tier, why = expected
        if (row["classification"], row["tier"], row["reason"]) != expected:
            raise ValueError(f"Live classification differs at {allele}")
        tally[tier, label] += 1
        if tier != "REJECT":
            expected_calls[allele] = expected
        reasons.update(r for r in why.split(",") if r.startswith("parent_normalized_") or r.startswith("parent_alt_mapq_"))
    with pysam.VariantFile(str(output / (OUT + ".vcf.gz"))) as family:
        if tuple(family.header.samples) != tuple(score.SAMPLES):
            raise ValueError("VCF sample order differs")
        seen = set()
        for rec in family.fetch():
            allele = (rec.contig, str(rec.pos), rec.ref, rec.alts[0])
            if allele in seen or allele not in expected_calls:
                raise ValueError(f"Unexpected VCF allele: {allele}")
            seen.add(allele)
            label, tier, why = expected_calls[allele]
            if rec.info["CLASS"] != label or tier not in rec.filter or list(rec.info["REASON"]) != why.split(","):
                raise ValueError(f"VCF classification differs at {allele}")
            if label in score.CLASS:
                if "PARENT_NORM_DP" not in rec.info or "PARENT_NORM_DP_CI" not in rec.info:
                    raise ValueError(f"Missing normalized parental depth at {allele}")
                ratios = rec.info["PARENT_NORM_DP"]
                low, high = rec.info["PARENT_NORM_DP_CI"]
                if not low <= ratios[0] <= high or not all(math.isfinite(x) for x in ratios):
                    raise ValueError(f"Invalid normalized depth interval at {allele}")
        if seen != set(expected_calls):
            raise ValueError("Family VCF omitted reportable alleles")
    summary = json.loads((output / (OUT + ".summary.json")).read_text())
    if (summary["n_shards"] != 8 or summary["total_evidence"] != len(baseline) or
            {(r["tier"], r["classification"]): r["count"] for r in summary["counts"]} != dict(tally) or
            summary["parent_context_review_reasons"] != dict(reasons) or
            summary["trio_autosomal_median_depth"] != dict(zip(score.SAMPLES, medians))):
        raise ValueError("Family summary differs from independently rescored rows")
    print(f"Verified all {len(measured)} regional rows and {len(expected_calls)} reportable alleles.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, help="Edited BAMs, upstream VCFs, indexes, blocks.bed and truth.tsv")
    parser.add_argument("--reference", type=Path, help="Indexed GIAB GRCh38 FASTA")
    parser.add_argument("--output", type=Path, default=HERE / "results")
    parser.add_argument("--check", action="store_true", help="Verify the archived live run against the marker replay")
    args = parser.parse_args()
    if args.check:
        if args.inputs or args.reference:
            parser.error("--check uses the deposited outputs")
    elif not (args.inputs and args.reference):
        parser.error("Supply --inputs and --reference for a fresh run, or use --check")
    else:
        measure(args.inputs.resolve(), args.reference.resolve(), args.output.resolve())
    check(args.output)
