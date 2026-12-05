"""Measure and independently check the candidate-phase guard at the 85 HG002 mosaic truth SNVs."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPLAYS = HERE.parent.parent
sys.path.insert(0, str(HERE.parent))
from replay import CALLER, CORES, GENOME, SAMPLES, caller, intervals, sha, write_evidence
from audit import LIVE, adjudicate, verify_inputs

sys.path.insert(0, str(REPLAYS / "coverage_gates"))
from score import key, people, table
from check_parent_z5 import verify_mutect

TRUTH = REPLAYS.parent / "child/child_per_truth.tsv"


def read(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def jobs(truth):
    cores = []
    for line in CORES.read_text().splitlines():
        name, region = line.split()
        chrom, limits = region.split(":")
        first, last = map(int, limits.split("-"))
        cores.append((chrom, first, last, name))
    return [
        (chrom, max(left, first), min(right, last), name)
        for chrom, left, right in intervals(truth)
        for contig, first, last, name in cores
        if chrom == contig and left <= last and right >= first
    ]


def results(truth, rows):
    by_key = {key(row): row for row in rows}
    if len(by_key) != len(rows) or len({key(r) for r in truth}) != 85 or len(truth) != 85:
        raise ValueError("Duplicate candidates or incomplete truth")
    output = []
    for r in truth:
        site = key(r)
        row = by_key.get(site)
        result = {k: r[k] for k in ("chrom", "pos", "ref", "alt", "truth_vaf_orthogonal", "bin_orthogonal")}
        result["published_tier"] = r["tier"]
        result.update(
            dict.fromkeys(
                (
                    "sources",
                    "child_alt",
                    "child_dp",
                    "child_phase",
                    "child_marker_pos",
                    "child_marker_ref",
                    "child_marker_alt",
                    "child_marker_nominee_class",
                    "required_roles",
                    "before_class",
                    "before_tier",
                    "before_reason",
                    "after_class",
                    "after_tier",
                    "after_reason",
                ),
                ".",
            )
        )
        if row:
            trio = people(row)
            cls, tier, reason = caller.classify(trio)
            expected, roles, _ = adjudicate(row, by_key, {})
            if expected != tuple(row[k] for k in ("classification", "tier", "reason")):
                raise ValueError(f"Guard differs from independent exact-key check at {site}")
            if row["phase_required_roles"] != roles:
                raise ValueError(f"Counterfactual roles differ at {site}")
            for k in (
                "sources",
                "child_alt",
                "child_dp",
                "child_phase",
                "child_marker_pos",
                "child_marker_ref",
                "child_marker_alt",
            ):
                result[k] = row[k]
            if row["child_marker_pos"] != ".":
                marker = (
                    site[0],
                    row["child_marker_pos"],
                    row["child_marker_ref"],
                    row["child_marker_alt"],
                )
                result["child_marker_nominee_class"] = by_key.get(marker, {}).get(
                    "classification", "not_nominated"
                )
            result.update(
                required_roles=roles,
                before_class=cls,
                before_tier=tier,
                before_reason=reason,
                after_class=expected[0],
                after_tier=expected[1],
                after_reason=expected[2],
            )
        output.append(result)
    return output


def measure(args, truth):
    archive = json.loads(GENOME.read_text())["inputs"]
    if hashlib.md5(args.truth_vcf.read_bytes()).hexdigest() != "3513df3030a46faddc730d7137d784b6":
        raise ValueError("Input truth VCF differs from the GIAB release")
    with gzip.open(args.truth_vcf, "rt") as f:
        source = [line.split("\t")[:5] for line in f if not line.startswith("#")]
    if {(c, p, r, a) for c, p, _, r, a in source} != {key(row) for row in truth}:
        raise ValueError("Published truth VCF differs from the deposited truth table")
    hashes = verify_mutect(args.mutect_dir, archive)
    regions = jobs(truth)
    opts = dict(reference=str(args.reference), dv=str(args.dv), hc=str(args.hc))
    for item in archive["bams"]:
        bam = args.bam_dir / item["name"]
        if bam.stat().st_size != item["bytes"] or sha(Path(str(bam) + ".bai")) != item["index_sha256"]:
            raise ValueError(f"BAM differs for {item['name']}")
    for role, sample in SAMPLES.items():
        opts.update(
            {
                role + "_id": sample,
                role + "_index": None,
                role + "_bam": str(args.bam_dir / (sample + "_80X.bam")),
            }
        )
    for v in (args.dv, args.hc):
        if sha(v) != archive["joint_vcf_sha256"][v.name]:
            raise ValueError(f"Unexpected family VCF: {v}")
    regional = json.loads((REPLAYS / "marker_gq_support/regions_default/manifest.json").read_text())
    for path, fingerprint in (
        (args.reference, regional["reference_sha256"]),
        (Path(str(args.reference) + ".fai"), archive["reference_fai_sha256"]),
    ):
        if sha(path) != fingerprint:
            raise ValueError(f"Reference differs: {path}")
    call_sha = sha(CALLER)
    all_rows = []
    for i, (chrom, left, right, name) in enumerate(regions, 1):
        with io.StringIO() as stream:
            caller.run(
                argparse.Namespace(
                    **opts,
                    region=f"{chrom}:{left}-{right}",
                    mutect=str(args.mutect_dir / (name + ".vcf.gz")),
                    handle=stream,
                )
            )
            stream.seek(0)
            all_rows.extend(csv.DictReader(stream, delimiter="\t"))
        if i % 20 == 0:
            print(f"Measured {i}/{len(regions)} child windows", flush=True)
    rows = list(caller.guard_candidate_phase(all_rows))
    if call_sha != sha(CALLER):
        raise ValueError("Caller changed during measurement")
    summary = results(truth, rows)
    args.output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output) as tmp:
        dest = Path(tmp)
        write_evidence(dest / "evidence.tsv.gz", rows)
        (dest / "per_truth.tsv").write_text(table(summary))
        manifest = dict(
            caller_sha256=call_sha,
            truth_vcf=args.truth_vcf.name,
            truth_vcf_sha256=sha(args.truth_vcf),
            truth_table_sha256=sha(TRUTH),
            reference_sha256=regional["reference_sha256"],
            reference_fai_sha256=archive["reference_fai_sha256"],
            genome_input_manifest_sha256=sha(GENOME),
            mutect_checksum_list_sha256=archive["mutect_checksum_list_sha256"],
            cores_sha256=sha(CORES),
            regions_1based=[f"{c}:{lo}-{hi}" for c, lo, hi, n in regions],
            used_mutect_sha256={n: hashes[n] for n in sorted({region[3] + ".vcf.gz" for region in regions})},
            output_sha256={n: sha(dest / n) for n in ("evidence.tsv.gz", "per_truth.tsv")},
        )
        (dest / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for product in dest.iterdir():
            product.replace(args.output / product.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    for option in ("reference", "truth-vcf", "dv", "hc", "mutect-dir", "bam-dir"):
        parser.add_argument("--" + option, type=Path)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    truth = read(TRUTH)
    if not args.check:
        if not all((args.reference, args.truth_vcf, args.dv, args.hc, args.mutect_dir, args.bam_dir)):
            parser.error("Supply --check or the benchmark inputs")
        measure(args, truth)
    manifest = json.loads((args.output / "manifest.json").read_text())
    if manifest["regions_1based"] != [f"{c}:{lo}-{hi}" for c, lo, hi, n in jobs(truth)] or any(
        sha(p) != manifest[k]
        for p, k in (
            (TRUTH, "truth_table_sha256"),
            (GENOME, "genome_input_manifest_sha256"),
            (CORES, "cores_sha256"),
        )
    ):
        raise ValueError("Coverage of the truth neighborhoods or archived input identity differs")
    # Check the parental audit's fixed Git blob against actual source bytes,
    # then require the identical source for both child and parental runs.
    verify_inputs()
    parental = json.loads((LIVE / "manifest.json").read_text())
    genome = json.loads(GENOME.read_text())["inputs"]
    if (
        manifest["caller_sha256"] != parental["classifier_sha256"]
        or manifest["truth_vcf_sha256"] != "c30fabbb23e25f3eb0bf08c9b39edc3bb731db612b83f8874225d0c1c53a48d0"
        or manifest["reference_sha256"] != parental["replay_input_sha256"]["reference"]
        or manifest["reference_fai_sha256"] != genome["reference_fai_sha256"]
        or manifest["mutect_checksum_list_sha256"] != genome["mutect_checksum_list_sha256"]
        or set(manifest["used_mutect_sha256"]) != {n + ".vcf.gz" for _, _, _, n in jobs(truth)}
        or set(manifest["output_sha256"]) != {"evidence.tsv.gz", "per_truth.tsv"}
    ):
        raise ValueError("Child replay provenance differs from the verified source and inputs")
    for n, h in manifest["output_sha256"].items():
        if sha(args.output / n) != h:
            raise ValueError(f"Checksum mismatch for {n}")
    result = results(truth, read(args.output / "evidence.tsv.gz"))
    if table(result) != (args.output / "per_truth.tsv").read_text():
        raise ValueError("Truth summary differs from raw evidence")
    for when in ("before", "after"):
        print(when, dict(Counter((r[when + "_class"], r[when + "_tier"]) for r in result)))


if __name__ == "__main__":
    main()
