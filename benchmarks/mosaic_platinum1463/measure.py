"""Measure fresh production broad and tuned decisions on public CEPH 1463 target neighborhoods."""
import argparse
from contextlib import ExitStack
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys

import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "workflow/scripts"))
import chromosome_coverage as coverage
import mosaic_snv as caller

CALLER_SHA = "2d5b173b857afe9fd6fe8897659639361124b141134449e58795c93ae68c125a"
SAMPLES = {"child": "2189", "father": "2209", "mother": "2188"}


def sha(p):
    with Path(p).open("rb") as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def table(rows, path, fields=None):
    with ExitStack() as stack:
        if path.suffix == ".gz":
            zipped = stack.enter_context(gzip.GzipFile(path, "wb", mtime=0))
            out = stack.enter_context(io.TextIOWrapper(zipped, newline=""))
        else:
            out = stack.enter_context(path.open("w", newline=""))
        writer = csv.DictWriter(out, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def calibration(work, dest):
    medians = []
    chromosome_depths = []
    for role, sample in SAMPLES.items():
        counts = coverage.read_coverage(work / (sample + ".bedcov.tsv"))
        depth = coverage.baseline(counts)
        if depth is None:
            raise ValueError(f"Incomplete autosomal baseline for {role}")
        medians.append(dict(sample=sample, autosomal_median_depth=coverage.fmt(depth)))
        for chrom in coverage.AUTOSOMES:
            data = counts[chrom]
            chromosome_depths.append(dict(sample=sample, chrom=chrom, mean_depth=data.depth))
    table(medians, dest / "depth.tsv")
    table(chromosome_depths, dest / "autosomes.tsv")


def run(a):
    if sha(caller.__file__) != CALLER_SHA:
        raise ValueError("Reproduce this measurement with the caller from f0e15ba")
    dest = a.output
    dest.mkdir(parents=True, exist_ok=True)
    labels = list(csv.DictReader((a.work / "targets.tsv").open(), delimiter="\t"))
    selected = [r for r in labels if r["mapping"] == "mapped"]
    # The released tables contain only public-trio calls and numeric sample IDs.
    table(labels, dest / "targets.tsv")
    regions = []
    for r in sorted(selected, key=lambda r: (int(r["chrom"][3:]), int(r["pos"]))):
        chrom, pos = r["chrom"], int(r["pos"])
        if regions and regions[-1][0] == chrom and pos - 150 <= regions[-1][2] + 1:
            regions[-1][2] = max(regions[-1][2], pos + 150)
        else:
            regions.append([chrom, pos - 150, pos + 150])
    d = a.discovery or (a.work / "discovery")
    vcfs = dict(mutect=d / "child.mutect.vcf.gz", dv=d / "joint.dv.vcf.gz", hc=d / "joint.hc.vcf.gz")
    bams = dict(zip(SAMPLES, (a.child_bam, a.father_bam, a.mother_bam)))
    calibration(a.work, dest)
    opts = {}
    for role, sample in SAMPLES.items():
        opts.update({role + "_id": sample, role + "_bam": str(bams[role]), role + "_index": None})
    runs = {
        "broad": {},
        "frozen": dict(
            min_parent_balance_z=5,
            max_parent_depth_ratio=1.5,
            parent_depth_table=str(dest / "depth.tsv"),
            min_child_alt_mapq=50,
            min_parent_alt_mapq=50,
        ),
    }
    for name, overrides in runs.items():
        all_rows = []
        for c, start, stop in regions:
            args = argparse.Namespace(
                region=f"{c}:{start}-{stop}",
                reference=str(a.reference),
                **{k: str(v) for k, v in vcfs.items()},
                **opts,
                **overrides,
            )
            all_rows.extend(caller.guard_candidate_phase(caller.classified_rows(args)))
        rows = list(caller.guard_candidate_phase(all_rows))
        table(rows, dest / (name + ".tsv.gz"), caller.HEADER)
    # Direct counts describe missing nominations without forcing any site into discovery.
    counts = []
    with ExitStack() as stack:
        handles = {r: stack.enter_context(pysam.AlignmentFile(str(p))) for r, p in bams.items()}
        for r in selected:
            c, p = r["chrom"], int(r["pos"]) - 1
            row = dict(source_row=r["source_row"])
            for role, f in handles.items():
                obs = caller.evidence_at_sites(f, c, [p], {p: None})[p]
                person = caller.measurements(obs, r["ref"], r["alt"], None)
                for field in ("dp", "alt", "alt_mapq"):
                    row[role + "_" + field] = (
                        "." if field == "alt_mapq" and not person["alt"] else person[field]
                    )
            counts.append(row)
    table(counts, dest / "fragment_counts.tsv")
    # Data files stay local. The release identifies them by content and public accession.
    meta = dict(
        caller_sha256=sha(caller.__file__),
        pysam=pysam.__version__,
        truth_sheet_sha256=sha(a.work / "ST10.xlsx"),
        forward_chain_sha256=sha(a.work / "hs1ToHg38.over.chain.gz"),
        reverse_chain_sha256=sha(a.work / "hg38ToHs1.over.chain.gz"),
        discovery_bed_sha256=sha(a.work / "regions.bed"),
        reference_fai_sha256=sha(str(a.reference) + ".fai"),
        alignments={
            s: dict(name=p.name, bytes=p.stat().st_size, index_sha256=sha(str(p) + ".bai"))
            for s, p in bams.items()
        },
        regional_vcf_sha256={s: sha(p) for s, p in vcfs.items()},
        discovery_windows=len((a.work / "regions.bed").read_text().splitlines()),
        scoring_windows=len(regions),
        output_sha256={
            name: sha(dest / name)
            for name in (
                "broad.tsv.gz",
                "frozen.tsv.gz",
                "depth.tsv",
                "autosomes.tsv",
                "fragment_counts.tsv",
                "targets.tsv",
            )
        },
    )
    (dest / "manifest.json").write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "output", "reference", "child-bam", "father-bam", "mother-bam"):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--discovery", type=Path, help="Re-use the packaged public regional discovery VCFs")
    run(p.parse_args())
