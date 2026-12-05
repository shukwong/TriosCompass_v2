"""Audit unavailable MAPQ (255) on primary read-window overlaps at the 391 genome-screen alleles."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
GENOME = HERE.parent / "genome"
ROWS = ["sample", "chrom", "pos", "ref", "alt", "primary_overlaps", "mapq_0_29", "mapq_30_254", "mapq_255"]
SUMMARY = ["sample", "allele_windows", *ROWS[5:]]


def encode(fields, rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode()


def measure(bam_dir, sites, inputs):
    import pysam

    rows = []
    for item in inputs:
        path = bam_dir / item["name"]
        index = Path(str(path) + ".bai")
        if path.stat().st_size != item["bytes"] or hashlib.sha256(index.read_bytes()).hexdigest() != item["index_sha256"]:
            raise ValueError(f"BAM identity differs from the genome replay: {path}")
        with pysam.AlignmentFile(str(path), "rb") as bam:
            for site in sites:
                chrom, pos = site["chrom"], int(site["pos"])
                bins = Counter()
                for read in bam.fetch(chrom, max(0, pos - 181), min(pos + 180, bam.get_reference_length(chrom))):
                    if read.flag & (4 | 256 | 512 | 1024 | 2048):
                        continue
                    mq = read.mapping_quality
                    label = "mapq_255" if mq == 255 else "mapq_0_29" if mq < 30 else "mapq_30_254"
                    bins[label] += 1
                rows.append(dict(sample=item["sample"], **site, primary_overlaps=sum(bins.values()),
                                 **{k: bins[k] for k in ROWS[6:]}))
    return rows


def summarize(rows, sites, inputs):
    expected = {(item["sample"], *(s[k] for k in ROWS[1:5])) for item in inputs for s in sites}
    keys = {(r["sample"], *(r[k] for k in ROWS[1:5])) for r in rows}
    if keys != expected or len(keys) != len(rows):
        raise ValueError("BAM measurements do not cover the complete allele screen")
    totals = {}
    for r in rows:
        counts = {k: int(r[k]) for k in ROWS[5:]}
        if min(counts.values()) < 0 or counts["primary_overlaps"] != sum(counts[k] for k in ROWS[6:]):
            raise ValueError(f"Invalid MAPQ bins: {r}")
        totals.setdefault(r["sample"], Counter()).update(counts)
    return encode(SUMMARY, [dict(sample=s, allele_windows=len(sites), **counts) for s, counts in sorted(totals.items())])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--bam-dir", type=Path, help="Regenerate counts from indexed 80x BAMs")
    mode.add_argument("--check", action="store_true", help="Reconstruct totals offline")
    args = parser.parse_args()
    with gzip.open(GENOME / "marker_veto_z5" / "evidence.tsv.gz", "rt") as src:
        sites = [{k: row[k] for k in ROWS[1:5]} for row in csv.DictReader(src, delimiter="\t")]
    inputs = json.loads((GENOME / "followup_default" / "manifest.json").read_text())["inputs"]["bams"]
    observations = HERE / "mapq_windows.tsv.gz"
    summary = HERE / "mapq_windows_summary.tsv"
    if args.check:
        with gzip.open(observations, "rt") as src:
            counts = summarize(list(csv.DictReader(src, delimiter="\t")), sites, inputs)
        if summary.read_bytes() != counts:
            raise ValueError("MAPQ totals disagree with the archived window counts")
    else:
        rows = measure(args.bam_dir, sites, inputs)
        counts = summarize(rows, sites, inputs)
        with observations.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as dest:
            dest.write(encode(ROWS, rows))
        summary.write_bytes(counts)
    print(counts.decode(), end="")


if __name__ == "__main__":
    main()
