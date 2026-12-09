"""Package region-restricted discovery from public blood WGS and preserve every variant record."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re

import pysam

NAMES = {"dv": "joint.dv.vcf.gz", "hc": "joint.hc.vcf.gz", "mutect": "child.mutect.vcf.gz"}
AUTOSOMES = {"chr" + str(i) for i in range(1, 23)}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def package(source, output):
    output.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for caller, name in NAMES.items():
        h = hashlib.sha256()
        rows = 0
        samples = None
        src, dst = source / name, output / name
        with gzip.open(src, "rb") as original, pysam.BGZFile(str(dst), "wb") as out:
            for line in original:
                if line.startswith(b"##contig="):
                    hit = re.search(rb"ID=([^,>]+).*?length=(\d+)", line)
                    if hit and hit[1].decode() in AUTOSOMES:
                        out.write(b"##contig=<ID=" + hit[1] + b",length=" + hit[2] + b">\n")
                elif line.startswith((b"##fileformat=", b"##INFO=", b"##FORMAT=", b"##FILTER=")):
                    out.write(line)
                elif line.startswith(b"#CHROM"):
                    samples = line.decode().rstrip().split("\t")[9:]
                    expected = {"2189"} if caller == "mutect" else {"2189", "2209", "2188"}
                    if len(samples) != len(expected) or set(samples) != expected:
                        raise ValueError(f"Unexpected sample IDs: {name}")
                    out.write(line)
                elif not line.startswith(b"#"):
                    fields = line.split(b"\t")
                    if len(fields) != 9 + len(samples) or fields[0].decode() not in AUTOSOMES:
                        raise ValueError("Unexpected variant record")
                    rows += 1
                    h.update(line)
                    out.write(line)
        pysam.tabix_index(str(dst), preset="vcf", force=True)
        m = {
            "source_sha256": digest(src),
            "record_sha256": h.hexdigest(),
            "records": rows,
            "sha256": digest(dst),
            "tbi_sha256": digest(Path(str(dst) + ".tbi")),
            "samples": samples,
        }
        manifest[caller] = m
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    package(args.source, args.output)
