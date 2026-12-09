"""Verify the IG interval fingerprints against the benchmark assembly and the reporter."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "workflow/scripts"))
import mosaic_report
import pysam


def check(reference=None):
    archive = json.loads((HERE.parent / "genome/followup_default/manifest.json").read_text())
    path = HERE / "ig_reference.json"
    if reference:
        expected_index = archive["inputs"]["reference_fai_sha256"]
        index_hash = hashlib.sha256(Path(str(reference) + ".fai").read_bytes()).hexdigest()
        if index_hash != expected_index:
            raise ValueError("Reference index differs from the benchmark manifest")
        status = {}
        verified = mosaic_report.verified_ig_loci(reference, status)
        intervals = []
        with pysam.FastaFile(str(reference)) as fasta:
            for contig, (name, start, end) in verified.items():
                sequence = fasta.fetch(contig, start - 1, end).upper().encode("ascii")
                intervals.append(dict(contig=contig, name=name, start=start, end=end,
                                      length=fasta.get_reference_length(contig),
                                      sha256=hashlib.sha256(sequence).hexdigest()))
        observed = dict(reference=reference.name, fai_sha256=index_hash, intervals=intervals,
                        reporter_status=status)
    else:
        observed = json.loads(path.read_text())
    if observed["fai_sha256"] != archive["inputs"]["reference_fai_sha256"]:
        raise ValueError("Unrecognized benchmark reference index")
    intervals = observed["intervals"]
    expected = mosaic_report.GRCH38_IG
    if {r["contig"] for r in intervals} != {"chr" + key for key in expected}:
        raise ValueError("Expected all three GRCh38 IG loci to verify")
    for row in intervals:
        key = row["contig"].removeprefix("chr")
        fields = ("name", "start", "end", "length", "sha256")
        if tuple(row[f] for f in fields) != expected[key]:
            raise ValueError(f"Reference fingerprint differs for {key}")
        if observed["reporter_status"][row["name"]] != {row["contig"]: "verified"}:
            raise ValueError(f"Reporter did not verify {key}")
    if reference:
        rendered = json.dumps(observed, indent=2) + "\n"
        if path.exists():
            if path.read_text() != rendered:
                raise ValueError("Live measurement differs from the deposited report")
        else:
            path.write_text(rendered)
    print("Verified all three IG interval fingerprints.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, help="Recompute on the indexed GIAB benchmark FASTA")
    check(parser.parse_args().reference)
