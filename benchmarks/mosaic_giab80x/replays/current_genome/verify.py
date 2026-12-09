"""Restore full tuned evidence from sparse tables, then verify genome-wide burden, PASS alleles and run provenance."""
import argparse
import csv
from collections import Counter
from contextlib import ExitStack
import gzip
import hashlib
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from pack import BENCH, DELTA, FAMILY_FIELDS, HERE, KEY, PROFILES, broad_parent_mapq, callable_overlap, line, select, sha, vcf_fingerprint
from prepare import COMMIT, SOURCES

MANIFEST_SHA = "f00112234b93bb3b7890d3429e36a5ac38b0860dfc2be35ebec5f3be8ae7002e"


def check_parent_shortlists():
    prior = HERE.parent / "child_alt_mapq/live/parent_z5.tsv"
    profiles = {"z5": "off", "z5_both50": "both50"}
    with prior.open() as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    expected = {p: {tuple(r[k] for k in KEY) + (r["parent"],) for r in records if r[gate] == "PASS"}
                for p, gate in profiles.items()}
    observed = {p: set() for p in profiles}
    classes = {"paternal_mosaic": "father", "maternal_mosaic": "mother"}
    with gzip.open(HERE / "pass.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["profile"] in profiles and r["classification"] in classes:
                observed[r["profile"]].add(tuple(r[k] for k in KEY) + (classes[r["classification"]],))
    if observed != expected:
        raise ValueError("Full-genome parental shortlist alleles or transmitting parents differ from the prior projection")


def check_streams(restore, output):
    manifest = HERE / "manifest.json"
    if sha(manifest) != MANIFEST_SHA:
        raise ValueError("Genome replay manifest differs from the published measurement")
    m = json.loads(manifest.read_text())
    inputs = m["inputs"]
    if (inputs["commit"] != COMMIT or inputs["sources"] != {k: v[1] for k, v in SOURCES.items()} or
            inputs["runner_sha256"] != sha(HERE / "run.py") or inputs["profiles"] != PROFILES or
            (inputs["cores"], inputs["measurement_pieces"]) != (300, 414)):
        raise ValueError("Unexpected executed sources, profile settings, or coverage")
    for path, digest in m["packaged_sha256"].items():
        if sha(HERE / path) != digest:
            raise ValueError(f"Changed genome result {path}")
    if callable_overlap(BENCH / "callset/GIAB.callable.bed.gz", HERE / m["callable_file"]) != m["mask_comparison"]:
        raise ValueError("Fresh and archived callable-mask intervals disagree with the deposited comparison")
    if vcf_fingerprint(HERE / "default/GIAB.vcf.gz") != m["portable_default_vcf"]:
        raise ValueError("Published default VCF differs from the measured header or variant records")
    pass_hash = hashlib.sha256()
    hashes = {p: hashlib.sha256() for p in PROFILES}
    counts = {p: Counter() for p in PROFILES}
    with ExitStack() as stack:
        base = stack.enter_context(gzip.open(HERE / "default/GIAB.evidence.tsv.gz", "rb"))
        deltas = {p: stack.enter_context(gzip.open(HERE / p / "delta.tsv.gz", "rb")) for p in PROFILES if p != "default"}
        restored = None
        if restore:
            restored = stack.enter_context(gzip.open(output, "xb"))
        hdr = next(base)
        for digest in hashes.values():
            digest.update(hdr)
        if restored:
            restored.write(hdr)
        columns = hdr.decode().rstrip("\n").split("\t")
        ti, ci = columns.index("tier"), columns.index("classification")
        dk = [columns.index(k) for k in DELTA]
        pi = [columns.index(k) for k in KEY + FAMILY_FIELDS]
        for d in deltas.values():
            if next(d).decode().rstrip("\n").split("\t") != list(KEY + DELTA):
                raise ValueError("Unexpected delta table header")
        next_row = {p: next(d, b"").rstrip(b"\n").split(b"\t") for p, d in deltas.items()}
        pass_hash.update(("\t".join(("profile",) + KEY + FAMILY_FIELDS) + "\n").encode())
        for raw in base:
            current = raw.rstrip(b"\n").split(b"\t")
            for p in PROFILES:
                d = next_row.get(p, ())
                fields, record = current, raw
                if d[:4] == current[:4]:
                    fields = list(current)
                    if len(d) != len(KEY) + len(DELTA):
                        raise ValueError(f"Incomplete profile delta for {p}: {d[:4]}")
                    for i, v in zip(dk, d[4:]):
                        fields[i] = v
                    record = line(fields)
                    next_row[p] = next(deltas[p], b"").rstrip(b"\n").split(b"\t")
                if p == restore:
                    restored.write(record)
                hashes[p].update(record)
                counts[p][fields[ci].decode(), fields[ti].decode()] += 1
                if fields[ti] == b"PASS":
                    pass_hash.update(line([p.encode(), *select(fields, pi)]))
        if any(row != [b""] for row in next_row.values()):
            raise ValueError("Profile deltas extend beyond the base evidence")
    for p, recap in m["profiles"].items():
        expected = {(r["classification"], r["tier"]): r["count"] for r in recap["counts"]}
        if counts[p] != expected or hashes[p].hexdigest() != recap["uncompressed_evidence_sha256"]:
            raise ValueError(f"Reconstructed family evidence differs from direct genome run: {p}")
        score = json.loads((HERE / p / "child/child_score_summary.json").read_text())
        if (score["genome_wide_rows"] != sum(counts[p].values()) or
                score["genome_wide_child_calls"]["PASS"] != counts[p]["child_mosaic", "PASS"] or
                score["coverage_callable_bp"] != m["mask_comparison"]["current_bp"]):
            raise ValueError(f"Child scorer denominator or burden differs in {p}")
    with gzip.open(HERE / "pass.tsv.gz", "rb") as f:
        if hashlib.sha256(f.read()).digest() != pass_hash.digest():
            raise ValueError("PASS inventory mismatch")
    check_parent_shortlists()
    if (HERE / "broad_parent_mapq.tsv").read_text() != broad_parent_mapq(HERE / "pass.tsv.gz"):
        raise ValueError("Fresh broad parental MAPQ counts differ")


def verify(restore=None, output=None):
    if restore is None:
        check_streams(None, None)
    else:
        if output.exists():
            raise FileExistsError(f"Choose a new output path: {output}")
        with TemporaryDirectory(dir=output.parent) as tmp:
            staged = Path(tmp) / output.name
            check_streams(restore, staged)
            os.link(staged, output)
    print("Verified complete alleles, tiers, reasons and fragment evidence for the three full-genome family reports.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--restore", choices=PROFILES, help="Also write the selected complete evidence table")
    ap.add_argument("--output", type=Path, help="New .tsv.gz path")
    args = ap.parse_args()
    if bool(args.restore) != bool(args.output):
        ap.error("Supply --restore and --output together")
    verify(args.restore, args.output)
