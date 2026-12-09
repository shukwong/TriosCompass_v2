"""Package complete common evidence and lossless profile-specific changes from three direct gathers."""
import argparse
import csv
from collections import Counter
from contextlib import ExitStack
import gzip
import hashlib
from itertools import zip_longest
import json
from pathlib import Path
import shutil

from run import PROFILES
from prepare import BENCH, HERE, sha

KEY = ("chrom", "pos", "ref", "alt")
DELTA = ("tier", "reason", "phase_required_roles", "phase_marker_outside_region_roles", "parent_cluster", "parent_nearby")
FAMILY_FIELDS = ("classification", "child_alt_mapq", "child_alt", "father_alt", "mother_alt",
                 "child_dp", "father_dp", "mother_dp", "father_alt_mapq", "mother_alt_mapq")
SCORE_FILES = ("child_per_truth.tsv", "child_precision_by_vaf.tsv", "child_queries.tsv.gz", "child_recall_by_vaf.tsv",
               "child_recall_published_vaf.tsv", "child_score_summary.json", "genome_wide_burdens.tsv")
SUFFIXES = ("evidence.tsv.gz", "vcf.gz", "vcf.gz.tbi", "summary.json", "callable.bed.gz", "parent_fragment_depth.tsv")


def select(values, fields):
    return [values[i] for i in fields]


def line(fields):
    return b"\t".join(fields) + b"\n"


def gz_writer(stack, path):
    return stack.enter_context(gzip.GzipFile(filename="", mode="wb", mtime=0,
                                           fileobj=stack.enter_context(path.open("wb"))))


def bed(path):
    with gzip.open(path, "rt") as f:
        for ln in f:
            chrom, a, b = ln.split()
            yield (int(chrom.removeprefix("chr")), int(a), int(b))


def callable_overlap(old, new):
    # Two sorted disjoint interval streams, BED is zero-based and right-exclusive.
    a, b = iter(bed(old)), iter(bed(new))
    left, right = next(a, None), next(b, None)
    inter = 0
    while left and right:
        if left[0] == right[0]:
            inter += max(0, min(left[2], right[2]) - max(left[1], right[1]))
        if (left[0], left[2]) <= (right[0], right[2]):
            left = next(a, None)
        else:
            right = next(b, None)
    old_bp, new_bp = (sum(r - l for _, l, r in bed(path)) for path in (old, new))
    return dict(archived_bp=old_bp, current_bp=new_bp, intersection_bp=inter,
                old_only_bp=old_bp - inter, new_only_bp=new_bp - inter)


def vcf_fingerprint(path, normalize=False, destination=None):
    header, records = hashlib.sha256(), hashlib.sha256()
    n, ref_lines = 0, 0
    with gzip.open(path, "rb") as f:
        for hdr in f:
            if hdr.startswith(b"##reference="):
                ref_lines += 1
                if normalize:
                    name = hdr.rstrip(b"\n").partition(b"=")[2].rsplit(b"/", 1)[-1]
                    hdr = b"##reference=" + name + b"\n"
            header.update(hdr)
            if destination is not None:
                destination.write(hdr)
            if hdr.startswith(b"#CHROM\t"):
                break
        else:
            raise ValueError(f"Missing VCF column header in {path}")
        if ref_lines != 1:
            raise ValueError(f"Expected one VCF reference header in {path}")
        for block in iter(lambda: f.read(1024 * 1024), b""):
            records.update(block)
            n += block.count(b"\n")
            if destination is not None:
                destination.write(block)
    return dict(header_sha256=header.hexdigest(), uncompressed_variant_records_sha256=records.hexdigest(),
                variant_records=n)


def portable_vcf(source, dest, samples, n):
    import pysam
    with pysam.BGZFile(str(dest), "wb") as out:
        expected = vcf_fingerprint(source, normalize=True, destination=out)
    if expected != vcf_fingerprint(dest) or expected["variant_records"] != n:
        raise ValueError("Portable default VCF differs from the production header or records")
    pysam.tabix_index(str(dest), preset="vcf", force=True)
    with pysam.VariantFile(str(dest)) as f:
        if list(f.header.samples) != samples or f.index is None:
            raise ValueError("Incorrect default family VCF index or sample order")
        for chrom in ("chr1", "chr15", "chr22"):
            if next(f.fetch(chrom)).chrom != chrom:
                raise ValueError(f"VCF index lookup failed on {chrom}")
    return expected


def vcf_rows(path, samples):
    with gzip.open(path, "rb") as f:
        for hdr in f:
            if hdr.startswith(b"#CHROM"):
                if hdr.rstrip(b"\n").split(b"\t")[9:] != [s.encode() for s in samples]:
                    raise ValueError(f"Unexpected sample IDs or order in {path.name}")
                break
        else:
            raise ValueError(f"Missing #CHROM in {path}")
        for raw in f:
            chrom, pos, _, ref, alt, _, filt, info, _ = raw.split(b"\t", 8)
            tags = dict(tag.split(b"=", 1) for tag in info.split(b";") if b"=" in tag)
            yield [chrom, pos, ref, alt], filt.split(b";")[0], tags[b"CLASS"], tags[b"REASON"]


def broad_parent_mapq(path):
    profile_counts = {r: Counter() for r in ("father", "mother", "all")}
    with gzip.open(path, "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            role = {"paternal_mosaic": "father", "maternal_mosaic": "mother"}.get(row["classification"])
            if row["profile"] != "default" or not role:
                continue
            child_mq, carrier_mq = row["child_alt_mapq"], row[role + "_alt_mapq"]
            if "." in (child_mq, carrier_mq):
                raise ValueError("Fresh parental PASS is missing a child or carrier ALT median")
            child, carrier = float(child_mq) >= 50, float(carrier_mq) >= 50
            for r in (role, "all"):
                profile_counts[r].update(dict(off=1, child50=child, carrier50=carrier, both50=child and carrier,
                                              fail_only_child=carrier and not child, fail_only_carrier=child and not carrier,
                                              fail_both=not child and not carrier))
    columns = list(profile_counts["all"])
    result = ["parent\t" + "\t".join(columns)]
    for r, counts in profile_counts.items():
        result.append("\t".join([r] + [str(counts[c]) for c in columns]))
    return "\n".join(result) + "\n"


def package(run_dir, out):
    inputs = json.loads((run_dir / "inputs.json").read_text())
    results = run_dir / "results"
    man = {"inputs": inputs, "profiles": {}}
    for label, opts in PROFILES.items():
        profile = results / label
        if (profile / "finished").read_text().strip() != inputs["commit"]:
            raise ValueError(f"Incomplete measured profile {label}")
        cfg = json.loads((profile / "GIAB.summary.json").read_text())
        if cfg["configuration"]["options"] != opts or cfg["n_shards"] != inputs["measurement_pieces"]:
            raise ValueError(f"Unexpected source options/shard count in {label}")
        dest = out / label
        (dest / "child").mkdir(parents=True, exist_ok=True)
        for n in SCORE_FILES:
            shutil.copyfile(profile / "child" / n, dest / "child" / n)
        man["profiles"][label] = dict(settings=opts, complete_output_sha256={s: sha(profile / ("GIAB." + s))
                                       for s in SUFFIXES}, counts=cfg["counts"], total_evidence=cfg["total_evidence"],
                                       coverage_callable_bp=cfg["coverage_callable_bp"],
                                       candidate_phase_guard=cfg["candidate_phase_guard"],
                                       normalized_depth_medians=cfg["trio_autosomal_median_depth"])
    mask = results / "default/GIAB.callable.bed.gz"
    old_mask = BENCH / "callset/GIAB.callable.bed.gz"
    mask_hashes = {}
    for p in PROFILES:
        digest = hashlib.sha256()
        with gzip.open(results / p / "GIAB.callable.bed.gz", "rb") as f:
            for chunk in iter(lambda: f.read(1024 * 1024), b""):
                digest.update(chunk)
        mask_hashes[p] = digest.hexdigest()
    if len(set(mask_hashes.values())) != 1:
        raise ValueError("Current profiles emitted different callable masks")
    man["uncompressed_mask_sha256"] = mask_hashes["default"]
    man["mask_comparison"] = callable_overlap(old_mask, mask)
    if man["mask_comparison"]["old_only_bp"] or man["mask_comparison"]["new_only_bp"]:
        shutil.copyfile(mask, out / "GIAB.callable.bed.gz")
        man["callable_file"] = "GIAB.callable.bed.gz"
    else:
        man["callable_file"] = "../../callset/GIAB.callable.bed.gz"
    shutil.copyfile(results / "default/GIAB.evidence.tsv.gz", out / "default/GIAB.evidence.tsv.gz")
    counts = {p: Counter() for p in PROFILES}
    split_boundary_roles = Counter()
    hashes = {p: hashlib.sha256() for p in PROFILES}
    with ExitStack() as stack:
        streams = [stack.enter_context(gzip.open(results / p / "GIAB.evidence.tsv.gz", "rb")) for p in PROFILES]
        headers = [s.readline() for s in streams]
        if len(set(headers)) != 1:
            raise ValueError("Evidence headers differ")
        cols = headers[0].decode().rstrip("\n").split("\t")
        key_idx = [cols.index(k) for k in KEY]
        delta_idx = [cols.index(k) for k in DELTA]
        pass_idx = [cols.index(k) for k in KEY + FAMILY_FIELDS]
        tier, cls, reason = (cols.index(k) for k in ("tier", "classification", "reason"))
        outside = cols.index("phase_marker_outside_region_roles")
        marker_pos = {r.encode(): cols.index(r + "_marker_pos") for r in ("child", "father", "mother")}
        vcfs = {p: vcf_rows(results / p / "GIAB.vcf.gz", [b["sample"] for b in inputs["bams"]])
                for p in PROFILES}
        delta_out = {p: gz_writer(stack, out / p / "delta.tsv.gz") for p in PROFILES if p != "default"}
        for outstream in delta_out.values():
            outstream.write(("\t".join(KEY + DELTA) + "\n").encode())
        passing = gz_writer(stack, out / "pass.tsv.gz")
        passing.write(("\t".join(("profile",) + KEY + FAMILY_FIELDS) + "\n").encode())
        for digest in hashes.values():
            digest.update(headers[0])
        for batch in zip_longest(*streams):
            if None in batch:
                raise ValueError("Evidence row count differs between production runs")
            default = batch[0].rstrip(b"\n").split(b"\t")
            for p, record in zip(PROFILES, batch):
                hashes[p].update(record)
                if record == batch[0]:
                    fields = default
                else:
                    fields = record.rstrip(b"\n").split(b"\t")
                    expected = list(default)
                    for i in delta_idx:
                        expected[i] = fields[i]
                    if expected != fields:
                        raise ValueError(f"Origin, order, or measurement differs across profiles: {p} {fields[:4]}")
                    delta_out[p].write(line(select(fields, key_idx + delta_idx)))
                if fields[outside] != b".":
                    core = (int(fields[key_idx[1]]) - 1) // 10_000_000
                    for role in fields[outside].split(b","):
                        if (int(fields[marker_pos[role]]) - 1) // 10_000_000 == core:
                            split_boundary_roles[p] += 1
                result = fields[cls].decode(), fields[tier].decode()
                counts[p][result] += 1
                if result[1] != "REJECT":
                    expected_vcf = select(fields, key_idx), fields[tier], fields[cls], fields[reason]
                    if next(vcfs[p], None) != expected_vcf:
                        raise ValueError(f"VCF and family evidence disagree for {p} {fields[:4]}")
                if result[1] == "PASS":
                    passing.write(line([p.encode(), *select(fields, pass_idx)]))
        if any(next(vcf, None) is not None for vcf in vcfs.values()):
            raise ValueError("A family VCF contains unexpected trailing records")
    for p in PROFILES:
        expected = {(x["classification"], x["tier"]): x["count"] for x in man["profiles"][p]["counts"]}
        if counts[p] != expected:
            raise ValueError(f"Evidence and family summary disagree for {p}")
        man["profiles"][p]["uncompressed_evidence_sha256"] = hashes[p].hexdigest()
        man["profiles"][p]["extra_piece_boundary_marker_roles"] = split_boundary_roles[p]
        man["profiles"][p]["verified_vcf_records"] = sum(n for (_, t), n in counts[p].items() if t != "REJECT")
    default_vcf = results / "default/GIAB.vcf.gz"
    man["portable_default_vcf"] = portable_vcf(default_vcf, out / "default/GIAB.vcf.gz",
                                               [b["sample"] for b in inputs["bams"]],
                                               man["profiles"]["default"]["verified_vcf_records"])
    man["packaged_sha256"] = {str(f.relative_to(out)): sha(f)
                              for p in PROFILES for f in sorted((out / p).rglob("*")) if f.is_file()}
    man["packaged_sha256"]["pass.tsv.gz"] = sha(out / "pass.tsv.gz")
    (out / "broad_parent_mapq.tsv").write_text(broad_parent_mapq(out / "pass.tsv.gz"))
    man["packaged_sha256"]["broad_parent_mapq.tsv"] = sha(out / "broad_parent_mapq.tsv")
    mask_source = mask if man["callable_file"] == "GIAB.callable.bed.gz" else old_mask
    man["packaged_sha256"][man["callable_file"]] = sha(mask_source)
    from compare_archive import compare
    compare(out / "default/GIAB.evidence.tsv.gz", out)
    for n in ("pass_changes.tsv.gz", "archive_comparison.json"):
        man["packaged_sha256"][n] = sha(out / n)
    (out / "manifest.json").write_text(json.dumps(man, indent=2) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True, type=Path)
    ap.add_argument("--output", type=Path, default=HERE)
    args = ap.parse_args()
    package(args.run, args.output)
