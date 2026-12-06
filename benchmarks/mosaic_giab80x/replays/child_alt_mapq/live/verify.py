"""Verify the paired family VCFs and reconstruct tables without BAMs, Git history or pysam."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path

from spikes import CLASS, HERE, KEY, REPLAYS, SOURCES, key, mq, read, summarize, tsv

TRUTH = REPLAYS.parent / "child/child_per_truth.tsv"
BASE = REPLAYS / "genome/followup_default"
PRIOR_TRUTH = REPLAYS / "candidate_marker_audit/child_truth/evidence.tsv.gz"
LABELS = ("child_off", "child_child50", "parent_off", "parent_child50")
CODES = {"mosaic_snv.py": "2d5b173b857afe9fd6fe8897659639361124b141134449e58795c93ae68c125a",
         "mosaic_report.py": "01f2ca7e942a56c6dea82170221f579952023cd3a63fd3d4dae2b09ae2dc19eb"}
MANIFEST_SHA = "7a6df8776325b5fb99251d29cae6be45474e66b91f45d6876afbd20487694bfc"
REASON = "child_alt_mapq_below_minimum"


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for data in iter(lambda: f.read(1 << 20), b""):
            digest.update(data)
    return digest.hexdigest()


def lookup(rows):
    result = {key(r): r for r in rows}
    if len(result) != len(rows):
        raise ValueError("Duplicate exact allele")
    return result


def vcf(path):
    rows = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                if line.split()[9:] != ["HG002_NA24385_son", "HG003_NA24149_father", "HG004_NA24143_mother"]:
                    raise ValueError("Unexpected pedigree order")
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, filters, info, form, child, *_ = line.rstrip().split("\t")
            fields = dict(pair.split("=", 1) if "=" in pair else (pair, True) for pair in info.split(";"))
            sample = dict(zip(form.split(":"), child.split(":")))
            site = (chrom, pos, ref, alt)
            if site in rows:
                raise ValueError(f"Duplicate VCF record {site}")
            rows[site] = (filters.split(";")[0], fields, sample)
    return rows


def family(label):
    rows = lookup(read(HERE / (label + ".evidence.tsv.gz")))
    records = vcf(HERE / (label + ".vcf.gz"))
    if records.keys() != {k for k, r in rows.items() if r["tier"] != "REJECT"}:
        raise ValueError(f"VCF allele list differs from gathered evidence for {label}")
    for site, (tier, info, sample) in records.items():
        r = rows[site]
        if (tier, info["CLASS"], info["REASON"]) != tuple(r[k] for k in ("tier", "classification", "reason")):
            raise ValueError(f"VCF and TSV disagree at {site}")
        amq = mq(r, "child")
        annotatable = r["classification"] in CLASS or r["classification"] == "child_mosaic"
        if ((sample.get("AMQ", ".") == ".") != (amq is None)
                or (amq is not None and float(sample["AMQ"]) != amq)):
            raise ValueError(f"Child VCF FORMAT/AMQ differs at {site}")
        for flag, expected in (("CHILD_LOW_ALT_MAPQ", annotatable and amq is not None and amq < 50),
                               ("CHILD_ALT_MAPQ_UNAVAILABLE", annotatable and amq is None)):
            if (flag in info) != expected or (r[flag.lower()] == "1") != expected:
                raise ValueError(f"VCF or TSV flag {flag} differs at {site}")
    summary = json.loads((HERE / (label + ".summary.json")).read_text())
    actual = Counter((r["tier"], r["classification"]) for r in rows.values())
    reported = {(r["tier"], r["classification"]): r["count"] for r in summary["counts"]}
    reasons = Counter(reason for r in rows.values() for reason in r["reason"].split(",")
                      if reason in (REASON, "child_alt_mapq_unavailable"))
    if actual != reported or summary["child_context_review_reasons"] != reasons:
        raise ValueError(f"Family summary differs from gathered evidence for {label}")
    return rows


def coverage(sites, windows):
    expected = {(c, i) for c, p, _, _ in sites for i in range(int(p) - 150, int(p) + 151)}
    cores = {}
    for line in (REPLAYS.parent / "rebenchmark/shards.tsv").read_text().splitlines():
        name, interval = line.split()
        c, bounds = interval.split(":")
        cores[name] = (c, *map(int, bounds.split("-")))
    covered = set()
    for region, name in windows:
        c, bounds = region.split(":")
        a, b = map(int, bounds.split("-"))
        owner, lo, hi = cores[name]
        positions = {(c, i) for i in range(a, b + 1)}
        if c != owner or not lo <= a <= b <= hi or covered.intersection(positions):
            raise ValueError(f"Incorrect or duplicate window ownership: {region}")
        covered.update(positions)
    if covered != expected:
        raise ValueError("Measured windows differ from the complete target neighborhoods")


def paired(regions):
    parents = {k: r for k, r in lookup(read(SOURCES / "genome_z5.tsv.gz")).items()
               if r["classification"] in CLASS and r["tier"] == "PASS"}
    truth = lookup(read(TRUTH))
    prior = lookup(read(PRIOR_TRUTH))
    scored = {k: r for k, r in lookup(read(BASE / "child/child_queries.tsv.gz")).items()
              if r["tier"] == "PASS" and (r["assessment"] == "known_mosaic" or r["assessment"].endswith("_FP"))}
    if (len(parents), len(truth), len(scored), len(truth.keys() & scored.keys())) != (16, 85, 187, 79):
        raise ValueError("Unexpected target design")
    summary = []
    truth_bins = Counter()
    score_bins = Counter()
    for kind, sites in (("child", truth.keys() | scored.keys()), ("parent", parents.keys())):
        coverage(sites, regions[kind])
        off, on = (family(f"{kind}_{floor}") for floor in ("off", "child50"))
        if off.keys() != on.keys() or not sites <= off.keys():
            raise ValueError("Paired runs differ in nominations or lack a target")
        for k, row in on.items():
            before = off[k]
            fields = [c for c in row if c.startswith(("child_", "father_", "mother_"))]
            if any(row[c] != before[c] for c in fields + ["sources", "classification"]):
                raise ValueError(f"ALT MAPQ gate changed evidence/origin at {k}")
        for k in sorted(sites, key=lambda k: (int(k[0][3:]), int(k[1]), k[2:])):
            before, after = off[k], on[k]
            amq = mq(before, "child")
            old = (prior.get(k) if k in truth else parents.get(k)) or {}
            if old:
                for c in ("tier", "reason", "classification", "sources", "child_alt", "child_dp", "child_alt_mapq"):
                    if old[c] != before[c]:
                        raise ValueError(f"Current baseline differs from guarded evidence at {k} ({c})")
            if k in scored and any(before[c] != scored[k][c] for c in ("child_alt", "child_dp")):
                raise ValueError(f"Current fragments differ from historic query at {k}")
            applicable = before["classification"] in CLASS or before["classification"] == "child_mosaic"
            low = applicable and amq is not None and amq < 50
            if low:
                if after["tier"] != "REVIEW" or REASON not in after["reason"].split(","):
                    raise ValueError(f"Missing low-MAPQ review for {k}")
            elif (before["tier"], before["reason"]) != (after["tier"], after["reason"]):
                raise ValueError(f"Unexpected tier or reason change at {k}")
            label = "truth" if k in truth else scored[k]["assessment"] if k in scored else CLASS[before["classification"]]
            summary.append(dict(**dict(zip(KEY, k)), category=label, historical_scored_pass=int(k in scored),
                                classification=before["classification"], child_alt=before["child_alt"],
                                child_dp=before["child_dp"], child_alt_mapq=before["child_alt_mapq"],
                                off_tier=before["tier"], off_reason=before["reason"],
                                child50_tier=after["tier"], child50_reason=after["reason"]))
            for floor, r in (("off", before), ("child50", after)):
                if k in truth:
                    truth_bins[truth[k]["bin_orthogonal"], floor, r["tier"]] += 1
                if k in scored:
                    score_bins[scored[k]["observed_bin"], floor, label == "truth", r["tier"]] += 1
    bt, bs = [], []
    band_order = ["<5%", "5-<10%", "10-<20%", "20-30%"]
    for band, floor in sorted({k[:2] for k in truth_bins}, key=lambda x: (band_order.index(x[0]), x[1])):
        p, r = (truth_bins[band, floor, t] for t in ("PASS", "REVIEW"))
        bt.append(dict(orthogonal_vaf=band, floor=floor, truth=p + r, child_pass=p, child_review=r))
    for band, floor in sorted({k[:2] for k in score_bins}, key=lambda x: (float(x[0].split("-")[0]), x[1])):
        tp, fp = (score_bins[band, floor, truth_status, "PASS"] for truth_status in (True, False))
        n = sum(v for k, v in score_bins.items() if k[:2] == (band, floor))
        bs.append(dict(observed_vaf=band, floor=floor, historical_scored_pass=n, current_tp_pass=tp,
                       current_fp_pass=fp, current_review_or_reject=n - tp - fp))
    return {"paired_targets.tsv": tsv(summary), "paired_truth_by_vaf.tsv": tsv(bt), "paired_scored_by_vaf.tsv": tsv(bs)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate tables after a read-backed run")
    parser.add_argument("--source-dir", type=Path, help="Also verify an exported copy of the measured production code")
    args = parser.parse_args()
    path = HERE / "manifest.json"
    m = json.loads(path.read_text())
    if m["code_sha256"] != CODES or sha(path) != MANIFEST_SHA:
        raise ValueError("Frozen source or measurement provenance differs")
    if args.source_dir and any(sha(args.source_dir / n) != h for n, h in CODES.items()):
        raise ValueError("Supplied code differs from the measured caller or reporter")
    for n, h in m["packaged_input_sha256"].items():
        if sha(REPLAYS.parent / n) != h:
            raise ValueError(f"Packaged measurement input differs: {n}")
    frozen = json.loads((SOURCES / "manifest.json").read_text())["output_sha256"]
    for n, h in frozen.items():
        if sha(SOURCES / n) != h:
            raise ValueError(f"Archived guarded evidence differs: {n}")
    outputs = {l + ext for l in LABELS for ext in (".evidence.tsv.gz", ".vcf.gz", ".vcf.gz.tbi", ".summary.json")}
    if set(m["output_sha256"]) != outputs or any(sha(HERE / n) != h for n, h in m["output_sha256"].items()):
        raise ValueError("Incomplete or modified raw measurement output")
    regions = m["region_cores"]
    if set(m["used_mutect_sha256"]) != {n + ".vcf.gz" for windows in regions.values() for _, n in windows}:
        raise ValueError("Core digests and selected windows differ")
    for name, data in {**paired(regions), **summarize()}.items():
        if args.write:
            (HERE / name).write_text(data)
        elif (HERE / name).read_text() != data:
            raise ValueError(f"Changed derived table: {name}")
    print("Verified paired family VCFs for 193 child and 16 parental targets, and all 480 designed transmissions.")


if __name__ == "__main__":
    main()
