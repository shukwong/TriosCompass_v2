"""Build blinded, contiguous-region 80x spike-ins from actual HG002 family fragments."""
import argparse
import bisect
import csv
import hashlib
import json
import random
from collections import Counter, defaultdict
from pathlib import Path

import pysam


ROLES = ("child", "father", "mother")
SAMPLES = dict(zip(ROLES, ("HG002_NA24385_son", "HG003_NA24149_father", "HG004_NA24143_mother")))
# Unselected background and all scoring sites come from these medium-size blocks.
BLOCKS = [
    ("chr1", 35000000, 35750000),
    ("chr2", 35000000, 35750000),
    ("chr3", 66000000, 66750000),
    ("chr5", 65000000, 65750000),
    ("chr7", 45000000, 45750000),
    ("chr10", 85000000, 85750000),
    ("chr14", 65000000, 65750000),
    ("chr20", 35000000, 35750000),
]
PADDING = 1000
SEED = 921476


def draw(key):
    return int.from_bytes(hashlib.blake2b(key.encode(), digest_size=8).digest(), "big") / (2**64)


def usable_gt(sample, is_het):
    ad = sample.get("AD")
    gt = sample.get("GT") or ()
    if len(gt) != 2 or sorted(x if x is not None else -1 for x in gt) != ([0, 1] if is_het else [0, 0]):
        return False
    if not ad or len(ad) != 2 or min(x if x is not None else -1 for x in ad) < 0:
        return False
    dp = sum(ad)
    if not (40 <= dp <= 150 and (sample.get("GQ") or 0) >= 30):
        return False
    af = ad[1] / dp
    return 0.38 <= af <= 0.62 if is_het else ad[1] == 0


def source_candidates(source_vcf, samples):
    candidates = []
    with pysam.VariantFile(str(source_vcf)) as vcf:
        for chrom, start, stop in BLOCKS:
            for r in vcf.fetch(chrom, start + 1000, stop - 1000):
                if (
                    len(r.ref) != 1
                    or not r.alts
                    or len(r.alts) != 1
                    or r.alts[0] not in "ACGT"
                    or len(r.alts[0]) != 1
                ):
                    continue
                if not usable_gt(r.samples[samples["child"]], True):
                    continue
                for role, other in (("mother", "father"), ("father", "mother")):
                    source = r.samples[samples[role]]
                    if usable_gt(source, True) and usable_gt(r.samples[samples[other]], False):
                        candidates.append(
                            (
                                chrom,
                                r.start,
                                r.ref,
                                r.alts[0],
                                role,
                                source["AD"][1] / sum(source["AD"]),
                                r.samples[samples["child"]]["AD"][1]
                                / sum(r.samples[samples["child"]]["AD"]),
                            )
                        )
    return candidates


def assign(source_vcf, samples):
    candidates = source_candidates(source_vcf, samples)
    rng = random.Random(SEED)
    rng.shuffle(candidates)
    design = {}
    for role in ("mother", "father"):
        scenarios = [
            (f"transmitted_{role}", p) for p in (0.02, 0.05, 0.10, 0.20, 0.35) for _ in range(48)
        ]
        for typ, probability in (
            ("ordinary_inherited", 0.5),
            ("constitutional_child", 0.0),
            ("single_parent_error", 0.0),
            ("trace_parent_signal", 0.01),
            ("child_only_mosaic", 0.15),
        ):
            scenarios.extend([(typ, probability)] * 12)
        rng.shuffle(scenarios)
        design[role] = scenarios
    occupied = defaultdict(list)
    table = []
    for chrom, start, ref, original, role, pfrac, cfrac in candidates:
        if not design[role]:
            continue
        positions = occupied[chrom]
        idx = bisect.bisect_left(positions, start)
        if any(abs(start - x) < 800 for x in positions[max(0, idx - 1) : idx + 1]):
            continue
        scenario, target = design[role].pop()
        bisect.insort(positions, start)
        alt = (
            original
            if scenario == "ordinary_inherited"
            else rng.choice(sorted(set("ACGT") - {ref, original}))
        )
        table.append(
            dict(
                chrom=chrom,
                pos=start + 1,
                ref=ref,
                original=original,
                alt=alt,
                source_parent=role,
                scenario=scenario,
                target_vaf=target,
                source_parent_af=pfrac,
                source_child_af=cfrac,
            )
        )
    if any(design.values()):
        raise RuntimeError(
            f"insufficient parent-informative sites: { {x:len(v) for x,v in design.items()} }"
        )
    return sorted(
        table, key=lambda r: (next(i for i, b in enumerate(BLOCKS) if b[0] == r["chrom"]), r["pos"])
    )


def template(read):
    return (read.get_tag("RG") if read.has_tag("RG") else "") + "/" + read.query_name


def one_template(bam, site):
    observations = defaultdict(set)
    pos = site["pos"] - 1
    for read in bam.fetch(site["chrom"], pos, pos + 1):
        if (
            read.flag & 3844
            or read.mapping_quality < 30
            or read.query_qualities is None
            or not read.query_sequence
        ):
            continue
        for q, r in read.get_aligned_pairs(matches_only=True):
            if r == pos and read.query_qualities[q] >= 20:
                observations[template(read)].add(read.query_sequence[q])
    eligible = [t for t, bases in observations.items() if bases == {site["original"]}]
    if not eligible:
        raise ValueError(f"No ALT template at {site['chrom']}:{pos+1}")
    return min(eligible, key=lambda t: draw(f"{SEED}|one|{pos}|{t}"))


def replace_base(site, role, name, single):
    category = site["scenario"]
    if category == "ordinary_inherited":
        return site["original"]
    if role == "child":
        keep = site["target_vaf"] / site["source_child_af"] if category == "child_only_mosaic" else 1
    elif role == site["source_parent"]:
        if category == "single_parent_error":
            return site["alt"] if name == single else site["ref"]
        keep = (
            site["target_vaf"] / site["source_parent_af"]
            if category.startswith("transmitted_") or category == "trace_parent_signal"
            else 0
        )
    else:
        return site["original"]
    u = draw(f"{SEED}|{site['chrom']}|{site['pos']}|{role}|{name}")
    return site["alt"] if u < keep else site["ref"]


def run(args):
    out = args.output_dir
    samples = {role: getattr(args, role + "_id") for role in ROLES}
    bams = {role: getattr(args, role + "_bam") for role in ROLES}
    if len(set(samples.values())) != len(ROLES):
        raise ValueError("The trio sample IDs must be distinct")
    for role, path in bams.items():
        with pysam.AlignmentFile(str(path), "rb", require_index=True) as bam:
            ids = {rg.get("SM") for rg in bam.header.to_dict().get("RG", [])}
            if ids != {samples[role]}:
                raise ValueError(f"{role} BAM read-group samples {ids} do not match {samples[role]}")
    rows = assign(args.source_vcf, samples)
    out.mkdir(parents=True, exist_ok=False)
    with (out / "truth.tsv").open("w") as f:
        w = csv.DictWriter(f, delimiter="\t", lineterminator="\n", fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    with (out / "blocks.bed").open("w") as f:
        for chrom, start, stop in BLOCKS:
            f.write(f"{chrom}\t{start}\t{stop}\n")
    stats = {}
    for role in ROLES:
        counts = Counter()
        with pysam.AlignmentFile(str(bams[role]), "rb") as src, pysam.AlignmentFile(
            str(out / (role + ".uncal.bam")), "wb", template=src
        ) as dst:
            singles = {
                (s["chrom"], s["pos"]): one_template(src, s)
                for s in rows
                if s["scenario"] == "single_parent_error" and role == s["source_parent"]
            }
            for chrom, start, stop in BLOCKS:
                sites = {
                    s["pos"] - 1: s
                    for s in rows
                    if s["chrom"] == chrom
                    and (role in ("child", s["source_parent"]))
                    and s["scenario"] != "ordinary_inherited"
                }
                positions = sorted(sites)
                for r in src.fetch(chrom, start - PADDING, stop + PADDING):
                    counts["records"] += 1
                    begin = bisect.bisect_left(positions, r.reference_start)
                    if (
                        r.query_sequence
                        and r.reference_end is not None
                        and begin < len(positions)
                        and positions[begin] < r.reference_end
                    ):
                        seq = list(r.query_sequence or "")
                        modified = False
                        for q, p in r.get_aligned_pairs(matches_only=True):
                            if p in sites and seq[q] == sites[p]["original"]:
                                s = sites[p]
                                replacement = replace_base(
                                    s, role, template(r), singles.get((chrom, s["pos"]))
                                )
                                if seq[q] != replacement:
                                    seq[q] = replacement
                                    modified = True
                        if modified:
                            quality = r.query_qualities
                            r.query_sequence = "".join(seq)
                            r.query_qualities = quality
                            for tag in ("NM", "MD", "UQ", "AS", "XS"):
                                if r.has_tag(tag):
                                    r.set_tag(tag, None)
                            counts["modified_records"] += 1
                    dst.write(r)
        stats[role] = dict(counts)
    (out / "generation.json").write_text(
        json.dumps(
            dict(
                seed=SEED,
                blocks=BLOCKS,
                sites=len(rows),
                fragment_key="RG/qname",
                samples=samples,
                stats=stats,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source-vcf",
        required=True,
        type=Path,
        help="Indexed, joint DeepVariant/GLnexus VCF of the original trio",
    )
    parser.add_argument("--output-dir", required=True, type=Path, help="New run directory")
    for role in ROLES:
        parser.add_argument("--" + role + "-bam", required=True, type=Path)
        parser.add_argument("--" + role + "-id", default=SAMPLES[role])
    run(parser.parse_args())
