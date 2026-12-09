"""Verify direct CEPH 1463 calls and score the published child and transmitted labels."""
import argparse
from collections import Counter
import csv
import gzip
from statistics import median
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "mosaic_giab80x/replays/coverage_gates"))
from score import caller, people, table

ROLES = ("child", "father", "mother")
ORIGINS = {"child": "child_mosaic", "father": "paternal_mosaic", "mother": "maternal_mosaic"}
KEY = ("chrom", "pos", "ref", "alt")
SITES = (
    "targets.tsv",
    "fragment_counts.tsv",
    "depth.tsv",
    "autosomes.tsv",
    "broad.tsv.gz",
    "frozen.tsv.gz",
)
SOURCE_SHA = "2d5b173b857afe9fd6fe8897659639361124b141134449e58795c93ae68c125a"


def read(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def profile_calls(evidence, options):
    output = []
    for original in evidence:
        r = dict(original)
        trio = people(r)
        label, tier, why = caller.classify(trio, **options)
        required = caller.phase_required_roles(trio, label, tier, **options)
        r.update(
            classification=label, tier=tier, reason=why, phase_required_roles=",".join(required) or "."
        )
        output.append(r)
    return list(caller.guard_candidate_phase(output))


def key(r):
    return tuple(r[k] for k in KEY)


def vaf_bin(v):
    if v < 0.05:
        return "<5%"
    if v < 0.1:
        return "5-<10%"
    if v < 0.2:
        return "10-<20%"
    if v <= 0.3:
        return "20-30%"
    return ">30%"


def verify_public_inputs(meta):
    manifests = json.loads((HERE / "discovery/manifest.json").read_text())
    expected = {"dv": "joint.dv.vcf.gz", "hc": "joint.hc.vcf.gz", "mutect": "child.mutect.vcf.gz"}
    if set(manifests) != set(expected) or set(meta["regional_vcf_sha256"]) != set(expected):
        raise ValueError("Unexpected discovery sources")
    for name, filename in expected.items():
        m = manifests[name]
        digest = hashlib.sha256()
        records = 0
        path = HERE / "discovery" / filename
        if (
            hashlib.sha256(path.read_bytes()).hexdigest() != m["sha256"]
            or hashlib.sha256(Path(str(path) + ".tbi").read_bytes()).hexdigest() != m["tbi_sha256"]
            or meta["regional_vcf_sha256"][name] not in (m["source_sha256"], m["sha256"])
        ):
            raise ValueError(f"Discovery input checksum differs: {filename}")
        with gzip.open(path, "rb") as f:
            for line in f:
                if line.startswith(b"#CHROM"):
                    ids = line.decode().rstrip().split("\t")[9:]
                    public = {"2189"} if name == "mutect" else {"2189", "2209", "2188"}
                    if ids != m["samples"] or set(ids) != public or len(ids) != len(public):
                        raise ValueError(f"Unexpected public sample columns: {filename}")
                elif not line.startswith(b"#"):
                    records += 1
                    digest.update(line)
        if records != m["records"] or digest.hexdigest() != m["record_sha256"]:
            raise ValueError(f"Changed public genotypes or nominations: {filename}")
    source = json.loads((HERE / "public_alignments.json").read_text())
    for role, bam in meta["alignments"].items():
        public = source[role]
        if (
            not public["url"].endswith("/" + bam["name"])
            or public["verified_index_sha256"] != bam["index_sha256"]
        ):
            raise ValueError(f"Incorrect alignment identity for {role}")


def score(directory):
    meta = json.loads((directory / "manifest.json").read_text())
    if meta["caller_sha256"] != SOURCE_SHA or set(meta["output_sha256"]) != set(SITES):
        raise ValueError("Unexpected production classifier or incomplete source files")
    verify_public_inputs(meta)
    for name in SITES:
        if hashlib.sha256((directory / name).read_bytes()).hexdigest() != meta["output_sha256"][name]:
            raise ValueError(f"Changed measured source: {name}")
    labels = read(directory / "targets.tsv")
    evidence = read(directory / "broad.tsv.gz")
    frozen = read(directory / "frozen.tsv.gz")
    fragments = {r["source_row"]: r for r in read(directory / "fragment_counts.tsv")}
    mapped = [r for r in labels if r["mapping"] == "mapped"]
    if len({key(r) for r in mapped}) != len(mapped) or {r["source_row"] for r in mapped} != set(fragments):
        raise ValueError("Unexpected target inventory")
    if len(evidence) != len(frozen) or len(evidence) != len(set(key(r) for r in evidence)):
        raise ValueError("Unexpected neighborhood nominee inventory")
    depth = caller.sample_depth_medians(directory / "depth.tsv", ("2189", "2209", "2188"))
    chromosomes = read(directory / "autosomes.tsv")
    for name, reference in zip(("2189", "2209", "2188"), depth):
        depths = [r for r in chromosomes if r["sample"] == name]
        if len(depths) != 22 or {r["chrom"] for r in depths} != {str(n) for n in range(1, 23)}:
            raise ValueError("Incomplete chromosome depth calibration")
        if float(format(median(float(r["mean_depth"]) for r in depths), ".8g")) != reference:
            raise ValueError("Autosomal median differs from the measured chromosome depths")
    z = {"min_parent_balance_z": 5}
    cap = {"max_parent_depths": tuple(1.5 * m for m in depth[1:])}
    mq = {"min_child_alt_mapq": 50, "min_parent_alt_mapq": 50}
    options = {
        "broad": {},
        "mapq50": mq,
        "z5": z,
        "cap": cap,
        "z5_cap": dict(z, **cap),
        "frozen": dict(z, **cap, **mq),
    }
    profiles = {}
    for profile, opts in options.items():
        reclassified = profile_calls(evidence, opts)
        if profile in ("broad", "frozen"):
            measured = evidence if profile == "broad" else frozen
            for old, new in zip(measured, reclassified):
                fields = (*KEY, "classification", "tier", "reason", "phase_required_roles")
                if any(old[c] != new[c] for c in fields):
                    raise ValueError(f"Classifier differs from direct {profile} measurement: {key(old)}")
        profiles[profile] = {key(r): r for r in reclassified}
    decisions = []
    scores = []
    bins = Counter()
    for profile, lookup in profiles.items():
        counts = Counter()
        for r in mapped:
            role, kind = r["role"], r["origin"]
            expected = ORIGINS[role]
            focal = lookup.get(key(r))
            measured = fragments[r["source_row"]]
            cls, tier, why = (
                (focal["classification"], focal["tier"], focal["reason"])
                if focal
                else (".", ".", "not_nominated")
            )
            if focal and any(
                str(float(focal[c])) != str(float(measured[c]))
                for c in measured
                if c != "source_row" and measured[c] != "."
            ):
                raise ValueError(f"Independent counts differ for {key(r)}")
            hit = cls == expected
            mosaic_pass = cls in ORIGINS.values() and tier == "PASS"
            for group in ((role, kind), ("all", kind)):
                counts[group, "total"] += 1
                counts[group, "nominated"] += int(focal is not None)
                counts[group, "origin_pass"] += int(hit and tier == "PASS")
                counts[group, "origin_review"] += int(hit and tier == "REVIEW")
                counts[group, "any_mosaic_pass"] += int(mosaic_pass)
            if kind == "postzygotic":
                band = vaf_bin(float(r["hifi_ab"]))
                for metric, inc in dict(
                    total=1,
                    nominated=focal is not None,
                    origin_pass=hit and tier == "PASS",
                    origin_review=hit and tier == "REVIEW",
                ).items():
                    bins[profile, role, band, metric] += int(inc)
            if profile in ("broad", "frozen"):
                decisions.append(
                    dict(
                        source_row=r["source_row"],
                        role=role,
                        published_origin=kind,
                        **{k: r[k] for k in KEY},
                        hifi_ab=r["hifi_ab"],
                        **{k: v for k, v in measured.items() if k != "source_row"},
                        profile=profile,
                        sources=focal["sources"] if focal else ".",
                        classification=cls,
                        tier=tier,
                        reason=why,
                    )
                )
        for role in (*ROLES, "all"):
            for kind in ("postzygotic", "germline"):
                g = (role, kind)
                scores.append(
                    dict(
                        profile=profile,
                        role=role,
                        origin=kind,
                        **{
                            m: counts[g, m]
                            for m in (
                                "total",
                                "nominated",
                                "origin_pass",
                                "origin_review",
                                "any_mosaic_pass",
                            )
                        },
                    )
                )
    strata = []
    for profile in ("broad", "frozen"):
        for role in ROLES:
            for band in ("<5%", "5-<10%", "10-<20%", "20-30%", ">30%"):
                strata.append(
                    dict(
                        profile=profile,
                        role=role,
                        hifi_ab_bin=band,
                        **{
                            m: bins[profile, role, band, m]
                            for m in ("total", "nominated", "origin_pass", "origin_review")
                        },
                    )
                )
    return {
        n: table(rows)
        for n, rows in [("per_site.tsv", decisions), ("profiles.tsv", scores), ("by_vaf.tsv", strata)]
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path, default=HERE)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    for name, data in score(args.directory).items():
        dest = args.directory / name
        if args.write:
            dest.write_text(data)
        elif dest.read_text() != data:
            raise ValueError(f"Changed scored benchmark: {name}")
    print("Verified paired public trio measurements, origins, mapped labels and HiFi-VAF strata.")
