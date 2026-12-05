"""Trace focal alleles on individual reads through independent, trio-informative SNVs."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
from functools import lru_cache
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
WINDOW = 25_000
SAMPLES = ("HG002", "HG003", "HG004")
CALLERS = ("dv", "hc")
ALLELES = ("ref", "alt", "other")
PHASES = ("transmitted", "other_homolog", "conflict", "unlinked")
MARKER_FIELDS = ["chrom", "focal_pos", "marker_pos", "ref", "alt", "maternal_allele"] + [
    f"{caller}_{sample}" for caller in CALLERS for sample in SAMPLES
]
READ_FIELDS = ["dataset", "sample", "chrom", "pos", "molecule", "calls"]
SUMMARY_FIELDS = ["dataset", "sample", "chrom", "pos", "markers_in_window"] + [
    f"{allele}_{phase}" for allele in ALLELES for phase in PHASES
] + ["ref_transmitted_both_flanks", "alt_transmitted_both_flanks"]
NEAREST_FIELDS = ["dataset", "sample", "chrom", "pos", "nearest_marker", "maternal_allele"] + [
    f"{allele}_{phase}" for allele in ALLELES for phase in ("transmitted", "other_homolog", "unlinked")
]


def table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def serialize(fields, rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode()


@lru_cache(maxsize=1)
def targets():
    return {(s["chrom"], int(s["pos"])): (s["ref"], s["alt"])
            for s in table(HERE.parent / "sites.tsv")
            if s["group"] == "depth_mapq_survivor" and s["carrier"] == "HG004"}


def genotype_support(gt, ad, gq, sample):
    if gt is None or ad is None or gq is None or len(ad) != 2 or None in ad or min(ad) < 0:
        return False
    depth = sum(ad)
    if gq < 30 or depth < 20:
        return False
    if sample == "HG003":
        return gt in ((0, 0), (1, 1)) and ad[gt[0]] >= 0.95 * depth
    return gt in ((0, 1), (1, 0)) and 0.30 * depth <= ad[1] <= 0.70 * depth


def validate_marker(row):
    chrom, focal, marker = row["chrom"], int(row["focal_pos"]), int(row["marker_pos"])
    if ((chrom, focal) not in targets() or not 0 < abs(marker - focal) <= WINDOW or
            row["ref"] not in {"A", "C", "G", "T"} or row["alt"] not in {"A", "C", "G", "T"} or row["ref"] == row["alt"]):
        raise ValueError(f"Invalid marker at {chrom}:{marker}")
    for sample in SAMPLES:
        genotypes = []
        for caller in CALLERS:
            gt, ad, gq = row[f"{caller}_{sample}"].split(":")
            gt = tuple(map(int, gt.split("/")))
            if not genotype_support(gt, tuple(map(int, ad.split(","))), int(gq), sample):
                raise ValueError(f"Unsupported {caller} genotype at {chrom}:{marker}")
            genotypes.append(gt)
        if genotypes[0] != genotypes[1]:
            raise ValueError(f"Discordant genotypes at {chrom}:{marker}")
        if sample == "HG003" and row["maternal_allele"] != (row["alt"], row["ref"])[gt[0]]:
            raise ValueError(f"Incorrect parent of origin at {chrom}:{marker}")


def find_markers(dv_path, hc_path):
    import pysam

    markers = []
    with pysam.VariantFile(str(dv_path)) as dv, pysam.VariantFile(str(hc_path)) as hc:
        for chrom, focal in targets():
            per_caller = []
            for caller, vcf in zip(CALLERS, (dv, hc)):
                sample_ids = {s.split("_")[0]: s for s in vcf.header.samples}
                if set(sample_ids) != set(SAMPLES) or len(vcf.header.samples) != 3:
                    raise ValueError(f"Unexpected {caller} sample IDs: {list(vcf.header.samples)}")
                calls = {}
                seen = set()
                for rec in vcf.fetch(chrom, max(0, focal - WINDOW - 1), focal + WINDOW):
                    if rec.pos == focal:
                        continue
                    if rec.pos in seen:
                        calls.pop(rec.pos, None)
                        continue
                    seen.add(rec.pos)
                    if (set(rec.filter) - {"PASS", "."} or not rec.alts or len(rec.alts) != 1 or
                            rec.ref not in {"A", "C", "G", "T"} or rec.alts[0] not in {"A", "C", "G", "T"}):
                        continue
                    fields = {}
                    genotypes = []
                    for sample in SAMPLES:
                        data = rec.samples[sample_ids[sample]]
                        gt, ad, gq = data.get("GT"), data.get("AD"), data.get("GQ")
                        if not genotype_support(gt, ad, gq, sample):
                            break
                        gt = tuple(sorted(gt))
                        fields[f"{caller}_{sample}"] = f"{gt[0]}/{gt[1]}:{ad[0]},{ad[1]}:{gq}"
                        genotypes.append(gt)
                    else:
                        calls[rec.pos] = ((rec.ref, rec.alts[0], *genotypes), fields)
                per_caller.append(calls)
            for pos in sorted(per_caller[0].keys() & per_caller[1].keys()):
                first, second = (calls[pos] for calls in per_caller)
                alleles, fields = first
                if alleles != second[0]:
                    continue
                ref, alt, _, father, _ = alleles
                row = dict(chrom=chrom, focal_pos=focal, marker_pos=pos, ref=ref, alt=alt,
                           maternal_allele=(alt, ref)[father[0]], **fields, **second[1])
                validate_marker(row)
                markers.append(row)
    return markers


def marker_calls(read, positions):
    """Collect 1-based SNV positions on aligned query bases. Clip, skip and gap operations cast no vote."""
    ref_start, query_start = read.reference_start + 1, 0
    calls = []
    sequence, qualities = read.query_sequence, read.query_qualities
    if sequence is None or qualities is None:
        return ()
    for op, length in read.cigartuples:
        if op in (0, 7, 8):
            end = ref_start + length
            for pos in positions[bisect_left(positions, ref_start):bisect_left(positions, end)]:
                index = query_start + pos - ref_start
                if qualities[index] >= 20 and sequence[index] in "ACGT":
                    calls.append(f"{pos}:{sequence[index]}:{qualities[index]}")
            ref_start = end
            query_start += length
        elif op in (1, 4):
            query_start += length
        elif op in (2, 3):
            ref_start += length
        elif op not in (5, 6):
            raise ValueError(f"Unsupported CIGAR operation {op}")
    return tuple(calls)


def focal_reads():
    ledger = {}
    for row in table(HERE.parent / "observations.tsv.gz"):
        site = (row["chrom"], int(row["pos"]))
        if (site not in targets() or row["sample"] == "HG003" or len(row["base"]) != 1 or
                row["base"] not in "ACGT" or int(row["bq"]) < 20 or not 30 <= int(row["mapq"]) < 255):
            continue
        key = (row["dataset"], row["sample"], *site, row["molecule"])
        if key in ledger:
            raise ValueError(f"Duplicate focal observation: {key}")
        ledger[key] = row["base"]
    return ledger


def verify_input(path, expected):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise ValueError(f"Input checksum mismatch: {path}")


def collect(bam_dir, markers, ledger):
    import pysam

    positions = defaultdict(list)
    for row in markers:
        positions[row["chrom"], int(row["focal_pos"])].append(int(row["marker_pos"]))
    inputs = json.loads((HERE.parent / "manifest.json").read_text())["alignments"]
    result = []
    for dataset, sample in sorted({key[:2] for key in ledger}):
        name = f"{dataset}.{sample}"
        path = bam_dir / f"{name}.bam"
        verify_input(path, inputs[name]["slice_sha256"])
        with pysam.AlignmentFile(str(path), "rb") as bam:
            for chrom, focal in targets():
                calls_by_molecule = {}
                for read in bam.fetch(chrom, focal - 1, focal):
                    if read.flag & (4 | 256 | 512 | 1024 | 2048):
                        continue
                    mol = hashlib.sha256(read.query_name.encode()).hexdigest()[:20]
                    if (dataset, sample, chrom, focal, mol) not in ledger:
                        continue
                    calls = marker_calls(read, positions[chrom, focal])
                    if mol in calls_by_molecule and calls != calls_by_molecule[mol]:
                        raise ValueError(f"Inconsistent primary records for molecule {mol}")
                    calls_by_molecule[mol] = calls
                for mol, calls in sorted(calls_by_molecule.items()):
                    result.append(dict(dataset=dataset, sample=sample, chrom=chrom, pos=focal,
                                       molecule=mol, calls=",".join(calls) or "."))
    return result


def classify(votes):
    if not votes:
        return "unlinked"
    if len(votes) > 1:
        return "conflict"
    return next(iter(votes))


def summarize(markers, reads, focal):
    by_site = defaultdict(dict)
    for row in markers:
        validate_marker(row)
        site = (row["chrom"], int(row["focal_pos"]))
        pos = int(row["marker_pos"])
        if pos in by_site[site]:
            raise ValueError(f"Duplicate marker at {site[0]}:{pos}")
        by_site[site][pos] = row
    nearest = {site: min(rows, key=lambda pos: (abs(pos - site[1]), pos)) for site, rows in by_site.items()}
    groups = defaultdict(Counter)
    nearest_counts = defaultdict(Counter)
    seen = set()
    for row in reads:
        site = (row["chrom"], int(row["pos"]))
        group = (row["dataset"], row["sample"], *site)
        key = (*group, row["molecule"])
        if key in seen:
            raise ValueError(f"Duplicate phased molecule: {key}")
        seen.add(key)
        base = focal[key]
        ref, alt = targets()[site]
        allele = "ref" if base == ref else "alt" if base == alt else "other"
        votes, nearest_votes, used = set(), set(), set()
        upstream = downstream = False
        for call in ([] if row["calls"] == "." else row["calls"].split(",")):
            pos, base, bq = call.split(":")
            pos = int(pos)
            if pos in used or len(base) != 1 or base not in "ACGT" or not 20 <= int(bq) <= 254:
                raise ValueError(f"Invalid marker observation: {key} {call}")
            used.add(pos)
            marker = by_site[site][pos]
            if base in (marker["ref"], marker["alt"]):
                label = "transmitted" if base == marker["maternal_allele"] else "other_homolog"
                votes.add(label)
                upstream |= pos < site[1]
                downstream |= pos > site[1]
                if pos == nearest[site]:
                    nearest_votes.add(label)
        assignment = classify(votes)
        groups[group][f"{allele}_{assignment}"] += 1
        if allele in ("ref", "alt") and assignment == "transmitted" and upstream and downstream:
            groups[group][f"{allele}_transmitted_both_flanks"] += 1
        nearest_counts[group][f"{allele}_{classify(nearest_votes)}"] += 1
    if seen != set(focal):
        raise ValueError("Read ledger does not cover all high-quality focal observations")
    full, single = [], []
    for group, counts in sorted(groups.items()):
        dataset, sample, chrom, pos = group
        site = chrom, pos
        base = dict(dataset=dataset, sample=sample, chrom=chrom, pos=pos)
        full.append(dict(**base, markers_in_window=len(by_site[site]),
                         **{field: counts[field] for field in SUMMARY_FIELDS[5:]}))
        marker = by_site[site][nearest[site]]
        single.append(dict(**base, nearest_marker=nearest[site], maternal_allele=marker["maternal_allele"],
                           **{field: nearest_counts[group][field] for field in NEAREST_FIELDS[6:]}))
    return serialize(SUMMARY_FIELDS, full), serialize(NEAREST_FIELDS, single)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument("--check", action="store_true")
    actions.add_argument("--collect", action="store_true")
    parser.add_argument("--dv", type=Path)
    parser.add_argument("--hc", type=Path)
    parser.add_argument("--bam-dir", type=Path)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    markers_path = args.out / "markers.tsv"
    reads_path = args.out / "marker_reads.tsv.gz"
    summary_path = args.out / "counts.tsv"
    nearest_path = args.out / "nearest.tsv"
    focal = focal_reads()
    if args.collect:
        if not all((args.bam_dir, args.dv, args.hc)):
            parser.error("--collect requires --bam-dir, --dv and --hc")
        provenance = HERE.parents[1] / "genome" / "followup_default" / "manifest.json"
        hashes = json.loads(provenance.read_text())["inputs"]["joint_vcf_sha256"]
        verify_input(args.dv, hashes["GIAB.dv_combined.vcf.gz"])
        verify_input(args.hc, hashes["GIAB.genotype_gvcf.g.vcf.gz"])
        markers = find_markers(args.dv, args.hc)
        reads = collect(args.bam_dir, markers, focal)
        summary, nearest = summarize(markers, reads, focal)
        args.out.mkdir(parents=True, exist_ok=True)
        markers_path.write_bytes(serialize(MARKER_FIELDS, markers))
        with reads_path.open("wb") as stream, gzip.GzipFile(filename="", fileobj=stream, mode="wb", mtime=0) as zipped:
            zipped.write(serialize(READ_FIELDS, reads))
        summary_path.write_bytes(summary)
        nearest_path.write_bytes(nearest)
    else:
        markers, reads = table(markers_path), table(reads_path)
        summary, nearest = summarize(markers, reads, focal)
        if summary != summary_path.read_bytes() or nearest != nearest_path.read_bytes():
            raise ValueError("Packaged phase counts do not reconstruct")
    print(f"{len(markers)} informative markers; {len(focal)} child and maternal focal molecules verified")


if __name__ == "__main__":
    main()
