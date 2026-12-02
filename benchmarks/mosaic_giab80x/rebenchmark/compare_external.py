"""Rescore public HG002 external submissions against the GIAB v1.1 child benchmark."""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import urlparse

from score_child import BINS, SCORE_BINS, bin_vaf, contains, open_text, read_bed, write_table


BENCHMARK = Path(__file__).resolve().parents[1]
BASES = {"A", "C", "G", "T"}
# Technology/depth and HG002 sample column in the submitted VCF.
SUBMISSIONS = {
    "CMKC_DRAGEN": ("Illumina 40x", "NA24385"),
    "Cornell_TNscope_candidates": ("Illumina 300x", "HG002"),
    "Google_DeepSomatic_element_Q0": ("Element 100x", "tumor"),
    "Google_DeepSomatic_element_Q10": ("Element 100x", "tumor"),
    "Google_DeepSomatic_illumina_Q0": ("Illumina 300x", "tumor"),
    "Google_DeepSomatic_illumina_Q10": ("Illumina 300x", "tumor"),
    "Google_DeepSomatic_onso_Q0": ("Onso 35x", "tumor"),
    "Google_DeepSomatic_revio_Q0": ("Revio 130x", "tumor"),
    "Google_DeepSomatic_revio_Q10": ("Revio 130x", "tumor"),
    "Illumina_DRAGEN_mosaic": ("Illumina 300x", "HG002"),
    "ITER_DRAGEN": ("Illumina 300x", "HG002"),
    "ITER_Mutect2": ("Illumina 300x", "HG002"),
    "ITER_Strelka2_HG003_control": ("Illumina 300x", "HG002"),
    "ITER_Strelka2_HG004_control": ("Illumina 300x", "HG002"),
    "Roche_NeuSomatic_HC": ("Illumina 300x", "SAMPLE"),
    "UCLA_consensus": ("Illumina 300x", "HG002"),
}


def table(path):
    with open_text(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def allele(row):
    return row["chrom"], int(row["pos"]), row["ref"], row["alt"]


def sample_vaf(formats, values, alt, index):
    data = dict(zip(formats.split(":"), values.split(":")))
    for field in ("VAF", "AF"):
        fractions = data.get(field, ".").split(",")
        if len(fractions) >= index and fractions[index - 1] != ".":
            return float(fractions[index - 1])
    alt_depths = data.get("AD", ".").split(",")
    if len(alt_depths) > index and alt_depths[index] != "." and data.get("DP", ".") != ".":
        depth = int(data["DP"])
        if depth > 0:
            return int(alt_depths[index]) / depth
    if all(data.get(base + "U", ".") != "." for base in BASES):
        # Strelka's first count for each nucleotide is tier-1 evidence.
        counts = {base: int(data[base + "U"].split(",")[0]) for base in BASES}
        total = sum(counts.values())
        if total:
            return counts[alt] / total
    return None


def site_records(stream, depth):
    for line in stream:
        fields = line.rstrip("\n").split("\t")
        if fields[0] in depth and fields[3] in BASES:
            yield fields


def compare_file(path, sample, submission, truth, unmatched, regions, depth):
    hits, repeats = set(), set()
    counts, filters = defaultdict(Counter), Counter()
    missing = 0
    with open_text(path) as stream:
        header = next(line for line in stream if line.startswith("#CHROM")).rstrip().split("\t")
        sample_column = header.index(sample)
        # A sorted VCF can have several records at one position. Count each allele once.
        for (chrom, pos), records in groupby(site_records(stream, depth), lambda f: (f[0], int(f[1]))):
            values = {}
            for fields in records:
                record_filter = fields[6]
                filters[record_filter] += 1
                if record_filter != "PASS" and not (submission == "ITER_Mutect2" and record_filter == "."):
                    continue
                for index, alt in enumerate(fields[4].split(","), 1):
                    if alt not in BASES or alt == fields[3]:
                        continue
                    key = chrom, pos, fields[3], alt
                    if key in truth:
                        hits.add(key)
                    if key in unmatched:
                        repeats.add(key)
                    if not (contains(regions, chrom, pos) and contains(depth, chrom, pos)):
                        continue
                    value = sample_vaf(fields[8], fields[sample_column], alt, index)
                    if key in values and values[key] != value:
                        raise ValueError(f"Conflicting VAF at duplicate allele {key} in {submission}")
                    values[key] = value
            for key, value in values.items():
                if value is None:
                    missing += 1
                    continue
                band = bin_vaf(value)
                if band in SCORE_BINS:
                    for label in (band, "5-30%"):
                        counts[label]["queries"] += 1
                        counts[label]["matched"] += key in truth
    return hits, repeats, counts, filters, missing


def score(args):
    truth = {allele(r): r for r in table(BENCHMARK / "child/child_per_truth.tsv")}
    queries = {allele(r): r for r in table(BENCHMARK / "child/child_queries.tsv.gz")
               if r["tier"] == "PASS" and r["giab_region"] == r["coverage_callable"] == "1"
               and r["observed_bin"] in SCORE_BINS}
    unmatched = set(queries) - set(truth)
    if (len(truth), len(queries), len(unmatched)) != (85, 187, 108):
        raise ValueError("The packaged HG002 truth or TriosCompass child query set has changed")
    regions, depth = read_bed(args.truth_bed), read_bed(args.coverage_bed)
    overlap = {}
    for key in sorted(set(truth) | unmatched):
        row = truth[key] if key in truth else queries[key]
        overlap[key] = dict(chrom=key[0], pos=key[1], ref=key[2], alt=key[3],
                            GIAB_truth=int(key in truth),
                            known_HG002_germline_nontruth=int(key in unmatched and queries[key]["germline_allele"] == "1"),
                            reference_VAF=row["truth_vaf_orthogonal"] if key in truth else ".",
                            TriosCompass_tier=row["tier"], TriosCompass_observed_VAF=row["observed_vaf"])

    manifest = {r["submission"]: r for r in table(BENCHMARK / "external/downloads.tsv")}
    selected = sorted(set(args.submission or manifest))
    summary, recall, precision = [], [], []
    for submission in selected:
        url = manifest[submission]["source_url"]
        remote = Path(urlparse(url).path)
        path = args.vcf_dir / remote.parent.name / remote.name
        technology, sample = SUBMISSIONS[submission]
        hits, repeats, counts, filters, missing = compare_file(path, sample, submission, truth, unmatched, regions, depth)
        for key, row in overlap.items():
            row[submission] = int(key in hits or key in repeats)
        for band in ("all", *BINS):
            eligible = [key for key, row in truth.items() if band == "all" or row["bin_orthogonal"] == band]
            recall.append(dict(submission=submission, reference_VAF=band, truth=len(eligible),
                               detected=sum(key in hits for key in eligible)))
        for band in ("5-30%", *SCORE_BINS):
            n, tp = counts[band]["queries"], counts[band]["matched"]
            precision.append(dict(submission=submission, observed_VAF=band, queries=n, truth_matches=tp,
                                  unmatched=n - tp, missing_VAF_in_mask=missing))
        summary.append(dict(submission=submission, data=technology, child_column=sample,
                            record_filter="PASS or ." if submission == "ITER_Mutect2" else "PASS",
                            recovered_of_85=len(hits), matched_5to30=counts["5-30%"]["matched"],
                            calls_5to30=counts["5-30%"]["queries"], also_called_of_108_unmatched=len(repeats),
                            missing_VAF_in_mask=missing, PASS_autosomal_1bp_REF=filters["PASS"],
                            unfiltered_autosomal_1bp_REF=filters["."], source_url=url))

    args.out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out) as staging:
        for filename, rows in [("comparison.tsv", summary), ("recall_by_reference_vaf.tsv", recall),
                               ("precision_by_observed_vaf.tsv", precision), ("allele_overlap.tsv", list(overlap.values()))]:
            write_table(Path(staging) / filename, rows)
        for path in Path(staging).iterdir():
            path.replace(args.out / path.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf-dir", required=True, type=Path, help="Download root containing contributor subdirectories")
    parser.add_argument("--truth-bed", required=True, type=Path, help="GIAB HG002 GRCh38 mosaic v1.1 benchmark BED")
    parser.add_argument("--coverage-bed", type=Path, default=BENCHMARK / "callset/GIAB.callable.bed.gz")
    parser.add_argument("--out", type=Path, required=True, help="Output directory for the four comparison tables")
    parser.add_argument("--submission", choices=sorted(SUBMISSIONS), action="append",
                        help="Score only the listed submission(s); default: all deposits")
    score(parser.parse_args())
