"""Count low-maternal-VAF rows in candidate windows and the known IGL loss."""
import argparse
from collections import Counter
import csv
import gzip
import io
from pathlib import Path

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE.parents[1] / "genome" / "followup_default" / "GIAB.evidence.tsv.gz"
SAMPLES = ("child", "father", "mother")
ALLELE_FIELDS = ["window", "chrom", "pos", "ref", "alt"] + [
    f"{sample}_{field}" for sample in SAMPLES for field in ("alt", "dp")
] + ["mother_alt_mapq", "classification", "tier"]
SUMMARY_FIELDS = ["window", "chrom", "start_1based", "end_inclusive", "bp", "nominated",
                  "selected", "selected_without_depth_floor"]


def tabular(fields, rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode()


def windows():
    with (HERE.parent / "sites.tsv").open() as src:
        sites = list(csv.DictReader(src, delimiter="\t"))
    result = {}
    for site in sites:
        if site["carrier"] == "HG004":
            chrom, pos = site["chrom"], int(site["pos"])
            result[f"{chrom}_{pos}"] = (chrom, pos - 100_000, pos + 100_000)
    result["IGL_block"] = ("chr22", 22_380_001, 22_890_000)
    return result


def calculate():
    intervals = windows()
    by_chrom = {}
    for label, (chrom, start, end) in intervals.items():
        by_chrom.setdefault(chrom, []).append((label, start, end))
    nominated, selected, no_floor = Counter(), Counter(), Counter()
    alleles = []
    with gzip.open(EVIDENCE, "rt") as src:
        header = next(src).rstrip("\n").split("\t")
        for line in src:
            chrom, position, _ = line.split("\t", 2)
            if chrom not in by_chrom:
                continue
            pos = int(position)
            labels = [name for name, start, end in by_chrom[chrom] if start <= pos <= end]
            if not labels:
                continue
            nominated.update(labels)
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            c, f, m = (int(row[s + "_alt"]) for s in SAMPLES)
            cd, fd, md = (int(row[s + "_dp"]) for s in SAMPLES)
            if (min(cd, fd, md) <= 0 or not 30 * cd <= 100 * c <= 70 * cd or
                    f > 1 or 100 * f > 5 * fd or m < 2 or 100 * m > 30 * md):
                continue
            no_floor.update(labels)
            if min(cd, fd, md) < 20:
                continue
            selected.update(labels)
            for name in labels:
                alleles.append(dict(window=name, **{key: row[key] for key in ALLELE_FIELDS[1:]}))
    summary = [dict(window=name, chrom=chrom, start_1based=start, end_inclusive=end, bp=end-start+1,
                    nominated=nominated[name], selected=selected[name],
                    selected_without_depth_floor=no_floor[name])
               for name, (chrom, start, end) in intervals.items()]
    return {"regional_counts.tsv": tabular(SUMMARY_FIELDS, summary),
            "regional_alleles.tsv": tabular(ALLELE_FIELDS, alleles)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for name, data in calculate().items():
        path = HERE / name
        if args.write:
            path.write_bytes(data)
        elif path.read_bytes() != data:
            raise ValueError(f"Regional measurement differs: {name}")
    print("Regional counts and allele records reproduced from the archived genome-wide candidate table")


if __name__ == "__main__":
    main()
