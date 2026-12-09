"""Score child fragment-count and MAPQ subsets of the measured whole-genome default PASS calls."""
import argparse
import csv
import gzip
import io
from pathlib import Path

HERE = Path(__file__).resolve().parent
KEY = ("chrom", "pos", "ref", "alt")


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as src:
        yield from csv.DictReader(src, delimiter="\t")


def allele(row):
    return tuple(row[k] for k in KEY)


def compute():
    child = HERE / "default/child"
    queries = {allele(row): row for row in read(child / "child_queries.tsv.gz") if row["tier"] == "PASS"}
    truth = {allele(row) for row in read(child / "child_per_truth.tsv")}
    profiles = {name: set() for name in ("default", "child50", "child50_min5", "child50_min5_zero_parent")}
    direct = {name: set() for name in ("z5", "z5_both50")}
    for row in read(HERE / "pass.tsv.gz"):
        if row["classification"] != "child_mosaic":
            continue
        key = allele(row)
        profile = row["profile"]
        if profile != "default":
            direct[profile].add(key)
            continue
        if key in profiles["default"] or key not in queries:
            raise ValueError(f"Duplicate or unscored default PASS allele {key}")
        query = queries[key]
        if int(row["child_alt"]) != int(query["child_alt"]) or (key in truth) != (query["truth_allele"] == "1"):
            raise ValueError(f"Allele counts or truth labels disagree at {key}")
        profiles["default"].add(key)
        if row["child_alt_mapq"] in ("", ".") or float(row["child_alt_mapq"]) < 50:
            continue
        profiles["child50"].add(key)
        if int(row["child_alt"]) >= 5:
            profiles["child50_min5"].add(key)
            if int(row["father_alt"]) == 0 and int(row["mother_alt"]) == 0:
                profiles["child50_min5_zero_parent"].add(key)
    if profiles["default"] != queries.keys():
        raise ValueError("The independently scored and measured default child PASS inventories differ")
    if direct["z5"] != profiles["default"] or direct["z5_both50"] != profiles["child50"]:
        raise ValueError("The projected child MAPQ filter differs from direct genome-wide classifications")

    bands = ("5-<10%", "10-<20%", "20-30%")
    scored = {key for key, row in queries.items()
              if row["giab_region"] == row["coverage_callable"] == "1" and row["observed_bin"] in bands}
    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(("profile", "autosomal_child_pass", "truth_pass", "all_truth", "observed_vaf",
                     "scored_tp", "scored_fp", "precision"))
    for profile, calls in profiles.items():
        scored_calls = calls & scored
        for band in ("5-30%", *bands):
            eligible = scored_calls if band == "5-30%" else {
                key for key in scored_calls if queries[key]["observed_bin"] == band
            }
            tp = len(eligible & truth)
            writer.writerow((profile, len(calls), len(calls & truth), len(truth), band, tp,
                             len(eligible) - tp, f"{tp / len(eligible):.6f}" if eligible else "."))
    return out.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate the deposited comparison")
    args = parser.parse_args()
    result = compute()
    path = HERE / "count_profiles.tsv"
    if args.write:
        path.write_text(result)
    elif result != path.read_text():
        raise SystemExit("Current-genome child count profile results differ")
    else:
        print("Verified whole-genome child count and MAPQ subsets and scored VAF bins.")
