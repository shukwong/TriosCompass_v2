"""Verify the reported 80× child and transmitted-parent results using the deposited sites."""
import csv
import gzip
from collections import Counter
from itertools import zip_longest
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def allele(row):
    return row["chrom"], int(row["pos"]), row["ref"], row["alt"]


def check(label, observed, expected):
    if observed != expected:
        raise ValueError(f"{label}: observed {observed}, expected {expected}")


def vaf_bin(alt, dp):
    # Integer comparisons keep exact 5%, 10%, 20% and 30% boundaries reproducible.
    for percent, label in [(5, "<5%"), (10, "5-<10%"), (20, "10-<20%")]:
        if 100 * alt < percent * dp:
            return label
    return "20-30%" if 100 * alt <= 30 * dp else ">30%"


def child_vcf_queries(path):
    """Read child calls in order, retaining exact alleles, tiers and counts."""
    child_column = None
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "#CHROM":
                child_column = fields.index("HG002_NA24385_son", 9)
                continue
            if child_column is None:
                raise ValueError(f"Missing VCF column header in {path}")
            if "CLASS=child_mosaic" not in fields[7].split(";"):
                continue
            site = (fields[0], int(fields[1]), fields[3], fields[4])
            filters = fields[6].split(";")
            if filters == ["PASS"]:
                tier = "PASS"
            elif "REVIEW" in filters and "PASS" not in filters:
                tier = "REVIEW"
            else:
                raise ValueError(f"Unexpected child VCF filters at {site}: {filters}")
            sample = dict(zip(fields[8].split(":"), fields[child_column].split(":")))
            _, alt = sample["AD"].split(",")
            yield site, tier, int(sample["DP"]), int(alt)


def verify_child():
    child = ROOT / "child"
    truth = {}
    bins = Counter()
    calls = Counter()
    for r in rows(child / "child_per_truth.tsv"):
        site = allele(r)
        if site in truth:
            raise ValueError(f"Duplicate child truth allele {site}")
        truth[site] = (r["classification"], r["tier"])
        band = vaf_bin(int(r["orthogonal_alt"]), int(r["orthogonal_depth"]))
        for label in (band, "ALL"):
            bins[label, "truth"] += 1
            if r["classification"] == "child_mosaic":
                bins[label, r["tier"]] += 1
    for r in rows(child / "child_recall_by_vaf.tsv"):
        if r["scope"] == "all_truth":
            k = r["vaf_bin"]
            check(f"child recall {k}", (bins[k, "truth"], bins[k, "PASS"], bins[k, "PASS"] + bins[k, "REVIEW"]),
                  (int(r["n_truth"]), int(r["child_pass"]), int(r["child_pass_or_review"])))
    seen_truth = {}
    total = 0
    vcf_calls = child_vcf_queries(ROOT / "callset" / "GIAB.vcf.gz")
    for r, call in zip_longest(rows(child / "child_queries.tsv.gz"), vcf_calls):
        if r is None or call is None:
            raise ValueError("Child query table and child VCF records differ in length")
        site = allele(r)
        check(f"child VCF allele, tier and fragment counts at {site}", call,
              (site, r["tier"], int(r["child_dp"]), int(r["child_alt"])))
        total += 1
        is_truth = site in truth
        check(f"truth annotation {site}", bool(int(r["truth_allele"])), is_truth)
        if is_truth:
            if site in seen_truth:
                raise ValueError(f"Duplicate child truth query {site}")
            seen_truth[site] = ("child_mosaic", r["tier"])
        if r["giab_region"] != "1" or r["coverage_callable"] != "1":
            continue
        band = vaf_bin(int(r["child_alt"]), int(r["child_dp"]))
        if band in ("<5%", ">30%"):
            continue
        for k in (band, "5-30%"):
            calls[k, r["tier"], "all"] += 1
            calls[k, r["tier"], "truth"] += is_truth
    check("genome-wide child calls reconciled with the VCF", total, 57038)
    check("classified truth queries", seen_truth, {k:v for k,v in truth.items() if v[0] == "child_mosaic" and v[1] in ("PASS", "REVIEW")})
    for r in rows(child / "child_precision_by_vaf.tsv"):
        if r["scope"] != "GIAB_BED_and_callable":
            continue
        k = r["observed_vaf_bin"]
        tiers = ("PASS",) if r["tier"] == "PASS" else ("PASS", "REVIEW")
        check(f"child precision {k} {r['tier']}",
              (sum(calls[k,t,"truth"] for t in tiers), sum(calls[k,t,"all"] for t in tiers)),
              (int(r["truth_match"]), int(r["queries"])))
    check("child PASS / truth and matches / scored queries",
          (bins["ALL","PASS"], bins["ALL","truth"], calls["5-30%","PASS","truth"], calls["5-30%","PASS","all"]),
          (79, 85, 79, 187))
    print(f"Matched {total:,} child queries with the VCF. Child PASS recall 79/85, "
          "precision 79/187 in the 5–30% observed VAF range.")


def verify_parents():
    parent = ROOT / "parental"
    groups = Counter()
    controls = Counter()
    seen = set()
    positives = passed = reviewed = wrong = control_pass = 0
    labels = {"mother": "maternal_mosaic", "father": "paternal_mosaic"}
    for r in rows(parent / "per_site.tsv"):
        site = allele(r)
        if site in seen:
            raise ValueError(f"Duplicate spike allele {site}")
        seen.add(site)
        source, tier, cls = r["source_parent"], r["tier"], r["classification"]
        if r["scenario"] == f"transmitted_{source}":
            positives += 1
            group = source, float(r["target_vaf"])
            groups[group, "total"] += 1
            if cls == labels[source]:
                groups[group, tier] += 1
                passed += tier == "PASS"
                reviewed += tier == "REVIEW"
            elif cls in labels.values() and tier in ("PASS", "REVIEW"):
                wrong += 1
        else:
            controls[r["scenario"], cls, tier] += 1
            control_pass += cls in labels.values() and tier == "PASS"
    for r in rows(parent / "by_target_vaf.tsv"):
        k = r["source_parent"], float(r["target_vaf"])
        check(f"parental {k}", (groups[k,"total"], groups[k,"PASS"], groups[k,"REVIEW"]),
              (int(r["n"]), int(r["correct_pass"]), int(r["correct_review"])))
    expected_controls = {(r["scenario"], r["classification"], r["tier"]): int(r["n"]) for r in rows(parent/"controls.tsv")}
    check("control groups", dict(controls), expected_controls)
    check("spike and control outcomes", (positives, passed, passed + reviewed, wrong, sum(controls.values()), control_pass),
          (480, 279, 412, 0, 120, 0))
    print("Correct transmitting parent: 279/480 PASS, 412/480 PASS or REVIEW; 0/120 parental PASS on controls.")


if __name__ == "__main__":
    verify_child()
    verify_parents()
