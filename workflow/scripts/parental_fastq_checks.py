"""Compare ONYX calls from raw reads with each trio member’s pedigree expectation."""
import argparse
import csv
from pathlib import Path

from trio_pedigree import read_members


def paired_reads(rows, base=None):
    """Keep mate correspondence and make lane selection independent of manifest order."""
    by_sample = {}
    for row in rows:
        sample = row["SAMPLE_ID"]
        pair = (row["R1"], row["R2"])
        if not all(isinstance(value, str) and value.strip() for value in (sample, *pair)):
            raise ValueError("The FASTQ table requires nonempty SAMPLE_ID, R1 and R2 fields")
        if base is not None:
            pair = tuple(str(base / path) for path in pair)
        by_sample.setdefault(sample, []).append(pair)
    for sample, pairs in by_sample.items():
        if len({path for pair in pairs for path in pair}) != 2 * len(pairs):
            raise ValueError(f"Repeated FASTQ file in paired reads for {sample}")
        pairs.sort()
    return by_sample


def manifest_reads(path):
    path = Path(path)
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"SAMPLE_ID", "R1", "R2"}.issubset(reader.fieldnames or []):
            raise ValueError(f"{path} requires tab-separated SAMPLE_ID, R1 and R2 columns")
        return paired_reads(reader, path.parent)


def report(peds, results, output):
    calls = {}
    columns = ["sample", "pairs", "lanes", "x_markers_hit", "y_markers_hit", "KR_hom", "KR_het", "threshold", "inferred_pattern"]
    for path in results:
        with open(path, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not set(columns).issubset(reader.fieldnames or []):
                raise ValueError(f"{path}: incomplete ONYX classification")
            rows = list(reader)
        if len(rows) != 1 or rows[0]["inferred_pattern"] not in ("XX-like", "XY-like", "INDETERMINATE"):
            raise ValueError(f"{path}: expected a single ONYX classification")
        call = rows[0]
        if call["sample"] in calls:
            raise ValueError(f"Duplicate ONYX classification for {call['sample']}")
        calls[call["sample"]] = call

    with open(output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["family", "sample", "role", "ped_sex", "expected_pattern", "expectation_source",
                         *columns[1:], "status"])
        for family, sample, role, sex in read_members(peds):
            if sample not in calls:
                raise ValueError(f"Missing ONYX classification for {family}/{sample}")
            call = calls[sample]
            role_sex = {"father": "1", "mother": "2"}.get(role)
            source = "PED" if sex != "0" else ("parent_role" if role_sex else "NA")
            expected = {"1": "XY-like", "2": "XX-like"}.get(role_sex if sex == "0" else sex, "NA")
            observed = call["inferred_pattern"]
            if role_sex and sex not in ("0", role_sex):
                status = "PARENT_PED_CONFLICT"
            elif observed == "INDETERMINATE":
                status = "PARENT_INDETERMINATE" if role_sex else "REVIEW"
            elif expected == "NA":
                status = "NO_EXPECTATION"
            elif expected == observed:
                status = "MATCH"
            else:
                status = "PARENT_MISMATCH" if role_sex else "CHILD_MISMATCH"
            writer.writerow([family, sample, role, sex, expected, source,
                             *(call[k] for k in columns[1:]), status])


def enforce(checks, output):
    marker = Path(output)
    marker.unlink(missing_ok=True)
    with open(checks, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    families = {r["family"] for r in rows}
    if not families or any({r["role"] for r in rows if r["family"] == family} !=
                           {"father", "mother", "child"} for family in families):
        raise ValueError(f"Incomplete ONYX pedigree check in {checks}")
    blocked = [f"{r['family']}/{r['sample']} ({r['role']}): {r['status']} "
               f"(expected {r['expected_pattern']}, observed {r['inferred_pattern']})"
               for r in rows if r["role"] in ("father", "mother") and r["status"] != "MATCH"]
    if blocked:
        raise ValueError("ONYX parental check blocked: " + "; ".join(blocked) + f". See {checks}")
    marker.write_text(f"ONYX matched both parental expectations in {len(families)} family/families.\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    reporting = actions.add_parser("report")
    reporting.add_argument("--ped", nargs="+", required=True)
    reporting.add_argument("--results", nargs="+", required=True)
    reporting.add_argument("--output", required=True)
    gate = actions.add_parser("gate")
    gate.add_argument("--checks", required=True)
    gate.add_argument("--output", required=True)
    args = parser.parse_args()
    try:
        if args.action == "report":
            report(args.ped, args.results, args.output)
        else:
            enforce(args.checks, args.output)
    except (ValueError, OSError, KeyError) as error:
        parser.exit(1, f"{error}\n")
