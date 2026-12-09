"""Check the two child-MAPQ spike-in runs against archived fragment evidence and VAF-specific expectations."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
RECEIPT_SHA = "a863ae4dd2eb1a5e84e6110e33abd3e89f4f3df08b588f446b40379ea3d0a36a"
CALLER_SHA = "2d5b173b857afe9fd6fe8897659639361124b141134449e58795c93ae68c125a"
sys.path.insert(0, str(HERE.parent / "live"))
from spikes import CLASS, KEY, SOURCES, gated, key, read


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def calls_hash(rows):
    # Hash the actual nominated alleles, origins and tiers in the caller's output order.
    fields = (*KEY, "classification", "tier")
    return hashlib.sha256("".join("\t".join(r[k] for k in fields) + "\n" for r in rows).encode()).hexdigest()


def verify(results, *, write=False):
    receipt = HERE / "verified.json"
    if not write and sha(receipt) != RECEIPT_SHA:
        raise ValueError("Direct-run receipt checksum differs")
    published = {} if write else json.loads(receipt.read_text())
    reference = json.loads((SOURCES / "manifest.json").read_text())
    by_vaf = read(HERE.parent / "live/spikes_by_vaf.tsv")
    historical_manifest = SOURCES.parents[1] / "marker_gq_support/regions_default/manifest.json"
    scorer_sha = json.loads(historical_manifest.read_text())["scorer_sha256"]
    data = {}
    for profile, table_profile in (("default", "broad"), ("z5", "z5")):
        baseline = SOURCES / f"regions_{profile}.tsv.gz"
        if sha(baseline) != reference["output_sha256"][baseline.name]:
            raise ValueError(f"Unexpected archived evidence for {profile}")
        expected = read(baseline)
        for row in expected:
            if row["tier"] == "PASS" and row["classification"] in (*CLASS, "child_mosaic"):
                row["tier"] = gated(row, "child50")
        expected_vaf = [(r["parent"], r["target_vaf"], r["n"], r["correct_pass"], r["correct_review"])
                        for r in by_vaf if r["profile"] == table_profile and r["floors"] == "child50"]
        expected_summary = dict(alleles=len(expected), correct_pass=sum(int(r[3]) for r in expected_vaf),
                                calls_sha256=calls_hash(expected), classifier_sha256=CALLER_SHA,
                                scorer_sha256=scorer_sha)
        if results is None:
            if any(published[profile].get(k) != v for k, v in expected_summary.items()):
                raise ValueError(f"Archived classifications, counts or source provenance differs for {profile}")
            for kind in ("by_target_vaf", "by_observed_vaf"):
                if sha(HERE / f"{profile}_{kind}.tsv") != published[profile][kind + "_sha256"]:
                    raise ValueError(f"Packaged VAF table differs for {profile} {kind}")
            continue
        out = results / profile
        manifest = json.loads((out / "manifest.json").read_text())
        inputs = dict(reference["regional_input_sha256"])
        overrides = []
        if profile == "z5":
            inputs["parent_qc_depth.tsv"] = reference["replay_input_sha256"]["parent_qc"]
            overrides.extend(["--min-parent-balance-z", "5", "--max-parent-depth-ratio", "1.5",
                              "--parent-depth-table", "parent_qc_depth.tsv"])
        overrides.extend(["--min-child-alt-mapq", "50"])
        if (manifest["profile"] != profile or manifest["classifier_overrides"] != overrides
                or manifest["classifier_sha256"] != CALLER_SHA or manifest["scorer_sha256"] != scorer_sha
                or manifest["input_sha256"] != inputs
                or manifest["reference_sha256"] != reference["replay_input_sha256"]["reference"]
                or manifest["reference_fai_sha256"] != reference["replay_input_sha256"]["reference_fai"]):
            raise ValueError(f"Unexpected inputs or caller settings for {profile}")
        for name, checksum in manifest["result_sha256"].items():
            if sha(out / name) != checksum:
                raise ValueError(f"Result checksum mismatch for {profile}/{name}")
        actual = read(out / "evidence.tsv.gz")
        variable = {"reason", "phase_required_roles", "phase_marker_outside_region_roles"}
        if len(actual) != len(expected) or len({key(r) for r in actual}) != len(actual):
            raise ValueError(f"Candidate inventory differs in {profile}")
        for observed, prior in zip(actual, expected):
            if observed.keys() != prior.keys() or any(observed[k] != prior[k] for k in prior.keys() - variable):
                raise ValueError(f"Unexpected measurement, origin or tier at {profile} {key(prior)}")
        direct_vaf = [(r["source_parent"], r["target_vaf"], r["n"], r["correct_pass"], r["correct_review"])
                      for r in read(out / "by_target_vaf.tsv")]
        if sorted(direct_vaf) != sorted(expected_vaf) or len(direct_vaf) != 10:
            raise ValueError(f"Parent or target-VAF score differs for {profile}")
        data[profile] = dict(alleles=len(actual), correct_pass=sum(int(r[3]) for r in direct_vaf),
                             calls_sha256=calls_hash(actual), classifier_sha256=manifest["classifier_sha256"],
                             scorer_sha256=manifest["scorer_sha256"], evidence_sha256=sha(out / "evidence.tsv.gz"))
        for kind in ("by_target_vaf", "by_observed_vaf"):
            raw = out / (kind + ".tsv")
            packaged = HERE / f"{profile}_{kind}.tsv"
            if write:
                packaged.write_bytes(raw.read_bytes())
            if sha(raw) != sha(packaged):
                raise ValueError(f"Direct VAF table differs for {profile} {kind}")
            data[profile][kind + "_sha256"] = sha(packaged)
    if write:
        receipt.write_text(json.dumps(data, indent=2) + "\n")
    elif results is not None and published != data:
        raise ValueError("Direct run differs from the deposited result")
    print("Both spike-in profiles match the recorded per-allele origins and tiers.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, help="Directory containing direct default/ and z5/ run outputs")
    parser.add_argument("--write", action="store_true", help="Record matched direct results")
    args = parser.parse_args()
    if args.write and args.results is None:
        parser.error("--write requires --results")
    verify(args.results, write=args.write)
