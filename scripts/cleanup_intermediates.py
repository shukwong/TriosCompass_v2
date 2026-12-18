#!/usr/bin/env python3
"""Preview or remove selected TriosCompass intermediates after a successful run.

Use a compute allocation for full comparisons on Biowulf (AGENTS.md).
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import stat
import sys
import zlib


# Only direct bgzip -c copies. Other rules also filter or sort their VCFs.
COPIES = {
    "deepvariant_pb": ".deepvariant.g.vcf",
    "gatkhc_pb": ".gatk.g.vcf",
    "gatk_genotype_gvcf_pb": ".genotype_gvcf.g.vcf",
    "svimmer": ".merged.vcf",
}
RAW_FINAL = "child.bam.generator.V2.overlap.hashcount.fastq.bam.FINAL.vcf"
BLOCK = 4 * 1024 * 1024
GIB = 1024 ** 3


def directory(path):
    """Only descend into real directories, one level at a time."""
    try:
        info = path.lstat()
    except FileNotFoundError:
        return False
    return stat.S_ISDIR(info.st_mode) and info.st_uid == os.getuid()


def snapshot(path):
    info = path.lstat()
    if (not stat.S_ISREG(info.st_mode) or info.st_uid != os.getuid()
            or info.st_nlink != 1 or info.st_size == 0):
        raise ValueError(f"Expected a nonempty, singly linked file owned by you at {path}")
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


def read_counts(path, columns):
    snapshot(path)
    counts = {}
    with path.open(newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        if next(rows, [])[:2] != columns:
            raise ValueError(f"Unexpected columns in {path}")
        for row in rows:
            if (len(row) < 2 or row[0] in ("", ".", "..") or "/" in row[0]
                    or row[0] in counts or not row[1].isdigit()):
                raise ValueError(f"Invalid or duplicate family in {path}")
            counts[row[0]] = int(row[1])
    if not counts:
        raise ValueError(f"No families in {path}")
    return counts


def check_calls(path, expected):
    """Catch truncated or stale published calls before retiring intermediates."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as handle:
        if not any(line.startswith(b"#CHROM\t") for line in handle):
            raise ValueError(f"Missing VCF column header in {path}")
        # RUFUS replaces the sample labels at publication but copies the records verbatim.
        records = hashlib.sha256()
        observed = 0
        for line in handle:
            if line.strip() and not line.startswith(b"#"):
                records.update(line)
                observed += 1
    if observed != expected:
        raise ValueError(f"Summary expects {expected} records in {path}, found {observed}")
    return records.digest()


def blockers(run, own_locks=()):
    # These are warning signs. The operator must still check the controller exit.
    metadata = run / ".snakemake"
    if metadata.is_symlink() or (metadata.exists() and not directory(metadata)):
        yield "cannot safely check Snakemake locks"
    elif metadata.exists():
        locks = metadata / "locks"
        if locks.is_symlink() or (locks.exists() and (
                not directory(locks) or any(p not in own_locks for p in locks.iterdir()))):
            yield "Snakemake locks present"
    state = run / "state.json"
    if state.exists() or state.is_symlink():
        snapshot(state)
        receipt = json.loads(state.read_text())
        status = receipt.get("state", "")
        if (status.lower() not in {"complete", "completed", "success", "succeeded"}
                or receipt.get("exit_code", 0) != 0):
            yield f"controller state is {status!r}"
    validation = run / "validation/validation.json"
    if validation.parent.is_symlink() or (validation.parent.exists() and not directory(validation.parent)):
        yield "cannot safely check validation directory"
    elif validation.exists() or validation.is_symlink():
        snapshot(validation)
        report = json.loads(validation.read_text())
        if (report.get("validation_passed") is not True
                or report.get("workflow_artifacts_complete", True) is not True):
            yield "validation did not pass"


def report_retained(out):
    # Show two potentially large categories that are never deletion targets.
    for name, suffixes in (
        ("fastp", (".R1.fastp.fastq.gz", ".R2.fastp.fastq.gz")),
        ("bam2bam", (".triocompass.addRG.redup.bam", ".triocompass.addRG.redup.HMQ.sorted.bam")),
    ):
        folder = out / name
        if not directory(folder):
            continue
        sizes = []
        for path in folder.iterdir():
            if path.name.endswith(suffixes):
                info = path.lstat()
                if stat.S_ISREG(info.st_mode) and info.st_uid == os.getuid():
                    sizes.append(info.st_size)
        if sizes:
            print(f"Keeping {len(sizes)} files under {name}/ ({sum(sizes) / GIB:.2f} GiB outside estimate)")


def vcf_copies(out, outputs=None):
    for name, suffix in COPIES.items():
        folder = out / name
        if directory(folder):
            for plain in sorted(folder.glob("*" + suffix)):
                if outputs is None or plain in outputs:
                    yield plain, (Path(str(plain) + ".gz"), Path(str(plain) + ".gz.tbi"))


def current_attempt(out, family, folder):
    """run_rufus.py logs the exact work directory before calling RUFUS."""
    logs = out / "logs" / "rufus"
    if not directory(logs.parent) or not directory(logs):
        return []
    log = logs / (family + ".log")
    snapshot(log)
    with log.open() as handle:
        for line in handle:
            if line.startswith("RUFUS work directory: "):
                attempt = Path(line.partition(": ")[2].rstrip("\r\n"))
                if (attempt.is_absolute() and attempt.parent.resolve() == folder
                        and attempt.name.startswith("attempt-")):
                    return [folder / attempt.name]
                break
    return []


def rufus_hashes(out, families, rufus_calls, outputs=None):
    rufus = out / "rufus"
    work = rufus / "work"
    if not directory(rufus) or not directory(work):
        return
    summary = rufus / "rufus_summary.tsv"
    counts = read_counts(summary, ["Family", "TotalRecords"])
    for family in sorted(families.keys() & counts.keys()):
        folder = work / family
        if not directory(folder):
            continue
        published = rufus / (family + ".rufus.vcf")
        if outputs is not None and published not in outputs:
            continue
        attempts = (sorted(folder.glob("attempt-*")) if outputs is None
                    else current_attempt(out, family, folder))
        for attempt in attempts:
            if not directory(attempt):
                continue
            manifest = attempt / "run.json"
            if not manifest.exists():
                continue
            snapshot(manifest)
            data = json.loads(manifest.read_text())
            if data.get("status") != "complete":
                continue
            raw = attempt / Path(data["raw_final_vcf"]).name
            if (data.get("family") != family or not data.get("finished_utc")
                    or Path(data["work_dir"]).resolve() != attempt
                    or Path(data["output"]).resolve() != published
                    or raw.name not in (RAW_FINAL, RAW_FINAL + ".gz")
                    or Path(data["raw_final_vcf"]).resolve() != raw
                    or data["counts"]["total_records"] != counts[family]):
                print(f"Skipping unmatched RUFUS attempt {attempt}", file=sys.stderr)
                continue
            for role in ("child", "father", "mother"):
                database = attempt / (role + ".bam.generator.Jhash")
                if database.exists():
                    rufus_calls[raw] = (published, counts[family])
                    yield database, (manifest, summary, published, raw)


def compare(plain, compressed):
    # Read through EOF to check every gzip member's CRC, including BGZF blocks.
    with plain.open("rb", buffering=BLOCK) as original, compressed.open(
            "rb", buffering=BLOCK) as packed, gzip.GzipFile(fileobj=packed) as copy:
        while True:
            block = original.read(BLOCK)
            if block != copy.read(BLOCK):
                raise ValueError(f"Decompressed content differs from {plain}")
            if not block:
                return


def check_unchanged(watched, paths=None):
    for path in (watched if paths is None else paths):
        if path.resolve() != path or snapshot(path) != watched[path]:
            raise ValueError(f"File changed during preflight at {path}")


def run(args, *, outputs=None, own_locks=()):
    if not directory(args.output):
        raise ValueError("Pass the actual TriosCompass output directory owned by you")
    out = args.output.resolve()
    if not directory(out / "dnm_vcf_summary") or not directory(out / "dnm_vcf"):
        raise ValueError("Missing DNM outputs. Pass output_dir from a completed run")
    summary = out / "dnm_vcf_summary/DNM_summary.txt"
    families = read_counts(summary, ["TrioID", "DNM_Cnt"])
    watched = {summary: snapshot(summary)}
    for family in families:
        for suffix in (".dnm.vcf.gz", ".dnm.vcf.gz.tbi"):
            path = out / "dnm_vcf" / (family + suffix)
            watched[path] = snapshot(path)

    # A configured output_dir can live outside Snakemake's working directory.
    roots = {out.parent}
    if outputs is not None:
        roots.add(Path.cwd().resolve())
    issues = [issue for root in roots for issue in blockers(root, own_locks)]
    for issue in issues:
        print(f"Deletion blocked, {issue}", file=sys.stderr)
    if args.delete and issues:
        return 1

    copies = list(vcf_copies(out, outputs))
    rufus_calls = {}
    hashes = list(rufus_hashes(out, families, rufus_calls, outputs)) if args.rufus_hashes else []
    plan = copies + hashes
    for path, retained in plan:
        for item in (path, *retained):
            if item not in watched:
                watched[item] = snapshot(item)
        print(f"{watched[path][2] / GIB:9.3f} GiB  {path.relative_to(out)}")
    total = sum(watched[path][2] for path, _ in plan)
    print(f"{len(copies)} plain VCFs, {len(hashes)} RUFUS databases, {total / GIB:.2f} GiB estimated")
    if not args.verify and not args.delete:
        report_retained(out)
        print("Preview only. No files changed or VCF contents compared.")
        return 0

    # Check the whole plan before the first unlink, even for a large cohort.
    for family, count in families.items():
        check_calls(out / "dnm_vcf" / (family + ".dnm.vcf.gz"), count)
    for raw, (published, count) in rufus_calls.items():
        if check_calls(raw, count) != check_calls(published, count):
            raise ValueError(f"RUFUS records differ from the published calls for {raw}")
    for path, (compressed, _) in copies:
        print(f"Comparing {path.relative_to(out)}", flush=True)
        compare(path, compressed)
    check_unchanged(watched)
    if args.verify:
        print("File checks passed. No files changed." + (" Deletion remains blocked." if issues else ""))
        return 0
    if any(any(blockers(root, own_locks)) for root in roots):
        raise ValueError("Run status changed during preflight")
    for path, retained in plan:
        check_unchanged(watched, (path, *retained))
        path.unlink()
        print(f"Deleted {path.relative_to(out)}")
    return 0


def after_success(workflow, output_dir):
    """Called by Snakemake's controller after scheduling has succeeded."""
    dag = workflow.persistence.dag
    if (workflow.scheduler.touch or workflow.immediate_submit or dag.notemp
            or dag.batch or dag.untilrules or dag.untilfiles or dag.omitrules
            or dag.omitfiles or len(dag.targetjobs) != 1):
        return
    target = next(iter(dag.targetjobs))
    if target.rule.name != "all" or not dag.finished(target):
        return

    # Include upstream jobs reused on resume, never other cohorts sharing a directory.
    outputs = {
        Path(path).parent.resolve() / Path(path).name
        for job in dag.jobs if job.rule.name in COPIES or job.rule.name == "run_rufus"
        for path in job.output
    }
    if not outputs:
        return
    # Snakemake 7 releases the controller's own locks *after* onsuccess returns.
    own_locks = {Path(path).absolute() for path in workflow.persistence._lockfile.values()}
    args = argparse.Namespace(output=Path(output_dir), delete=True, verify=False,
                              rufus_hashes=any(p.name.endswith(".rufus.vcf") for p in outputs))
    if run(args, outputs=outputs, own_locks=own_locks):
        print("Automatic cleanup skipped. Review the warnings before manual cleanup.", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("output", type=Path, help="TriosCompass output_dir")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--dry-run", action="store_true", help="preview only (default)")
    mode.add_argument("--verify", action="store_true", help="compare all VCFs without deleting")
    mode.add_argument("--delete", action="store_true",
                      help="confirm the workflow succeeded and is idle, verify and delete")
    parser.add_argument("--rufus-hashes", action="store_true",
                        help="include completed attempts' trio Jhash files under rufus/work")
    try:
        return run(parser.parse_args())
    except (OSError, ValueError, EOFError, zlib.error, KeyError, TypeError, AttributeError) as exc:
        print(f"Cleanup stopped. {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
