#!/usr/bin/env python3
"""Status hook for the optional asynchronous Grid Engine profile (single jobs)."""

from pathlib import Path
import re
import subprocess
import sys
import time


# Snakemake 7 polls jobs serially. Let it schedule the next poll instead of
# sleeping in this process while the accounting log catches up.
ACCOUNTING_GRACE_SECONDS = 600
ACCOUNTING_FIELDS = {"jobnumber", "job_number", "pe_taskid", "failed", "exit_status"}


def accounting_status(text, jobid):
    """Check the last matching master record in the append-only qacct log."""
    for block in reversed(re.split(r"(?m)^[ \t]*={3,}[ \t]*$", text)):
        if not block.strip():
            continue
        fields = {}
        for line in block.splitlines():
            parts = line.split(None, 1)
            if not parts or parts[0] not in ACCOUNTING_FIELDS:
                continue
            key = parts[0]
            if key in fields:
                # Missing record boundary. Never combine two attempts.
                return None
            fields[key] = parts[1].strip() if len(parts) == 2 else ""

        number = fields.get("jobnumber", fields.get("job_number"))
        if number is not None and number != str(jobid):
            continue
        if fields.get("pe_taskid", "NONE") not in {"NONE", "undefined"}:
            continue

        # A scheduler failure may include a diagnostic after the numeric code
        # and can leave the script's exit status at zero or unset.
        failed = re.fullmatch(r"([0-9]+)(?:\s*:.*)?", fields.get("failed", ""))
        # Migration (24) and rescheduling (25) signal another attempt.
        # Ignore that attempt's exit status while the next record is pending.
        if failed and int(failed[1]) in (24, 25):
            return None
        exited = re.fullmatch(r"([0-9]+)", fields.get("exit_status", ""))
        if any(code and int(code[1]) != 0 for code in (failed, exited)):
            return "failed"
        if failed and exited:
            return "success"
        # The newest attempt may still be flushing. An older success is stale.
        return None
    return None


def query(*args):
    return subprocess.check_output(args, timeout=30).decode(errors="replace")


def job_status(jobid, marker=None):
    if marker is None:
        marker = Path(".snakemake") / f"sge-accounting-{jobid}.pending"
    try:
        listing = query("qstat", "-s", "prs")
    except (OSError, subprocess.SubprocessError) as exc:
        # A failed query is not evidence that the worker has terminated.
        print(f"Cannot query qstat for job {jobid}: {exc}", file=sys.stderr)
        return "running"

    for row in listing.splitlines():
        columns = row.split()
        if columns and columns[0] == str(jobid):
            marker.unlink(missing_ok=True)
            return "failed" if len(columns) >= 5 and "E" in columns[4] else "running"

    try:
        status = accounting_status(query("qacct", "-j", str(jobid)), jobid)
    except (OSError, subprocess.SubprocessError):
        status = None
    if status is not None:
        marker.unlink(missing_ok=True)
        return status

    # One timestamp per delayed job, in Snakemake's existing working directory.
    # Repeated polls must not restart the grace period.
    try:
        marker.touch(exist_ok=False)
    except FileExistsError:
        if time.time() - marker.stat().st_mtime >= ACCOUNTING_GRACE_SECONDS:
            marker.unlink()
            print(f"No terminal qacct record for job {jobid} after "
                  f"{ACCOUNTING_GRACE_SECONDS}s", file=sys.stderr)
            return "failed"
    except OSError as exc:
        print(f"Cannot track accounting delay for job {jobid}: {exc}", file=sys.stderr)
        return "failed"
    return "running"


if __name__ == "__main__":
    print(job_status(int(sys.argv[1])))
