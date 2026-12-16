#!/usr/bin/env python3
"""Translate Snakemake 7 job properties to Grid Engine qsub arguments.

See https://gc.hgc.jp/uge/uge-def-slot/ and https://gc.hgc.jp/uge/queue/.
On Biowulf see AGENTS.md and use only the offline tests.
"""

import argparse
import os
import re
import shlex
import subprocess

from snakemake import io
from snakemake.utils import read_job_properties

OPTION_MAPPING = {
    "binding": ("binding",),
    "cwd"    : ("cwd",),
    "e"      : ("e", "error"),
    "hard"   : ("hard",),
    "j"      : ("j", "join"),
    "m"      : ("m", "mail_options"),
    "M"      : ("M", "email"),
    "notify" : ("notify",),
    "now"    : ("now",),
    "N"      : ("N", "name"),
    "o"      : ("o", "output"),
    "P"      : ("P", "project"),
    "p"      : ("p", "priority"),
    "pe"     : ("pe", "parallel_environment"),
    "pty"    : ("pty",),
    "q"      : ("q", "queue"),
    "R"      : ("R", "reservation"),
    "r"      : ("r", "rerun"),
    "soft"   : ("soft",),
    "S"      : ("S", "shell"),
    "v"      : ("v", "variable"),
    "V"      : ("V", "export_env")
}

RESOURCE_MAPPING = {
    # default queue resources
    "qname"            : ("qname",),
    "hostname"         : ("hostname",),
    # "notify" -- conflicts with OPTION_MAPPING
    "calendar"         : ("calendar",),
    "min_cpu_interval" : ("min_cpu_interval",),
    "tmpdir"           : ("tmpdir",),
    "seq_no"           : ("seq_no",),
    "s_rt"             : ("s_rt", "soft_runtime", "soft_walltime"),
    "h_rt"             : ("h_rt", "time", "walltime"),
    "s_cpu"            : ("s_cpu", "soft_cpu"),
    "h_cpu"            : ("h_cpu", "cpu"),
    "s_data"           : ("s_data", "soft_data"),
    "h_data"           : ("h_data", "data"),
    "s_stack"          : ("s_stack", "soft_stack"),
    "h_stack"          : ("h_stack", "stack"),           
    "s_core"           : ("s_core", "soft_core"),
    "h_core"           : ("h_core", "core"),
    "s_rss"            : ("s_rss", "soft_resident_set_size"),
    "h_rss"            : ("h_rss", "resident_set_size"),
    # default host resources
    "slots"            : ("slots",),
    "s_vmem"           : ("s_vmem", "soft_memory", "soft_virtual_memory"),
    "h_vmem"           : ("h_vmem", "mem", "memory", "virtual_memory"),
    "s_fsize"          : ("s_fsize", "soft_file_size"),
    "h_fsize"          : ("h_fsize", "file_size"),
}

# Snakemake estimates total working space. h_fsize limits each file, which
# could truncate a decompressed VCF. Only set it on an explicit request.
IGNORED_RESOURCES = {"mem_mib", "disk_mb", "disk_mib", "tmpdir"}
GPU_MODELS = ("a100", "h100", "l4")
# Preserve tools and container settings without copying the controller's
# scheduler IDs, TMPDIR or GPU visibility into another job.
EXPORT_NAMES = (
    "PATH", "LD_LIBRARY_PATH", "CONDA_EXE", "CONDA_PREFIX",
    "APPTAINER_BINDPATH", "SINGULARITY_BINDPATH",
    "APPTAINER_CACHEDIR", "SINGULARITY_CACHEDIR",
)


def positive(value, name):
    if not re.fullmatch(r"[0-9]+", str(value)) or int(value) < 1:
        raise ValueError(f"{name} must be a positive integer, got {value!r}")
    return int(value)


def aliases(builtins, custom):
    lookup = {key: name for name, keys in builtins.items() for key in keys}
    for name, keys in custom.items():
        lookup[name] = name
        for key in keys if isinstance(keys, list) else [keys]:
            lookup[key] = name
    return lookup


def merge_settings(source, options, resources, option_names, resource_names, memory_divisor):
    """Apply one layer of settings, giving native SGE overrides priority."""
    source = dict(source)
    if "mem_mb" in source:
        total = positive(source.pop("mem_mb"), "mem_mb")
        # SHIROKANE charges s_vmem per slot. An explicit s_vmem is already per slot.
        source.setdefault("s_vmem", (total + memory_divisor - 1) // memory_divisor)
    if "runtime" in source:
        runtime = source.pop("runtime")
        if "h_rt" not in source:
            hours, minutes = divmod(positive(runtime, "runtime in minutes"), 60)
            source["h_rt"] = f"{hours:02d}:{minutes:02d}:00"
    for key, value in source.items():
        if key in IGNORED_RESOURCES:
            continue
        if key in resource_names:
            name = resource_names[key]
            if name in ("s_vmem", "h_vmem", "s_fsize", "h_fsize") and str(value).isdigit():
                value = f"{value}M"
            resources[name] = value
        elif key in option_names:
            options[option_names[key]] = value
        else:
            raise ValueError(f"Unknown SGE option or resource: {key}")


def shirokane_requests(resources, slots, site):
    """Apply HGC's documented shared-queue limits to the final request."""
    match = re.fullmatch(r"([0-9]+):([0-5][0-9]):([0-5][0-9])", str(resources["h_rt"]))
    if not match:
        raise ValueError("h_rt must use HH:MM:SS")
    h, m, s = map(int, match.groups())
    seconds = positive(h * 3600 + m * 60 + s, "h_rt")
    size = re.fullmatch(r"([0-9]+(?:\.[0-9]+)?)([kKmMgGtT])", str(resources["s_vmem"]))
    if not size or float(size[1]) <= 0:
        raise ValueError("s_vmem must be a positive per-slot size, e.g. 4000M or 4G")
    unit = size[2]
    multiplier = (1024 if unit.isupper() else 1000) ** ("kmgt".index(unit.lower()) + 1)
    total_bytes = float(size[1]) * multiplier * slots
    gpu = resources.pop("gpu", 0)
    if gpu != 0:
        model = os.environ.get("SHIROKANE_GPU", site.get("gpu_model"))
        if model not in GPU_MODELS:
            raise ValueError("GPU rule requires SHIROKANE_GPU or gpu_model set to a100, h100 or l4")
        resources[model] = positive(gpu, "gpu")
        limit_days = 4
    elif total_bytes > 768 * 1024**3:
        resources["lmem"] = ""
        limit_days = 14
    elif seconds > 48 * 3600:
        resources["ljob"] = ""
        limit_days = 62
    else:
        limit_days = 2
    if seconds > limit_days * 86400:
        raise ValueError(f"Requested wall time exceeds the selected queue's {limit_days}-day limit")


def command(properties, config, jobscript, sync):
    slots = positive(properties.get("threads", 1), "threads")
    rule = properties["groupid"] if properties["type"] == "group" else properties["rule"]
    site = config.get("__shirokane__")
    resource_names = aliases(RESOURCE_MAPPING, config.get("__resources__", {}))
    option_names = aliases(OPTION_MAPPING, config.get("__options__", {}))
    options = {"cwd": ""}
    if site is None:
        options["V"] = ""
    else:
        exported = [key for key in EXPORT_NAMES if os.environ.get(key)]
        if exported:
            options["v"] = ",".join(exported)
    resources = {}
    memory_divisor = slots if site is not None else 1
    for source, allowed in (
        (config["__default__"], option_names),
        (properties.get("resources", {}), {}),  # rules cannot inject qsub options
        (config.get(rule, {}), option_names),
        (properties.get("cluster", {}), option_names),
    ):
        merge_settings(source, options, resources, allowed, resource_names, memory_divisor)
    if site is not None:
        shirokane_requests(resources, slots, site)

    argv = ["qsub", "-sync", "y"] if sync else ["qsub", "-terse"]
    logdirs = set()
    for name, value in options.items():
        argv.append(f"-{name}")
        if value == "":
            continue
        if isinstance(value, bool):
            value = "yes" if value else "no"
        value = str(value).format(rulename=rule, jobid=properties["jobid"])
        if name in ("o", "e") and os.path.dirname(value):
            logdirs.add(os.path.dirname(value))
        if name == "pe":
            argv.extend([value.strip(), str(slots)])
        else:
            argv.append(value)
    for name, value in resources.items():
        if isinstance(value, bool):
            value = str(value).lower()
        argv.extend(["-l", name if value == "" else f"{name}={value}"])
    return [*argv, jobscript], logdirs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--async", dest="sync", action="store_false",
                        help="Return a job ID for the legacy asynchronous executor")
    parser.add_argument("--preview", action="store_true", help="Print the command without writing files or submitting")
    parser.add_argument("jobscript")
    args = parser.parse_args()
    config = io.load_configfile(os.path.join(os.path.dirname(__file__), "cluster.yaml"))
    properties = read_job_properties(args.jobscript)
    if not properties:
        parser.error("Missing Snakemake job properties")
    try:
        argv, logdirs = command(properties, config, args.jobscript, args.sync)
    except (KeyError, ValueError) as exc:
        parser.error(f"Invalid SGE job settings: {exc}")
    if args.preview:
        print(shlex.join(argv))
        return
    for directory in logdirs:
        os.makedirs(directory, exist_ok=True)
    if args.sync:
        # The synchronous executor observes qsub's process exit code directly.
        os.execvp(argv[0], argv)
    else:
        # The asynchronous executor expects only the external job ID on stdout.
        print(subprocess.check_output(argv).decode().strip())


if __name__ == "__main__":
    main()
