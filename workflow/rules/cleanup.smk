# The controller must finish the entire requested DAG before removing any file.
_keep_intermediates = config.get("keep_intermediates", False)
if type(_keep_intermediates) is not bool:
    raise ValueError("keep_intermediates must be a YAML boolean (true or false)")

_cleanup_script = workflow.source_path("../../scripts/cleanup_intermediates.py")

onsuccess:
    if not _keep_intermediates:
        import runpy
        import sys
        try:
            runpy.run_path(str(_cleanup_script))["after_success"](workflow, output_dir)
        except Exception as exc:
            # Verified results remain usable if housekeeping cannot finish.
            print(f"WARNING: Automatic cleanup stopped. {exc}", file=sys.stderr)
