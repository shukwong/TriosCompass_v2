"""Select an alignment index once for both the DAG and regional reads."""
from pathlib import Path
import stat


def _sidecars(path, extensions):
    for ext in extensions:
        yield Path(str(path) + ext)
        yield path.with_suffix(ext)


def current_index(alignment, declared=None):
    """Return the newest usable index, preserving its conventional suffix."""
    path = Path(alignment)
    target = path.resolve()
    link = path.lstat()
    modified = path.stat().st_mtime_ns if stat.S_ISLNK(link.st_mode) else link.st_mtime_ns
    extensions = (".crai",) if path.suffix.lower() == ".cram" else (".bai", ".csi")
    # A link can be repointed to an older archive. Its old sidecars must
    # postdate the link too. Indexes beside the target only need to match it.
    target_indexes = set(_sidecars(target, extensions))
    if declared is None:
        candidates = (item for base in (path, target) for item in _sidecars(base, extensions))
    else:
        candidates = [Path(declared)]
    current = []
    for candidate in dict.fromkeys(candidates):
        try:
            info = candidate.stat()
        except FileNotFoundError:
            continue
        if not stat.S_ISREG(info.st_mode) or not info.st_size or info.st_mtime_ns < modified:
            continue
        if info.st_mtime_ns < link.st_mtime_ns and candidate.absolute() not in target_indexes:
            # An explicitly supplied alias of the target's own index is safe too.
            if not any(item.is_file() and candidate.samefile(item) for item in target_indexes):
                continue
        current.append((info.st_mtime_ns, str(candidate.absolute())))
    return max(current, key=lambda item: item[0])[1] if current else None
