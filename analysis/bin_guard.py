"""Guard against mixing chunk sizes when expanding --bin-glob."""

from pathlib import Path
import re

_CHUNK_N_RE = re.compile(r"_n(\d+)_")


def check_bin_glob(paths: list[Path] | list[str]) -> list[Path]:
    """Verify every matched bin path carries _n<N>_ and all share one N."""
    resolved = [Path(p) for p in paths]
    missing = [str(p) for p in resolved if not _CHUNK_N_RE.search(p.name)]
    if missing:
        raise SystemExit(
            "bin_guard: path(s) missing _n<N>_ chunk-size tag: " + ", ".join(missing)
        )
    counts = {_CHUNK_N_RE.search(p.name).group(1): p for p in resolved}
    if len(counts) > 1:
        detail = ", ".join(f"_n{n}_ ({p.name})" for n, p in sorted(counts.items()))
        raise SystemExit(f"bin_guard: mixed chunk sizes in glob: {detail}")
    return resolved
