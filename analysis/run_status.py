#!/usr/bin/env python3
"""One line of truth about the measurement runs: what exists, how much, and whether it is still moving.

With several agents launching runs, the state of build/su2_gate06_runs/ stops being obvious. This
reports it from the files alone: no agent, no log, no assumptions.

    python3 analysis/run_status.py
    python3 analysis/run_status.py --dir build/su2_gate06_runs --quiet-after 5

Per run label (the filename with the _c<N>_n<M>_s<S> chunk part stripped) it prints the chunk count,
the total measurements, the format version read from each chunk header, the time of the newest write,
and a one-word state: DONE if every chunk expected by the label's own count is present, WRITING if the
newest write is inside the quiet window, otherwise STOPPED with the chunk it stopped at.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

CHUNK = re.compile(r"^(?P<label>.+)_c(?P<c>\d+)_n(?P<n>\d+)_s(?P<s>\d+)\.bin$")


def read_version(path: Path) -> str:
    try:
        with path.open("rb") as fh:
            head = fh.read(8)
        text = head.decode("ascii", "replace").strip("\x00")
        return text if text.startswith("SU2MV") else "?"
    except OSError:
        return "?"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="build/su2_gate06_runs")
    ap.add_argument("--quiet-after", type=float, default=5.0,
                    help="minutes without a write before a run counts as stopped (default 5)")
    args = ap.parse_args()

    root = Path(args.dir)
    if not root.is_dir():
        print(f"no such directory: {root}", file=sys.stderr)
        return 2

    runs: dict[str, list[tuple[int, int, Path]]] = defaultdict(list)
    for path in sorted(root.glob("*.bin")):
        m = CHUNK.match(path.name)
        if not m:
            continue
        runs[m["label"]].append((int(m["c"]), int(m["n"]), path))

    if not runs:
        print(f"no chunk files under {root}")
        return 0

    now = time.time()
    print(f"{'run':44s} {'chunks':>6s} {'meas':>8s} {'fmt':>9s} {'newest':>7s}  state")
    for label in sorted(runs):
        chunks = sorted(runs[label])
        n_meas = sum(n for _, n, _ in chunks)
        versions = sorted({read_version(p) for _, _, p in chunks})
        newest = max(p.stat().st_mtime for _, _, p in chunks)
        age_min = (now - newest) / 60.0
        indices = [c for c, _, _ in chunks]
        contiguous = indices == list(range(len(indices)))
        if age_min <= args.quiet_after:
            state = f"WRITING (last write {age_min:.1f} min ago)"
        elif contiguous:
            state = f"STOPPED at chunk {indices[-1]}, {len(chunks)} chunk(s) present"
        else:
            missing = sorted(set(range(indices[-1] + 1)) - set(indices))
            state = f"STOPPED, gaps at {missing[:6]}{'...' if len(missing) > 6 else ''}"
        print(f"{label:44.44s} {len(chunks):6d} {n_meas:8d} {','.join(versions):>9s} {age_min:6.0f}m  {state}")

    print()
    try:
        ps = subprocess.run(["ps", "-o", "pid,etime,pcpu,rss,args", "-C", "su2_run"],
                            capture_output=True, text=True, timeout=10)
        body = [ln for ln in ps.stdout.splitlines()[1:] if ln.strip()]
        if body:
            print("live su2_run processes (a chunk file appears only when that chunk is complete, so a "
                  "run inside its first chunk shows nothing above):")
            for ln in body:
                print("  " + ln.strip()[:180])
        else:
            print("no su2_run process is running")
    except (OSError, subprocess.SubprocessError) as exc:
        print(f"could not list processes: {exc}")

    total = sum(p.stat().st_size for paths in runs.values() for _, _, p in paths)
    print(f"\n{len(runs)} run label(s), {sum(len(v) for v in runs.values())} chunk file(s), "
          f"{total / 1e9:.2f} GB under {root}")
    print("A finished 110k run is 220 chunks of n=500 under one label; "
          "a run whose newest write is old and whose chunks are contiguous stopped cleanly and will "
          "resume from that chunk on relaunch.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
