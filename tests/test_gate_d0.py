#!/usr/bin/env python3
"""Gate D0: 4D SU(2) bit-identical physics-array regression gate."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))
from su2_spectroscopy import load_su2_meas_bin  # noqa: E402

BASELINE = ROOT / "configs" / "d0_baseline_sha256.json"
BIN_RUN = ROOT / "build" / "su2_run"


def physics_sha256(bin_path: Path) -> str:
    """Hash all deterministic physics arrays (excluding wall-clock timing fields)."""
    d = load_su2_meas_bin(bin_path)
    h = hashlib.sha256()
    for k in sorted(d.keys()):
        if "ms" in k or "time" in k:
            continue
        v = d[k]
        if hasattr(v, "tobytes"):
            h.update(k.encode())
            h.update(v.tobytes())
        else:
            h.update(f"{k}={v!r}".encode())
    return h.hexdigest()


def main() -> None:
    cfg = json.loads(BASELINE.read_text())
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"

    with tempfile.TemporaryDirectory() as tmp:
        for beta, spec in cfg["ensembles"].items():
            out = Path(tmp) / f"d0_{beta}.bin"
            cmd = [
                str(BIN_RUN),
                "8",
                "8",
                beta,
                str(cfg["n_or"]),
                str(cfg["burn_in"]),
                str(cfg["n_meas"]),
                str(cfg["meas_stride"]),
                str(cfg["smear"][0]),
                str(cfg["smear"][1]),
                str(cfg["smear"][2]),
                str(cfg["alpha_ape"]),
                str(spec["seed"]),
                str(out),
            ]
            subprocess.run(cmd, cwd=ROOT, env=env, check=True, stdout=subprocess.DEVNULL)
            got = physics_sha256(out)
            exp = spec["sha256"]
            if got != exp:
                raise AssertionError(f"Gate D0 mismatch at beta={beta}: got {got} != expected {exp}")
            print(f"gate_d0 beta={beta}: PASS ({got[:16]}...)")


if __name__ == "__main__":
    main()
