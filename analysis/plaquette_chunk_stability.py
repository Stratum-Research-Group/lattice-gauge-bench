#!/usr/bin/env python3
"""Per-chunk plaquette stability check (reconstructed from inline runs)."""

import argparse
import glob
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
from analysis.su2_spectroscopy import load_su2_meas_bin


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin-glob", required=True)
    args = ap.parse_args()
    paths = sorted(Path(p) for p in glob.glob(args.bin_glob))
    means = np.array([float(np.mean(load_su2_meas_bin(p)["a1_ops"][:, :, 0])) for p in paths])
    med = float(np.median(means))
    std = float(np.std(means, ddof=1))
    z = (means - med) / std
    worst = int(np.argmax(np.abs(z)))
    print(f"{len(paths)} chunks, median={med:.6f}, std={std:.6f}, max|z|={abs(z[worst]):.2f} ({paths[worst].name})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
