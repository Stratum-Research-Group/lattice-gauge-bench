#!/usr/bin/env python3
"""2-state correlated GLS fit on the folded trace correlator (reconstructed from inline runs)."""

import argparse
import glob
import math
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
from scipy.optimize import least_squares
from analysis.su2_spectroscopy import load_su2_meas_bins, folded_correlator_jk


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin-glob", required=True)
    ap.add_argument("--channel", choices=["a1pp", "torelon"], default="a1pp")
    ap.add_argument("--n-blocks", type=int, default=40)
    ap.add_argument("--t-max", type=int, default=6)
    args = ap.parse_args()

    paths = sorted(Path(p) for p in glob.glob(args.bin_glob))
    d = load_su2_meas_bins(paths)
    key = "a1_ops" if args.channel == "a1pp" else "poly_odd"
    ops = d[key]
    N = ops.shape[0]
    blocks = [(int(b[0]), int(b[-1]) + 1) for b in np.array_split(np.arange(N), args.n_blocks)]
    C_mean, C_jk = folded_correlator_jk(ops, blocks=blocks)
    y = np.trace(C_mean, axis1=1, axis2=2)
    y_jk = np.trace(C_jk, axis1=2, axis2=3)
    B = y_jk.shape[0]
    tidx = np.arange(0, args.t_max + 1)
    diff = y_jk[:, tidx] - y[None, tidx]
    cov = ((B - 1) / B) * (diff.T @ diff)
    Ls = np.linalg.inv(np.linalg.cholesky(cov))
    ts = tidx.astype(float)
    yt = y[tidx]
    r2 = least_squares(
        lambda p: Ls @ (p[0] * np.exp(-p[1] * ts) + p[2] * np.exp(-(p[1] + p[3]) * ts) - yt),
        [abs(yt[0]) * 0.5, 0.6, abs(yt[0]) * 0.5, 1.0],
        bounds=([0, 0.01, 0, 0.05], [10.0, 5.0, 10.0, 5.0]),
    )
    c2 = float(np.sum(r2.fun ** 2))
    dof2 = len(ts) - 4
    perr2 = np.sqrt(np.diag(np.linalg.inv(r2.jac.T @ r2.jac)))
    print(f"N={N} channel={args.channel} t=0..{args.t_max}: m={r2.x[1]:.4f}+-{perr2[1]:.4f} d={r2.x[3]:.4f}+-{perr2[3]:.4f} chi2/dof={c2/dof2:.2f} ({c2:.2f}/{dof2})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
