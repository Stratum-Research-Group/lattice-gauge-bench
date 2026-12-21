#!/usr/bin/env python3
"""Blind synthetic correlator injector matched to real SU(2) covariance."""
from __future__ import annotations

import json
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from su2_spectroscopy import load_su2_meas_bin


def compute_blocked_correlator_cov(ops: np.ndarray, block_size: int = 16) -> tuple[np.ndarray, np.ndarray]:
    """Compute connected correlator C(t) and blocked covariance Sigma(t, t') for t=0..Lt-1."""
    # ops shape: (n_meas, n_ops, Lt). Use sum over smeared ops (indices 3..14) for high SNR.
    x = ops[:, 3:, :].mean(axis=1)  # (n_meas, Lt)
    n_meas, Lt = x.shape
    n_blocks = n_meas // block_size
    x = x[: n_blocks * block_size].reshape(n_blocks, block_size, Lt)

    # Per-block connected correlator C_b(dt) = mean_{t0} <x(t0) x(t0+dt)> - <x>^2
    block_means = x.mean(axis=1)  # (n_blocks, Lt)
    mu_global = block_means.mean()
    corr_blocks = np.zeros((n_blocks, Lt), dtype=np.float64)
    for dt in range(Lt):
        prod = (x * np.roll(x, -dt, axis=2)).mean(axis=(1, 2))
        corr_blocks[:, dt] = prod - mu_global ** 2

    c_mean = corr_blocks.mean(axis=0)
    # Covariance of the sample mean over n_blocks
    diff = corr_blocks - c_mean[None, :]
    cov = (diff.T @ diff) / (n_blocks * (n_blocks - 1))
    return c_mean, cov


def kernel_matrix(t_vals: np.ndarray, omega_vals: np.ndarray, Lt: int) -> np.ndarray:
    """Periodic lattice cosh kernel K(t, omega) = cosh(omega*(Lt/2 - t)) / sinh(omega*Lt/2)."""
    t = t_vals[:, None]
    w = omega_vals[None, :]
    return np.cosh(w * (Lt / 2.0 - t)) / np.sinh(w * Lt / 2.0)


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    bin_path = root / "build" / "su2_diag_2509_20x26_extra.bin"
    d = load_su2_meas_bin(bin_path)
    n_ref = int(d["n_meas"])
    Lt_ref = int(d["Lt"])
    c_real, cov_full = compute_blocked_correlator_cov(d["a1_ops"], block_size=16)

    rng = np.random.default_rng(20261220)
    n_trials = 50

    cases = [
        {"id": "ctrl_1state_Lt20_16k", "Lt": 20, "t_max": 10, "n_meas": 16000, "m1": 0.68, "m2": None, "a1": 1.0, "a2": 0.0},
        {"id": "2state_gap1.5_Lt20_16k", "Lt": 20, "t_max": 10, "n_meas": 16000, "m1": 0.68, "m2": 1.02, "a1": 1.0, "a2": 0.5},
        {"id": "2state_gap2.0_Lt20_16k", "Lt": 20, "t_max": 10, "n_meas": 16000, "m1": 0.68, "m2": 1.36, "a1": 1.0, "a2": 0.5},
        {"id": "2state_gap2.0_eq_Lt20_30k", "Lt": 20, "t_max": 10, "n_meas": 30000, "m1": 0.68, "m2": 1.36, "a1": 1.0, "a2": 1.0},
        {"id": "ctrl_1state_Nt8_30k", "Lt": 8, "t_max": 4, "n_meas": 30000, "m1": 0.68, "m2": None, "a1": 1.0, "a2": 0.0},
        {"id": "2state_gap1.5_Nt8_30k", "Lt": 8, "t_max": 4, "n_meas": 30000, "m1": 0.68, "m2": 1.02, "a1": 1.0, "a2": 0.5},
        {"id": "2state_gap2.0_eq_Nt8_30k", "Lt": 8, "t_max": 4, "n_meas": 30000, "m1": 0.68, "m2": 1.36, "a1": 1.0, "a2": 1.0},
    ]

    blind_cases = []
    truth_cases = []

    for case in cases:
        Lt = case["Lt"]
        t_vals = np.arange(1, case["t_max"] + 1, dtype=np.float64)
        # Match covariance to real 0++ correlator at t=1..t_max, scaled by n_ref / n_meas
        cov_sub = cov_full[np.ix_(t_vals.astype(int), t_vals.astype(int))] * (n_ref / case["n_meas"])
        # Normalize signal scale to real C(t=1)
        scale = float(c_real[1])
        omegas = np.array([case["m1"]] + ([case["m2"]] if case["m2"] is not None else []), dtype=np.float64)
        amps = np.array([case["a1"]] + ([case["a2"]] if case["m2"] is not None else []), dtype=np.float64)
        K = kernel_matrix(t_vals, omegas, Lt)
        c_clean = K @ amps
        c_clean = c_clean * (scale / c_clean[0])

        # Regularize tiny negative eigenvalues if any
        eigvals, eigvecs = np.linalg.eigh(cov_sub)
        eigvals = np.maximum(eigvals, 1e-18)
        cov_reg = (eigvecs * eigvals) @ eigvecs.T

        trials = rng.multivariate_normal(c_clean, cov_reg, size=n_trials)
        blind_cases.append({
            "id": case["id"],
            "Lt": Lt,
            "t_vals": t_vals.tolist(),
            "cov": cov_reg.tolist(),
            "trials": trials.tolist(),
        })
        truth_cases.append(case)

    out_dir = root / "out" / "spectral_blind"
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "correlators.json", "w") as f:
        json.dump({"cases": blind_cases}, f)
    with open(out_dir / "truth.json", "w") as f:
        json.dump({"n_trials": n_trials, "cases": truth_cases}, f, indent=2)
    print(f"Wrote {len(blind_cases)} blind cases ({n_trials} trials each) to {out_dir}")


if __name__ == "__main__":
    main()
