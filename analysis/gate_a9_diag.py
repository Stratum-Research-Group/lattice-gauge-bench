#!/usr/bin/env python3
"""Gate A9 4-slice cosh/sinh fit diagnostic (Run 13, 2026-12-21)."""
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, "analysis")
from su2_spectroscopy import load_su2_meas_bin
from stage_a_map import kernel_ft, build_spectrum, tikhonov_invert, count_peaks

if __name__ == "__main__":
    d = load_su2_meas_bin(Path("build/su2_stage_a_ii_pilot_2538_8x26.bin"))
    ops = d["a1_ops"][:, 3:, :].mean(axis=1)
    n_meas, Lt = ops.shape
    bs = n_meas // 40
    nb = n_meas // bs
    xb = ops[:nb * bs].reshape(nb, bs, Lt)
    mu = xb.mean()
    corr_b = np.zeros((nb, Lt))
    for dt in range(Lt):
        corr_b[:, dt] = (xb * np.roll(xb, -dt, axis=2)).mean(axis=(1, 2)) - mu ** 2
    cov_12k = np.cov(corr_b[:, 1:5], rowvar=False, ddof=1) / float(nb)

    t_vals = np.arange(1, 5, dtype=np.float64)
    m0 = 0.58
    omega = np.linspace(0.1 * m0, 4.0 * m0, 60)
    K = kernel_ft(t_vals, omega, Lt)
    cov = cov_12k * (12000.0 / 24000.0) + 1e-12 * np.eye(4)
    eigvals, eigvecs = np.linalg.eigh(cov)
    eigvals = np.maximum(eigvals, 1e-12)
    cov_inv = eigvecs @ np.diag(1.0 / eigvals) @ eigvecs.T
    cov_inv_sqrt = eigvecs @ np.diag(1.0 / np.sqrt(eigvals)) @ eigvecs.T
    L_chol = np.linalg.cholesky(cov)
    rng = np.random.default_rng(20261221)

    for delta in [0.3, 0.6, 1.0, 1.5]:
        c_true = K @ build_spectrum("S2", omega, m0, param=delta)
        rec_ok, n_peaks_list, chi2_list, w0_list = 0, [], [], []
        for _ in range(200):
            c_obs = c_true + L_chol @ rng.standard_normal(4)
            rho_rec = tikhonov_invert(K, c_obs, cov_inv_sqrt, lam=1e-2 * 0.3)
            diff = K @ rho_rec - c_obs
            chi2_list.append(float(diff @ cov_inv @ diff))
            pks = count_peaks(omega, rho_rec, threshold=0.05)
            n_peaks_list.append(len(pks))
            if pks:
                w0_list.append(pks[0][0])
            if len(pks) >= 2:
                ws = sorted([p[0] for p in pks[:2]])
                if abs(ws[0] - m0) < 0.35 * m0 and abs(ws[1] - m0 * (1 + delta)) < 0.5 * m0:
                    rec_ok += 1
        print(f"Delta={delta}: rec={rec_ok/200:.3f}, mean_peaks={np.mean(n_peaks_list):.2f}, mean_chi2={np.mean(chi2_list):.3f}, mean_w0={np.mean(w0_list) if w0_list else None:.3f}")
