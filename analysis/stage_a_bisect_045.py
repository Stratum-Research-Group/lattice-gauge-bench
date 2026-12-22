#!/usr/bin/env python3
"""Bisection check at Delta=0.45, N_cfg=24000, basis=15 (Run 11, 2026-12-21)."""
import sys
import numpy as np

sys.path.insert(0, "analysis")
from stage_a_map import extract_cov, kernel_t0, build_spectrum, tikhonov_invert, count_peaks

if __name__ == "__main__":
    cov_2509, n_2509 = extract_cov("build/su2_gate06_runs/meas_2509_20x26_c*_n500_s2.bin", 20)
    cov_2600, n_2600 = extract_cov("build/su2_gate06_runs/meas_2600_30x36_c*_n500_s3.bin", 30)
    for beta, Lt, m0, cov_base, n_base in [(2.509, 20, 0.6563, cov_2509, n_2509), (2.600, 30, 0.5001, cov_2600, n_2600)]:
        t_vals = np.arange(1, min(8, Lt // 2 + 1), dtype=np.float64)
        omega = np.linspace(0.1 * m0, 4.0 * m0, 60)
        K = kernel_t0(t_vals, omega)
        cov = cov_base[:len(t_vals), :len(t_vals)] * (n_base / 24000.0) + 1e-12 * np.eye(len(t_vals))
        eigvals, eigvecs = np.linalg.eigh(cov)
        eigvals = np.maximum(eigvals, 1e-12)
        cov_inv_sqrt = eigvecs @ np.diag(1.0 / np.sqrt(eigvals)) @ eigvecs.T
        L_chol = np.linalg.cholesky(cov)
        rho_true = build_spectrum("S2", omega, m0, param=0.45)
        c_true = K @ rho_true
        rng = np.random.default_rng(20261221 + int(beta * 1000))
        best_rec = 0.0
        for pw in [0.1, 0.3, 1.0]:
            for meth in ["tikhonov", "backus_gilbert"]:
                lam = (1e-2 if meth == "tikhonov" else 5e-2) * pw
                rec_ok = 0
                for _ in range(200):
                    noise = L_chol @ rng.standard_normal(len(t_vals))
                    rho_rec = tikhonov_invert(K, c_true + noise, cov_inv_sqrt, lam)
                    pks = count_peaks(omega, rho_rec, threshold=0.05)
                    if len(pks) >= 2:
                        w_sorted = sorted([p[0] for p in pks[:2]])
                        if abs(w_sorted[0] - m0) < 0.35 * m0 and abs(w_sorted[1] - m0 * 1.45) < 0.5 * m0:
                            rec_ok += 1
                best_rec = max(best_rec, rec_ok / 200.0)
        print(f"beta={beta}: Delta=0.45 max recovery={best_rec:.3f} (pass>=0.80: {best_rec>=0.80})")
