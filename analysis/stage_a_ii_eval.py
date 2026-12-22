#!/usr/bin/env python3
"""Stage A-ii tau_int and Gate A9 evaluation on 8x26^3 pilot (Run 12, 2026-12-21)."""
import json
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
    x = ops[:, 1] - ops[:, 1].mean()
    acf = np.correlate(x, x, mode="full")[n_meas - 1:] / (np.var(x) * n_meas)
    tau_int_meas = 0.5 + np.sum(acf[1:20])
    tau_int_sweeps = tau_int_meas * d["meas_stride"]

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
    rng = np.random.default_rng(20261221)
    res_a9 = {}
    for n_cfg in [12000, 24000]:
        cov = cov_12k * (12000.0 / n_cfg) + 1e-12 * np.eye(4)
        eigvals, eigvecs = np.linalg.eigh(cov)
        eigvals = np.maximum(eigvals, 1e-12)
        cov_inv_sqrt = eigvecs @ np.diag(1.0 / np.sqrt(eigvals)) @ eigvecs.T
        L_chol = np.linalg.cholesky(cov)
        R_val = float("inf")
        for delta in [0.3, 0.6, 1.0, 1.5]:
            c_true = K @ build_spectrum("S2", omega, m0, param=delta)
            rec_ok = 0
            for _ in range(200):
                rho_rec = tikhonov_invert(K, c_true + L_chol @ rng.standard_normal(4), cov_inv_sqrt, lam=1e-2 * 0.3)
                pks = count_peaks(omega, rho_rec, threshold=0.05)
                if len(pks) >= 2:
                    ws = sorted([p[0] for p in pks[:2]])
                    if abs(ws[0] - m0) < 0.35 * m0 and abs(ws[1] - m0 * (1 + delta)) < 0.5 * m0:
                        rec_ok += 1
            if rec_ok / 200.0 >= 0.80:
                R_val = delta
                break
        res_a9[str(n_cfg)] = R_val

    gate_a9_pass = res_a9["24000"] <= 1.5
    out = {
        "ensemble": "8x26^3_beta2.538",
        "n_meas": int(n_meas),
        "stride": int(d["meas_stride"]),
        "tau_int_meas": float(tau_int_meas),
        "tau_int_sweeps": float(tau_int_sweeps),
        "gate_A9_R_over_m0": res_a9,
        "gate_A9_status": "PASS" if gate_a9_pass else "STOP",
    }
    Path("runs/stage_a_ii_pilot.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
