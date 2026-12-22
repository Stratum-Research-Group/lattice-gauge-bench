#!/usr/bin/env python3
"""Blocked-covariance spatial screening-mass fitter with automatic UNCONSTRAINED guard."""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize


def fit_screening_bin(bin_path: Path, n_meas: int = 2000, Lz: int = 26, block_size: int = 20) -> dict:
    raw = bin_path.read_bytes()
    rec_doubles = 4 + 56 * Lz
    arr = np.frombuffer(raw[80:], dtype=np.float64).reshape(n_meas, rec_doubles)
    a1_ops = arr[:, 4 : 4 + 20 * Lz].reshape(n_meas, 20, Lz)

    nb = n_meas // block_size
    x0_ms = 0.40
    lo_ms, hi_ms = 0.05, 2.50
    rows = []

    for lvl, steps in [(0, 4), (1, 8), (2, 12)]:
        x = a1_ops[:, lvl * 5 + 0, :]
        xb = x[: nb * block_size].reshape(nb, block_size, Lz)
        mu = xb.mean()
        corr_b = np.zeros((nb, Lz))
        for dz in range(Lz):
            corr_b[:, dz] = (xb * np.roll(xb, -dz, axis=2)).mean(axis=(1, 2)) - mu**2

        for z_min in [1, 2, 3, 4]:
            z_vals = np.arange(z_min, Lz // 2, dtype=float)
            cb = corr_b[:, z_min : Lz // 2]
            c_mean = cb.mean(axis=0)
            diff = cb - c_mean[None, :]
            cov = (diff.T @ diff) / (nb * (nb - 1))
            cov_inv = np.linalg.inv(cov)

            def chi2(params):
                a0, ms = params
                r = a0 * np.cosh(ms * (Lz / 2.0 - z_vals)) - c_mean
                return float(r @ cov_inv @ r)

            res = minimize(
                chi2,
                [c_mean[0] / np.cosh(x0_ms * (Lz / 2.0 - z_min)), x0_ms],
                bounds=[(0, None), (lo_ms, hi_ms)],
                method="L-BFGS-B",
            )
            ms = float(res.x[1])
            eps = 1e-4
            h = (chi2([res.x[0], ms + eps]) - 2.0 * res.fun + chi2([res.x[0], ms - eps])) / (eps**2)
            ms_se = math.sqrt(2.0 / h) if h > 0 else float("nan")
            dof = len(z_vals) - 2
            chi2_dof = float(res.fun / dof)

            unconstrained = (
                abs(ms - x0_ms) < 1e-6
                or ms <= lo_ms + 1e-6
                or ms >= hi_ms - 1e-6
                or not math.isfinite(ms_se)
            )
            rows.append({
                "smear_level": lvl,
                "ape_steps": steps,
                "z_min": z_min,
                "status": "UNCONSTRAINED" if unconstrained else "CONSTRAINED",
                "a_ms": None if unconstrained else ms,
                "a_ms_se": None if unconstrained else ms_se,
                "chi2_dof": chi2_dof,
            })
    return {"bin_path": str(bin_path), "n_meas": n_meas, "Lz": Lz, "rows": rows}


if __name__ == "__main__":
    p = Path(sys.argv[1])
    out = fit_screening_bin(p)
    for r in out["rows"]:
        if r["status"] == "UNCONSTRAINED":
            print(f"lvl={r['smear_level']}({r['ape_steps']}) z_min={r['z_min']}: UNCONSTRAINED (chi2/dof={r['chi2_dof']:.2f})")
        else:
            print(f"lvl={r['smear_level']}({r['ape_steps']}) z_min={r['z_min']}: a*m_s={r['a_ms']:.4f} +/- {r['a_ms_se']:.4f} (chi2/dof={r['chi2_dof']:.2f})")
