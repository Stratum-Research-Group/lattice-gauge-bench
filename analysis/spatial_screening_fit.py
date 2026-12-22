#!/usr/bin/env python3
"""Blocked-covariance spatial screening-mass fitter with profile-likelihood SE and UNCONSTRAINED guard."""
from __future__ import annotations

import json
import math
import struct
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
from su2_spectroscopy import madras_sokal_tau_int


def fit_screening_bin(bin_path: Path, block_size: int = 20) -> dict:
    raw = bin_path.read_bytes()
    if len(raw) < 80:
        raise ValueError(f"File too short: {bin_path}")
    magic = raw[:8].decode("ascii", errors="replace")
    hdr_i = struct.unpack("<14i", raw[8:64])
    Lt, L, n_meas = hdr_i[1], hdr_i[2], hdr_i[5]
    if magic != "SU2MS001" and Lt == L:
        raise ValueError(f"Temporal layout detected (Lt={Lt} == L={L}, magic={magic})")
    Lz = L
    rec_doubles = 4 + 56 * Lz
    expected_bytes = 80 + n_meas * rec_doubles * 8
    if len(raw) != expected_bytes:
        raise ValueError(f"Size mismatch: got {len(raw)} bytes, expected {expected_bytes} (n_meas={n_meas}, Lz={Lz})")

    arr = np.frombuffer(raw[80:], dtype=np.float64).reshape(n_meas, rec_doubles)
    a1_ops = arr[:, 4 : 4 + 20 * Lz].reshape(n_meas, 20, Lz)

    nb = n_meas // block_size
    n_dropped = n_meas - nb * block_size
    x0_ms = 0.40
    lo_ms, hi_ms = 0.05, 2.50
    rows = []
    tau_ints = {}

    for lvl, steps in [(0, 4), (1, 8), (2, 12)]:
        x = a1_ops[:, lvl * 5 + 0, :]
        # Measure tau_int on the z-averaged operator time series
        tau_info = madras_sokal_tau_int(x[: nb * block_size].mean(axis=1))
        tau_ints[f"lvl_{lvl}"] = float(tau_info)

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

            eigvals = np.linalg.eigvalsh(cov)
            min_eig = float(eigvals[0])
            max_eig = float(eigvals[-1])
            cond = float(max_eig / min_eig) if min_eig > 0 else float("inf")
            diag_fallback = (min_eig <= 0.0) or (cond > 1e8)

            if diag_fallback:
                cov_inv = np.diag(1.0 / np.maximum(np.diag(cov), 1e-30))
            else:
                cov_inv = np.linalg.inv(cov)

            p0 = [float(c_mean[0] / np.cosh(x0_ms * (Lz / 2.0 - z_min))), x0_ms]

            def chi2(params):
                a0, ms = params
                r = a0 * np.cosh(ms * (Lz / 2.0 - z_vals)) - c_mean
                return float(r @ cov_inv @ r)

            res = minimize(
                chi2,
                p0,
                bounds=[(None, None), (lo_ms, hi_ms)],
                method="L-BFGS-B",
            )
            ms = float(res.x[1])
            chi2_min = float(res.fun)
            dof = len(z_vals) - 2
            chi2_dof = float(chi2_min / dof)

            # Profile likelihood chi2(ms) - chi2_min <= 1
            ms_grid = np.linspace(lo_ms, hi_ms, 246)
            prof_chi2 = np.empty_like(ms_grid)
            for j, m_val in enumerate(ms_grid):
                basis = np.cosh(m_val * (Lz / 2.0 - z_vals))
                denom = float(basis @ cov_inv @ basis)
                a0_opt = float((basis @ cov_inv @ c_mean) / denom) if denom > 0 else 0.0
                r = a0_opt * basis - c_mean
                prof_chi2[j] = float(r @ cov_inv @ r)

            inside = ms_grid[prof_chi2 - chi2_min <= 1.0]
            if len(inside) >= 2:
                ms_lo, ms_hi = float(inside[0]), float(inside[-1])
                ms_se = 0.5 * (ms_hi - ms_lo)
                prof_at_bound = (ms_lo <= lo_ms + 1e-6) or (ms_hi >= hi_ms - 1e-6)
            else:
                ms_lo, ms_hi, ms_se = float("nan"), float("nan"), float("nan")
                prof_at_bound = True

            unconstrained = (
                (not res.success)
                or (res.nit <= 1)
                or (not math.isfinite(ms_se))
                or prof_at_bound
                or (abs(ms - x0_ms) <= ms_se)
                or (ms - lo_ms <= ms_se)
                or (hi_ms - ms <= ms_se)
            )

            rows.append({
                "smear_level": lvl,
                "ape_steps": steps,
                "z_min": z_min,
                "p0": p0,
                "success": bool(res.success),
                "nit": int(res.nit),
                "message": str(res.message),
                "jac": [float(v) for v in res.jac],
                "cov_min_eig": min_eig,
                "cov_cond": cond,
                "diag_fallback": diag_fallback,
                "status": "UNCONSTRAINED" if unconstrained else "CONSTRAINED",
                "a_ms": None if unconstrained else ms,
                "a_ms_se": None if unconstrained else ms_se,
                "a_ms_lo": None if unconstrained else ms_lo,
                "a_ms_hi": None if unconstrained else ms_hi,
                "chi2_dof": chi2_dof,
            })
    return {
        "bin_path": str(bin_path),
        "magic": magic,
        "Lt": Lt,
        "Lz": Lz,
        "n_meas": n_meas,
        "block_size": block_size,
        "n_blocks": nb,
        "n_dropped": n_dropped,
        "tau_int": tau_ints,
        "rows": rows,
    }


if __name__ == "__main__":
    p = Path(sys.argv[1])
    out = fit_screening_bin(p)
    print(f"n_meas={out['n_meas']}, nb={out['n_blocks']}, n_dropped={out['n_dropped']}, tau_int={out['tau_int']}")
    for r in out["rows"]:
        if r["status"] == "UNCONSTRAINED":
            print(f"lvl={r['smear_level']}({r['ape_steps']}) z_min={r['z_min']}: UNCONSTRAINED (chi2/dof={r['chi2_dof']:.2f}, nit={r['nit']})")
        else:
            print(f"lvl={r['smear_level']}({r['ape_steps']}) z_min={r['z_min']}: a*m_s={r['a_ms']:.4f} [{r['a_ms_lo']:.4f}, {r['a_ms_hi']:.4f}] (chi2/dof={r['chi2_dof']:.2f})")
