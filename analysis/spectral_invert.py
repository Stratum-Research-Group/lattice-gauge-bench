#!/usr/bin/env python3
"""Blind spectral-function inverter (Tikhonov NNLS + Backus-Gilbert). Never reads truth.json."""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.optimize import nnls


def kernel_matrix(t_vals: np.ndarray, omega_vals: np.ndarray, Lt: int) -> np.ndarray:
    t = t_vals[:, None]
    w = omega_vals[None, :]
    return np.cosh(w * (Lt / 2.0 - t)) / np.sinh(w * Lt / 2.0)


def tikhonov_nnls(K: np.ndarray, c: np.ndarray, cov_inv_sqrt: np.ndarray, lam_grid: np.ndarray) -> np.ndarray:
    """Non-negative Tikhonov inversion with Morozov discrepancy selection."""
    n_t, n_w = K.shape
    Kw = cov_inv_sqrt @ K
    cw = cov_inv_sqrt @ c
    best_rho = None
    best_diff = float("inf")
    for lam in lam_grid:
        A = np.vstack([Kw, np.sqrt(lam) * np.eye(n_w)])
        b = np.concatenate([cw, np.zeros(n_w)])
        rho, _ = nnls(A, b)
        chi2 = float(np.sum((Kw @ rho - cw) ** 2))
        diff = abs(chi2 - n_t)
        if diff < best_diff:
            best_diff = diff
            best_rho = rho
    return best_rho if best_rho is not None else np.zeros(n_w)


def backus_gilbert(K: np.ndarray, c: np.ndarray, cov: np.ndarray, omega_vals: np.ndarray, lam: float = 1e-2) -> np.ndarray:
    """Backus-Gilbert linear estimator."""
    n_t, n_w = K.shape
    dw = omega_vals[1] - omega_vals[0]
    R = np.sum(K, axis=1) * dw  # normalization vector
    rho = np.zeros(n_w, dtype=np.float64)
    for j, w0 in enumerate(omega_vals):
        W = (omega_vals - w0) ** 2 * dw
        # S_tt' = sum_w K(t,w) W(w) K(t',w)
        S = (K * W[None, :]) @ K.T
        M = (1.0 - lam) * S + lam * cov / (np.trace(cov) / n_t + 1e-18)
        M += 1e-12 * np.eye(n_t)
        Minv_R = np.linalg.solve(M, R)
        denom = float(R @ Minv_R)
        g = Minv_R / denom if abs(denom) > 1e-18 else np.zeros(n_t)
        rho[j] = max(0.0, float(g @ c))
    return rho


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    in_path = root / "out" / "spectral_blind" / "correlators.json"
    with open(in_path) as f:
        data = json.load(f)

    omega_vals = np.linspace(0.1, 3.0, 120)
    lam_grid = np.logspace(-4, 2, 19)
    results = []

    for case in data["cases"]:
        Lt = int(case["Lt"])
        t_vals = np.array(case["t_vals"], dtype=np.float64)
        cov = np.array(case["cov"], dtype=np.float64)
        eigvals, eigvecs = np.linalg.eigh(cov)
        eigvals = np.maximum(eigvals, 1e-18)
        cov_inv_sqrt = (eigvecs / np.sqrt(eigvals)) @ eigvecs.T
        K = kernel_matrix(t_vals, omega_vals, Lt)

        tik_trials = []
        bg_trials = []
        for c_list in case["trials"]:
            c = np.array(c_list, dtype=np.float64)
            tik_trials.append(tikhonov_nnls(K, c, cov_inv_sqrt, lam_grid).tolist())
            bg_trials.append(backus_gilbert(K, c, cov, omega_vals, lam=0.05).tolist())

        results.append({
            "id": case["id"],
            "omega_vals": omega_vals.tolist(),
            "tikhonov": tik_trials,
            "backus_gilbert": bg_trials,
        })

    out_path = root / "out" / "spectral_blind" / "reconstructions.json"
    with open(out_path, "w") as f:
        json.dump({"results": results}, f)
    print(f"Inverted {len(results)} blind cases -> {out_path}")


if __name__ == "__main__":
    main()
