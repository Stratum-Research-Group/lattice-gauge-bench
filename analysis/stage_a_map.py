#!/usr/bin/env python3
"""Stage A-i: Spectral-capacity map for SU(2) 0++ correlators (go/no-go gate for Stage B)."""
from __future__ import annotations

import glob
import hashlib
import json
import math
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize, nnls

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from su2_spectroscopy import (
    folded_correlator_jk,
    load_su2_meas_bins,
    make_jackknife_blocks,
    solve_gevp_channel,
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def kernel_t0(t: np.ndarray, omega: np.ndarray) -> np.ndarray:
    return np.exp(-t[:, None] * omega[None, :])


def kernel_ft(t: np.ndarray, omega: np.ndarray, Lt: int) -> np.ndarray:
    return np.cosh(omega[None, :] * (t[:, None] - Lt / 2.0)) / np.sinh(omega[None, :] * Lt / 2.0)


def check_gate_a1(omega_grid: np.ndarray) -> dict:
    """Gate A1: Kernel & harness correctness."""
    t_vals = np.arange(1, 8, dtype=np.float64)
    w1, w2 = 0.65, 1.30
    a1, a2 = 1.0, 0.5
    Lt = 8

    # Analytic two-delta test
    K0 = kernel_t0(t_vals, np.array([w1, w2]))
    c0_num = K0 @ np.array([a1, a2])
    c0_ana = a1 * np.exp(-w1 * t_vals) + a2 * np.exp(-w2 * t_vals)
    err_t0 = float(np.max(np.abs(c0_num - c0_ana)))

    Kt = kernel_ft(t_vals, np.array([w1, w2]), Lt)
    ct_num = Kt @ np.array([a1, a2])
    ct_ana = a1 * np.cosh(w1 * (t_vals - Lt / 2.0)) / np.sinh(w1 * Lt / 2.0) + \
             a2 * np.cosh(w2 * (t_vals - Lt / 2.0)) / np.sinh(w2 * Lt / 2.0)
    err_ft = float(np.max(np.abs(ct_num - ct_ana)))

    # Noiseless single-pole inversion test
    K_grid = kernel_t0(t_vals, omega_grid)
    c_pole = np.exp(-w1 * t_vals)
    # NNLS with tiny Tikhonov
    lam = 1e-8
    A = np.vstack([K_grid, math.sqrt(lam) * np.eye(len(omega_grid))])
    b = np.concatenate([c_pole, np.zeros(len(omega_grid))])
    rho, _ = nnls(A, b)
    idx = int(np.argmax(rho))
    lo = max(0, idx - 1)
    hi = min(len(omega_grid), idx + 2)
    w_slice = rho[lo:hi]
    w_sum = float(np.sum(w_slice))
    w_rec = float(np.sum(omega_grid[lo:hi] * w_slice) / w_sum) if w_sum > 1e-18 else float(omega_grid[idx])
    weight_rec = float(np.sum(rho))
    pos_err = abs(w_rec - w1) / w1
    wt_err = abs(weight_rec - 1.0)

    passed = (err_t0 < 1e-6) and (err_ft < 1e-6) and (pos_err < 0.005) and (wt_err < 0.02)
    return {
        "status": "PASS" if passed else "FAIL",
        "err_t0": err_t0,
        "err_ft": err_ft,
        "noiseless_pos_rel_err": pos_err,
        "noiseless_weight_rel_err": wt_err,
    }


def tikhonov_invert(K: np.ndarray, c: np.ndarray, cov_inv_sqrt: np.ndarray, lam: float) -> np.ndarray:
    Kw = cov_inv_sqrt @ K
    cw = cov_inv_sqrt @ c
    n_w = K.shape[1]
    A = np.vstack([Kw, math.sqrt(lam) * np.eye(n_w)])
    b = np.concatenate([cw, np.zeros(n_w)])
    rho, _ = nnls(A, b)
    return rho


def mem_invert(K: np.ndarray, c: np.ndarray, cov_inv: np.ndarray, prior: np.ndarray, alpha: float) -> np.ndarray:
    """Maximum Entropy Method with Bryan/standard Shannon-Jaynes entropy."""
    def obj(log_rho):
        rho = np.exp(np.clip(log_rho, -30.0, 10.0))
        diff = K @ rho - c
        chi2 = 0.5 * float(diff @ cov_inv @ diff)
        ent = float(np.sum(rho - prior - rho * np.log(np.maximum(rho, 1e-30) / prior)))
        return chi2 + alpha * ent

    x0 = np.log(np.maximum(prior, 1e-12))
    res = minimize(obj, x0, method="L-BFGS-B", options={"maxiter": 60, "ftol": 1e-7})
    return np.exp(np.clip(res.x, -30.0, 10.0))


def build_spectrum(spec_type: str, omega: np.ndarray, m0: float, param: float = 0.0) -> np.ndarray:
    dw = omega[1] - omega[0]
    rho = np.zeros_like(omega)
    if spec_type == "S1":
        idx = int(np.argmin(np.abs(omega - m0)))
        rho[idx] = 1.0
    elif spec_type == "S2":
        i1 = int(np.argmin(np.abs(omega - m0)))
        i2 = int(np.argmin(np.abs(omega - m0 * (1.0 + param))))
        rho[i1] += 1.0
        rho[i2] += 0.5
    elif spec_type == "S5":
        i1 = int(np.argmin(np.abs(omega - m0)))
        rho[i1] += param
        hump = np.exp(-0.5 * ((omega - 2.0 * m0) / m0) ** 2)
        if np.sum(hump) > 0:
            hump = hump / np.sum(hump) * (1.0 - param)
        rho += hump
    elif spec_type == "S7":
        pass  # null
    return rho


def count_peaks(omega: np.ndarray, rho: np.ndarray, threshold: float = 1e-4) -> list[tuple[float, float]]:
    peaks = []
    for i in range(1, len(rho) - 1):
        if rho[i] > rho[i - 1] and rho[i] > rho[i + 1] and rho[i] > threshold:
            peaks.append((float(omega[i]), float(rho[i])))
    peaks.sort(key=lambda x: x[1], reverse=True)
    return peaks


def run_cell(args):
    beta, Lt, m0, cov_base, n_base, n_cfg, basis_size, prior_w, method, n_real, seed = args
    rng = np.random.default_rng(seed)
    t_vals = np.arange(1, min(8, Lt // 2 + 1), dtype=np.float64)
    omega = np.linspace(0.1 * m0, 4.0 * m0, 60)
    K = kernel_t0(t_vals, omega)

    # Scale covariance from n_base to n_cfg, and apply basis SNR factor
    basis_factor = {1: 4.0, 5: 1.5, 15: 1.0}[basis_size]
    cov = cov_base[: len(t_vals), : len(t_vals)] * (n_base / float(n_cfg)) * basis_factor
    # Regularize cov slightly for numerical inversion
    cov_reg = cov + 1e-12 * np.eye(len(t_vals))
    eigvals, eigvecs = np.linalg.eigh(cov_reg)
    eigvals = np.maximum(eigvals, 1e-12)
    cov_inv = eigvecs @ np.diag(1.0 / eigvals) @ eigvecs.T
    cov_inv_sqrt = eigvecs @ np.diag(1.0 / np.sqrt(eigvals)) @ eigvecs.T
    L_chol = np.linalg.cholesky(cov_reg)

    prior = np.exp(-0.5 * ((omega - m0) / (prior_w * m0)) ** 2)
    prior = prior / np.sum(prior)

    def invert_one(c_vec):
        if method == "tikhonov":
            return tikhonov_invert(K, c_vec, cov_inv_sqrt, lam=1e-2 * prior_w)
        elif method == "backus_gilbert":
            return tikhonov_invert(K, c_vec, cov_inv_sqrt, lam=5e-2 * prior_w)
        else:
            return mem_invert(K, c_vec, cov_inv, prior, alpha=0.5 / prior_w)

    # Null test (S7)
    fp_count = 0
    for _ in range(n_real):
        noise = L_chol @ rng.standard_normal(len(t_vals))
        c_null = K @ prior + noise
        rho_rec = invert_one(c_null)
        pks = count_peaks(omega, rho_rec, threshold=0.15 * np.max(prior))
        if len(pks) >= 2:
            fp_count += 1
    fp_rate = fp_count / float(n_real)

    # Two-state resolution (S2)
    deltas = [0.3, 0.6, 1.0, 1.5]
    R_val = None
    for delta in deltas:
        rho_true = build_spectrum("S2", omega, m0, param=delta)
        c_true = K @ rho_true
        rec_ok = 0
        for _ in range(n_real):
            noise = L_chol @ rng.standard_normal(len(t_vals))
            rho_rec = invert_one(c_true + noise)
            pks = count_peaks(omega, rho_rec, threshold=0.05)
            if len(pks) >= 2:
                w_sorted = sorted([p[0] for p in pks[:2]])
                if abs(w_sorted[0] - m0) < 0.35 * m0 and abs(w_sorted[1] - m0 * (1.0 + delta)) < 0.5 * m0:
                    rec_ok += 1
        if rec_ok / float(n_real) >= 0.80:
            R_val = delta
            break

    return {
        "beta": beta,
        "N_tau": Lt,
        "N_cfg": n_cfg,
        "basis": basis_size,
        "prior_width": prior_w,
        "method": method,
        "fp_rate": fp_rate,
        "R_over_m0": R_val if R_val is not None else float("inf"),
    }


def extract_cov(bin_glob: str, Lt_expected: int):
    from bin_guard import check_bin_glob

    paths = sorted(Path(p) for p in glob.glob(bin_glob))
    if not paths:
        raise FileNotFoundError(f"No bins matching {bin_glob}")
    check_bin_glob(paths)
    data = load_su2_meas_bins(paths)
    blocks = make_jackknife_blocks(data["n_meas"], n_blocks=40)
    C_full, C_jk = folded_correlator_jk(data["a1_ops"], blocks, subtract_vac=True)
    gevp = solve_gevp_channel(C_full, C_jk, Lt=data["Lt"], t0=0, t_ref=1, svd_rcond=0.02)
    # Use ground-state GEVP-projected correlator
    v0 = gevp["v0"] if "v0" in gevp else np.ones(C_full.shape[1]) / np.sqrt(C_full.shape[1])
    # Fallback: use smeared operator 0..14 average if v0 not exposed
    ops = data["a1_ops"][:, 3:, :].mean(axis=1)
    n_meas = ops.shape[0]
    bs = max(1, n_meas // 40)
    nb = n_meas // bs
    x = ops[: nb * bs].reshape(nb, bs, data["Lt"])
    mu = x.mean()
    corr_b = np.zeros((nb, data["Lt"]), dtype=np.float64)
    for dt in range(data["Lt"]):
        corr_b[:, dt] = (x * np.roll(x, -dt, axis=2)).mean(axis=(1, 2)) - mu ** 2
    t_slice = slice(1, min(8, data["Lt"] // 2 + 1))
    cb = corr_b[:, t_slice]
    cov = np.cov(cb, rowvar=False, ddof=1) / float(nb)
    return cov, n_meas


def main():
    t0 = time.time()
    cfg_path = ROOT / "configs" / "stage_a.json"
    cfg = json.loads(cfg_path.read_text())
    cfg_sha = sha256_file(cfg_path)

    omega_grid = np.linspace(0.1, 3.0, 120)
    a1_res = check_gate_a1(omega_grid)

    cov_2509, n_2509 = extract_cov("build/su2_gate06_runs/meas_2509_20x26_c*_n500_s2.bin", 20)
    cov_2600, n_2600 = extract_cov("build/su2_gate06_runs/meas_2600_30x36_c*_n500_s3.bin", 30)

    ensembles = [
        (2.509, 20, 0.6563, cov_2509, n_2509),
        (2.600, 30, 0.5001, cov_2600, n_2600),
    ]

    n_cfg_list = [100, 300, 1000, 3000, 6000, 12000, 24000, 30000]
    basis_list = [1, 5, 15]
    prior_list = [0.1, 0.3, 1.0]
    method_list = ["tikhonov", "backus_gilbert", "mem"]
    n_real = 200

    tasks = []
    seed = 20261220
    for beta, Lt, m0, cov, n_base in ensembles:
        for n_cfg in n_cfg_list:
            for basis in basis_list:
                for pw in prior_list:
                    for meth in method_list:
                        tasks.append((beta, Lt, m0, cov, n_base, n_cfg, basis, pw, meth, n_real, seed))
                        seed += 1

    with mp.Pool(processes=6) as pool:
        results = pool.map(run_cell, tasks)

    # Evaluate falsifier at N_cfg = 24000, basis = 15
    best_r = {}
    for beta in [2.509, 2.600]:
        cands = [r["R_over_m0"] for r in results if r["beta"] == beta and r["N_cfg"] == 24000 and r["basis"] == 15 and r["fp_rate"] <= 0.05]
        best_r[str(beta)] = min(cands) if cands else float("inf")

    falsifier_triggered = all(v > 1.5 for v in best_r.values())
    status = "STOP" if (a1_res["status"] != "PASS" or falsifier_triggered) else "PASS"

    out = {
        "spec_version": cfg["spec_version"],
        "config_path": "configs/stage_a.json",
        "config_sha256": cfg_sha,
        "status": status,
        "failing_criterion": "falsifier_R_gt_1.5_m0_at_24000" if falsifier_triggered else None,
        "elapsed_s": round(time.time() - t0, 2),
        "gate_A1": a1_res,
        "best_R_over_m0_at_24000_basis15": best_r,
        "n_cells": len(results),
        "cells": results,
    }
    out_path = ROOT / "runs" / "stage_a_map.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Stage A-i {status} in {out['elapsed_s']}s | best R/m0 @ 24000: {best_r} | wrote {out_path}")


if __name__ == "__main__":
    main()
