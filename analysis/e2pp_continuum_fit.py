#!/usr/bin/env python3
"""Reproduce the matched-geometry (L^4) physical-basis e2pp continuum fit (Section 15).

Computes 40-block correlated jackknife solve_cosh_meff plateau estimates for:
  - beta = 2.600 (26^4, 4a, t = 3..8)
  - beta = 2.900 (64^4, 8a, t = 4..10)
  - beta = 3.000 (80^4, 8a, t = 9..12)
and runs the a^2 linear fit, constant fit, and 27-combination plateau-window sensitivity scan.
"""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np

from analysis.su2_spectroscopy import (
    folded_correlator_jk,
    jk_se,
    load_su2_meas_bin,
    make_jackknife_blocks,
    solve_cosh_meff,
)

ENSEMBLES = [
    ("2.600", "build/su2_beta2600_cuda/meas_v2_2600_26x26x26x26_c0_n260000_s3_nf.bin", 0.1326, [(3, 8), (3, 6), (4, 7)]),
    ("2.900", "build/su2_beta2900_cuda/meas_v2_2900_64x64x64x64_c0_n10000_s3_nf_8a.bin", 0.0560, [(4, 10), (4, 8), (5, 9)]),
    ("3.000", "build/su2_beta3000_cuda/meas_v2_3000_80x80x80x80_c0_n10000_s3_nf_8a.bin", 0.0430, [(9, 12), (8, 12), (10, 12)]),
]


def extract_window(tr_f: np.ndarray, tr_jk: np.ndarray, Lt: int, asq: float, t0: int, t1: int, n_blocks: int) -> tuple[float, float]:
    m_f = np.array([solve_cosh_meff(float(tr_f[t] / tr_f[t + 1]), t, Lt) for t in range(t0, t1 + 1)]) / asq
    m_jk = np.array([[solve_cosh_meff(float(tr_jk[b, t] / tr_jk[b, t + 1]), t, Lt) for t in range(t0, t1 + 1)] for b in range(n_blocks)]) / asq
    errs_t = np.array([jk_se(m_f[i], m_jk[:, i]) for i in range(t1 - t0 + 1)])
    ws = 1.0 / errs_t**2
    ws /= ws.sum()
    mean_f = float(np.sum(ws * m_f))
    corr_err = jk_se(mean_f, m_jk @ ws)
    return mean_f, corr_err


def fit_a2(asqs: np.ndarray, ys: np.ndarray, es: np.ndarray) -> tuple[float, float, float, float, np.ndarray]:
    xs = asqs**2
    W = np.diag(1.0 / es**2)
    X = np.vstack([np.ones_like(xs), xs]).T
    cov = np.linalg.inv(X.T @ W @ X)
    b = cov @ X.T @ W @ ys
    pulls = (ys - X @ b) / es
    chi2 = float(np.sum(pulls**2))
    return float(b[0]), float(np.sqrt(cov[0, 0])), float(b[1]), chi2, pulls


def main() -> int:
    extracted: dict[str, list[tuple[str, float, float]]] = {}
    for name, path, asq, wins in ENSEMBLES:
        d = load_su2_meas_bin(Path(path))
        Lt = d["Lt"]
        blocks = make_jackknife_blocks(d["n_meas"], 40)
        ops = np.concatenate([d["e1_ops"], d["e2_ops"]], axis=1)
        cf, cjk = folded_correlator_jk(ops, blocks, subtract_vac=False)
        tr_f = cf.sum(axis=tuple(i for i, s in enumerate(cf.shape) if s == 24))
        tr_jk = cjk.sum(axis=tuple(i for i, s in enumerate(cjk.shape) if s == 24))
        extracted[name] = []
        for t0, t1 in wins:
            m_f, err = extract_window(tr_f, tr_jk, Lt, asq, t0, t1, len(blocks))
            extracted[name].append((f"{t0}..{t1}", m_f, err))
            print(f"{name} t={t0}..{t1}: {m_f:.3f} +/- {err:.3f}")

    asqs = np.array([e[2] for e in ENSEMBLES])
    ys = np.array([extracted[e[0]][0][1] for e in ENSEMBLES])
    es = np.array([extracted[e[0]][0][2] for e in ENSEMBLES])

    m0, s0, slope, chi2, pulls = fit_a2(asqs, ys, es)
    print(f"\na^2 linear fit (1 dof): {m0:.4f} +/- {s0:.4f} (stat), slope={slope:.3f}, chi2/dof={chi2:.3f}/1, pulls={[round(float(p), 2) for p in pulls]}")

    ws = 1.0 / es**2
    m_c = float(np.sum(ws * ys) / np.sum(ws))
    e_c = float(1.0 / np.sqrt(np.sum(ws)))
    chi2_c = float(np.sum(((ys - m_c) / es) ** 2))
    print(f"Constant fit (2 dof):   {m_c:.4f} +/- {e_c:.4f}, chi2/dof={chi2_c:.3f}/2")

    intercepts = [
        fit_a2(asqs, np.array([p1[1], p2[1], p3[1]]), np.array([p1[2], p2[2], p3[2]]))[0]
        for p1, p2, p3 in itertools.product(extracted["2.600"], extracted["2.900"], extracted["3.000"])
    ]
    lo, hi = min(intercepts), max(intercepts)
    win_sys = (hi - lo) / 2.0
    form_sys = abs(m0 - m_c)
    tot = float(np.sqrt(s0**2 + form_sys**2 + win_sys**2))
    print(f"27-comb window range:   [{lo:.3f}, {hi:.3f}], half-spread={win_sys:.3f}")
    print(f"Total:                  {m0:.3f} +/- {s0:.3f} (stat) +/- {form_sys:.3f} (form) +/- {win_sys:.3f} (win) = {m0:.2f} +/- {tot:.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
