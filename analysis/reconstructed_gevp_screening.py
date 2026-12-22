#!/usr/bin/env python3
"""RECONSTRUCTED from chat transcript: GEVP check on spatial screening .bin files."""
import sys
import numpy as np
from pathlib import Path

bin_path = Path(sys.argv[1])
idx_ops = [int(i) for i in sys.argv[2].split(",")]
raw = bin_path.read_bytes()
n_meas, Lz = 2000, 26
arr = np.frombuffer(raw[80:], dtype=np.float64).reshape(n_meas, 4 + 56 * Lz)
a1 = arr[:, 4 : 4 + 20 * Lz].reshape(n_meas, 20, Lz)
ops = a1[:, idx_ops, :]
xb = ops.reshape(100, 20, len(idx_ops), Lz)
mu = xb.mean(axis=(0, 1, 3))
C_b = np.zeros((100, len(idx_ops), len(idx_ops), Lz))
for dz in range(Lz):
    xr = np.roll(xb, -dz, axis=3)
    C_b[:, :, :, dz] = np.einsum("bmiz,bmjz->bij", xb, xr) / (20 * Lz) - np.outer(mu, mu)[None, :, :]
C_full = C_b.mean(axis=0)
C0 = 0.5 * (C_full[:, :, 0] + C_full[:, :, 0].T)
C1 = 0.5 * (C_full[:, :, 1] + C_full[:, :, 1].T)
evals, evecs = np.linalg.eigh(C0)
keep = evals > 1e-6 * evals[-1]
W = evecs[:, keep] / np.sqrt(evals[keep])
lam, U = np.linalg.eigh(W.T @ C1 @ W)
v0 = W @ U[:, -1]
P_b = np.einsum("i,bijz,j->bz", v0, C_b, v0)
p_mean = P_b.mean(axis=0)
p_se = P_b.std(axis=0, ddof=1) / np.sqrt(100)
for dz in range(8):
    print(f"dz={dz}: P(dz) = {p_mean[dz]:+.6e} +/- {p_se[dz]:.6e}")
