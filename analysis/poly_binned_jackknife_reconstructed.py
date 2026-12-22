#!/usr/bin/env python3
"""
RECONSTRUCTED: Binned jackknife (>= 10*tau_int) for xi_2nd/L and U4 on CH41
Polyakov-loop .bin files.

This script is a reconstruction of the inline Python analyses run during
2026-12-20 to 2026-12-22; the original inline invocations were not saved.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import chi4_analysis as ca


def binder(qbar: np.ndarray) -> float:
    m2 = float(np.mean(qbar**2))
    m4 = float(np.mean(qbar**4))
    return 1.0 - m4 / (3.0 * m2 * m2)


def measure_xi(q_grid: np.ndarray, L: int, Lsub: int) -> tuple[float, float]:
    n = q_grid.shape[0]
    Nsub = (L // Lsub) ** 3
    qbar = q_grid.reshape(n, Nsub).mean(axis=1)
    chi_sub = float((L**3) * np.var(qbar, ddof=1))
    fk = np.fft.fftn(q_grid - qbar[:, None, None, None], axes=(1, 2, 3))
    Sk = np.mean(np.abs(fk) ** 2, axis=0) / Nsub
    Sk1 = float((Sk[1, 0, 0] + Sk[0, 1, 0] + Sk[0, 0, 1]) / 3.0 * (Lsub**3))
    k1 = 2.0 * np.pi / L
    xi = float(np.sqrt(max(chi_sub / Sk1 - 1.0, 0.0)) / (2.0 * np.sin(k1 / 2.0))) if Sk1 > 0 else 0.0
    return chi_sub, xi
