#!/usr/bin/env python3
"""
RECONSTRUCTED: Pairwise local log-log slope -d(ln xi)/d(ln t_red) on 4x32^3.

This script is a reconstruction of the inline Python diagnostic run on
2026-12-20; the original inline invocation was not saved.
"""

from __future__ import annotations

import numpy as np


def pairwise_slopes(betas, t_red, xi, xi_e):
    for i in range(len(betas) - 1):
        dln_t = np.log(t_red[i + 1]) - np.log(t_red[i])
        dln_xi = np.log(xi[i + 1]) - np.log(xi[i])
        slope = -dln_xi / dln_t
        err = np.sqrt((xi_e[i] / xi[i]) ** 2 + (xi_e[i + 1] / xi[i + 1]) ** 2) / abs(dln_t)
        print(f"{betas[i]:.2f} -> {betas[i+1]:.2f}: nu_eff = {slope:.3f} +- {err:.3f}")
