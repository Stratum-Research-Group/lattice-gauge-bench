#!/usr/bin/env python3
"""RECONSTRUCTED from chat transcript: 2-state diagonal-error drainage fit on 2.600 torelon meff_cosh."""
import json
import math
import numpy as np
from scipy.optimize import curve_fit

with open("runs/su2_gate06.json") as f:
    d = json.load(f)

def ng_sigma(ew, L):
    a, b, c = L**2, -math.pi / 3.0, -ew**2
    return math.sqrt((-b + math.sqrt(b**2 - 4 * a * c)) / (2 * a))

for vol, L in [("2.600_30^4", 30), ("2.600_30x36^3", 36)]:
    tor = d["measurements"]["ensembles"][vol]["torelon"]
    tbl = tor["meff_table_torelon"]
    t = np.array([row["t"] for row in tbl], dtype=float)
    m = np.array([row["meff_cosh"] for row in tbl], dtype=float)
    se = np.array([row["meff_cosh_se"] for row in tbl], dtype=float)
    mask = np.isfinite(m) & np.isfinite(se) & (t <= 9)
    t, m, se = t[mask], m[mask], se[mask]
    popt, pcov = curve_fit(
        lambda x, e0, a, de: e0 + a * np.exp(-de * x),
        t, m, sigma=se, absolute_sigma=True,
        p0=[m[-1], 0.1, 0.8], bounds=([0, 0, 0.05], [2.0, 2.0, 3.0]), maxfev=5000,
    )
    perr = np.sqrt(np.diag(pcov))
    print(f"{vol}: E0={popt[0]:.5f} +/- {perr[0]:.5f}, a*sqrt(sigma)={ng_sigma(popt[0], L):.5f}")
