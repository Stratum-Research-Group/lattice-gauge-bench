#!/usr/bin/env python3
"""
Reproducible finite-size scaling (FSS) analysis for the Nt=4 SU(2)
Polyakov-loop study (docs/nt4-polyakov-fss.md).

Reads the 15-point (beta, L, xi_2nd/L, err) grid from the CH41 binned
jackknife measurements and runs:
  1. nu-free quadratic and linear FSS fits (15 points)
  2. nu-fixed (3D Ising nu = 0.629971) linear, quadratic, and L^-omega fits
"""

import numpy as np
from scipy.optimize import curve_fit

NU_ISING = 0.629971
OMEGA_ISING = 0.830

# 15-point grid: (beta, L, xi_2nd/L, binned_jackknife_err)
GRID_15 = [
    (2.290, 16, 0.485, 0.019),
    (2.290, 24, 0.388, 0.017),
    (2.290, 32, 0.331, 0.030),
    (2.293, 16, 0.559, 0.010),
    (2.293, 24, 0.465, 0.017),
    (2.293, 32, 0.351, 0.009),
    (2.296, 16, 0.605, 0.011),
    (2.296, 24, 0.514, 0.016),
    (2.296, 32, 0.484, 0.011),
    (2.298, 16, 0.657, 0.012),
    (2.298, 24, 0.589, 0.017),
    (2.298, 32, 0.585, 0.012),
    (2.300, 16, 0.699, 0.021),
    (2.300, 24, 0.716, 0.013),
    (2.300, 32, 0.739, 0.037),
]


def f_lin(X, bc, nu, c0, c1):
    b, L = X
    return c0 + c1 * (b - bc) * (L ** (1.0 / nu))


def f_quad(X, bc, nu, c0, c1, c2):
    b, L = X
    x = (b - bc) * (L ** (1.0 / nu))
    return c0 + c1 * x + c2 * x**2


def f_lin_fixed(X, bc, c0, c1):
    b, L = X
    return c0 + c1 * (b - bc) * (L ** (1.0 / NU_ISING))


def f_quad_fixed(X, bc, c0, c1, c2):
    b, L = X
    x = (b - bc) * (L ** (1.0 / NU_ISING))
    return c0 + c1 * x + c2 * x**2


def f_corr_fixed(X, bc, c0, c1, d):
    b, L = X
    x = (b - bc) * (L ** (1.0 / NU_ISING))
    return c0 + c1 * x + d * (L ** (-OMEGA_ISING))


def main():
    b_arr = np.array([p[0] for p in GRID_15])
    L_arr = np.array([p[1] for p in GRID_15], dtype=float)
    y_arr = np.array([p[2] for p in GRID_15])
    e_arr = np.array([p[3] for p in GRID_15])

    print("=== 1. nu-free FSS fits (15 points) ===")
    for name, fn, p0 in [
        ("Linear FSS (4 params, 11 dof)", f_lin, [2.298, 0.63, 0.60, 1.0]),
        ("Quadratic FSS (5 params, 10 dof)", f_quad, [2.298, 0.63, 0.60, 1.0, 0.0]),
    ]:
        popt, pcov = curve_fit(
            fn, (b_arr, L_arr), y_arr, sigma=e_arr, absolute_sigma=True, p0=p0, maxfev=20000
        )
        perr = np.sqrt(np.diag(pcov))
        corr = pcov[0, 1] / (perr[0] * perr[1])
        chi2 = np.sum(((y_arr - fn((b_arr, L_arr), *popt)) / e_arr) ** 2)
        dof = len(y_arr) - len(popt)
        print(
            f"  {name}: beta_c={popt[0]:.4f}+-{perr[0]:.4f}, "
            f"nu={popt[1]:.3f}+-{perr[1]:.3f}, corr={corr:.3f}, "
            f"chi2/dof={chi2/dof:.2f} (chi2={chi2:.2f}, dof={dof})"
        )

    print("\n=== 2. nu-fixed (3D Ising nu=0.629971) FSS fits (15 points) ===")
    for name, fn, p0 in [
        ("Linear, fixed nu", f_lin_fixed, [2.2986, 0.60, 1.0]),
        ("Quadratic, fixed nu", f_quad_fixed, [2.2986, 0.60, 1.0, 0.0]),
        ("Linear + L^-omega (omega=0.830), fixed nu", f_corr_fixed, [2.2986, 0.60, 1.0, 0.0]),
    ]:
        popt, pcov = curve_fit(
            fn, (b_arr, L_arr), y_arr, sigma=e_arr, absolute_sigma=True, p0=p0, maxfev=20000
        )
        perr = np.sqrt(np.diag(pcov))
        chi2 = np.sum(((y_arr - fn((b_arr, L_arr), *popt)) / e_arr) ** 2)
        dof = len(y_arr) - len(popt)
        print(
            f"  {name}: beta_c={popt[0]:.4f}+-{perr[0]:.4f}, "
            f"chi2/dof={chi2/dof:.2f} (chi2={chi2:.2f}, dof={dof})"
        )


if __name__ == "__main__":
    main()
