#!/usr/bin/env python3
"""
Reproducible finite-size scaling (FSS) analysis for the Nt=4 SU(2)
Polyakov-loop study (docs/nt4-polyakov-fss.md).

Reads the (beta, L, xi_2nd_over_L, err) table from --input CSV, runs:
  1. nu-free quadratic and linear FSS fits
  2. nu-fixed (3D Ising nu = 0.629971) linear, quadratic, and L^-omega fits
and writes results + a run manifest JSON next to --out.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

import provenance

NU_ISING = 0.629971
OMEGA_ISING = 0.830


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


def load_grid(csv_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    bs, Ls, ys, es = [], [], [], []
    with csv_path.open(newline="") as f:
        for row in csv.DictReader(f):
            bs.append(float(row["beta"]))
            Ls.append(float(row["L"]))
            ys.append(float(row["xi_2nd_over_L"]))
            es.append(float(row["err"]))
    return np.array(bs), np.array(Ls), np.array(ys), np.array(es)


def main() -> None:
    parser = argparse.ArgumentParser(description="Nt=4 Polyakov-loop FSS analysis")
    parser.add_argument("--input", type=Path, default=Path("runs/nt4_poly_grid15.csv"))
    parser.add_argument("--out", type=Path, default=Path("runs/nt4_poly_fss_results.json"))
    args = parser.parse_args()

    run_id = provenance.generate_ulid()
    started_at = provenance.iso_now()
    b_arr, L_arr, y_arr, e_arr = load_grid(args.input)

    numbers: dict[str, object] = {}
    results: dict[str, object] = {"nu_free": {}, "nu_fixed": {}}

    print("=== 1. nu-free FSS fits ===")
    for key, name, fn, p0 in [
        ("linear", "Linear FSS (4 params, 11 dof)", f_lin, [2.298, 0.63, 0.60, 1.0]),
        ("quadratic", "Quadratic FSS (5 params, 10 dof)", f_quad, [2.298, 0.63, 0.60, 1.0, 0.0]),
    ]:
        popt, pcov = curve_fit(
            fn, (b_arr, L_arr), y_arr, sigma=e_arr, absolute_sigma=True, p0=p0, maxfev=20000
        )
        perr = np.sqrt(np.diag(pcov))
        corr = float(pcov[0, 1] / (perr[0] * perr[1]))
        chi2 = float(np.sum(((y_arr - fn((b_arr, L_arr), *popt)) / e_arr) ** 2))
        dof = int(len(y_arr) - len(popt))
        results["nu_free"][key] = {
            "beta_c": float(popt[0]),
            "beta_c_err": float(perr[0]),
            "nu": float(popt[1]),
            "nu_err": float(perr[1]),
            "corr_beta_c_nu": corr,
            "chi2": chi2,
            "dof": dof,
            "chi2_per_dof": chi2 / dof,
        }
        numbers[f"nu_free_{key}_nu"] = {"value": round(float(popt[1]), 4), "err": round(float(perr[1]), 4), "units": "dimensionless"}
        numbers[f"nu_free_{key}_beta_c"] = {"value": round(float(popt[0]), 5), "err": round(float(perr[0]), 5), "units": "dimensionless"}
        print(
            f"  {name}: beta_c={popt[0]:.4f}+-{perr[0]:.4f}, "
            f"nu={popt[1]:.3f}+-{perr[1]:.3f}, corr={corr:.3f}, "
            f"chi2/dof={chi2/dof:.2f} (chi2={chi2:.2f}, dof={dof})"
        )

    print("\n=== 2. nu-fixed (3D Ising nu=0.629971) FSS fits ===")
    for key, name, fn, p0 in [
        ("linear", "Linear, fixed nu", f_lin_fixed, [2.2986, 0.60, 1.0]),
        ("quadratic", "Quadratic, fixed nu", f_quad_fixed, [2.2986, 0.60, 1.0, 0.0]),
        ("linear_omega", "Linear + L^-omega (omega=0.830), fixed nu", f_corr_fixed, [2.2986, 0.60, 1.0, 0.0]),
    ]:
        popt, pcov = curve_fit(
            fn, (b_arr, L_arr), y_arr, sigma=e_arr, absolute_sigma=True, p0=p0, maxfev=20000
        )
        perr = np.sqrt(np.diag(pcov))
        chi2 = float(np.sum(((y_arr - fn((b_arr, L_arr), *popt)) / e_arr) ** 2))
        dof = int(len(y_arr) - len(popt))
        results["nu_fixed"][key] = {
            "beta_c": float(popt[0]),
            "beta_c_err": float(perr[0]),
            "chi2": chi2,
            "dof": dof,
            "chi2_per_dof": chi2 / dof,
        }
        numbers[f"nu_fixed_{key}_beta_c"] = {"value": round(float(popt[0]), 5), "err": round(float(perr[0]), 5), "units": "dimensionless"}
        print(
            f"  {name}: beta_c={popt[0]:.4f}+-{perr[0]:.4f}, "
            f"chi2/dof={chi2/dof:.2f} (chi2={chi2:.2f}, dof={dof})"
        )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(results, indent=2) + "\n")

    manifest_path = args.out.with_suffix(".manifest.json")
    provenance.write_manifest(
        manifest_path,
        run_id=run_id,
        started_at=started_at,
        finished_at=provenance.iso_now(),
        kind="analysis",
        name="poly_fss_analysis.py",
        binary_path=Path(__file__).resolve(),
        inputs=[args.input],
        outputs=[args.out],
        numbers=numbers,
        status="ok",
    )
    print(f"\nmanifest: {manifest_path}")


if __name__ == "__main__":
    main()
