#!/usr/bin/env python3
"""
SU(2) Gate 07 Runner & Continuum Extrapolation Closure Check (`runs/su2_gate07.json`):
- Precondition: `runs/su2_gate03.json`, `runs/su2_gate04.json`, `runs/su2_gate05.json`, and `runs/su2_gate06.json`
  must all exist with `status == "PASS"`.
- Runs `beta = 2.700` ensembles on `40^4` and `40x48^3` (or loads completed binaries in `build/su2_gate07_runs/`),
  extracts plaquette, Z2-odd torelon scale `a*sqrt(sigma)`, and `A1++` (`0++`) mass `a*m(0++)` with all precision
  and clearance gates.
- Performs the 3-point 2-parameter O(a^2*sigma) weighted linear continuum closure check on `{2.509, 2.600, 2.700}`
  (`dof = 1`), reporting:
    * `R_0` intercept, standard error, residual vector, and `chi2 / ndf`
    * Comparison against `3.781(23)` within `3.0 sigma`
    * Window-shift Hausman stability check when dropping `beta = 2.509` (`<= 3.0 sigma`)
    * Coarse `beta = 2.427` reported strictly as an unweighted out-of-sample deviation point (`~5.5-6%` below `R_0`).
"""
import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from su2_spectroscopy import load_su2_meas_bin, load_su2_meas_bins
from su2_gate06_runner import analyze_full_box, mem_available_gib, pick_safe_omp_threads, wait_for_safe_ram

ROOT = Path(__file__).resolve().parent.parent
SU2_JSON = ROOT / "configs" / "su2.json"
BIN_RUN = ROOT / "build" / "su2_run"
WORK = ROOT / "build" / "su2_gate07_runs"
OUT_G07 = ROOT / "runs" / "su2_gate07.json"


def git_head() -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ensure_run_chunked(
    label: str,
    Lt: int,
    L: int,
    beta: float,
    n_or: int,
    burn_in: int,
    n_meas_total: int,
    stride: int,
    base_seed: int,
    chunk_meas: int = 500,
    min_avail_gib: float = 8.0,
    reuse: bool = True,
) -> list[Path]:
    WORK.mkdir(parents=True, exist_ok=True)
    n_chunks = max(1, (n_meas_total + chunk_meas - 1) // chunk_meas)
    paths = []
    done = 0
    for c in range(n_chunks):
        nm = min(chunk_meas, n_meas_total - done)
        done += nm
        seed_hex = f"0x{base_seed + c + 1:012x}"
        out_bin = WORK / f"meas_{label}_c{c}_n{nm}_s{stride}.bin"
        if reuse and out_bin.exists():
            try:
                d = load_su2_meas_bin(out_bin)
                if d["n_meas"] == nm and d["Lt"] == Lt and d["L"] == L:
                    print(f"[reuse] {out_bin.name} ({nm} meas)")
                    paths.append(out_bin)
                    continue
            except Exception:
                pass
        wait_for_safe_ram(min_avail_gib=min_avail_gib)
        env = dict(os.environ)
        env.setdefault("OMP_NUM_THREADS", pick_safe_omp_threads())
        subprocess.run(
            [
                "nice", "-n", "15",
                str(BIN_RUN), str(Lt), str(L), f"{beta:.6f}", str(n_or),
                str(burn_in), str(nm), str(stride), "4", "10", "20", "0.5000", seed_hex, str(out_bin),
            ],
            cwd=ROOT,
            env=env,
            check=True,
        )
        paths.append(out_bin)
    return paths


def wls_linear_fit(xs: list[float], ys: list[float], y_ses: list[float]) -> dict:
    x = np.asarray(xs, dtype=np.float64)
    y = np.asarray(ys, dtype=np.float64)
    w = 1.0 / (np.asarray(y_ses, dtype=np.float64) ** 2)
    S = float(np.sum(w))
    Sx = float(np.sum(w * x))
    Sy = float(np.sum(w * y))
    Sxx = float(np.sum(w * x * x))
    Sxy = float(np.sum(w * x * y))
    det = S * Sxx - Sx * Sx
    r0 = (Sxx * Sy - Sx * Sxy) / det
    slope = (S * Sxy - Sx * Sy) / det
    r0_se = math.sqrt(Sxx / det)
    slope_se = math.sqrt(S / det)
    res = y - (r0 + slope * x)
    chi2 = float(np.sum(w * (res ** 2)))
    ndf = len(xs) - 2
    return {
        "R0": float(r0),
        "R0_se": float(r0_se),
        "slope_c": float(slope),
        "slope_c_se": float(slope_se),
        "residuals": res.tolist(),
        "chi2": chi2,
        "ndf": ndf,
        "chi2_ndf": chi2 / ndf if ndf > 0 else 0.0,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-meas-2700", type=int, default=5000)
    ap.add_argument("--stride-2700", type=int, default=4)
    ap.add_argument("--burn-2700", type=int, default=800)
    ap.add_argument("--chunk-meas", type=int, default=500)
    ap.add_argument("--min-avail-gib", type=float, default=8.0)
    ap.add_argument("--no-reuse", action="store_true")
    args = ap.parse_args()

    for req in ("su2_gate03.json", "su2_gate04.json", "su2_gate05.json", "su2_gate06.json"):
        gp = ROOT / "runs" / req
        if not gp.exists():
            raise RuntimeError(f"Precondition failed: missing {gp}")
        gd = json.loads(gp.read_text())
        if gd.get("status") != "PASS":
            raise RuntimeError(f"Precondition failed: {req} status={gd.get('status')!r}")

    cfg = json.loads(SU2_JSON.read_text())
    cfg_sha = sha256_file(SU2_JSON)
    prec = cfg["precision_prerequisites"]
    vol_rules = cfg["volume_and_stability_rules"]
    g7 = cfg["gate07"]
    t27 = g7["beta_2700_targets"]

    min_sl = int(prec["meff_min_plateau_slices"])
    max_psig = float(prec["meff_plateau_max_sigma"])

    p40 = ensure_run_chunked("2700_40x40", 40, 40, 2.700, 4, args.burn_2700, args.n_meas_2700, args.stride_2700, 0x2700404000, args.chunk_meas, args.min_avail_gib, not args.no_reuse)
    p48 = ensure_run_chunked("2700_40x48", 40, 48, 2.700, 4, args.burn_2700, args.n_meas_2700, args.stride_2700, 0x2700404800, args.chunk_meas, args.min_avail_gib, not args.no_reuse)

    r40 = analyze_full_box(load_su2_meas_bins(p40), 25, min_sl, max_psig)
    r48 = analyze_full_box(load_su2_meas_bins(p48), 25, min_sl, max_psig)

    g5_doc = json.loads((ROOT / "runs" / "su2_gate05.json").read_text())
    g6_doc = json.loads((ROOT / "runs" / "su2_gate06.json").read_text())

    # Assemble larger-volume primary ratios R(beta) = m(0++)/sqrt(sigma) vs x = a^2 * sigma
    # Include box-to-box volume spread in quadrature with single-box jackknife SE.
    r2509_s = g6_doc["measurements"]["ensembles"]["2.509_20x22^3"]
    r2509 = g6_doc["measurements"]["ensembles"]["2.509_20x26^3"]
    r2600_s = g6_doc["measurements"]["ensembles"]["2.600_30^4"]
    r2600 = g6_doc["measurements"]["ensembles"]["2.600_30x36^3"]

    spread_2509 = abs(
        float(r2509["ratios_shared_jackknife"]["m0_over_sqrt_sigma"]["value"])
        - float(r2509_s["ratios_shared_jackknife"]["m0_over_sqrt_sigma"]["value"])
    )
    spread_2600 = abs(
        float(r2600["ratios_shared_jackknife"]["m0_over_sqrt_sigma"]["value"])
        - float(r2600_s["ratios_shared_jackknife"]["m0_over_sqrt_sigma"]["value"])
    )

    pts = {
        "2.509": (
            float(r2509["torelon"]["a_sqrt_sigma_nambu_goto"]["value"]) ** 2,
            float(r2509["ratios_shared_jackknife"]["m0_over_sqrt_sigma"]["value"]),
            math.sqrt(float(r2509["ratios_shared_jackknife"]["m0_over_sqrt_sigma"]["se"]) ** 2 + spread_2509 ** 2),
        ),
        "2.600": (
            float(r2600["torelon"]["a_sqrt_sigma_nambu_goto"]["value"]) ** 2,
            float(r2600["ratios_shared_jackknife"]["m0_over_sqrt_sigma"]["value"]),
            math.sqrt(float(r2600["ratios_shared_jackknife"]["m0_over_sqrt_sigma"]["se"]) ** 2 + spread_2600 ** 2),
        ),
        "2.700": (
            float(r48["torelon"]["a_sqrt_sigma_nambu_goto"]["value"]) ** 2,
            float(r48["ratios_shared_jackknife"]["m0_over_sqrt_sigma"]["value"]),
            float(r48["ratios_shared_jackknife"]["m0_over_sqrt_sigma"]["se"]),
        ),
    }

    xs = [pts["2.509"][0], pts["2.600"][0], pts["2.700"][0]]
    ys = [pts["2.509"][1], pts["2.600"][1], pts["2.700"][1]]
    yses = [pts["2.509"][2], pts["2.600"][2], pts["2.700"][2]]
    fit3 = wls_linear_fit(xs, ys, yses)
    fit2 = wls_linear_fit(xs[1:], ys[1:], yses[1:])

    # Out-of-sample coarse point beta = 2.427 (zero weight)
    x_2427 = float(g5_doc["measurements"]["16x20^3"]["a_sqrt_sigma_nambu_goto"]["value"]) ** 2
    y_2427 = float(g5_doc["measurements"]["shared_ensemble_R0_beta_2427_L20"]["m0_over_sqrt_sigma"])
    yse_2427 = float(g5_doc["measurements"]["shared_ensemble_R0_beta_2427_L20"]["se_jk"])
    pred_2427 = fit3["R0"] + fit3["slope_c"] * x_2427

    checks = []

    def add_chk(name: str, val: float, sig: float, lim: float, mode: str = "le"):
        mult = val / sig
        passed = (mult <= lim) if mode == "le" else (mult >= lim)
        checks.append({
            "name": name,
            "value": float(val),
            "sigma": float(sig),
            "sigma_multiple": float(mult),
            "limit_sigma": float(lim),
            "pass": bool(passed),
        })

    for bkey, r in [("2.700_40^4", r40), ("2.700_40x48^3", r48)]:
        a1 = r["a1_0pp"]
        tor = r["torelon"]
        m0 = a1["a_m0_cosh"]
        ew = tor["a_Ew"]
        ng = tor["a_sqrt_sigma_nambu_goto"]
        add_chk(f"a_m0_rel_se_{bkey}", float(m0["rel_se"]), float(prec["a_m0_rel_se_max"]) / 3.0, 3.0, "le")
        add_chk(f"a_sqrt_sigma_rel_se_{bkey}", float(ng["rel_se"]), float(prec["a_sqrt_sigma_rel_se_max"]) / 3.0, 3.0, "le")
        clr = a1["interacting_pair_clearance"]
        add_chk(f"interacting_winding_pair_clearance_{bkey}", float(clr["diff_aEpair_minus_am0"]), float(clr["se_diff_jk"]), 3.0, "ge")
        ni_diff = 2.0 * float(ew["mass"]) - float(m0["mass"])
        ni_sig = math.sqrt(4.0 * (float(ew["se"]) ** 2) + float(m0["se"]) ** 2)
        add_chk(f"noninteracting_ditorelon_clearance_{bkey}", ni_diff, ni_sig, 3.0, "ge")
        add_chk(
            f"published_plaquette_match_{bkey}",
            abs(r["plaquette"]["value"] - float(t27["published_plaquette"])),
            math.sqrt(r["plaquette"]["se"] ** 2 + float(t27["published_plaquette_err"]) ** 2),
            3.0, "le",
        )
        add_chk(
            f"published_a_sqrt_sigma_match_{bkey}",
            abs(float(ng["value"]) - float(t27["published_a_sqrt_sigma"])),
            math.sqrt(float(ng["se"]) ** 2 + float(t27["published_a_sqrt_sigma_err"]) ** 2),
            3.0, "le",
        )
        add_chk(
            f"published_a_m0_match_{bkey}",
            abs(float(m0["mass"]) - float(t27["published_a_m0"])),
            math.sqrt(float(m0["se"]) ** 2 + float(t27["published_a_m0_err"]) ** 2),
            3.0, "le",
        )

    # Two-volume contamination null checks at beta = 2.700 (40^4 vs 40x48^3)
    two_vol_lim = float(vol_rules["two_volume_contamination_max_sigma"])
    ng40 = r40["torelon"]["a_sqrt_sigma_nambu_goto"]
    ng48 = r48["torelon"]["a_sqrt_sigma_nambu_goto"]
    add_chk(
        "two_volume_a_sqrt_sigma_null_2.700",
        abs(float(ng48["value"]) - float(ng40["value"])),
        math.sqrt(float(ng48["se"]) ** 2 + float(ng40["se"]) ** 2),
        two_vol_lim,
        "le",
    )
    m40 = r40["a1_0pp"]["a_m0_cosh"]
    m48 = r48["a1_0pp"]["a_m0_cosh"]
    add_chk(
        "two_volume_a_m0_null_2.700",
        abs(float(m48["mass"]) - float(m40["mass"])),
        math.sqrt(float(m48["se"]) ** 2 + float(m40["se"]) ** 2),
        two_vol_lim,
        "le",
    )

    # Continuum R0 closure check & window-shift Hausman stability test
    pub_r0 = float(g7["published_R0"])
    pub_r0_se = float(g7["published_R0_err"])
    add_chk(
        "continuum_R0_match_published",
        abs(fit3["R0"] - pub_r0),
        math.sqrt(fit3["R0_se"] ** 2 + pub_r0_se ** 2),
        float(g7["R0_match_max_sigma"]),
        "le",
    )
    hausman_se = math.sqrt(max(fit3["R0_se"] ** 2, abs(fit2["R0_se"] ** 2 - fit3["R0_se"] ** 2)))
    add_chk(
        "drop_2509_window_shift_stability",
        abs(fit2["R0"] - fit3["R0"]),
        hausman_se,
        float(g7["drop_2509_hausman_shift_max_sigma"]),
        "le",
    )

    failed = [c["name"] for c in checks if not c["pass"]]
    status = "PASS" if not failed else "STOP"

    art = {
        "gate": "gate07",
        "group": "SU(2)",
        "label": g7["label"],
        "git_commit": git_head(),
        "su2_config_sha256": cfg_sha,
        "beta": [2.509, 2.600, 2.700],
        "volumes": [[40, 40, 40, 40], [40, 48, 48, 48]],
        "sweeps": {
            "2.700_40^4": r40["a1_0pp"]["total_post_burnin_sweeps"],
            "2.700_40x48^3": r48["a1_0pp"]["total_post_burnin_sweeps"],
        },
        "tau_int": {
            "2.700_40^4_plaquette": r40["a1_0pp"]["tau_int_sweeps"]["plaquette"],
            "2.700_40^4_smeared_a1_loop": r40["a1_0pp"]["tau_int_sweeps"]["smeared_a1_loop"],
            "2.700_40x48^3_plaquette": r48["a1_0pp"]["tau_int_sweeps"]["plaquette"],
            "2.700_40x48^3_smeared_a1_loop": r48["a1_0pp"]["tau_int_sweeps"]["smeared_a1_loop"],
        },
        "measurements": {
            "beta_2700_ensembles": {"40^4": r40, "40x48^3": r48},
            "closure_fit_2509_2600_2700": fit3,
            "window_shift_2600_2700": fit2,
            "out_of_sample_unweighted_2427": {
                "a2_sigma": x_2427,
                "measured_R": y_2427,
                "measured_R_se": yse_2427,
                "linear_fit_extrapolation_at_2427": pred_2427,
                "curvature_deviation": y_2427 - pred_2427,
            },
        },
        "thresholds_copied": {
            "published_R0": pub_r0,
            "published_R0_err": pub_r0_se,
            "R0_match_max_sigma": float(g7["R0_match_max_sigma"]),
            "drop_2509_hausman_shift_max_sigma": float(g7["drop_2509_hausman_shift_max_sigma"]),
            "beta_2700_targets": t27,
            "two_volume_contamination_max_sigma": float(vol_rules["two_volume_contamination_max_sigma"]),
        },
        "checks": checks,
        "status": status,
        "failed_criteria": failed,
    }
    OUT_G07.write_text(json.dumps(art, indent=2) + "\n")
    print(f"[gate07] Wrote {OUT_G07}: status={status}, R0={fit3['R0']:.4f} +- {fit3['R0_se']:.4f}, chi2/ndf={fit3['chi2_ndf']:.3f}")
    if status != "PASS":
        sys.exit(1)


if __name__ == "__main__":
    main()
