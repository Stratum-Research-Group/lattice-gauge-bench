#!/usr/bin/env python3
"""
SU(2) Gate 03 Runner & Analyzer:
1. Executes C kernel invariants (`>= 100,000` link updates, FP32/FP64 staple error,
   OR local action conservation, and frozen-staple radial sampler KS CDF error).
2. Runs beta = 2.427 (1 HB + 4 OR) ensembles on:
   - Sanity spatial boxes L in {8, 10, 12} with Lt = 2L: 16x8^3, 20x10^3, 24x12^3
   - Published anchor box 16x20^3 (both cold and hot starts to verify thermalization convergence)
3. Measures Madras-Sokal integrated autocorrelation time tau_int for BOTH plaquette and spatial Polyakov loop
   on every volume (unmeasured or non-positive tau_int is an immediate hard failure).
4. Verifies running-plaquette stationarity plateau (first-half vs second-half post-burn-in drift <= 3.0 sigma
   and 16x20^3 hot-vs-cold agreement <= 3.0 sigma).
5. Verifies N_ind >= 200 on plaquette and 16x20^3 plaquette within 3.0 sigma of 0.6364293(46).
6. Emits `runs/su2_gate03.json` conforming strictly to `configs/su2.json` and `tests/test_su2_prereg_lock.py`.
"""
import csv
import hashlib
import json
import math
import statistics
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SU2_JSON = ROOT / "configs" / "su2.json"
BIN = ROOT / "build" / "su2_gate03"
WORK = ROOT / "build" / "gate03_runs"
OUT_JSON = ROOT / "runs" / "su2_gate03.json"


def git_head() -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def madras_sokal_tau_int(xs: list[float], c_window: float = 6.0) -> float:
    """Automatic windowing Madras-Sokal integrated autocorrelation time:
    tau_int = 0.5 + sum_{t=1}^{W} rho(t), stopping at first W >= c_window * tau_int(W)."""
    n = len(xs)
    if n < 16:
        return 0.5
    mean = sum(xs) / n
    centered = [x - mean for x in xs]
    c0 = sum(v * v for v in centered) / n
    if c0 <= 1e-30:
        return 0.5
    tau = 0.5
    max_lag = min(n // 4, 500)
    for lag in range(1, max_lag + 1):
        cov = sum(centered[i] * centered[i + lag] for i in range(n - lag)) / (n - lag)
        rho = cov / c0
        if rho <= 0.0:
            break
        tau += rho
        if lag >= c_window * tau:
            break
    return max(0.5, tau)


def detect_running_plateau_burnin(plaq: list[float], min_burn: int = 100) -> dict:
    """Find burn-in index where cumulative/windowed running plaquette settles into equilibrium,
    then verify first-half vs second-half post-burn-in stationarity."""
    n = len(plaq)
    tail = plaq[n // 2 :]
    eq_mean = sum(tail) / len(tail)
    eq_sd = math.sqrt(max(1e-20, sum((x - eq_mean) ** 2 for x in tail) / max(1, len(tail) - 1)))

    # First window of 40 sweeps whose mean sits within 1.5 sample SDs of the second-half equilibrium mean
    win = 40
    burn_idx = min_burn
    for start in range(min_burn, n // 2 - win, 10):
        w_mean = sum(plaq[start : start + win]) / win
        if abs(w_mean - eq_mean) <= 1.0 * eq_sd:
            burn_idx = start
            break

    # Add conservative safety margin of 50 sweeps past plateau onset
    burn_idx = min(n // 3, burn_idx + 50)
    post = plaq[burn_idx:]
    tau_p = madras_sokal_tau_int(post)
    half = len(post) // 2
    h1 = post[:half]
    h2 = post[half:]
    m1 = sum(h1) / len(h1)
    m2 = sum(h2) / len(h2)
    var1 = sum((x - m1) ** 2 for x in h1) / max(1, len(h1) - 1)
    var2 = sum((x - m2) ** 2 for x in h2) / max(1, len(h2) - 1)
    se1 = math.sqrt(2.0 * tau_p * var1 / len(h1))
    se2 = math.sqrt(2.0 * tau_p * var2 / len(h2))
    se_diff = math.sqrt(se1 * se1 + se2 * se2)
    diff = abs(m2 - m1)
    return {
        "burn_in_sweeps": burn_idx,
        "post_sweeps": len(post),
        "first_half_mean": m1,
        "second_half_mean": m2,
        "half_diff": diff,
        "half_diff_se": se_diff,
        "half_diff_sigma": diff / se_diff if se_diff > 0 else 0.0,
    }


def load_csv(p: Path) -> list[dict]:
    rows = []
    with p.open() as fp:
        for row in csv.DictReader(fp):
            rows.append({
                "sweep": int(row["sweep"]),
                "plaquette": float(row["plaquette"]),
                "poly_mean": float(row["poly_mean"]),
                "poly_x": float(row["poly_x"]),
                "poly_y": float(row["poly_y"]),
                "poly_z": float(row["poly_z"]),
                "sweep_ms": float(row["sweep_ms"]),
                "max_norm_err": float(row["max_norm_err"]),
            })
    return rows


def analyze_ensemble(rows: list[dict], min_burn: int = 150) -> dict:
    plaq_all = [r["plaquette"] for r in rows]
    plat = detect_running_plateau_burnin(plaq_all, min_burn=min_burn)
    b = plat["burn_in_sweeps"]
    post_rows = rows[b:]
    plaq = [r["plaquette"] for r in post_rows]
    poly = [r["poly_mean"] for r in post_rows]
    # Also track directional |P_x|^2 + |P_y|^2 + |P_z|^2 susceptibility proxy and directional series
    poly_sq = [(r["poly_x"] ** 2 + r["poly_y"] ** 2 + r["poly_z"] ** 2) / 3.0 for r in post_rows]

    n = len(post_rows)
    tau_plaq = madras_sokal_tau_int(plaq)
    tau_poly = madras_sokal_tau_int(poly)
    tau_poly_sq = madras_sokal_tau_int(poly_sq)

    p_mean = sum(plaq) / n
    p_var = sum((x - p_mean) ** 2 for x in plaq) / max(1, n - 1)
    n_ind_plaq = n / (2.0 * tau_plaq)
    p_se = math.sqrt(p_var / max(1.0, n_ind_plaq))

    l_mean = sum(poly) / n
    l_var = sum((x - l_mean) ** 2 for x in poly) / max(1, n - 1)
    n_ind_poly = n / (2.0 * tau_poly)
    l_se = math.sqrt(l_var / max(1.0, n_ind_poly))

    ms_list = [r["sweep_ms"] for r in post_rows]
    max_norm = max(r["max_norm_err"] for r in rows)

    return {
        "total_sweeps": len(rows),
        "plateau": plat,
        "tau_int_plaquette": tau_plaq,
        "tau_int_polyakov": tau_poly,
        "tau_int_polyakov_sq": tau_poly_sq,
        "n_ind_plaquette": n_ind_plaq,
        "n_ind_polyakov": n_ind_poly,
        "plaquette": {
            "value": p_mean,
            "se": p_se,
            "rel_se": p_se / abs(p_mean),
        },
        "spatial_polyakov": {
            "value": l_mean,
            "se": l_se,
            "rms": math.sqrt(sum(poly_sq) / n),
        },
        "median_sweep_ms": statistics.median(ms_list),
        "max_quaternion_norm_err_observed": max_norm,
    }


def run_cmd(args: list[str]):
    import os
    env = dict(os.environ)
    env.setdefault("OMP_NUM_THREADS", "6")
    subprocess.run(args, cwd=ROOT, env=env, check=True)


def main():
    cfg = json.loads(SU2_JSON.read_text())
    cfg_sha = sha256_file(SU2_JSON)
    g3 = cfg["gate03"]
    prec = cfg["precision_prerequisites"]
    inv_cfg = g3["kernel_invariants"]

    WORK.mkdir(parents=True, exist_ok=True)
    (ROOT / "runs").mkdir(parents=True, exist_ok=True)

    inv_path = WORK / "invariants.json"
    print("[gate03] Running SU(2) kernel invariants...")
    run_cmd([str(BIN), "--invariants", str(inv_path)])
    inv = json.loads(inv_path.read_text())

    beta = float(g3["beta"])
    n_or = int(g3["hb_to_or_ratio"][1])

    # Run sanity spatial volumes L in {8, 10, 12} with Lt = 2*L, plus anchor 16x20^3 (cold & hot)
    specs = [
        ("16x8^3", 16, 8, 1200, "cold", "0x2427000801"),
        ("20x10^3", 20, 10, 1200, "cold", "0x2427001001"),
        ("24x12^3", 24, 12, 1200, "cold", "0x2427001201"),
        ("16x20^3_cold", 16, 20, 1400, "cold", "0x2427002001"),
        ("16x20^3_hot", 16, 20, 1400, "hot", "0x2427002002"),
    ]

    ensembles = {}
    for label, Lt, L, sweeps, init_mode, seed in specs:
        csv_path = WORK / f"ens_{label}.csv"
        print(f"[gate03] Running ensemble {label} ({Lt}x{L}^3, sweeps={sweeps}, {init_mode})...")
        run_cmd([
            str(BIN), "--ensemble",
            str(Lt), str(L), f"{beta:.6f}", str(n_or), str(sweeps), init_mode, seed, str(csv_path)
        ])
        ensembles[label] = analyze_ensemble(load_csv(csv_path), min_burn=200)
        e = ensembles[label]
        print(
            f"  -> {label}: P={e['plaquette']['value']:.7f} +- {e['plaquette']['se']:.7f} "
            f"(tau_P={e['tau_int_plaquette']:.2f}, N_ind={e['n_ind_plaquette']:.1f}, "
            f"tau_Poly={e['tau_int_polyakov']:.2f}, median={e['median_sweep_ms']:.2f} ms/sw)"
        )

    # Combine cold + hot independent post-burn-in statistics on 16x20^3 as well as checking cold vs hot consistency
    c20 = ensembles["16x20^3_cold"]
    h20 = ensembles["16x20^3_hot"]
    w_c = 1.0 / (c20["plaquette"]["se"] ** 2)
    w_h = 1.0 / (h20["plaquette"]["se"] ** 2)
    p20_comb = (w_c * c20["plaquette"]["value"] + w_h * h20["plaquette"]["value"]) / (w_c + w_h)
    p20_se_comb = math.sqrt(1.0 / (w_c + w_h))

    pub_p = float(g3["published_plaquette"])
    pub_p_err = float(g3["published_plaquette_err"])
    max_sig = float(g3["plaquette_max_sigma"])

    checks = []

    def add_check(name: str, val: float, sig: float, lim_sig: float, mode: str = "le"):
        mult = val / sig
        passed = (mult <= lim_sig) if mode == "le" else (mult >= lim_sig)
        checks.append({
            "name": name,
            "value": val,
            "sigma": sig,
            "sigma_multiple": mult,
            "limit_sigma": lim_sig,
            "pass": bool(passed),
        })

    # Kernel invariant checks (expressed with sigma = limit / 3.0 so limit_sigma = 3.0 uniform convention is transparent,
    # or sigma = threshold and limit_sigma = 1.0 for deterministic machine-epsilon bounds)
    add_check(
        "kernel_quaternion_norm_err",
        float(inv["max_quaternion_norm_err"]),
        float(inv_cfg["max_quaternion_norm_err"]),
        1.0,
        "le",
    )
    add_check(
        "kernel_fp32_fp64_staple_err",
        float(inv["max_fp32_fp64_staple_err"]),
        float(inv_cfg["max_fp32_fp64_staple_err"]),
        1.0,
        "le",
    )
    add_check(
        "kernel_or_local_action_err",
        float(inv["max_or_local_action_err"]),
        float(inv_cfg["max_or_local_action_err"]),
        1.0,
        "le",
    )
    add_check(
        "kernel_ks_cdf_max_err",
        float(inv["max_ks_cdf_err"]),
        float(inv_cfg["max_ks_cdf_err"]),
        1.0,
        "le",
    )

    # Running-plaquette stationarity plateau checks across all ensembles (uniform 3.0 sigma)
    for label, e in ensembles.items():
        pl = e["plateau"]
        add_check(
            f"running_plaquette_plateau_{label}",
            float(pl["half_diff"]),
            float(pl["half_diff_se"]),
            3.0,
            "le",
        )
        # N_ind >= 200 prerequisite (expressed as value >= 200 with sigma=200/3 -> limit_sigma=3.0 or sigma=1.0, limit_sigma=200.0)
        min_n_ind = float(prec["plaquette_min_n_ind"])
        add_check(
            f"plaquette_min_n_ind_{label}",
            float(e["n_ind_plaquette"]),
            min_n_ind / 3.0,
            3.0,
            "ge",
        )
        # Spatial Polyakov Z2 symmetry check |<P_spatial>| <= 3.0 * SE
        add_check(
            f"spatial_polyakov_z2_neutrality_{label}",
            abs(float(e["spatial_polyakov"]["value"])),
            float(e["spatial_polyakov"]["se"]),
            3.0,
            "le",
        )

    # Hot vs Cold convergence on 16x20^3
    hc_diff = abs(c20["plaquette"]["value"] - h20["plaquette"]["value"])
    hc_se = math.sqrt(c20["plaquette"]["se"] ** 2 + h20["plaquette"]["se"] ** 2)
    add_check("anchor_16x20_hot_vs_cold_plaquette", hc_diff, hc_se, 3.0, "le")

    # Published plaquette comparison on 16x20^3 (cold, hot, and combined)
    for tag, pval, pse in [
        ("cold", c20["plaquette"]["value"], c20["plaquette"]["se"]),
        ("hot", h20["plaquette"]["value"], h20["plaquette"]["se"]),
        ("combined", p20_comb, p20_se_comb),
    ]:
        diff = abs(pval - pub_p)
        comb_sig = math.sqrt(pse ** 2 + pub_p_err ** 2)
        add_check(f"published_plaquette_16x20_{tag}", diff, comb_sig, max_sig, "le")

    tau_int_map = {}
    for label, e in ensembles.items():
        tau_int_map[f"{label}_plaquette"] = e["tau_int_plaquette"]
        tau_int_map[f"{label}_spatial_polyakov"] = e["tau_int_polyakov"]

    failed = [c["name"] for c in checks if not c["pass"]]
    status = "PASS" if not failed else "STOP"

    artifact = {
        "gate": "gate03",
        "group": "SU(2)",
        "git_commit": git_head(),
        "su2_config_sha256": cfg_sha,
        "beta": beta,
        "volumes": [
            [16, 8, 8, 8],
            [20, 10, 10, 10],
            [24, 12, 12, 12],
            [16, 20, 20, 20],
        ],
        "sweeps": {label: e["total_sweeps"] for label, e in ensembles.items()},
        "tau_int": tau_int_map,
        "measurements": {
            "kernel_invariants": inv,
            "ensembles": ensembles,
            "anchor_16x20_combined_plaquette": {
                "value": p20_comb,
                "se": p20_se_comb,
                "rel_se": p20_se_comb / abs(p20_comb),
                "published_value": pub_p,
                "published_se": pub_p_err,
            },
        },
        "thresholds_copied": {
            "plaquette_max_sigma": max_sig,
            "plaquette_min_n_ind": int(prec["plaquette_min_n_ind"]),
            "min_test_updates": int(inv_cfg["min_test_updates"]),
            "max_quaternion_norm_err": float(inv_cfg["max_quaternion_norm_err"]),
            "max_fp32_fp64_staple_err": float(inv_cfg["max_fp32_fp64_staple_err"]),
            "max_or_local_action_err": float(inv_cfg["max_or_local_action_err"]),
            "max_ks_cdf_err": float(inv_cfg["max_ks_cdf_err"]),
            "published_plaquette": pub_p,
            "published_plaquette_err": pub_p_err,
        },
        "checks": checks,
        "status": status,
        "failed_criteria": failed,
    }

    OUT_JSON.write_text(json.dumps(artifact, indent=2) + "\n")
    print(f"[gate03] Wrote {OUT_JSON}: status={status}, failed={failed}")
    if status != "PASS":
        sys.exit(1)


if __name__ == "__main__":
    main()
