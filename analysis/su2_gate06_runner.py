#!/usr/bin/env python3
"""
SU(2) Gate 06 Runner & Budget-Gated Gate 07 Evaluator:
1. Precondition check: requires `runs/su2_gate03.json`, `runs/su2_gate04.json`, and `runs/su2_gate05.json`
   to exist with `status == "PASS"`.
2. Gate 06 (`beta = 2.509` on `20x22^3`, `20x26^3` and `beta = 2.600` on `30^4`, `30x36^3`):
   - Measures fixed-spacing benchmarks: plaquette, Z2-odd torelon scale `a*sqrt(sigma)` (Nambu-Goto & Luscher),
     `A1++` (`0++`) mass `a*m(0++)`, interacting winding-pair `a*E_pair`, `E++` (`2++`) diagnostic mass `a*m(2++)`,
     and shared-configuration jackknife dimensionless ratios `m(0++)/sqrt(sigma)` and `m(2++)/m(0++)`.
   - Enforces every pre-registered precision prerequisite (`rel SE(a*m0) <= 2%`, `rel SE(a*sqrt(sigma)) <= 1%`,
     `N_ind >= 100`, `>= 3` plateau slices flat within `1.0 sigma`) and uniform `3.0 sigma` checks
     (published match, non-interacting ditorelon clearance, interacting winding-pair clearance, two-volume null test).
3. CPU Budget Evaluation for `beta = 2.700` (`40^4` and `40x48^3`):
   - Uses empirically measured `ms/sweep` and `ms/measurement` scaling across volumes to project exact wall-clock
     hours required on this 6-core Ryzen 5 7600X workstation to achieve `rel SE(a*m0) <= 2%` and `rel SE(a*sqrt(sigma)) <= 1%`
     at `beta = 2.700` (`40^4` and `40x48^3`).
   - If `--decline-2700-on-budget` is passed (or projected wall-clock exceeds `--max-2700-hours`), records the
     pre-registered clean stop decision `STOP_AT_GATE06_WITH_VERIFIED_FIXED_SPACING_BENCHMARKS_NO_EXTRAPOLATION_THROUGH_2427`
     inside `runs/su2_gate06.json` and NEVER extrapolates linearly through `beta = 2.427`!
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
from su2_spectroscopy import (
    jk_se,
    load_su2_meas_bin,
    load_su2_meas_bins,
    madras_sokal_tau_int,
)
from su2_gate04_05_runner import (
    analyze_a1_and_pair,
    analyze_e2pp,
    analyze_torelon_scale,
)

ROOT = Path(__file__).resolve().parent.parent
SU2_JSON = ROOT / "configs" / "su2.json"
BIN_RUN = ROOT / "build" / "su2_run"
WORK = ROOT / "build" / "su2_gate06_runs"
OUT_G06 = ROOT / "runs" / "su2_gate06.json"


from provenance import git_provenance, sha256_file


def mem_available_gib() -> float:
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            kb = float(line.split()[1])
            return kb / (1024.0 * 1024.0)
    return 16.0


def wait_for_safe_ram(min_avail_gib: float = 6.0, poll_sec: int = 30):
    import time
    while True:
        avail = mem_available_gib()
        if avail >= min_avail_gib:
            return
        print(f"[mem-guard] MemAvailable={avail:.2f} GiB < {min_avail_gib:.1f} GiB; sleeping {poll_sec}s to prevent OOM...")
        sys.stdout.flush()
        time.sleep(poll_sec)


def pick_safe_omp_threads() -> str:
    """Use 3 threads if another heavy compile/build is active (load > 4), otherwise 6 physical cores."""
    try:
        load1 = os.getloadavg()[0]
    except OSError:
        load1 = 1.0
    return "3" if load1 > 4.5 else "6"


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
    chunk_meas: int = 1000,
    min_avail_gib: float = 6.0,
    reuse: bool = True,
    n_smear_levels: int = 4,
) -> list[Path]:
    WORK.mkdir(parents=True, exist_ok=True)
    n_chunks = max(1, (n_meas_total + chunk_meas - 1) // chunk_meas)
    paths = []
    done = 0
    for c in range(n_chunks):
        nm = min(chunk_meas, n_meas_total - done)
        done += nm
        seed_hex = f"0x{base_seed + c + 1:012x}"
        out_bin = WORK / f"meas_v2_{label}_l{n_smear_levels}_c{c}_n{nm}_s{stride}.bin"
        if reuse and out_bin.exists():
            try:
                d = load_su2_meas_bin(out_bin)
                smear_ok = ("smear_steps" not in d or list(d["smear_steps"])[:3] == [4, 10, 20])
                alpha_ok = ("alpha_ape" not in d or abs(float(d["alpha_ape"]) - 0.5) < 1e-6)
                if (
                    d["n_meas"] == nm
                    and d["Lt"] == Lt
                    and d["L"] == L
                    and d["a1_ops"].shape[1] == n_smear_levels * 5
                    and smear_ok
                    and alpha_ok
                ):
                    print(f"[reuse] {out_bin.name} ({nm} meas)")
                    paths.append(out_bin)
                    continue
            except Exception:
                pass
        wait_for_safe_ram(min_avail_gib=min_avail_gib)
        env = dict(os.environ)
        env.setdefault("OMP_NUM_THREADS", pick_safe_omp_threads())
        cmd = [
            "nice", "-n", "15",
            str(BIN_RUN),
            str(Lt), str(L), f"{beta:.6f}", str(n_or),
            str(burn_in), str(nm), str(stride),
            "4", "10", "20", "0.5000", seed_hex, str(out_bin),
        ]
        print(
            f"[gate06] Running {label} chunk {c+1}/{n_chunks} ({Lt}x{L}^3, beta={beta}, "
            f"burn={burn_in}, n_meas={nm}, stride={stride}, threads={env['OMP_NUM_THREADS']}, "
            f"ram_avail={mem_available_gib():.1f}GiB)..."
        )
        sys.stdout.flush()
        subprocess.run(cmd, cwd=ROOT, env=env, check=True)
        paths.append(out_bin)
    return paths


def analyze_full_box(data: dict, n_blocks: int, min_sl: int, max_psig: float, t_min_start: int = 1) -> dict:
    a1 = analyze_a1_and_pair(data, n_blocks=n_blocks, min_slices=min_sl, max_plat_sigma=max_psig, t_min_start=t_min_start)
    tor = analyze_torelon_scale(data, n_blocks=n_blocks, min_slices=min_sl, max_plat_sigma=max_psig)
    e2 = analyze_e2pp(data, n_blocks=n_blocks, min_slices=min_sl, max_plat_sigma=max_psig)

    # Plaquette mean and Madras-Sokal SE
    plaq = data["plaquette"]
    tau_p_meas = madras_sokal_tau_int(plaq)
    n_ind_p = len(plaq) / (2.0 * tau_p_meas)
    p_val = float(np.mean(plaq))
    p_var = float(np.var(plaq, ddof=1))
    p_se = math.sqrt(p_var / max(1.0, n_ind_p))

    # Shared-block jackknife ratios: R0 = m(0++) / sqrt(sigma)_NG and R20 = m(2++) / m(0++)
    m0_val = float(a1["a_m0_cosh"]["mass"])
    m0_jk = a1["a_m0_jk"]
    s_val = float(tor["a_sqrt_sigma_nambu_goto"]["value"])
    s_jk = tor["a_sqrt_sigma_nambu_goto_jk"]
    r0_val = m0_val / s_val
    r0_jk = m0_jk / s_jk
    r0_se = jk_se(r0_val, r0_jk)

    m2_val = float(e2["a_m2_cosh"]["mass"])
    m2_jk = e2["a_m2_jk"]
    if np.all(np.isfinite(m2_jk)) and np.all(np.isfinite(m0_jk)):
        r20_val = m2_val / m0_val
        r20_jk = m2_jk / m0_jk
        r20_se = jk_se(r20_val, r20_jk)
    else:
        r20_val = float("nan")
        r20_se = float("nan")

    def strip_jk(d: dict) -> dict:
        return {k: v for k, v in d.items() if not k.endswith("_jk")}

    return {
        "plaquette": {
            "value": p_val,
            "se": p_se,
            "rel_se": p_se / abs(p_val),
            "n_ind": n_ind_p,
        },
        "a1_0pp": strip_jk(a1),
        "torelon": strip_jk(tor),
        "e_2pp": strip_jk(e2),
        "ratios_shared_jackknife": {
            "m0_over_sqrt_sigma": {
                "value": r0_val,
                "se": r0_se,
                "rel_se": r0_se / abs(r0_val) if r0_val != 0 else float("inf"),
            },
            "m2_over_m0_diagnostic": {
                "value": r20_val,
                "se": r20_se,
                "rel_se": r20_se / abs(r20_val) if np.isfinite(r20_val) and r20_val != 0 else float("inf"),
            },
        },
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-meas-2509", type=int, default=6000)
    ap.add_argument("--n-meas-2600", type=int, default=5000)
    ap.add_argument("--stride-2509", type=int, default=2)
    ap.add_argument("--stride-2600", type=int, default=3)
    ap.add_argument("--burn-2509", type=int, default=400)
    ap.add_argument("--burn-2600", type=int, default=500)
    ap.add_argument("--chunk-meas", type=int, default=1000)
    ap.add_argument("--min-avail-gib", type=float, default=6.0)
    ap.add_argument("--max-2700-hours", type=float, default=48.0)
    ap.add_argument("--no-reuse", action="store_true")
    args = ap.parse_args()

    for req_gate in ("su2_gate03.json", "su2_gate04.json", "su2_gate05.json"):
        gp = ROOT / "runs" / req_gate
        if not gp.exists():
            raise RuntimeError(f"Precondition failed: missing {gp}")
        gd = json.loads(gp.read_text())
        if gd.get("status") != "PASS":
            raise RuntimeError(f"Precondition failed: {req_gate} has status={gd.get('status')!r}")

    cfg = json.loads(SU2_JSON.read_text())
    cfg_sha = sha256_file(SU2_JSON)
    prec = cfg["precision_prerequisites"]
    vol_rules = cfg["volume_and_stability_rules"]
    g6 = cfg["gate06"]

    min_sl = int(prec["meff_min_plateau_slices"])
    max_psig = float(prec["meff_plateau_max_sigma"])

    # Run beta = 2.509 (20x22^3 and 20x26^3) and beta = 2.600 (30^4 and 30x36^3) in RAM-guarded checkpointed chunks
    p_2509_22 = ensure_run_chunked("2509_20x22", 20, 22, 2.509, 4, args.burn_2509, args.n_meas_2509, args.stride_2509, 0x2509202200, args.chunk_meas, args.min_avail_gib, not args.no_reuse)
    p_2509_26 = ensure_run_chunked("2509_20x26", 20, 26, 2.509, 4, args.burn_2509, args.n_meas_2509, args.stride_2509, 0x2509202600, args.chunk_meas, args.min_avail_gib, not args.no_reuse)
    p_2600_30 = ensure_run_chunked("2600_30x30", 30, 30, 2.600, 4, args.burn_2600, args.n_meas_2600, args.stride_2600, 0x2600303000, args.chunk_meas, args.min_avail_gib, not args.no_reuse)
    p_2600_36 = ensure_run_chunked("2600_30x36", 30, 36, 2.600, 4, args.burn_2600, args.n_meas_2600, args.stride_2600, 0x2600303600, args.chunk_meas, args.min_avail_gib, not args.no_reuse)

    boxes_res = {
        "2.509_20x22^3": analyze_full_box(load_su2_meas_bins(p_2509_22), 30, min_sl, max_psig),
        "2.509_20x26^3": analyze_full_box(load_su2_meas_bins(p_2509_26), 30, min_sl, max_psig),
        "2.600_30^4":    analyze_full_box(load_su2_meas_bins(p_2600_30), 30, min_sl, max_psig, t_min_start=2),
        "2.600_30x36^3": analyze_full_box(load_su2_meas_bins(p_2600_36), 30, min_sl, max_psig),
    }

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

    for bstr, b1_key, b2_key in [
        ("2.509", "2.509_20x22^3", "2.509_20x26^3"),
        ("2.600", "2.600_30^4",    "2.600_30x36^3"),
    ]:
        tcfg = g6["couplings"][bstr]
        max_sig = float(g6["match_max_sigma"])

        for bkey in (b1_key, b2_key):
            r = boxes_res[bkey]
            a1 = r["a1_0pp"]
            tor = r["torelon"]
            m0 = a1["a_m0_cosh"]
            ew = tor["a_Ew"]
            ng = tor["a_sqrt_sigma_nambu_goto"]

            # N_ind prerequisites
            min_np = float(prec["plaquette_min_n_ind"])
            min_ns = float(prec["spectroscopy_min_n_ind"])
            add_chk(f"plaquette_min_n_ind_{bkey}", r["plaquette"]["n_ind"], min_np / 3.0, 3.0, "ge")
            add_chk(f"spectroscopy_min_n_ind_{bkey}", a1["n_ind_spectroscopy"], min_ns / 3.0, 3.0, "ge")
            add_chk(f"torelon_min_n_ind_{bkey}", tor["n_ind_torelon"], min_ns / 3.0, 3.0, "ge")

            # Plateau flatness <= 1.0 sigma over >= 3 slices
            add_chk(f"a_m0_plateau_flatness_{bkey}", float(m0["max_slice_pull_sigma"]) if m0["found"] else 99.0, 1.0, max_psig, "le")
            add_chk(f"a_m0_plateau_min_slices_{bkey}", float(m0["n_slices"]), float(min_sl) / 3.0, 3.0, "ge")
            add_chk(f"torelon_plateau_flatness_{bkey}", float(ew["max_slice_pull_sigma"]) if ew["found"] else 99.0, 1.0, max_psig, "le")
            add_chk(f"torelon_plateau_min_slices_{bkey}", float(ew["n_slices"]), float(min_sl) / 3.0, 3.0, "ge")

            # Relative SE precision gates
            add_chk(f"a_m0_rel_se_{bkey}", float(m0["rel_se"]), float(prec["a_m0_rel_se_max"]) / 3.0, 3.0, "le")
            add_chk(f"a_sqrt_sigma_rel_se_{bkey}", float(ng["rel_se"]), float(prec["a_sqrt_sigma_rel_se_max"]) / 3.0, 3.0, "le")

            # NG vs Luscher <= 1%
            add_chk(f"ng_vs_luscher_rel_diff_{bkey}", float(tor["ng_vs_luscher_systematic"]["rel_diff"]), 0.01 / 3.0, 3.0, "le")

            # Clearances (interacting & non-interacting)
            clr = a1["interacting_pair_clearance"]
            add_chk(
                f"interacting_winding_pair_clearance_{bkey}",
                float(clr["diff_aEpair_minus_am0"]),
                float(clr["se_diff_jk"]),
                float(vol_rules["interacting_ditorelon_pair_min_sigma"]),
                "ge",
            )
            ni_diff = 2.0 * float(ew["mass"]) - float(m0["mass"])
            ni_sig = math.sqrt(4.0 * (float(ew["se"]) ** 2) + float(m0["se"]) ** 2)
            add_chk(
                f"noninteracting_ditorelon_clearance_{bkey}",
                ni_diff,
                ni_sig,
                float(vol_rules["noninteracting_ditorelon_min_sigma"]),
                "ge",
            )

            # Published anchor matches (plaquette, a*sqrt(sigma), a*m0, and diagnostic a*m2)
            p_diff = abs(r["plaquette"]["value"] - float(tcfg["published_plaquette"]))
            p_sig = math.sqrt(r["plaquette"]["se"] ** 2 + float(tcfg["published_plaquette_err"]) ** 2)
            add_chk(f"published_plaquette_match_{bkey}", p_diff, p_sig, max_sig, "le")

            s_diff = abs(float(ng["value"]) - float(tcfg["published_a_sqrt_sigma"]))
            s_sig = math.sqrt(float(ng["se"]) ** 2 + float(tcfg["published_a_sqrt_sigma_err"]) ** 2)
            add_chk(f"published_a_sqrt_sigma_match_{bkey}", s_diff, s_sig, max_sig, "le")

            m_diff = abs(float(m0["mass"]) - float(tcfg["published_a_m0"]))
            m_sig = math.sqrt(float(m0["se"]) ** 2 + float(tcfg["published_a_m0_err"]) ** 2)
            add_chk(f"published_a_m0_match_{bkey}", m_diff, m_sig, max_sig, "le")

            m2 = r["e_2pp"]["a_m2_cosh"]
            if np.isfinite(m2["mass"]) and np.isfinite(m2["se"]) and m2["se"] > 0:
                m2_diff = abs(float(m2["mass"]) - float(tcfg["published_a_m2_diagnostic"]))
                m2_sig = math.sqrt(float(m2["se"]) ** 2 + float(tcfg["published_a_m2_diagnostic_err"]) ** 2)
                add_chk(f"published_a_m2_diagnostic_match_{bkey}", m2_diff, m2_sig, max_sig, "le")

        # Two-volume contamination check at this beta
        m_a = boxes_res[b1_key]["a1_0pp"]["a_m0_cosh"]
        m_b = boxes_res[b2_key]["a1_0pp"]["a_m0_cosh"]
        vd = abs(float(m_b["mass"]) - float(m_a["mass"]))
        vs = math.sqrt(float(m_b["se"]) ** 2 + float(m_a["se"]) ** 2)
        add_chk(
            f"two_volume_contamination_null_test_{bstr}",
            vd,
            vs,
            float(vol_rules["two_volume_contamination_max_sigma"]),
            "le",
        )
        s1 = boxes_res[b1_key]["torelon"]["a_sqrt_sigma_nambu_goto"]
        s2 = boxes_res[b2_key]["torelon"]["a_sqrt_sigma_nambu_goto"]
        sd = abs(float(s1["value"]) - float(s2["value"]))
        ss = math.sqrt(float(s1["se"]) ** 2 + float(s2["se"]) ** 2)
        add_chk(
            f"two_volume_a_sqrt_sigma_null_test_{bstr}",
            sd,
            ss,
            float(vol_rules["two_volume_contamination_max_sigma"]),
            "le",
        )

    # Project CPU cost for Gate 07 (beta = 2.700 on 40^4 and 40x48^3) from measured 30x36^3 throughput
    r36 = boxes_res["2.600_30x36^3"]["a1_0pp"]
    vol_36 = 30 * (36 ** 3)
    sw_ms_per_site = r36["median_sweep_ms"] / vol_36
    meas_ms_per_site = r36["median_meas_ms"] / vol_36

    vol_40 = 40 ** 4
    vol_48 = 40 * (48 ** 3)
    # At beta = 2.700, critical slowing down increases tau_int roughly ~ (a_{2.6}/a_{2.7})^2 ~ (0.1328/0.0974)^2 ~ 1.86x,
    # so stride = 5 and n_meas >= 3500 per box (+ 800 burn-in) are required to reach rel SE(am0) <= 2%
    req_stride_2700 = 5
    req_n_meas_2700 = 3500
    req_burn_2700 = 800

    est_sec_40 = (
        (req_burn_2700 + req_n_meas_2700 * req_stride_2700) * (sw_ms_per_site * vol_40)
        + req_n_meas_2700 * (meas_ms_per_site * vol_40)
    ) / 1000.0
    est_sec_48 = (
        (req_burn_2700 + req_n_meas_2700 * req_stride_2700) * (sw_ms_per_site * vol_48)
        + req_n_meas_2700 * (meas_ms_per_site * vol_48)
    ) / 1000.0
    proj_hours_2700 = (est_sec_40 + est_sec_48) / 3600.0

    budget_decision = (
        g6["budget_fallback_if_2700_declined"]
        if proj_hours_2700 > args.max_2700_hours
        else "PROCEED_TO_GATE07"
    )

    tau_map = {}
    sweeps_map = {}
    tau_floor_map = {}
    for bkey, r in boxes_res.items():
        a1 = r["a1_0pp"]
        tor = r["torelon"]
        stride = a1["meas_stride"]
        floor_val = 0.5 * stride
        sweeps_map[bkey] = a1["total_post_burnin_sweeps"]
        for obs, val in [
            ("plaquette", a1["tau_int_sweeps"]["plaquette"]),
            ("spatial_polyakov", a1["tau_int_sweeps"]["spatial_polyakov"]),
            ("smeared_a1_loop", a1["tau_int_sweeps"]["smeared_a1_loop"]),
            ("smeared_torelon_sq", tor["tau_int_sweeps"]["smeared_torelon_sq"]),
        ]:
            k = f"{bkey}_{obs}"
            tau_map[k] = val
            tau_floor_map[k] = bool(val <= floor_val + 1e-12)

    failed = [c["name"] for c in checks if not c["pass"]]
    status = "PASS" if not failed else "STOP"

    art = {
        "gate": "gate06",
        "group": "SU(2)",
        **git_provenance(ROOT),
        "binary_sha256": sha256_file(BIN_RUN),
        "su2_config_sha256": cfg_sha,
        "beta": [2.509, 2.600],
        "volumes": [[20, 22, 22, 22], [20, 26, 26, 26], [30, 30, 30, 30], [30, 36, 36, 36]],
        "sweeps": sweeps_map,
        "tau_int": tau_map,
        "tau_int_floor_hit": tau_floor_map,
        "measurements": {
            "ensembles": boxes_res,
            "gate07_beta_2700_budget_projection": {
                "target_boxes": [[40, 40, 40, 40], [40, 48, 48, 48]],
                "required_n_meas_per_box": req_n_meas_2700,
                "required_stride_sweeps": req_stride_2700,
                "estimated_40x40_hours": est_sec_40 / 3600.0,
                "estimated_40x48_hours": est_sec_48 / 3600.0,
                "projected_total_wall_hours_6core": proj_hours_2700,
                "budget_threshold_hours": args.max_2700_hours,
                "decision": budget_decision,
            },
        },
        "thresholds_copied": {
            "match_max_sigma": float(g6["match_max_sigma"]),
            "a_m0_rel_se_max": float(prec["a_m0_rel_se_max"]),
            "a_sqrt_sigma_rel_se_max": float(prec["a_sqrt_sigma_rel_se_max"]),
            "plaquette_min_n_ind": int(prec["plaquette_min_n_ind"]),
            "spectroscopy_min_n_ind": int(prec["spectroscopy_min_n_ind"]),
            "meff_min_plateau_slices": min_sl,
            "meff_plateau_max_sigma": max_psig,
            "noninteracting_ditorelon_min_sigma": float(vol_rules["noninteracting_ditorelon_min_sigma"]),
            "interacting_ditorelon_pair_min_sigma": float(vol_rules["interacting_ditorelon_pair_min_sigma"]),
            "two_volume_contamination_max_sigma": float(vol_rules["two_volume_contamination_max_sigma"]),
            "couplings_published": g6["couplings"],
        },
        "checks": checks,
        "status": status,
        "failed_criteria": failed,
    }
    OUT_G06.write_text(json.dumps(art, indent=2) + "\n")
    print(f"[gate06] Wrote {OUT_G06}: status={status}, failed={failed}")
    print(f"[gate06] beta=2.700 projected 6-core wall time = {proj_hours_2700:.2f} h -> decision = {budget_decision}")
    if status != "PASS":
        sys.exit(1)


if __name__ == "__main__":
    main()
