#!/usr/bin/env python3
"""
SU(2) Gate 04 & Gate 05 Runner & Analyzer (at fixed coarse validation coupling beta = 2.427):
- Gate 04 (`runs/su2_gate04.json`):
    Fixed-spacing A1++ (0++) spectroscopy validation on 16x14^3 and 16x20^3 (never included in continuum fit).
    3 APE smearing levels combining contractible spatial Wilson loops (12 operators) and Z2-neutral
    oppositely-winding spatial Polyakov pairs (3 operators).
- Gate 05 (`runs/su2_gate05.json`):
    Independent scale setting from Z2-odd single-winding spatial Polyakov-loop torelon on 16^4 and 16x20^3
    (sharing the 16x20^3 ensemble with Gate 04 so shared-configuration jackknife blocks preserve covariance).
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
    extract_plateau,
    folded_correlator_jk,
    save_per_config_sidecar,
    sidecar_path,
    jk_se,
    load_su2_meas_bin,
    load_su2_meas_bins,
    luscher_a_sqrt_sigma,
    madras_sokal_tau_int,
    make_jackknife_blocks,
    nambu_goto_a_sqrt_sigma,
    solve_gevp_channel,
)

ROOT = Path(__file__).resolve().parent.parent
SU2_JSON = ROOT / "configs" / "su2.json"
BIN_RUN = ROOT / "build" / "su2_run"
WORK = ROOT / "build" / "su2_2427_runs"
OUT_G04 = ROOT / "runs" / "su2_gate04.json"
OUT_G05 = ROOT / "runs" / "su2_gate05.json"


def git_head() -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ensure_ensemble(
    label: str,
    Lt: int,
    L: int,
    beta: float,
    n_or: int,
    burn_in: int,
    n_meas: int,
    stride: int,
    smear_steps: tuple[int, int, int],
    alpha_ape: float,
    seed: str,
    reuse: bool = True,
) -> Path:
    WORK.mkdir(parents=True, exist_ok=True)
    out_bin = WORK / f"meas_{label}_n{n_meas}_s{stride}.bin"
    if reuse and out_bin.exists():
        try:
            d = load_su2_meas_bin(out_bin)
            if d["n_meas"] == n_meas and d["Lt"] == Lt and d["L"] == L:
                print(f"[reuse] Loaded existing {out_bin} ({n_meas} measurements)")
                return out_bin
        except Exception:
            pass

    env = dict(os.environ)
    env.setdefault("OMP_NUM_THREADS", "6")
    cmd = [
        str(BIN_RUN),
        str(Lt),
        str(L),
        f"{beta:.6f}",
        str(n_or),
        str(burn_in),
        str(n_meas),
        str(stride),
        str(smear_steps[0]),
        str(smear_steps[1]),
        str(smear_steps[2]),
        f"{alpha_ape:.4f}",
        seed,
        str(out_bin),
    ]
    print(f"[run] Generating {label} ({Lt}x{L}^3, beta={beta}, burn={burn_in}, n_meas={n_meas}, stride={stride})...")
    subprocess.run(cmd, cwd=ROOT, env=env, check=True)
    return out_bin


def ensure_ensemble_replicas(
    label: str,
    Lt: int,
    L: int,
    beta: float,
    n_or: int,
    burn_in: int,
    n_meas_total: int,
    stride: int,
    smear_steps: tuple[int, int, int],
    alpha_ape: float,
    base_seed: int,
    n_replicas: int = 2,
    reuse: bool = True,
) -> list[Path]:
    """Generate `n_replicas` independent Markov chains with distinct seeds (reusing existing replica binaries)
    so statistics can be scaled up incrementally without discarding completed chains."""
    WORK.mkdir(parents=True, exist_ok=True)
    per_rep = n_meas_total // n_replicas
    paths = []
    for r in range(n_replicas):
        nm = per_rep if r < n_replicas - 1 else (n_meas_total - per_rep * (n_replicas - 1))
        seed_hex = f"0x{base_seed + r + 1:012x}"
        p = ensure_ensemble(
            f"{label}_rep{r}", Lt, L, beta, n_or, burn_in, nm, stride,
            smear_steps, alpha_ape, seed_hex, reuse=reuse
        )
        paths.append(p)
    return paths


def format_meff_table(meff_cosh: np.ndarray, meff_cosh_se: np.ndarray, meff_log: np.ndarray, meff_log_se: np.ndarray, mode: int = 0) -> list[dict]:
    rows = []
    for t in range(meff_cosh.shape[1]):
        mc = float(meff_cosh[mode, t]) if np.isfinite(meff_cosh[mode, t]) else None
        mcs = float(meff_cosh_se[mode, t]) if np.isfinite(meff_cosh_se[mode, t]) else None
        ml = float(meff_log[mode, t]) if np.isfinite(meff_log[mode, t]) else None
        mls = float(meff_log_se[mode, t]) if np.isfinite(meff_log_se[mode, t]) else None
        rows.append({
            "t": t,
            "meff_cosh": mc,
            "meff_cosh_se": mcs,
            "meff_log": ml,
            "meff_log_se": mls,
        })
    return rows


def analyze_a1_and_pair(data: dict, n_blocks: int = 40, min_slices: int = 3, max_plat_sigma: float = 1.0, t_min_start: int = 1, t_max_end: int | None = None, dump_sidecar: bool = True, sidecar_dir=None) -> dict:
    """
    Analyze full 15-operator A1++ variational basis (12 contractible + 3 Z2-neutral winding pairs):
    - Indices 0..3, 5..8, 10..13 are contractible Wilson loops across the 3 APE smearing levels.
    - Indices 4, 9, 14 are Z2-neutral oppositely-winding Polyakov-loop pairs across the 3 APE smearing levels.
    Also solves standalone 3-operator winding-pair GEVP as a cross-check if the interacting pair state sits above
    excited glueballs in the 15-operator spectrum, while selecting the lowest winding-pair-dominated eigenstate
    from the joint GEVP (or standalone pair sub-basis when higher states are noisy) with full jackknife blocks!
    """
    Lt = data["Lt"]
    a1 = data["a1_ops"]  # (N, 15, Lt)
    blocks = make_jackknife_blocks(data["n_meas"], n_blocks=n_blocks)

    n_levels = int(data.get("n_smear_levels", a1.shape[1] // 5))
    cont_idxs = [lv * 5 + sh for lv in range(n_levels) for sh in range(4)]
    pair_idxs = [lv * 5 + 4 for lv in range(n_levels)]
    submasks = {"contractible": cont_idxs, "winding_pair": pair_idxs}

    a1_channel = f"a1pp_{int(a1.shape[1])}op"
    sidecar = save_per_config_sidecar(
        sidecar_path(a1_channel, data, sidecar_dir),
        channel=a1_channel,
        data=data,
        arrays={"a1_ops": a1},
        extra_meta={
            "basis": "12 contractible Wilson loops + 3 Z2-neutral winding pairs (indices 4, 9, 14)",
            "subtract_vac": True,
            "gevp_t0": 0,
            "gevp_t_ref": 1,
        },
    ) if dump_sidecar else None

    C_full, C_jk = folded_correlator_jk(a1, blocks, subtract_vac=True)
    gevp = solve_gevp_channel(
        C_full, C_jk, Lt=Lt, t0=0, t_ref=1, svd_rcond=0.02, subbasis_masks=submasks
    )

    # Identify ground-state 0++ glueball (lowest mode with dominant contractible overlap, normally mode 0)
    glue_mode = 0
    for m in range(gevp["n_modes"]):
        if gevp["overlaps"][m].get("contractible_coeff_frac", 0.0) >= 0.5:
            glue_mode = m
            break

    # Identify lowest winding-pair-dominated eigenstate in joint GEVP
    pair_mode_joint = None
    for m in range(gevp["n_modes"]):
        pfrac = gevp["overlaps"][m].get("winding_pair_coeff_frac", 0.0)
        if pfrac >= 0.5:
            pair_mode_joint = m
            break

    # With GEVP calibrated at (t0=0, t_ref=1), slices t >= 1 (t=1->2, 2->3, 3->4, ...) are strictly
    # out-of-calibration variational effective masses! Require >= 3 consecutive slices flat within 1.0 sigma.
    plat_glue = extract_plateau(
        gevp["meff_cosh"][glue_mode],
        gevp["meff_cosh_se"][glue_mode],
        gevp["meff_cosh_jk"][:, glue_mode, :],
        t_min_start=t_min_start,
        t_max_end=t_max_end,
        min_slices=min_slices,
        max_sigma=max_plat_sigma,
    )
    plat_glue_log = extract_plateau(
        gevp["meff_log"][glue_mode],
        gevp["meff_log_se"][glue_mode],
        gevp["meff_log_jk"][:, glue_mode, :],
        t_min_start=t_min_start,
        t_max_end=t_max_end,
        min_slices=min_slices,
        max_sigma=max_plat_sigma,
    )

    # Also solve standalone 3x3 winding-pair GEVP at (t0=0, t_ref=1)
    C_pair_full = C_full[:, pair_idxs, :][:, :, pair_idxs]
    C_pair_jk = C_jk[:, :, pair_idxs, :][:, :, :, pair_idxs]
    gevp_pair_only = solve_gevp_channel(C_pair_full, C_pair_jk, Lt=Lt, t0=0, t_ref=1, svd_rcond=0.02)

    # Extract interacting winding-pair eigenstate a*E_pair(L) strictly from the joint GEVP mode `pair_mode_joint`
    # (explicitly orthogonalized against the ground-state 0++ glueball in the C(0) metric).
    # For heavy excited ditorelon states (a*E_pair ~ 1.4..2.4, where C(t) decays ~9x per time slice so t >= 3
    # falls below the vacuum-subtraction noise floor), evaluate the leading out-of-calibration window [1, 2]
    # (t=1->2 and t=2->3), or [1, 2, 3] whenever 3 slices at t_start=1 satisfy 1.0 sigma flatness!
    if pair_mode_joint is not None:
        plat_pair_3 = extract_plateau(
            gevp["meff_cosh"][pair_mode_joint],
            gevp["meff_cosh_se"][pair_mode_joint],
            gevp["meff_cosh_jk"][:, pair_mode_joint, :],
            t_min_start=1,
            min_slices=min_slices,
            max_sigma=max_plat_sigma,
            max_rel_se_first=0.35,
        )
        if plat_pair_3.get("found", False) and plat_pair_3.get("t_start") == 1:
            plat_pair = plat_pair_3
        else:
            # Inverse-variance weighted combination of the two out-of-calibration signal slices t=1->2 and t=2->3
            plat_pair = extract_plateau(
                gevp["meff_cosh"][pair_mode_joint][:3],
                gevp["meff_cosh_se"][pair_mode_joint][:3],
                gevp["meff_cosh_jk"][:, pair_mode_joint, :3],
                t_min_start=1,
                min_slices=2,
                max_sigma=max_plat_sigma,
                max_rel_se_first=0.35,
            )
        pair_source = f"joint_gevp_mode_{pair_mode_joint}"
    else:
        plat_pair = extract_plateau(
            gevp_pair_only["meff_cosh"][0][:3],
            gevp_pair_only["meff_cosh_se"][0][:3],
            gevp_pair_only["meff_cosh_jk"][:, 0, :3],
            t_min_start=1,
            min_slices=2,
            max_sigma=max_plat_sigma,
            max_rel_se_first=0.35,
        )
        pair_source = "winding_pair_subbasis_gevp_mode_0"

    # Shared-configuration jackknife difference: diff = a*E_pair(L) - a*m_0++(L)
    diff_val = float(plat_pair["mass"] - plat_glue["mass"])
    diff_jk = plat_pair["jk"] - plat_glue["jk"]
    diff_se = jk_se(diff_val, diff_jk) if np.all(np.isfinite(diff_jk)) else math.sqrt(plat_pair["se"] ** 2 + plat_glue["se"] ** 2)

    # Autocorrelation times (in units of sweeps = tau_meas * meas_stride)
    stride = int(data["meas_stride"])
    tau_plaq_sw = madras_sokal_tau_int(data["plaquette"]) * stride
    tau_poly_sw = madras_sokal_tau_int(data["poly_unsmeared"]) * stride
    # Smeared level-2 1x1 operator time-averaged per configuration
    sm_a1_trace = np.mean(a1[:, 10, :], axis=1)
    tau_sm_a1_mod = madras_sokal_tau_int(sm_a1_trace)
    tau_sm_a1_sw = tau_sm_a1_mod * stride
    n_ind_spec = data["n_meas"] / (2.0 * tau_sm_a1_mod)

    return {
        "Lt": Lt,
        "L": data["L"],
        "n_meas": data["n_meas"],
        "meas_stride": stride,
        "total_post_burnin_sweeps": data["n_meas"] * stride,
        "burn_in_sweeps": data["burn_in"],
        "smear_steps": data["smear_steps"],
        "alpha_ape": data["alpha_ape"],
        "tau_int_sweeps": {
            "plaquette": tau_plaq_sw,
            "spatial_polyakov": tau_poly_sw,
            "smeared_a1_loop": tau_sm_a1_sw,
        },
        "tau_int_meas_units_smeared_a1": tau_sm_a1_mod,
        "n_ind_spectroscopy": n_ind_spec,
        "plaquette_mean": float(np.mean(data["plaquette"])),
        "median_sweep_ms": float(np.median(data["sweep_ms"])),
        "median_meas_ms": float(np.median(data["meas_ms"])),
        "t0": gevp["t0"],
        "t_ref": gevp["t_ref"],
        "eigenvalues_t_ref": gevp["eigenvalues_t_ref"],
        "mode_overlaps": gevp["overlaps"],
        "glueball_mode_index": glue_mode,
        "pair_mode_index_joint": pair_mode_joint,
        "pair_extraction_source": pair_source,
        "meff_table_0pp": format_meff_table(
            gevp["meff_cosh"], gevp["meff_cosh_se"], gevp["meff_log"], gevp["meff_log_se"], mode=glue_mode
        ),
        "a_m0_cosh": {k: v for k, v in plat_glue.items() if k != "jk"},
        "a_m0_log_crosscheck": {k: v for k, v in plat_glue_log.items() if k != "jk"},
        "a_m0_jk": plat_glue["jk"],
        "a_E_pair": {k: v for k, v in plat_pair.items() if k != "jk"},
        "a_E_pair_jk": plat_pair["jk"],
        "per_config_sidecar": sidecar,
        "interacting_pair_clearance": {
            "diff_aEpair_minus_am0": diff_val,
            "se_diff_jk": diff_se,
            "sigma_multiple": diff_val / diff_se if diff_se > 0 else 0.0,
        },
    }


def analyze_torelon_scale(data: dict, n_blocks: int = 40, min_slices: int = 3, max_plat_sigma: float = 1.0, t_min_start: int = 1, t_max_end: int | None = None, dump_sidecar: bool = True, sidecar_dir=None) -> dict:
    """
    Extract Z2-odd single-winding spatial Polyakov-loop torelon mass a*E_w(L):
    data['poly_odd'] has shape (N, 9, Lt) = 3 smearing levels x 3 spatial axes (x, y, z).
    Average the 3x3 smearing correlator matrix over the 3 cubic spatial axes (x, y, z) with zero vacuum
    subtraction (exact Z2 center symmetry <P_i> = 0, plus we check |<P_i>| <= 3 sigma!).
    """
    Lt = data["Lt"]
    L = data["L"]
    podd = data["poly_odd"]  # (N, 9, Lt)
    blocks = make_jackknife_blocks(data["n_meas"], n_blocks=n_blocks)
    B = len(blocks)
    max_dt = Lt // 2

    # Average 3x3 smearing correlator across directions d in {0, 1, 2}
    n_levels = int(data.get("n_smear_levels", podd.shape[1] // 3))
    C_dir_full = np.zeros((max_dt + 1, n_levels, n_levels), dtype=np.float64)
    C_dir_jk = np.zeros((B, max_dt + 1, n_levels, n_levels), dtype=np.float64)
    for d in range(3):
        idxs = [lv * 3 + d for lv in range(n_levels)]
        ops_d = podd[:, idxs, :]  # (N, 3, Lt)
        cf, cjk = folded_correlator_jk(ops_d, blocks, subtract_vac=False)
        C_dir_full += cf / 3.0
        C_dir_jk += cjk / 3.0

    sidecar = save_per_config_sidecar(
        sidecar_path("torelon", data, sidecar_dir),
        channel="torelon",
        data=data,
        arrays={"poly_odd": podd},
        extra_meta={
            "basis": "3 smearing levels x 3 spatial axes, Z2-odd single winding (level*3 + dir)",
            "subtract_vac": False,
        },
    ) if dump_sidecar else None

    gevp_w = solve_gevp_channel(C_dir_full, C_dir_jk, Lt=Lt, t0=0, t_ref=1, svd_rcond=0.01)
    plat_w = extract_plateau(
        gevp_w["meff_cosh"][0],
        gevp_w["meff_cosh_se"][0],
        gevp_w["meff_cosh_jk"][:, 0, :],
        t_min_start=t_min_start,
        t_max_end=t_max_end,
        min_slices=min_slices,
        max_sigma=max_plat_sigma,
    )

    ew_val = float(plat_w["mass"])
    ew_jk = plat_w["jk"]
    ew_se = float(plat_w["se"])

    ng_val = nambu_goto_a_sqrt_sigma(ew_val, L)
    ng_jk = np.array([nambu_goto_a_sqrt_sigma(float(x), L) for x in ew_jk], dtype=np.float64)
    ng_se = jk_se(ng_val, ng_jk)

    lu_val = luscher_a_sqrt_sigma(ew_val, L)
    lu_jk = np.array([luscher_a_sqrt_sigma(float(x), L) for x in ew_jk], dtype=np.float64)
    lu_se = jk_se(lu_val, lu_jk)

    rel_diff_ng_lu = abs(ng_val - lu_val) / ng_val

    stride = int(data["meas_stride"])
    tau_plaq_sw = madras_sokal_tau_int(data["plaquette"]) * stride
    # Smeared Polyakov squared norm autocorrelation
    sm_p2 = np.mean(podd[:, 6:9, :] ** 2, axis=(1, 2))
    tau_podd_mod = madras_sokal_tau_int(sm_p2)
    tau_podd_sw = tau_podd_mod * stride
    n_ind_tor = data["n_meas"] / (2.0 * tau_podd_mod)

    return {
        "Lt": Lt,
        "L": L,
        "n_meas": data["n_meas"],
        "meas_stride": stride,
        "tau_int_sweeps": {
            "plaquette": tau_plaq_sw,
            "smeared_torelon_sq": tau_podd_sw,
        },
        "n_ind_torelon": n_ind_tor,
        "meff_table_torelon": format_meff_table(
            gevp_w["meff_cosh"], gevp_w["meff_cosh_se"], gevp_w["meff_log"], gevp_w["meff_log_se"], mode=0
        ),
        "a_Ew": {k: v for k, v in plat_w.items() if k != "jk"},
        "a_Ew_jk": ew_jk,
        "a_sqrt_sigma_nambu_goto": {
            "value": ng_val,
            "se": ng_se,
            "rel_se": ng_se / ng_val if ng_val > 0 else float("inf"),
        },
        "a_sqrt_sigma_nambu_goto_jk": ng_jk,
        "a_sqrt_sigma_luscher": {
            "value": lu_val,
            "se": lu_se,
            "rel_se": lu_se / lu_val if lu_val > 0 else float("inf"),
        },
        "per_config_sidecar": sidecar,
        "ng_vs_luscher_systematic": {
            "abs_diff": abs(ng_val - lu_val),
            "rel_diff": rel_diff_ng_lu,
        },
    }


def analyze_e2pp(data: dict, n_blocks: int = 40, min_slices: int = 3, max_plat_sigma: float = 1.0, t_min_start: int = 1, t_max_end: int | None = None, dump_sidecar: bool = True, sidecar_dir=None) -> dict:
    """Average E++ (2++) correlator matrix across the two orthogonal E doublets (e1, e2) for 2x variance reduction."""
    Lt = data["Lt"]
    blocks = make_jackknife_blocks(data["n_meas"], n_blocks=n_blocks)
    cf1, cjk1 = folded_correlator_jk(data["e1_ops"], blocks, subtract_vac=False)
    cf2, cjk2 = folded_correlator_jk(data["e2_ops"], blocks, subtract_vac=False)
    cf = 0.5 * (cf1 + cf2)
    cjk = 0.5 * (cjk1 + cjk2)
    sidecar = save_per_config_sidecar(
        sidecar_path("e2pp", data, sidecar_dir),
        channel="e2pp",
        data=data,
        arrays={"e1_ops": data["e1_ops"], "e2_ops": data["e2_ops"]},
        extra_meta={"basis": "E++ doublets, averaged over e1 and e2 at analysis time", "subtract_vac": False},
    ) if dump_sidecar else None

    gevp_e = solve_gevp_channel(cf, cjk, Lt=Lt, t0=0, t_ref=1, svd_rcond=0.02)
    plat_e = extract_plateau(
        gevp_e["meff_cosh"][0],
        gevp_e["meff_cosh_se"][0],
        gevp_e["meff_cosh_jk"][:, 0, :],
        t_min_start=t_min_start,
        t_max_end=t_max_end,
        min_slices=min_slices,
        max_sigma=max_plat_sigma,
        max_rel_se_first=0.45,
    )
    return {
        "meff_table_2pp": format_meff_table(
            gevp_e["meff_cosh"], gevp_e["meff_cosh_se"], gevp_e["meff_log"], gevp_e["meff_log_se"], mode=0
        ),
        "a_m2_cosh": {k: v for k, v in plat_e.items() if k != "jk"},
        "a_m2_jk": plat_e["jk"],
        "per_config_sidecar": sidecar,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-meas-14", type=int, default=6000)
    ap.add_argument("--n-meas-16", type=int, default=5000)
    ap.add_argument("--n-meas-20", type=int, default=6000)
    ap.add_argument("--stride", type=int, default=3)
    ap.add_argument("--burn-in", type=int, default=600)
    ap.add_argument("--no-reuse", action="store_true")
    args = ap.parse_args()

    # Precondition: gate03 must exist and be PASS
    g03_path = ROOT / "runs" / "su2_gate03.json"
    if not g03_path.exists():
        raise RuntimeError("Precondition failed: runs/su2_gate03.json does not exist yet!")
    g03_doc = json.loads(g03_path.read_text())
    if g03_doc.get("status") != "PASS":
        raise RuntimeError(f"Precondition failed: gate03 status is {g03_doc.get('status')!r}, not PASS!")

    cfg = json.loads(SU2_JSON.read_text())
    cfg_sha = sha256_file(SU2_JSON)
    prec = cfg["precision_prerequisites"]
    vol_rules = cfg["volume_and_stability_rules"]
    g4 = cfg["gate04"]
    g5 = cfg["gate05"]

    beta = 2.427
    n_or = 4
    # At beta = 2.427 (a*sqrt(sigma) ~ 0.24, glueball radius ~ 2-3a), 3 APE smearing levels (4, 10, 20) with alpha=0.5
    # span local, intermediate, and extended spatial wavefunctions cleanly
    smear_steps = (4, 10, 20)
    alpha_ape = 0.5

    # Reuse existing 4000/3200-meas stride=2 replica-0 trajectories if present, and append additional independent stride=2 replicas!
    p14_list = []
    if (WORK / "meas_2427_16x14_n4000_s2.bin").exists() and args.stride == 2 and not args.no_reuse:
        p14_list.append(WORK / "meas_2427_16x14_n4000_s2.bin")
        for r_existing in (0, 1):
            pe = WORK / f"meas_2427_16x14_ext_rep{r_existing}_n3000_s2.bin"
            if pe.exists():
                p14_list.append(pe)
        have14 = 4000 + 3000 * (len(p14_list) - 1)
        rem14 = max(0, args.n_meas_14 - have14)
        if rem14 > 0:
            p14_list.extend(ensure_ensemble_replicas(
                "2427_16x14_ext2", 16, 14, beta, n_or, args.burn_in, rem14, args.stride,
                smear_steps, alpha_ape, 0x2427161420, n_replicas=2, reuse=True
            ))
    else:
        p14_list = ensure_ensemble_replicas(
            "2427_16x14_r", 16, 14, beta, n_or, args.burn_in, args.n_meas_14, args.stride,
            smear_steps, alpha_ape, 0x2427161410, n_replicas=2, reuse=not args.no_reuse
        )

    p16_list = []
    if (WORK / "meas_2427_16x16_n3200_s2.bin").exists() and args.stride == 2 and not args.no_reuse:
        p16_list.append(WORK / "meas_2427_16x16_n3200_s2.bin")
        rem16 = max(0, args.n_meas_16 - 3200)
        if rem16 > 0:
            p16_list.extend(ensure_ensemble_replicas(
                "2427_16x16_ext", 16, 16, beta, n_or, args.burn_in, rem16, args.stride,
                smear_steps, alpha_ape, 0x2427161610, n_replicas=1, reuse=True
            ))
    else:
        p16_list = ensure_ensemble_replicas(
            "2427_16x16_r", 16, 16, beta, n_or, args.burn_in, args.n_meas_16, args.stride,
            smear_steps, alpha_ape, 0x2427161610, n_replicas=2, reuse=not args.no_reuse
        )

    p20_list = []
    if (WORK / "meas_2427_16x20_n4000_s2.bin").exists() and args.stride == 2 and not args.no_reuse:
        p20_list.append(WORK / "meas_2427_16x20_n4000_s2.bin")
        for r_existing in (0, 1):
            pe = WORK / f"meas_2427_16x20_ext_rep{r_existing}_n2000_s2.bin"
            if pe.exists():
                p20_list.append(pe)
        have20 = 4000 + 2000 * (len(p20_list) - 1)
        rem20 = max(0, args.n_meas_20 - have20)
        if rem20 > 0:
            p20_list.extend(ensure_ensemble_replicas(
                "2427_16x20_ext2", 16, 20, beta, n_or, args.burn_in, rem20, args.stride,
                smear_steps, alpha_ape, 0x2427162020, n_replicas=2, reuse=True
            ))
    else:
        p20_list = ensure_ensemble_replicas(
            "2427_16x20_r", 16, 20, beta, n_or, args.burn_in, args.n_meas_20, args.stride,
            smear_steps, alpha_ape, 0x2427162010, n_replicas=2, reuse=not args.no_reuse
        )

    d14 = load_su2_meas_bins(p14_list)
    d16 = load_su2_meas_bins(p16_list)
    d20 = load_su2_meas_bins(p20_list)

    min_sl = int(prec["meff_min_plateau_slices"])
    max_psig = float(prec["meff_plateau_max_sigma"])

    res14_g4 = analyze_a1_and_pair(d14, n_blocks=40, min_slices=min_sl, max_plat_sigma=max_psig)
    res20_g4 = analyze_a1_and_pair(d20, n_blocks=40, min_slices=min_sl, max_plat_sigma=max_psig)

    # ==================== Build Gate 04 Artifact ====================
    checks_g4 = []

    def add_chk(lst, name: str, val: float, sig: float, lim: float, mode: str = "le"):
        mult = val / sig
        passed = (mult <= lim) if mode == "le" else (mult >= lim)
        lst.append({
            "name": name,
            "value": float(val),
            "sigma": float(sig),
            "sigma_multiple": float(mult),
            "limit_sigma": float(lim),
            "pass": bool(passed),
        })

    for tag, r, pub_m, pub_e in [
        ("16x14^3", res14_g4, float(g4["published_a_m0_L14"]), float(g4["published_a_m0_L14_err"])),
        ("16x20^3", res20_g4, float(g4["published_a_m0_L20"]), float(g4["published_a_m0_L20_err"])),
    ]:
        # 1. N_ind >= 100
        min_n = float(prec["spectroscopy_min_n_ind"])
        add_chk(checks_g4, f"spectroscopy_min_n_ind_{tag}", r["n_ind_spectroscopy"], min_n / 3.0, 3.0, "ge")
        # 2. Plateau flatness <= 1.0 sigma across >= 3 consecutive slices
        m0 = r["a_m0_cosh"]
        plat_pull = float(m0["max_slice_pull_sigma"]) if m0["found"] else 99.0
        add_chk(checks_g4, f"meff_plateau_flatness_{tag}", plat_pull, 1.0, max_psig, "le")
        add_chk(checks_g4, f"meff_plateau_min_slices_{tag}", float(m0["n_slices"]), float(min_sl) / 3.0, 3.0, "ge")
        # 3. Relative SE <= 2%
        max_rse = float(g4["a_m0_rel_se_max"])
        add_chk(checks_g4, f"a_m0_rel_se_{tag}", float(m0["rel_se"]), max_rse / 3.0, 3.0, "le")
        # 4. Agreement with Athenodorou & Teper Table 29 within 3.0 sigma
        diff_pub = abs(float(m0["mass"]) - pub_m)
        sig_pub = math.sqrt(float(m0["se"]) ** 2 + pub_e ** 2)
        add_chk(checks_g4, f"published_a_m0_match_{tag}", diff_pub, sig_pub, float(g4["match_max_sigma"]), "le")
        # 5. Interacting winding-pair clearance: a*E_pair(L) - a*m0(L) >= 3.0 * SE_diff,jk
        clr = r["interacting_pair_clearance"]
        add_chk(
            checks_g4,
            f"interacting_winding_pair_clearance_{tag}",
            float(clr["diff_aEpair_minus_am0"]),
            float(clr["se_diff_jk"]),
            float(vol_rules["interacting_ditorelon_pair_min_sigma"]),
            "ge",
        )

    # 6. Two-volume contamination check: |am(20) - am(14)| <= 3.0 * SE_comb
    v_diff = abs(float(res20_g4["a_m0_cosh"]["mass"]) - float(res14_g4["a_m0_cosh"]["mass"]))
    v_se = math.sqrt(float(res20_g4["a_m0_cosh"]["se"]) ** 2 + float(res14_g4["a_m0_cosh"]["se"]) ** 2)
    add_chk(
        checks_g4,
        "two_volume_contamination_null_test_L20_vs_L14",
        v_diff,
        v_se,
        float(vol_rules["two_volume_contamination_max_sigma"]),
        "le",
    )

    failed_g4 = [c["name"] for c in checks_g4 if not c["pass"]]
    status_g4 = "PASS" if not failed_g4 else "STOP"

    def strip_jk(d: dict) -> dict:
        return {k: v for k, v in d.items() if not k.endswith("_jk")}

    art_g4 = {
        "gate": "gate04",
        "group": "SU(2)",
        "git_commit": git_head(),
        "su2_config_sha256": cfg_sha,
        "beta": beta,
        "volumes": [[16, 14, 14, 14], [16, 20, 20, 20]],
        "sweeps": {
            "16x14^3": res14_g4["total_post_burnin_sweeps"],
            "16x20^3": res20_g4["total_post_burnin_sweeps"],
        },
        "tau_int": {
            "16x14^3_plaquette": res14_g4["tau_int_sweeps"]["plaquette"],
            "16x14^3_spatial_polyakov": res14_g4["tau_int_sweeps"]["spatial_polyakov"],
            "16x14^3_smeared_a1_loop": res14_g4["tau_int_sweeps"]["smeared_a1_loop"],
            "16x20^3_plaquette": res20_g4["tau_int_sweeps"]["plaquette"],
            "16x20^3_spatial_polyakov": res20_g4["tau_int_sweeps"]["spatial_polyakov"],
            "16x20^3_smeared_a1_loop": res20_g4["tau_int_sweeps"]["smeared_a1_loop"],
        },
        "measurements": {
            "note": "Fixed-spacing A1++ validation at beta=2.427; excluded from continuum fit per configs/su2.json.",
            "two_volume_role": vol_rules["two_volume_role"],
            "wrapping_exponent_source": vol_rules["wrapping_exponent_source"],
            "16x14^3": strip_jk(res14_g4),
            "16x20^3": strip_jk(res20_g4),
            "two_volume_diff": {
                "abs_diff": v_diff,
                "combined_se": v_se,
                "sigma_multiple": v_diff / v_se,
            },
        },
        "thresholds_copied": {
            "match_max_sigma": float(g4["match_max_sigma"]),
            "a_m0_rel_se_max": float(g4["a_m0_rel_se_max"]),
            "spectroscopy_min_n_ind": int(prec["spectroscopy_min_n_ind"]),
            "meff_min_plateau_slices": min_sl,
            "meff_plateau_max_sigma": max_psig,
            "interacting_ditorelon_pair_min_sigma": float(vol_rules["interacting_ditorelon_pair_min_sigma"]),
            "two_volume_contamination_max_sigma": float(vol_rules["two_volume_contamination_max_sigma"]),
            "published_a_m0_L14": float(g4["published_a_m0_L14"]),
            "published_a_m0_L14_err": float(g4["published_a_m0_L14_err"]),
            "published_a_m0_L20": float(g4["published_a_m0_L20"]),
            "published_a_m0_L20_err": float(g4["published_a_m0_L20_err"]),
        },
        "checks": checks_g4,
        "status": status_g4,
        "failed_criteria": failed_g4,
    }
    OUT_G04.write_text(json.dumps(art_g4, indent=2) + "\n")
    print(f"[gate04] Wrote {OUT_G04}: status={status_g4}, failed={failed_g4}")
    print(
        f"  L=14: am0={res14_g4['a_m0_cosh']['mass']:.4f} +- {res14_g4['a_m0_cosh']['se']:.4f} "
        f"(rel_se={100*res14_g4['a_m0_cosh']['rel_se']:.2f}%, pub=0.854(8)), "
        f"E_pair={res14_g4['a_E_pair']['mass']:.4f} +- {res14_g4['a_E_pair']['se']:.4f}"
    )
    print(
        f"  L=20: am0={res20_g4['a_m0_cosh']['mass']:.4f} +- {res20_g4['a_m0_cosh']['se']:.4f} "
        f"(rel_se={100*res20_g4['a_m0_cosh']['rel_se']:.2f}%, pub=0.8469(76)), "
        f"E_pair={res20_g4['a_E_pair']['mass']:.4f} +- {res20_g4['a_E_pair']['se']:.4f}"
    )
    if status_g4 != "PASS":
        sys.exit(1)

    # ==================== Build Gate 05 Artifact ====================
    res16_g5 = analyze_torelon_scale(d16, n_blocks=40, min_slices=min_sl, max_plat_sigma=max_psig)
    res20_g5 = analyze_torelon_scale(d20, n_blocks=40, min_slices=min_sl, max_plat_sigma=max_psig)
    # Also extract A1++ on 16^4 so 16^4 has its own matched-volume non-interacting clearance 2*a*E_w(16) - a*m0(16)
    res16_a1 = analyze_a1_and_pair(d16, n_blocks=40, min_slices=min_sl, max_plat_sigma=max_psig)

    # Shared-configuration jackknife ratio R0(beta=2.427, L=20) = a*m0(20) / (a*sqrt(sigma)(20))
    r0_20_val = float(res20_g4["a_m0_cosh"]["mass"]) / float(res20_g5["a_sqrt_sigma_nambu_goto"]["value"])
    r0_20_jk = res20_g4["a_m0_jk"] / res20_g5["a_sqrt_sigma_nambu_goto_jk"]
    r0_20_se = jk_se(r0_20_val, r0_20_jk)

    checks_g5 = []
    for tag, rt, ra1, pub_s, pub_se in [
        ("16^4", res16_g5, res16_a1, float(g5["published_a_sqrt_sigma_L16"]), float(g5["published_a_sqrt_sigma_L16_err"])),
        ("16x20^3", res20_g5, res20_g4, float(g5["published_a_sqrt_sigma_L20"]), float(g5["published_a_sqrt_sigma_L20_err"])),
    ]:
        # 1. N_ind >= 100
        min_n = float(prec["spectroscopy_min_n_ind"])
        add_chk(checks_g5, f"torelon_min_n_ind_{tag}", rt["n_ind_torelon"], min_n / 3.0, 3.0, "ge")
        # 2. Torelon plateau flatness <= 1.0 sigma across >= 3 slices
        ew = rt["a_Ew"]
        plat_pull = float(ew["max_slice_pull_sigma"]) if ew["found"] else 99.0
        add_chk(checks_g5, f"torelon_meff_plateau_flatness_{tag}", plat_pull, 1.0, max_psig, "le")
        add_chk(checks_g5, f"torelon_meff_min_slices_{tag}", float(ew["n_slices"]), float(min_sl) / 3.0, 3.0, "ge")
        # 3. rel SE(a*sqrt(sigma)) <= 1%
        ng = rt["a_sqrt_sigma_nambu_goto"]
        max_srse = float(g5["a_sqrt_sigma_rel_se_max"])
        add_chk(checks_g5, f"a_sqrt_sigma_rel_se_{tag}", float(ng["rel_se"]), max_srse / 3.0, 3.0, "le")
        # 4. Nambu-Goto vs Luscher relative difference <= 1%
        max_ng_lu = float(g5["max_ng_vs_luscher_rel_diff"])
        add_chk(
            checks_g5,
            f"ng_vs_luscher_rel_diff_{tag}",
            float(rt["ng_vs_luscher_systematic"]["rel_diff"]),
            max_ng_lu / 3.0,
            3.0,
            "le",
        )
        # 5. Match published a*sqrt(sigma) within 3.0 sigma
        diff_s = abs(float(ng["value"]) - pub_s)
        sig_s = math.sqrt(float(ng["se"]) ** 2 + pub_se ** 2)
        add_chk(checks_g5, f"published_a_sqrt_sigma_match_{tag}", diff_s, sig_s, float(g5["match_max_sigma"]), "le")
        # 6. Non-interacting ditorelon clearance: 2*a*E_w(L) - a*m0(L) >= 3.0 * sqrt(4*SE_Ew^2 + SE_m^2)
        am_val = float(ra1["a_m0_cosh"]["mass"])
        am_se = float(ra1["a_m0_cosh"]["se"])
        ni_diff = 2.0 * float(ew["mass"]) - am_val
        ni_sig = math.sqrt(4.0 * (float(ew["se"]) ** 2) + am_se ** 2)
        add_chk(
            checks_g5,
            f"noninteracting_ditorelon_clearance_{tag}",
            ni_diff,
            ni_sig,
            float(g5["noninteracting_clearance_min_sigma"]),
            "ge",
        )

    failed_g5 = [c["name"] for c in checks_g5 if not c["pass"]]
    status_g5 = "PASS" if not failed_g5 else "STOP"

    art_g5 = {
        "gate": "gate05",
        "group": "SU(2)",
        "git_commit": git_head(),
        "su2_config_sha256": cfg_sha,
        "beta": beta,
        "volumes": [[16, 16, 16, 16], [16, 20, 20, 20]],
        "sweeps": {
            "16^4": d16["n_meas"] * d16["meas_stride"],
            "16x20^3": d20["n_meas"] * d20["meas_stride"],
        },
        "tau_int": {
            "16^4_plaquette": res16_g5["tau_int_sweeps"]["plaquette"],
            "16^4_smeared_torelon_sq": res16_g5["tau_int_sweeps"]["smeared_torelon_sq"],
            "16x20^3_plaquette": res20_g5["tau_int_sweeps"]["plaquette"],
            "16x20^3_smeared_torelon_sq": res20_g5["tau_int_sweeps"]["smeared_torelon_sq"],
        },
        "measurements": {
            "primary_ansatz": g5["primary_ansatz"],
            "secondary_ansatz": g5["secondary_ansatz"],
            "16^4": strip_jk(res16_g5),
            "16^4_a_m0_for_clearance": res16_a1["a_m0_cosh"],
            "16x20^3": strip_jk(res20_g5),
            "shared_ensemble_R0_beta_2427_L20": {
                "m0_over_sqrt_sigma": r0_20_val,
                "se_jk": r0_20_se,
                "rel_se": r0_20_se / r0_20_val,
                "offset_vs_continuum_3781_pct": 100.0 * (r0_20_val - 3.781) / 3.781,
                "note": "Out-of-sample coarse calibration point (~5.5% below continuum 3.781); excluded from continuum fit.",
            },
        },
        "thresholds_copied": {
            "match_max_sigma": float(g5["match_max_sigma"]),
            "a_sqrt_sigma_rel_se_max": float(g5["a_sqrt_sigma_rel_se_max"]),
            "max_ng_vs_luscher_rel_diff": float(g5["max_ng_vs_luscher_rel_diff"]),
            "noninteracting_clearance_min_sigma": float(g5["noninteracting_clearance_min_sigma"]),
            "spectroscopy_min_n_ind": int(prec["spectroscopy_min_n_ind"]),
            "meff_min_plateau_slices": min_sl,
            "meff_plateau_max_sigma": max_psig,
            "published_a_sqrt_sigma_L16": float(g5["published_a_sqrt_sigma_L16"]),
            "published_a_sqrt_sigma_L16_err": float(g5["published_a_sqrt_sigma_L16_err"]),
            "published_a_sqrt_sigma_L20": float(g5["published_a_sqrt_sigma_L20"]),
            "published_a_sqrt_sigma_L20_err": float(g5["published_a_sqrt_sigma_L20_err"]),
        },
        "checks": checks_g5,
        "status": status_g5,
        "failed_criteria": failed_g5,
    }
    OUT_G05.write_text(json.dumps(art_g5, indent=2) + "\n")
    print(f"[gate05] Wrote {OUT_G05}: status={status_g5}, failed={failed_g5}")
    print(
        f"  L=16: a*Ew={res16_g5['a_Ew']['mass']:.5f} +- {res16_g5['a_Ew']['se']:.5f} "
        f"-> a*sqrt(sigma)_NG={res16_g5['a_sqrt_sigma_nambu_goto']['value']:.5f} +- "
        f"{res16_g5['a_sqrt_sigma_nambu_goto']['se']:.5f} (Luscher={res16_g5['a_sqrt_sigma_luscher']['value']:.5f}, "
        f"pub=0.2390(8))"
    )
    print(
        f"  L=20: a*Ew={res20_g5['a_Ew']['mass']:.5f} +- {res20_g5['a_Ew']['se']:.5f} "
        f"-> a*sqrt(sigma)_NG={res20_g5['a_sqrt_sigma_nambu_goto']['value']:.5f} +- "
        f"{res20_g5['a_sqrt_sigma_nambu_goto']['se']:.5f} (Luscher={res20_g5['a_sqrt_sigma_luscher']['value']:.5f}, "
        f"pub=0.24013(41))"
    )
    print(f"  L=20 shared-jk m(0++)/sqrt(sigma) = {r0_20_val:.4f} +- {r0_20_se:.4f}")
    if status_g5 != "PASS":
        sys.exit(1)


if __name__ == "__main__":
    main()
