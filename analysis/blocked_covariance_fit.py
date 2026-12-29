#!/usr/bin/env python3
"""
Blocked-covariance two-state fit for a GEVP-projected SU(2) correlator.

Why: the plateau fits in gate04/05/06 use diagonal errors only, because the run artifacts drop every
per-block jackknife array. This script does the correlated fit properly, on the raw ensemble or on the
per-config sidecar written by save_per_config_sidecar, and reports the fit-window stability band that
the diagonal fit could not give.

Method, per box and channel:
  1. Build the blocked jackknife correlator matrices C_full(t) and C_jk(b, t) exactly as
     su2_spectroscopy.folded_correlator_jk does, so the operator definition matches the plateau fits.
  2. Solve the generalised eigenproblem at (t0, t_ref) on C_full and keep the ground-state eigenvector
     v0, then project every block with the SAME v0: P_b(t) = v0^T C_b(t) v0. Fixed eigenvector, which is
     what su2_spectroscopy does, so the projection noise does not leak into the fit.
  3. Estimate the full covariance of P(t) from the delete-one-block samples,
         Cov(t,t') = (B-1)/B * sum_b (P_b(t) - Pbar(t)) (P_b(t') - Pbar(t')).
  4. Fit  C(t) = A0 [e^{-m0 t} + e^{-m0 (Lt-t)}] + A1 [e^{-m1 t} + e^{-m1 (Lt-t)}]  with that covariance,
     over t in [t_min, t_max], for a scan of t_min. Refit each delete-one-block sample for the parameter
     errors, so the errors and the chi2 come from the same covariance.
  5. Report per t_min: m0, a*sqrt(sigma) (Nambu-Goto and Luscher), chi2/dof, and the spread of m0 across
     the scan. The spread is the systematic the diagonal fit could not report.

numpy only, no scipy. Run:
  python3 analysis/blocked_covariance_fit.py \
      --bin-glob 'build/su2_gate06_runs/meas_v2_2600_30x30_c*_n500_s3.bin' \
      --channel torelon --n-blocks 40 --t-min-scan 1,2,3,4
or from the sidecar:
  python3 analysis/blocked_covariance_fit.py --npz runs/correlators/2.600_30x30x30x30__torelon_per_config.npz
"""
import argparse
import glob
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from su2_spectroscopy import (  # noqa: E402
    folded_correlator_jk,
    load_su2_meas_bins,
    luscher_a_sqrt_sigma,
    make_jackknife_blocks,
    nambu_goto_a_sqrt_sigma,
)

ROOT = Path(__file__).resolve().parent.parent


# ----------------------------------------------------------------------------- input

def load_channel(args) -> dict:
    """Return a data dict with Lt, L, n_meas, meas_stride, beta, and the operator arrays for one channel."""
    if args.npz:
        z = np.load(args.npz)
        meta = json.loads(str(z["meta_json"]))
        data = {
            "Lt": meta["Lt"], "L": meta["L"], "n_meas": meta["n_meas"],
            "meas_stride": meta["meas_stride"], "burn_in": meta.get("burn_in", 0),
            "n_or": meta.get("n_or", 3), "beta": meta["beta"],
            "alpha_ape": meta.get("alpha_ape", 0.5), "smear_steps": meta.get("smear_steps", [0, 0, 0]),
            "shape": meta.get("shape"),
        }
        for name in ("a1_ops", "e1_ops", "e2_ops", "poly_odd"):
            if name in z.files:
                data[name] = z[name]
        data["_source"] = str(args.npz)
        return data

    from bin_guard import check_bin_glob

    paths = sorted(glob.glob(args.bin_glob))
    if not paths:
        raise SystemExit(f"no files match {args.bin_glob!r}")
    check_bin_glob(paths)
    paths.sort(key=lambda p: (0, int(p.rsplit("_c", 1)[1].split("_", 1)[0])) if "_c" in Path(p).name else (1, p))
    data = load_su2_meas_bins([Path(p) for p in paths])
    data["_source"] = f"{len(paths)} chunks: {Path(paths[0]).name} .. {Path(paths[-1]).name}"
    data["_paths"] = paths
    return data


# ----------------------------------------------------------------------------- GEVP projection

def ground_state_vector(C_full: np.ndarray, t0: int = 0, t_ref: int = 1, rcond: float = 0.02) -> np.ndarray:
    """Ground-state eigenvector of C(t_ref) v = lambda C(t0) v, in the raw operator basis.

    Same construction as su2_spectroscopy.solve_gevp_channel, deliberately: operators normalised by
    diag(C(0))^{-1/2}, C(t0) whitened keeping modes above rcond * max, symmetric problem at t_ref, and
    the LARGEST eigenvalue is the ground state because lambda_n(t) ~ exp(-m_n t). Taking the smallest
    eigenvalue returns the heaviest state, which on real data gives a mass several times too big and a
    correlator that dies before t=4, so the fit window then has no signal in it. The returned vector is
    mapped back to the raw basis so it can be applied to C_full and C_jk directly.
    """
    diag0 = np.maximum(np.diag(C_full[0]), 1e-30)
    inv_scale = 1.0 / np.sqrt(diag0)
    Cn = C_full * (inv_scale[None, :, None] * inv_scale[None, None, :])

    s0 = 0.5 * (Cn[t0] + Cn[t0].T)
    evals0, evecs0 = np.linalg.eigh(s0)
    keep = evals0 >= max(1e-12, rcond * float(evals0.max()))
    if not np.any(keep):
        raise RuntimeError("C(t0) has no mode above rcond; pass --rcond larger or --t0 elsewhere")
    W = evecs0[:, keep] / np.sqrt(evals0[keep])[None, :]
    M = 0.5 * (W.T @ (0.5 * (Cn[t_ref] + Cn[t_ref].T)) @ W)
    M = 0.5 * (M + M.T)
    lam, u = np.linalg.eigh(M)
    order = np.argsort(lam)[::-1]          # descending: mode 0 is the lightest state
    v_norm = W @ u[:, order[0]]
    v_raw = v_norm * inv_scale             # undo the diagonal normalisation
    denom = float(v_raw @ C_full[t0] @ v_raw)
    if denom <= 0:
        raise RuntimeError("projected C(t0) is not positive; the eigenvector is not usable")
    return v_raw / math.sqrt(denom)


def project(C: np.ndarray, v: np.ndarray) -> np.ndarray:
    """C is (..., T, K, K) -> (..., T) projected correlator v^T C(t) v."""
    return np.einsum("k,...tkj,j->...t", v, C, v)


# ----------------------------------------------------------------------------- correlated fit

def unpack(p: np.ndarray, states: int = 2):
    """Amplitudes positive, masses positive, and (for two states) m1 > m0 strictly.

    The two-state form is symmetric under (A0, m0) <-> (A1, m1), so without the ordering the fit lands
    in whichever basin it starts in and the labels swap between jackknife blocks, which turns the
    parameter errors into noise. Parameterising m1 = m0 + exp(...) removes the degeneracy outright.
    One-state ordering is [log A0, log m0]; two-state is [log A0, log A1, log m0, log(m1 - m0)].
    """
    A0 = math.exp(min(float(p[0]), 50.0))
    if states == 1:
        m0 = math.exp(min(float(p[1]), 10.0))
        return A0, 0.0, m0, 0.0
    A1 = math.exp(min(float(p[1]), 50.0))
    m0 = math.exp(min(float(p[2]), 10.0))
    m1 = m0 + math.exp(min(float(p[3]), 10.0))
    return A0, A1, m0, m1


def _basis(m: float, t: np.ndarray, Lt: int) -> np.ndarray:
    return np.exp(-m * t) + np.exp(-m * (Lt - t))


def model(p: np.ndarray, t: np.ndarray, Lt: int, states: int = 2) -> np.ndarray:
    A0, A1, m0, m1 = unpack(p, states)
    y = A0 * _basis(m0, t, Lt)
    if states == 2:
        y = y + A1 * _basis(m1, t, Lt)
    return y


def _chi2(p, y, Cinv, t, Lt, states):
    with np.errstate(over="ignore", invalid="ignore"):
        m = model(p, t, Lt, states)
        if not np.all(np.isfinite(m)):
            return float("inf")
        r = y - m
        val = float(r @ Cinv @ r)
    return val if math.isfinite(val) else float("inf")


def _jacobian(p, y, t, Lt, states, h=1e-5):
    base = model(p, t, Lt, states)
    J = np.empty((y.size, p.size))
    for i in range(p.size):
        q = p.copy()
        q[i] += h
        with np.errstate(over="ignore", invalid="ignore"):
            J[:, i] = (model(q, t, Lt, states) - base) / h
    J[~np.isfinite(J)] = 0.0
    return J


def fit_correlated(y: np.ndarray, cov: np.ndarray, t: np.ndarray, Lt: int, p0: np.ndarray,
                   states: int = 2, n_iter: int = 400) -> tuple[np.ndarray, float]:
    """Levenberg-Marquardt on a correlated chi2. Returns (parameters, chi2)."""
    Cinv = np.linalg.pinv(cov, hermitian=True)
    p = np.asarray(p0, dtype=np.float64)
    cur = _chi2(p, y, Cinv, t, Lt, states)
    lam = 1e-3
    for _ in range(n_iter):
        J = _jacobian(p, y, t, Lt, states)
        r = y - model(p, t, Lt, states)
        A = J.T @ Cinv @ J
        g = J.T @ Cinv @ r
        try:
            step = np.linalg.solve(A + lam * np.diag(np.diag(A) + 1e-12), g)
        except np.linalg.LinAlgError:
            lam *= 10.0
            continue
        trial = p + step
        val = _chi2(trial, y, Cinv, t, Lt, states)
        if np.isfinite(val) and val < cur:
            p, cur = trial, val
            lam = max(lam / 3.0, 1e-12)
            if np.max(np.abs(step)) < 1e-10:
                break
        else:
            lam *= 6.0
            if lam > 1e10:
                break
    return p, cur


def initial_guess(y: np.ndarray, t: np.ndarray, Lt: int, cov: np.ndarray, states: int = 2) -> np.ndarray:
    """Coarse mass grid with the amplitudes solved exactly, then that as the LM starting point.

    A plain effective-mass guess lands in the wrong basin often enough to matter: with a weak second
    state the optimiser walks exp(p3) to zero and returns a one-state fit with a large chi2. The model
    is linear in the amplitudes once the masses are fixed, so a grid over the masses costs nothing and
    finds the global basin.
    """
    Cinv = np.linalg.pinv(np.atleast_2d(cov), hermitian=True)

    def lin_fit(masses):
        X = np.column_stack([_basis(m, t, Lt) for m in masses])
        XtC = X.T @ Cinv
        beta = np.linalg.solve(XtC @ X, XtC @ y)
        if not np.all(np.isfinite(beta)) or np.any(beta <= 0):
            return None
        r = y - X @ beta
        return float(r @ Cinv @ r), beta

    best = None
    if states == 1:
        for m0 in np.linspace(0.05, 3.0, 300):
            got = lin_fit([m0])
            if got and (best is None or got[0] < best[0]):
                best = (got[0], got[1][0], m0)
        if best is None:
            return np.log(np.array([max(y[0], 1e-12), 0.5]))
        _, A0, m0 = best
        return np.log(np.array([A0, m0]))

    for m0 in np.linspace(0.05, 3.0, 40):
        for m1 in np.linspace(m0 + 0.05, 8.0, 40):
            got = lin_fit([m0, m1])
            if got and (best is None or got[0] < best[0]):
                best = (got[0], got[1][0], got[1][1], m0, m1)
    if best is None:
        return np.log(np.array([max(y[0], 1e-12), 0.1 * max(y[0], 1e-12), 0.5, 0.5]))
    _, A0, A1, m0, m1 = best
    return np.array([math.log(A0), math.log(A1), math.log(m0), math.log(m1 - m0)])


# ----------------------------------------------------------------------------- driver

def analyse(P_full: np.ndarray, P_jk: np.ndarray, Lt: int, L: int, t_min_scan, t_max: int, label: str,
            states: int = 2) -> dict:
    B, T = P_jk.shape
    norm = float(P_full[0]) if P_full[0] != 0 else 1.0
    y_all = P_full / norm
    yb_all = P_jk / norm

    rows = []
    for t_min in t_min_scan:
        t_max_eff = min(t_max, T - 1)
        if t_max_eff - t_min + 1 < 5:
            rows.append({"t_min": t_min, "skipped": "fewer than 5 points, dof <= 0"})
            continue
        sl = slice(t_min, t_max_eff + 1)
        t = np.arange(t_min, t_max_eff + 1, dtype=np.float64)
        y = y_all[sl]
        yb = yb_all[:, sl]
        dev = yb - yb.mean(axis=0)
        cov = (B - 1) / B * (dev.T @ dev)
        try:
            p, chi2 = fit_correlated(y, cov, t, Lt, initial_guess(y, t, Lt, cov, states), states)
        except Exception as exc:  # noqa: BLE001 - report, never crash the scan
            rows.append({"t_min": t_min, "error": f"{type(exc).__name__}: {exc}"})
            continue
        dof = y.size - p.size
        A0, A1, m0, m1 = unpack(p, states)
        # share of the correlator at the first fitted slice carried by the "ground" state. A two-state
        # fit on single-state data splits off a spurious light state with a negligible amplitude, which
        # then gets reported as a mass; this catches that, where a mass-collapsed-to-zero test does not.
        total0 = float(model(p, t[:1], Lt, states)[0])
        ground0 = float(A0 * _basis(m0, t[:1], Lt)[0])
        share0 = ground0 / total0 if total0 != 0 else 0.0

        # jackknife parameter errors: refit each delete-one-block sample against the full covariance
        jk_m0, jk_m1 = [], []
        for b in range(B):
            try:
                pb, _ = fit_correlated(yb[b], cov, t, Lt, p, states)
                jk_m0.append(unpack(pb, states)[2])
                jk_m1.append(unpack(pb, states)[3])
            except Exception:  # noqa: BLE001
                continue
        jk_m0 = np.asarray(jk_m0)
        jk_m1 = np.asarray(jk_m1)

        def jk_se(vals, centre):
            if vals.size < 2:
                return float("nan")
            return float(math.sqrt((vals.size - 1) / vals.size * np.sum((vals - vals.mean()) ** 2)))

        m0_se = jk_se(jk_m0, m0)
        a_sig_ng = nambu_goto_a_sqrt_sigma(float(m0), L)
        a_sig_lu = luscher_a_sqrt_sigma(float(m0), L)
        ng_jk = np.array([nambu_goto_a_sqrt_sigma(float(x), L) for x in jk_m0])
        lu_jk = np.array([luscher_a_sqrt_sigma(float(x), L) for x in jk_m0])

        rows.append({
            "t_min": t_min,
            "t_max": t_max_eff,
            "n_points": int(y.size),
            "dof": int(dof),
            "chi2": float(chi2),
            "chi2_per_dof": float(chi2 / dof) if dof > 0 else None,
            "chi2_acceptable": bool(dof > 0 and chi2 / dof <= 2.0),
            # a fit that has run into the positivity/clip bound is not a measurement; flag it rather
            # than letting the clipped value be read as a mass
            "fit_at_parameter_bound": bool(m0 >= 2.0e4 or m1 >= 2.0e4 or A0 >= 1e20 or A1 >= 1e20),
            # a mass that has collapsed toward zero is a failed fit, not a light state
            "ground_state_share": share0,
            "fit_collapsed": bool(m0 <= 1e-3 or share0 < 0.05 or (states == 2 and m1 <= m0 + 1e-3) or not math.isfinite(m0_se)),
            "states": int(states),
            "sqrt_chi2_per_dof": float(math.sqrt(max(chi2 / dof, 0.0))) if dof > 0 else None,
            "a_Ew": float(m0),
            "a_Ew_se": m0_se,
            "a_m1": float(m1),
            "a_m1_se": jk_se(jk_m1, m1),
            "A0": float(A0),
            "A1": float(A1),
            "a_sqrt_sigma_nambu_goto": {"value": a_sig_ng, "se": jk_se(ng_jk, a_sig_ng)},
            "a_sqrt_sigma_luscher": {"value": a_sig_lu, "se": jk_se(lu_jk, a_sig_lu)},
        })

    summary = {"label": label, "n_blocks": int(B), "rows": rows}
    summary["stability"] = summarise_stability(rows)
    return summary


def summarise_stability(rows: list[dict]) -> dict:
    """Fit-window stability, computed from usable rows only.

    A row flagged fit_collapsed or fit_at_parameter_bound is not a measurement: its a_Ew is a
    collapsed or clipped value. Including such a row in the band is not conservative, it is wrong in
    both directions. It widens the spread (a collapsed row at 0.0000 next to a good row at 0.5085
    reports a spread of 0.5085) and it can carry the verdict, so a scan whose only stable-looking
    rows all failed can still print "window-stable".

    So: split the rows, compute the band from the usable ones, and name the excluded ones in the
    output with the reason and the value they would have contributed.
    """
    usable = [
        r for r in rows
        if "a_Ew" in r and not r.get("fit_collapsed") and not r.get("fit_at_parameter_bound")
    ]
    excluded = [
        {
            "t_min": r.get("t_min"),
            "reason": "failed fit" if r.get("fit_collapsed") else "at parameter bound",
            "a_Ew": r.get("a_Ew"),
        }
        for r in rows
        if "a_Ew" in r and (r.get("fit_collapsed") or r.get("fit_at_parameter_bound"))
    ]
    out = {"usable_rows": len(usable), "excluded_rows": excluded}
    if not usable:
        out["verdict"] = "no usable window: every fit in the scan failed"
        return out
    vals = np.array([r["a_Ew"] for r in usable])
    errs = np.array([r["a_Ew_se"] for r in usable])
    spread = float(vals.max() - vals.min())
    med = float(np.nanmedian(errs))
    best = float(np.nanmin(errs))
    # Two tolerances, and the verdict has to clear both. The median error across the scan is the
    # lenient one: the noisiest windows are in it, so a scan with one tight late window can look
    # stable against a tolerance set by its own worst row. The best single error is the strict one:
    # if the spread is more than twice the smallest error in the scan, the window is a real
    # systematic and quoting any one row hides it.
    ok_med = spread <= 2.0 * med
    ok_best = spread <= 2.0 * best
    if ok_med and ok_best:
        verdict = "window-stable"
    elif ok_med and not ok_best:
        verdict = ("window-dependent against the tightest row: the spread exceeds twice the smallest "
                   "statistical error, so quote the spread as the systematic")
    else:
        verdict = "window-dependent: quote the spread as the systematic"
    out.update({
        "a_Ew_min": float(vals.min()),
        "a_Ew_max": float(vals.max()),
        "a_Ew_spread": spread,
        "median_stat_error": med,
        "min_stat_error": best,
        "spread_over_stat_error": float(spread / med) if med > 0 else None,
        "spread_over_best_stat_error": float(spread / best) if best > 0 else None,
        "verdict": verdict,
    })
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin-glob", default=None, help="glob for the chunked .bin files of one ensemble")
    ap.add_argument("--npz", default=None, help="per-config sidecar written by save_per_config_sidecar")
    ap.add_argument("--channel", default="torelon", choices=["torelon", "a1pp", "e2pp"])
    ap.add_argument("--states", type=int, default=2, choices=[1, 2],
                    help="1 for a near-single-state channel such as the torelon; 2 for the glueball drainage fit")
    ap.add_argument("--n-blocks", type=int, default=40)
    ap.add_argument("--block-size", type=int, default=None,
                    help="configurations per block; overrides --n-blocks so the blocking matches an existing analysis")
    ap.add_argument("--t0", type=int, default=0)
    ap.add_argument("--t-ref", type=int, default=1)
    ap.add_argument("--rcond", type=float, default=None,
                    help="whitening cut; defaults to 0.01 for torelon and 0.02 for a1pp/e2pp, matching the gate runners")
    ap.add_argument("--t-min-scan", default="1,2,3,4")
    ap.add_argument("--t-max", type=int, default=None)
    ap.add_argument("--torelon-axis", default="all", choices=["all", "x", "y", "z", "0", "1", "2"],
                    help="spatial axis for torelon (default 'all' averages x,y,z; use 'z' for anisotropic runs)")
    ap.add_argument("--L-wrap", type=int, default=None,
                    help="override wrap length L_w for NG/Luscher inversion on anisotropic boxes")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    if not args.bin_glob and not args.npz:
        ap.error("give --bin-glob or --npz")

    data = load_channel(args)
    Lt = int(data["Lt"])
    L = int(args.L_wrap) if args.L_wrap is not None else int(data["L"])
    n_blocks = args.n_blocks
    if args.block_size:
        n_blocks = max(10, int(data["n_meas"]) // int(args.block_size))
    blocks = make_jackknife_blocks(int(data["n_meas"]), n_blocks=n_blocks)

    if args.channel == "torelon":
        if "poly_odd" not in data:
            raise SystemExit("torelon channel needs poly_odd")
        podd = data["poly_odd"]
        n_levels = int(data.get("n_smear_levels", podd.shape[1] // 3))
        T = Lt // 2 + 1
        C_full = np.zeros((T, n_levels, n_levels))
        C_jk = np.zeros((len(blocks), T, n_levels, n_levels))
        axis_map = {"all": [0, 1, 2], "x": [0], "0": [0], "y": [1], "1": [1], "z": [2], "2": [2]}
        axes = axis_map[args.torelon_axis]
        for d in axes:
            idxs = [lv * 3 + d for lv in range(n_levels)]
            cf, cjk = folded_correlator_jk(podd[:, idxs, :], blocks, subtract_vac=False)
            C_full += cf / float(len(axes))
            C_jk += cjk / float(len(axes))
    elif args.channel == "a1pp":
        if "a1_ops" not in data:
            raise SystemExit("a1pp channel needs a1_ops")
        C_full, C_jk = folded_correlator_jk(data["a1_ops"], blocks, subtract_vac=True)
    else:
        if "e1_ops" not in data or "e2_ops" not in data:
            raise SystemExit("e2pp channel needs e1_ops and e2_ops")
        cf1, cjk1 = folded_correlator_jk(data["e1_ops"], blocks, subtract_vac=False)
        cf2, cjk2 = folded_correlator_jk(data["e2_ops"], blocks, subtract_vac=False)
        C_full = 0.5 * (cf1 + cf2)
        C_jk = 0.5 * (cjk1 + cjk2)

    rcond = args.rcond if args.rcond is not None else (0.01 if args.channel == "torelon" else 0.02)
    v0 = ground_state_vector(C_full, args.t0, args.t_ref, rcond=rcond)
    P_full = project(C_full, v0)
    P_jk = project(C_jk, v0)

    label = f"{float(data['beta']):.3f}_Lt{Lt}_L{L}"
    t_max = args.t_max if args.t_max is not None else (Lt // 2 - 1)
    t_min_scan = [int(x) for x in str(args.t_min_scan).split(",") if str(x).strip()]
    out = analyse(P_full, P_jk, Lt, L, t_min_scan, t_max, label, states=args.states)
    out.update({
        "source": data.get("_source"),
        "channel": args.channel,
        "states": args.states,
        "beta": float(data["beta"]),
        "Lt": Lt,
        "L": L,
        "n_meas": int(data["n_meas"]),
        "meas_stride": int(data["meas_stride"]),
        "gevp_t0": args.t0,
        "gevp_t_ref": args.t_ref,
        "gevp_rcond": rcond,
        "eigenvector": [float(x) for x in v0],
        "projected_correlator": [float(x) for x in P_full / P_full[0]],
    })

    print(f"{label}  channel={args.channel}  n_meas={out['n_meas']}  blocks={len(blocks)}")
    print(f"{'t_min':>5} {'pts':>4} {'dof':>4} {'chi2/dof':>9} {'a*Ew':>9} {'+-':>8} "
          f"{'a*sqrt(sig) NG':>15} {'+-':>8} {'Luscher':>9}")
    for r in out["rows"]:
        if "a_Ew" not in r:
            print(f"{r.get('t_min'):>5}  {r.get('skipped') or r.get('error')}")
            continue
        ng = r["a_sqrt_sigma_nambu_goto"]
        lu = r["a_sqrt_sigma_luscher"]
        c2 = r["chi2_per_dof"]
        flag = ""
        if r.get("fit_at_parameter_bound"):
            flag = "  <-- at parameter bound, not a measurement"
        elif r.get("fit_collapsed"):
            flag = f"  <-- failed fit: ground state carries {r['ground_state_share']*100:.2f}% of C(t_min)"
        print(f"{r['t_min']:>5} {r['n_points']:>4} {r['dof']:>4} {c2:>9.2f} {r['a_Ew']:>9.4f} "
              f"{r['a_Ew_se']:>8.4f} {ng['value']:>15.5f} {ng['se']:>8.5f} {lu['value']:>9.5f}{flag}")
    st = out.get("stability")
    if st:
        if st.get("usable_rows"):
            print(f"\nstability: a*Ew {st['a_Ew_min']:.4f} .. {st['a_Ew_max']:.4f}  "
                  f"spread {st['a_Ew_spread']:.4f}  median stat error {st['median_stat_error']:.4f}  "
                  f"from {st['usable_rows']} usable row(s)")
            print(f"verdict: {st['verdict']}")
        else:
            print(f"\nstability: {st['verdict']}")
        for ex in st.get("excluded_rows", []):
            print(f"  excluded t_min={ex['t_min']}: {ex['reason']} (a*Ew {ex['a_Ew']:.4f})")

    dest = Path(args.out) if args.out else ROOT / "runs" / f"blocked_covariance_{label}_{args.channel}.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nwrote {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
