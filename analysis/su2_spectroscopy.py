#!/usr/bin/env python3
"""
SU(2) Variational Spectroscopy & Torelon Scale-Setting Library (gate04 / gate05 / gate06 / gate07):
- Loads binary SU2MV001 time-slice operator trajectories.
- Computes Madras-Sokal integrated autocorrelation times tau_int on plaquette, spatial Polyakov loop,
  and smeared operator traces.
- Builds blocked-jackknife vacuum-subtracted time-folded correlator matrices:
    C_ij(dt) = (1 / (2*Lt)) sum_{t=0}^{Lt-1} [ <O_i(t+dt) O_j(t)> + <O_i(t-dt) O_j(t)> ] - <O_i><O_j>
- Solves SVD-whitened GEVP at t0 = 1:
    C(t_ref) v_n = lambda_n(t_ref, t0) C(t0) v_n
  and projects the full time dependence lambda_n(t) = (v_n^T C(t) v_n) / (v_n^T C(t0) v_n)
  with identical fixed eigenvectors v_n across jackknife blocks (and per-block variational propagation)
  to eliminate state-swapping noise at larger t while preserving full covariance.
- Computes both standard m_eff(t) = ln(lambda(t) / lambda(t+1)) and periodic cosh-corrected m_eff_cosh(t)
  solving cosh(m*(t - Lt/2)) / cosh(m*(t + 1 - Lt/2)) = lambda(t) / lambda(t+1).
- Enforces the pre-registered plateau criterion: >= 3 consecutive time slices flat within 1.0 sigma
  (|m_eff(t) - m_plateau| <= 1.0 * SE(m_eff(t)) on every slice in the window).
- Classifies eigenstates by normalized C(t0)-metric overlap onto the contractible Wilson-loop sub-basis
  vs the Z2-neutral winding-pair sub-basis, extracting both a*m(0++) and interacting a*E_pair(L) with
  shared-block jackknife difference SE_diff,jk.
- Extracts Z2-odd single-winding torelon ground state a*E_w(L) from the 3x3 APE-smeared Polyakov-loop
  correlator matrix (strictly Z2-odd, zero vacuum expectation by center symmetry) and inverts both:
    Primary Nambu-Goto: a*E_w(L) = (a^2*sigma)*L*sqrt(1 - 2*pi / (3*(a^2*sigma)*L^2))
      => exact quadratic root: u = a^2*sigma = [ (a*E_w/L)^2 ... ]:
         Wait: (a*E_w)^2 = u^2 * L^2 * (1 - 2*pi / (3 * u * L^2)) = u^2 * L^2 - (2*pi/3) * u
         => L^2 * u^2 - (2*pi/3) * u - (a*E_w)^2 = 0
         => u = [ (2*pi/3) + sqrt((2*pi/3)^2 + 4 * L^2 * (a*E_w)^2) ] / (2 * L^2)
            = (pi / (3*L^2)) + sqrt( (pi / (3*L^2))^2 + (a*E_w / L)^2 )!
    Secondary Luscher:  a*E_w(L) = (a^2*sigma)*L - pi / (3*L)
      => u_luscher = a*E_w(L) / L + pi / (3 * L^2).
"""
import math
import struct
from pathlib import Path
import numpy as np


def madras_sokal_tau_int(xs: np.ndarray, c_window: float = 6.0) -> float:
    x = np.asarray(xs, dtype=np.float64)
    n = x.shape[0]
    if n < 16:
        return 0.5
    c = x - np.mean(x)
    c0 = float(np.dot(c, c)) / n
    if c0 <= 1e-30:
        return 0.5
    tau = 0.5
    max_lag = min(n // 4, 500)
    for lag in range(1, max_lag + 1):
        cov = float(np.dot(c[:-lag], c[lag:])) / (n - lag)
        rho = cov / c0
        if rho <= 0.0:
            break
        tau += rho
        if lag >= c_window * tau:
            break
    return max(0.5, tau)


def load_su2_meas_bin(path: Path) -> dict:
    raw = path.read_bytes()
    magic = raw[:8]
    if magic == b"SU2MV001":
        D = 4
        hdr_i = struct.unpack("<9i", raw[8:44])
        hdr_d = struct.unpack("<2d", raw[44:60])
        Lt, L, n_meas, stride, burn_in, n_or, s0, s1, s2 = hdr_i
        beta, alpha_ape = hdr_d
        shape = [Lt, L, L, L]
        hdr_bytes = 60
        n_a1, n_e1, n_e2, n_podd = 15, 9, 9, 9
    elif magic == b"SU2MV002":
        hdr_i = struct.unpack("<14i", raw[8:64])
        hdr_d = struct.unpack("<2d", raw[64:80])
        D, L0, L1, L2, L3, n_meas, stride, burn_in, n_or, s0, s1, s2, n_a1, n_e1 = hdr_i
        if D not in (2, 3, 4):
            raise ValueError(f"{path}: unsupported dimension D={D} (must be 2, 3, or 4)")
        beta, alpha_ape = hdr_d
        shape = [L0, L1, L2, L3][:D]
        Lt, L = shape[0], shape[1]
        hdr_bytes = 80
        n_e2 = n_e1
        n_levels = max(1, n_a1 // 5)
        n_podd = n_levels * (D - 1) if D > 1 else 0
    else:
        raise ValueError(f"{path}: bad magic {magic!r} (expected SU2MV001 or SU2MV002)")

    rec_doubles = 4 + (n_a1 + n_e1 + n_e2 + n_podd) * Lt
    expected_bytes = hdr_bytes + n_meas * rec_doubles * 8
    if len(raw) != expected_bytes:
        raise ValueError(f"{path}: size {len(raw)} != expected {expected_bytes}")

    arr = np.frombuffer(raw, dtype="<f8", offset=hdr_bytes).reshape(n_meas, rec_doubles)
    plaq = arr[:, 0].copy()
    poly_unsm = arr[:, 1].copy()
    sweep_ms = arr[:, 2].copy()
    meas_ms = arr[:, 3].copy()

    off = 4
    a1 = arr[:, off : off + n_a1 * Lt].reshape(n_meas, n_a1, Lt).copy()
    off += n_a1 * Lt
    e1 = arr[:, off : off + n_e1 * Lt].reshape(n_meas, n_e1, Lt).copy()
    off += n_e1 * Lt
    e2 = arr[:, off : off + n_e2 * Lt].reshape(n_meas, n_e2, Lt).copy()
    off += n_e2 * Lt
    podd = arr[:, off : off + n_podd * Lt].reshape(n_meas, n_podd, Lt).copy()

    return {
        "D": D,
        "shape": shape,
        "Lt": Lt,
        "L": L,
        "n_meas": n_meas,
        "meas_stride": stride,
        "burn_in": burn_in,
        "n_or": n_or,
        "smear_steps": [s0, s1, s2],
        "n_smear_levels": n_a1 // 5,
        "beta": beta,
        "alpha_ape": alpha_ape,
        "plaquette": plaq,
        "poly_unsmeared": poly_unsm,
        "sweep_ms": sweep_ms,
        "meas_ms": meas_ms,
        "a1_ops": a1,     # (N, 15, Lt)
        "e1_ops": e1,     # (N, 9, Lt)
        "e2_ops": e2,     # (N, 9, Lt)
        "poly_odd": podd, # (N, 9, Lt) -> (level*3 + dir)
    }


def load_su2_meas_bins(paths: list[Path]) -> dict:
    """Load and concatenate one or more independent SU2MV001 trajectory files of identical lattice/smearing parameters."""
    if not paths:
        raise ValueError("Empty paths list")
    if len(paths) == 1:
        return load_su2_meas_bin(paths[0])
    parts = [load_su2_meas_bin(p) for p in paths]
    ref = parts[0]
    for p, d in zip(paths[1:], parts[1:]):
        for k in ("D", "shape", "Lt", "L", "meas_stride", "n_or", "smear_steps", "beta", "alpha_ape", "n_meas"):
            if d[k] != ref[k]:
                raise ValueError(f"Mismatch on {k} when concatenating {p}: {d[k]} != {ref[k]}")
    return {
        "D": ref["D"],
        "shape": ref["shape"],
        "Lt": ref["Lt"],
        "L": ref["L"],
        "n_meas": sum(d["n_meas"] for d in parts),
        "meas_stride": ref["meas_stride"],
        "burn_in": ref["burn_in"],
        "n_or": ref["n_or"],
        "smear_steps": ref["smear_steps"],
        "n_smear_levels": ref.get("n_smear_levels", ref["a1_ops"].shape[1] // 5),
        "beta": ref["beta"],
        "alpha_ape": ref["alpha_ape"],
        "plaquette": np.concatenate([d["plaquette"] for d in parts], axis=0),
        "poly_unsmeared": np.concatenate([d["poly_unsmeared"] for d in parts], axis=0),
        "sweep_ms": np.concatenate([d["sweep_ms"] for d in parts], axis=0),
        "meas_ms": np.concatenate([d["meas_ms"] for d in parts], axis=0),
        "a1_ops": np.concatenate([d["a1_ops"] for d in parts], axis=0),
        "e1_ops": np.concatenate([d["e1_ops"] for d in parts], axis=0),
        "e2_ops": np.concatenate([d["e2_ops"] for d in parts], axis=0),
        "poly_odd": np.concatenate([d["poly_odd"] for d in parts], axis=0),
    }


def make_jackknife_blocks(n_meas: int, n_blocks: int = 40) -> list[tuple[int, int]]:
    b = min(n_blocks, n_meas // 10)
    b = max(10, b)
    block_size = n_meas // b
    return [(i * block_size, (i + 1) * block_size if i < b - 1 else n_meas) for i in range(b)]


def folded_correlator_jk(ops: np.ndarray, blocks: list[tuple[int, int]], subtract_vac: bool = True):
    """
    ops: shape (N, K, Lt)
    Returns:
      C_full: (Lt//2 + 1, K, K)
      C_jk:   (B, Lt//2 + 1, K, K) leave-one-block-out jackknife correlator matrices
    """
    N, K, Lt = ops.shape
    max_dt = Lt // 2
    B = len(blocks)

    # Precompute per-measurement time-averaged value and folded cross-correlations via FFT or direct shifts
    # Lt <= 40 and K <= 15, direct roll is fast and exact!
    # Per-block sums of O_i (summed over t) and sum_{t} O_i(t+dt) O_j(t)
    blk_cnt = np.zeros(B, dtype=np.float64)
    blk_mean_sum = np.zeros((B, K), dtype=np.float64)
    blk_corr_sum = np.zeros((B, max_dt + 1, K, K), dtype=np.float64)

    for b_idx, (s, e) in enumerate(blocks):
        sub = ops[s:e]  # (nb, K, Lt)
        nb = sub.shape[0]
        blk_cnt[b_idx] = nb
        # Time-averaged sum over configs in block
        blk_mean_sum[b_idx] = np.sum(np.mean(sub, axis=2), axis=0)
        for dt in range(max_dt + 1):
            shifted_f = np.roll(sub, -dt, axis=2)
            shifted_b = np.roll(sub, dt, axis=2)
            sym_shift = 0.5 * (shifted_f + shifted_b)
            # Average over Lt, sum over nb: einsum('nkt,njt->kj') / Lt
            cross = np.einsum("nkt,njt->kj", sub, sym_shift) / float(Lt)
            blk_corr_sum[b_idx, dt] = 0.5 * (cross + cross.T)

    tot_cnt = float(np.sum(blk_cnt))
    tot_mean_sum = np.sum(blk_mean_sum, axis=0)
    tot_corr_sum = np.sum(blk_corr_sum, axis=0)

    mean_full = tot_mean_sum / tot_cnt
    C_full = tot_corr_sum / tot_cnt
    if subtract_vac:
        vac = np.outer(mean_full, mean_full)
        C_full = C_full - vac[None, :, :]

    C_jk = np.zeros((B, max_dt + 1, K, K), dtype=np.float64)
    for b_idx in range(B):
        rem_cnt = tot_cnt - blk_cnt[b_idx]
        m_b = (tot_mean_sum - blk_mean_sum[b_idx]) / rem_cnt
        c_b = (tot_corr_sum - blk_corr_sum[b_idx]) / rem_cnt
        if subtract_vac:
            c_b = c_b - np.outer(m_b, m_b)[None, :, :]
        C_jk[b_idx] = c_b

    return C_full, C_jk


DEFAULT_SIDECAR_DIR = Path(__file__).resolve().parent.parent / "runs" / "correlators"


def box_label(data: dict) -> str:
    """Collision-free box label from the loaded ensemble header, e.g. 2.600_30x30x36x36.

    Must use the full shape: 30^4 and 30x36^3 both have Lt = 30 and L = 30, so a label built from
    (beta, Lt, L) alone maps two different boxes onto one filename.
    """
    beta = float(data["beta"])
    shape = data.get("shape") or [data["Lt"], data["L"], data["L"], data["L"]]
    return f"{beta:.3f}_" + "x".join(str(int(s)) for s in shape)


def sidecar_path(channel: str, data: dict, directory=None) -> Path:
    d = Path(directory) if directory is not None else DEFAULT_SIDECAR_DIR
    return d / f"{box_label(data)}__{channel}_per_config.npz"


def save_per_config_sidecar(path, *, channel: str, data: dict, arrays: dict, extra_meta: dict | None = None) -> dict:
    """Persist the per-configuration operator time series that a fit was computed from.

    Every *_jk key is stripped from runs/*.json, so once the raw .bin ensemble is gone the
    configuration-level covariance of any fitted number is unrecoverable. These arrays are the
    primitive that fixes that: from them the blocked covariance, a multi-state re-fit or a
    different plateau window can all be recomputed without the gauge configurations.

    Stored uncompressed: float64 Monte Carlo operator data does not compress, and a compression
    pass on a ~50 MB array costs seconds per box for no saving.

    The manifest carries the npz's sha256 so the run artifact proves which sidecar its numbers came from.
    """
    import hashlib
    import json as _json

    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    payload = {name: np.ascontiguousarray(np.asarray(arr, dtype=np.float64)) for name, arr in arrays.items()}
    meta = {
        "channel": channel,
        "box_label": box_label(data),
        "shape": [int(x) for x in (data.get("shape") or [data["Lt"], data["L"], data["L"], data["L"]])],
        "Lt": int(data["Lt"]),
        "L": int(data["L"]),
        "n_meas": int(data["n_meas"]),
        "meas_stride": int(data["meas_stride"]),
        "burn_in": int(data["burn_in"]),
        "n_or": int(data["n_or"]),
        "beta": float(data["beta"]),
        "alpha_ape": float(data["alpha_ape"]),
        "smear_steps": [int(x) for x in data["smear_steps"]],
        "arrays": {name: [int(x) for x in arr.shape] for name, arr in payload.items()},
        **(extra_meta or {}),
    }
    np.savez(p, **payload, meta_json=np.array(_json.dumps(meta, sort_keys=True)))
    raw = p.read_bytes()
    return {
        "path": str(p),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "bytes": len(raw),
        "channel": channel,
        "n_meas": int(data["n_meas"]),
        "arrays": {name: [int(x) for x in arr.shape] for name, arr in payload.items()},
    }


def solve_cosh_meff(ratio: float, t: int, Lt: int) -> float:
    """Solve cosh(m*(t - Lt/2)) / cosh(m*(t + 1 - Lt/2)) = ratio for m > 0.
    Wait: at t < Lt/2, let d0 = Lt/2 - t > 0 and d1 = Lt/2 - (t + 1) = d0 - 1 >= 0.
    Since cosh(m*d0) > cosh(m*d1) for d0 > d1 >= 0 and m > 0, ratio = lambda(t)/lambda(t+1) > 1!
    When ratio <= 1.0, return NaN."""
    if not np.isfinite(ratio) or ratio <= 1.0:
        return float("nan")
    d0 = 0.5 * Lt - float(t)
    d1 = 0.5 * Lt - float(t + 1)
    if d0 <= 0.0:
        return float("nan")
    # Initial bracket around ln(ratio)
    m_log = math.log(ratio)
    lo = 1e-6
    hi = max(5.0, 2.5 * m_log)

    def f(m: float) -> float:
        # Avoid overflow for large m*d0: cosh(m*d0)/cosh(m*d1) = exp(m*(d0-d1)) * (1 + exp(-2*m*d0)) / (1 + exp(-2*m*d1))
        e0 = math.exp(-2.0 * m * d0) if m * d0 < 200 else 0.0
        e1 = math.exp(-2.0 * m * abs(d1)) if m * abs(d1) < 200 else 0.0
        # note d0 - |d1| = 1 when d1 >= 0
        if d1 >= 0:
            val = math.exp(m) * (1.0 + e0) / (1.0 + e1)
        else:
            val = (1.0 + e0) / (1.0 + e1)
        return val - ratio

    if f(lo) >= 0.0:
        return lo
    while f(hi) < 0.0 and hi < 50.0:
        hi *= 2.0
    if f(hi) < 0.0:
        return m_log
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def jk_se(full_val: float, jk_vals: np.ndarray) -> float:
    B = len(jk_vals)
    diffs = jk_vals - np.mean(jk_vals)
    return float(math.sqrt((B - 1.0) / B * float(np.dot(diffs, diffs))))


def solve_gevp_channel(
    C_full: np.ndarray,
    C_jk: np.ndarray,
    Lt: int,
    t0: int = 0,
    t_ref: int = 1,
    svd_rcond: float = 0.02,
    subbasis_masks: dict[str, list[int]] | None = None,
):
    """
    SVD-whitened GEVP on C(t_ref) v = lambda C(t0) v (default t0=0, t_ref=1 per Teper/Morningstar-Peardon
    glueball variational method, where C(0) has minimal statistical noise and every effective mass
    m_eff(1), m_eff(2), m_eff(3), ... is strictly outside the GEVP calibration interval [0, 1]!):
    1. Normalize operators by diag(C_full(0))^{-1/2}.
    2. Keep whitened modes of C_norm(t0) with eigenvalue >= svd_rcond * max_eig.
    3. Solve symmetric eigenvalue problem in whitened space at t_ref, sort eigenvalues descending.
    4. Project both full-sample C_full(t) and leave-one-block-out jackknife matrices C_jk[b, t] onto
       the fixed orthonormal full-sample variational eigenvectors v_n (which eliminates O(1/N) finite-sample
       Rayleigh-quotient optimization bias at t_ref and prevents branch-cut state swapping across blocks!).
    """
    B, n_t, K, _ = C_jk.shape

    diag0 = np.maximum(np.diag(C_full[0]), 1e-30)
    inv_scale = 1.0 / np.sqrt(diag0)
    Cn_full = C_full * (inv_scale[None, :, None] * inv_scale[None, None, :])
    Cn_jk = C_jk * (inv_scale[None, None, :, None] * inv_scale[None, None, None, :])

    def gevp_solve_single(Cn_t0: np.ndarray, Cn_tref: np.ndarray):
        s0 = 0.5 * (Cn_t0 + Cn_t0.T)
        evals0, evecs0 = np.linalg.eigh(s0)
        max_ev = float(np.max(evals0))
        keep = evals0 >= max(1e-12, svd_rcond * max_ev)
        evals_k = evals0[keep]
        evecs_k = evecs0[:, keep]
        W = evecs_k * (1.0 / np.sqrt(evals_k))[None, :]
        M = 0.5 * (W.T @ (0.5 * (Cn_tref + Cn_tref.T)) @ W)
        M = 0.5 * (M + M.T)
        lam, u = np.linalg.eigh(M)
        order = np.argsort(lam)[::-1]
        lam = lam[order]
        u = u[:, order]
        V = W @ u
        return lam, V

    lam_ref, V_full = gevp_solve_single(Cn_full[t0], Cn_full[t_ref])
    n_modes = V_full.shape[1]

    lam_full = np.zeros((n_modes, n_t), dtype=np.float64)
    lam_jk = np.zeros((B, n_modes, n_t), dtype=np.float64)
    for n in range(n_modes):
        vn = V_full[:, n]
        denom_full = max(1e-15, float(vn.T @ Cn_full[t0] @ vn))
        for t in range(n_t):
            lam_full[n, t] = float(vn.T @ Cn_full[t] @ vn) / denom_full
        for b in range(B):
            denom_b = max(1e-15, float(vn.T @ Cn_jk[b, t0] @ vn))
            for t in range(n_t):
                lam_jk[b, n, t] = float(vn.T @ Cn_jk[b, t] @ vn) / denom_b

    # Effective masses: both standard ln(lambda(t)/lambda(t+1)) and cosh-corrected
    meff_log = np.full((n_modes, n_t - 1), np.nan)
    meff_log_se = np.full((n_modes, n_t - 1), np.nan)
    meff_log_jk = np.full((B, n_modes, n_t - 1), np.nan)

    meff_cosh = np.full((n_modes, n_t - 1), np.nan)
    meff_cosh_se = np.full((n_modes, n_t - 1), np.nan)
    meff_cosh_jk = np.full((B, n_modes, n_t - 1), np.nan)

    for n in range(n_modes):
        for t in range(n_t - 1):
            if lam_full[n, t] > 0 and lam_full[n, t + 1] > 0:
                r_full = lam_full[n, t] / lam_full[n, t + 1]
                if r_full > 1.0:
                    meff_log[n, t] = math.log(r_full)
                    meff_cosh[n, t] = solve_cosh_meff(r_full, t, Lt)
                    ok = True
                    for b in range(B):
                        if lam_jk[b, n, t] > 0 and lam_jk[b, n, t + 1] > 0:
                            rb = lam_jk[b, n, t] / lam_jk[b, n, t + 1]
                            if rb > 1.0:
                                meff_log_jk[b, n, t] = math.log(rb)
                                meff_cosh_jk[b, n, t] = solve_cosh_meff(rb, t, Lt)
                            else:
                                ok = False
                        else:
                            ok = False
                    if ok:
                        meff_log_se[n, t] = jk_se(meff_log[n, t], meff_log_jk[:, n, t])
                        meff_cosh_se[n, t] = jk_se(meff_cosh[n, t], meff_cosh_jk[:, n, t])

    # Sub-basis overlaps for each mode
    overlaps = []
    C0_mat = 0.5 * (Cn_full[t0] + Cn_full[t0].T)
    diag_t0 = np.maximum(np.diag(C0_mat), 1e-30)
    for n in range(n_modes):
        vn = V_full[:, n]
        # Correlator-metric projections <n | O_i> / sqrt(<O_i | O_i>) at t0
        proj = (C0_mat @ vn) / np.sqrt(diag_t0)
        entry = {}
        if subbasis_masks:
            raw_w = {}
            for sname, idxs in subbasis_masks.items():
                # Subspace R^2 projection: vn^T C0[:, S] (C0[S, S])^+ C0[S, :] vn
                S = np.array(idxs, dtype=int)
                Css = C0_mat[np.ix_(S, S)]
                Csv = C0_mat[S, :] @ vn
                r2 = float(Csv.T @ np.linalg.pinv(Css, rcond=1e-4) @ Csv)
                entry[f"{sname}_subspace_r2"] = min(1.0, max(0.0, r2))
                entry[f"{sname}_max_op_corr"] = float(np.max(np.abs(proj[S])))
                raw_w[sname] = float(np.sum((vn[S] ** 2) * diag_t0[S]))
            tot_w = max(1e-30, sum(raw_w.values()))
            for sname, wv in raw_w.items():
                entry[f"{sname}_coeff_frac"] = wv / tot_w
        overlaps.append(entry)

    return {
        "t0": t0,
        "t_ref": t_ref,
        "n_modes": n_modes,
        "eigenvalues_t_ref": lam_ref.tolist(),
        "meff_log": meff_log,
        "meff_log_se": meff_log_se,
        "meff_log_jk": meff_log_jk,
        "meff_cosh": meff_cosh,
        "meff_cosh_se": meff_cosh_se,
        "meff_cosh_jk": meff_cosh_jk,
        "overlaps": overlaps,
    }


def extract_plateau(
    meff: np.ndarray,
    meff_se: np.ndarray,
    meff_jk: np.ndarray,
    t_min_start: int = 1,
    t_max_end: int | None = None,
    min_slices: int = 3,
    max_sigma: float = 1.0,
    max_rel_se_first: float = 0.25,
) -> dict:
    """
    Pre-registered plateau finder:
    Searches contiguous windows [t_start, t_end] (length >= min_slices, t_start >= t_min_start)
    where all slices in the window have finite jackknife SE (and the leading slice t_start has
    well-determined signal rel_SE <= max_rel_se_first so pure-noise tail windows at t ~ Lt/2
    cannot masquerade as plateaus), fits inverse-variance weighted constant m_plat (and jackknife
    blocks m_plat_jk), and checks max_{t in window} |m_eff(t) - m_plat| / SE(m_eff(t)) <= max_sigma (1.0 sigma).
    """
    n_slices = len(meff)
    if t_max_end is not None:
        n_slices = min(n_slices, t_max_end + 1)
    B = meff_jk.shape[0]
    best = None

    for t_s in range(t_min_start, n_slices - min_slices + 1):
        for length in range(min_slices, n_slices - t_s + 1):
            t_e = t_s + length - 1  # inclusive
            vals = meff[t_s : t_e + 1]
            ses = meff_se[t_s : t_e + 1]
            jks = meff_jk[:, t_s : t_e + 1]
            if not (np.all(np.isfinite(vals)) and np.all(np.isfinite(ses)) and np.all(ses > 0)):
                continue
            if not np.all(np.isfinite(jks)):
                continue
            if ses[0] / max(1e-12, abs(vals[0])) > max_rel_se_first:
                continue
            # Prevent appending wild >100% error tail slices that add zero information
            if ses[-1] / max(1e-12, abs(vals[-1])) > 1.25:
                continue

            w = 1.0 / (ses ** 2)
            w_sum = float(np.sum(w))
            m_plat = float(np.sum(w * vals) / w_sum)
            m_jk = np.sum(jks * w[None, :], axis=1) / w_sum
            m_se = jk_se(m_plat, m_jk)

            pulls = np.abs(vals - m_plat) / ses
            max_pull = float(np.max(pulls))
            chi2 = float(np.sum(((vals - m_plat) / ses) ** 2))
            ndf = length - 1

            if max_pull <= max_sigma:
                cand = {
                    "found": True,
                    "t_start": int(t_s),
                    "t_end": int(t_e),
                    "n_slices": int(length),
                    "mass": m_plat,
                    "se": m_se,
                    "rel_se": m_se / abs(m_plat) if m_plat != 0 else float("inf"),
                    "jk": m_jk,
                    "max_slice_pull_sigma": max_pull,
                    "chi2_diag": chi2,
                    "chi2_ndf_diag": chi2 / max(1, ndf),
                }
                if best is None:
                    best = cand
                else:
                    # Prefer earliest passing t_start; for same t_start, only extend to t_e+1 if the final slice
                    # has meaningful signal (rel_se <= 0.35) rather than pure exponential-decay noise!
                    last_rel_se = ses[-1] / max(1e-12, abs(vals[-1]))
                    if cand["t_start"] < best["t_start"] or (
                        cand["t_start"] == best["t_start"]
                        and cand["n_slices"] > best["n_slices"]
                        and last_rel_se <= 0.35
                    ):
                        best = cand

    if best is not None:
        return best

    # Fallback report when no window satisfies 1.0 sigma (so gate fails transparently with diagnostic numbers)
    fallback = None
    for t_s in range(t_min_start, n_slices - min_slices + 1):
        t_e = t_s + min_slices - 1
        vals = meff[t_s : t_e + 1]
        ses = meff_se[t_s : t_e + 1]
        jks = meff_jk[:, t_s : t_e + 1]
        if not (np.all(np.isfinite(vals)) and np.all(np.isfinite(ses)) and np.all(ses > 0) and np.all(np.isfinite(jks))):
            continue
        w = 1.0 / (ses ** 2)
        m_plat = float(np.sum(w * vals) / np.sum(w))
        m_jk = np.sum(jks * w[None, :], axis=1) / np.sum(w)
        m_se = jk_se(m_plat, m_jk)
        max_pull = float(np.max(np.abs(vals - m_plat) / ses))
        if fallback is None or max_pull < fallback["max_slice_pull_sigma"]:
            fallback = {
                "found": False,
                "t_start": int(t_s),
                "t_end": int(t_e),
                "n_slices": int(min_slices),
                "mass": m_plat,
                "se": m_se,
                "rel_se": m_se / abs(m_plat) if m_plat != 0 else float("inf"),
                "jk": m_jk,
                "max_slice_pull_sigma": max_pull,
                "chi2_diag": float(np.sum(((vals - m_plat) / ses) ** 2)),
                "chi2_ndf_diag": float(np.sum(((vals - m_plat) / ses) ** 2)) / max(1, min_slices - 1),
            }
    if fallback is not None:
        return fallback
    return {
        "found": False,
        "t_start": -1,
        "t_end": -1,
        "n_slices": 0,
        "mass": float("nan"),
        "se": float("nan"),
        "rel_se": float("nan"),
        "jk": np.full(B, np.nan),
        "max_slice_pull_sigma": float("inf"),
        "chi2_diag": float("nan"),
        "chi2_ndf_diag": float("nan"),
    }


def nambu_goto_a_sqrt_sigma(a_ew: float, L: int, D: int = 4) -> float:
    """Invert a*E_w(L) = (a^2*sigma)*L*sqrt(1 - (D-2)*pi/(3*(a^2*sigma)*L^2)) for a*sqrt(sigma):
    u = a^2*sigma = c + sqrt( c^2 + (a*E_w / L)^2 ), c = (D-2)*pi/(6*L^2)."""
    c = float(D - 2) * math.pi / (6.0 * float(L * L))
    u = c + math.sqrt(c * c + (a_ew / float(L)) ** 2)
    return math.sqrt(u)


def luscher_a_sqrt_sigma(a_ew: float, L: int, D: int = 4) -> float:
    """Invert a*E_w(L) = (a^2*sigma)*L - (D-2)*pi/(6*L) for a*sqrt(sigma):
    u = a^2*sigma = a*E_w / L + (D-2)*pi/(6*L^2)."""
    u = a_ew / float(L) + float(D - 2) * math.pi / (6.0 * float(L * L))
    return math.sqrt(max(0.0, u))
