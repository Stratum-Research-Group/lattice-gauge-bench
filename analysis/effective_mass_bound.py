#!/usr/bin/env python3
"""
Effective-mass bound from a finite spectral representation.

The Lean module `LatticeGauge.EffectiveMassBound` proves, for a correlator that is a finite sum of
decaying exponentials,

    C(t) = sum_i w_i exp(-m_i t),   w_i >= 0,   m_i >= 0,

that with m_eff(t) = log(C(t) / C(t+1)) and m_min the smallest mass carrying non-zero weight:

  (a) m_eff(t) >= m_min for every t,
  (b) m_eff is non-increasing in t,
  (c) m_eff(t) -> m_min as t -> infinity when the m_min weight is strictly positive.

Statement (a) is the one that matters for a mass measurement: the smallest effective mass over a
window is an upper bound on the lightest mass in the spectral representation, not only an estimate of
it.  This script computes that bound from the per-configuration data, with a delete-one-block
jackknife error on every m_eff(t) and on the reported minimum.

Input is the per-configuration sidecar written by `save_per_config_sidecar` (channel `a1pp_15op`,
`e2pp` or `torelon`), or the raw `SU2MV001`/`SU2MV002` .bin files.  The correlator is the trace of the
blocked, vacuum-subtracted folded correlator matrix: the trace is a sum of diagonal entries, each of
which is itself a positive sum of exponentials, so the trace satisfies the hypothesis of the theorem.
A GEVP-projected correlator with a general eigenvector does not (its weights can be negative), so the
projected plateau fits in gate04/05/06 are deliberately not what this script bounds.

Two caveats, both of which the docs note repeats:

  * The theorem is about the exact correlator.  The Monte Carlo estimate of that correlator carries a
    statistical error that no interval arithmetic can certify; the jackknife error below is that
    statistical error, not a proof.
  * On a lattice with periodic time the measured correlator also contains the mirror term
    sum_i w_i exp(-m_i (Lt - t)).  That term grows with t and pushes the naive log ratio below the
    one-sided m_eff, so the bound is exact only where the mirror term is negligible.  The script
    prints an estimate of the mirror contamination, exp(-2 m_eff (Lt/2 - t)), next to every slice, and
    also the cosh-corrected mass, which removes the mirror term exactly for a single state.

The `eps` columns are the empirical-Bernstein error of the sample mean of `N` per-configuration values
in an interval of width `B` with empirical variance `V`:

    eps = B L / (3 N) + sqrt((B L / (3 N))^2 + 2 V L / N),   L = log(3 m / delta),

the exact quadratic inversion of `3 exp(-N eps^2 / (2 V + (2/3) B eps)) = delta / m`, with `m`
the number of slices the statement covers. The factor 3 is the union bound over the data-derived
variance estimate and the two sides of the deviation, which is what makes `V` usable.

`B` is the per-configuration bound on the trace of the blocked correlator, and the columns differ in
where it comes from:

  * `eps cert` uses B derived from the operator normalisation in `src/su2/su2_measure.c` (see
    `OPERATOR_ABS_BOUND`): every operator is a combination of Wilson loops whose value is
    (1/2) Re Tr of a unitary product, so its magnitude is bounded before any data is looked at. This
    B holds for every gauge configuration, so the range term is fixed by B, N and delta and not chosen;
    the *sampling* assumption (independent configurations) is still the named hypothesis
    `EmpBernsteinTail` of the Lean module, and it is not discharged here.
  * `eps illus` uses the range actually seen in the sample, max over t and configurations minus min.
    That is a statistic of the same data the mean comes from, so it is not a bound on the distribution
    and the number is illustrative, not certified.

The two columns are never mixed: a certified number appears only under `eps cert`, an illustrative one
only under `eps illus`, and a dash means the column does not apply.

Run:
  python3 analysis/effective_mass_bound.py --npz runs/correlators/2.600_30x30x30x30__a1pp_15op_per_config.npz
  python3 analysis/effective_mass_bound.py --bin-glob 'build/su2_gate06_runs/meas_v2_2600_30x30_c*_n500_s3.bin' --channel torelon
  python3 analysis/effective_mass_bound.py --synthetic

numpy only, no scipy.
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
    jk_se,
    load_su2_meas_bins,
    make_jackknife_blocks,
    solve_cosh_meff,
)

CHANNEL_ARRAYS = {
    # channel -> arrays whose operator matrices are concatenated along the operator axis
    "a1pp_15op": ["a1_ops"],
    "a1pp": ["a1_ops"],
    "e2pp": ["e1_ops", "e2_ops"],
    "torelon": ["poly_odd"],
}

# A-priori bound on |O_i| for each operator array, read off `src/su2/su2_measure.c`.
#
# Every planar and hexagonal loop in that file is `q32_dot(p_top, p_bot)`, the four-dimensional
# quaternion dot product, which for unit quaternions is (1/2) Re Tr of the loop product: it lies in
# [-1, 1].  The arrays combine those loops as follows.
#
#   a1_ops[level*5 + 0..2]  average over the three planes of one planar shape        -> |.| <= 1
#   a1_ops[level*5 + 3]     average over the three orientations of the hex loop      -> |.| <= 1
#   a1_ops[level*5 + 4]     (P_x^2 + P_y^2 + P_z^2)/3 with each P in [-1, 1]        -> |.| <= 1
#   e1_ops[level*3 + k]     (w_xy - w_xz)/sqrt(2)                                    -> |.| <= sqrt(2)
#   e2_ops[level*3 + k]     (2 w_yz - w_xy - w_xz)/sqrt(6)                           -> |.| <= 4/sqrt(6)
#   poly_odd[level*3 + d]   P_d, the single-winding spatial Polyakov loop            -> |.| <= 1
#
# These hold configuration by configuration, before any ensemble average, which is what makes them a
# bound on the distribution rather than a summary of the sample.
OPERATOR_ABS_BOUND = {
    "a1_ops": 1.0,
    "e1_ops": math.sqrt(2.0),
    "e2_ops": 4.0 / math.sqrt(6.0),
    "poly_odd": 1.0,
}

DEFAULT_DELTA = 0.05


# ----------------------------------------------------------------------------- input

def load_chunk_meta_sidecars(paths: list[str]) -> dict:
    """Read `<chunk>.meta` sidecars written by su2_run/su2_chi4_run/su2_poly_chi4_run."""
    entries = []
    missing = []
    incomplete = []
    git_heads: set[str] = set()
    git_dirties: set[str] = set()
    binary_shas: set[str] = set()
    backends: set[str] = set()
    for p in paths:
        mp = Path(f"{p}.meta")
        if not mp.exists():
            missing.append(p)
            entries.append({"chunk": p, "meta_path": str(mp), "status": "missing"})
            continue
        meta = json.loads(mp.read_text())
        st = meta.get("status", "unestablished")
        if st != "completed":
            incomplete.append((p, st))
        gh = meta.get("git_head", "unestablished")
        gd = meta.get("git_dirty", "unestablished")
        bs = meta.get("binary_sha256", "unestablished")
        be = meta.get("backend", "unestablished")
        git_heads.add(str(gh))
        git_dirties.add(str(gd))
        binary_shas.add(str(bs))
        backends.add(str(be))
        entries.append({
            "chunk": p,
            "meta_path": str(mp),
            "status": st,
            "n_meas_completed": meta.get("n_meas_completed"),
            "git_head": gh,
            "git_dirty": gd,
            "binary_sha256": bs,
            "backend": be,
        })
    if missing:
        print(f"WARNING: {len(missing)}/{len(paths)} chunks are missing .meta provenance sidecars "
              f"(first: {Path(missing[0]).name})", file=sys.stderr)
    if incomplete:
        print(f"WARNING: {len(incomplete)}/{len(paths)} chunks have non-completed .meta status "
              f"(first: {Path(incomplete[0][0]).name} status={incomplete[0][1]!r})", file=sys.stderr)
    return {
        "n_chunks": len(paths),
        "n_missing": len(missing),
        "n_incomplete": len(incomplete),
        "git_head": sorted(git_heads) if len(git_heads) != 1 else next(iter(git_heads)),
        "git_dirty": sorted(git_dirties) if len(git_dirties) != 1 else next(iter(git_dirties)),
        "binary_sha256": sorted(binary_shas) if len(binary_shas) != 1 else next(iter(binary_shas)),
        "backend": sorted(backends) if len(backends) != 1 else next(iter(backends)),
        "chunks": entries,
    }


def load_input(args) -> dict:
    """Return a data dict with Lt, n_meas, beta and the operator arrays, from a sidecar or .bin files."""
    if args.npz:
        z = np.load(args.npz)
        meta = json.loads(str(z["meta_json"]))
        data = {
            "Lt": int(meta["Lt"]),
            "L": int(meta["L"]),
            "n_meas": int(meta["n_meas"]),
            "meas_stride": int(meta["meas_stride"]),
            "beta": float(meta["beta"]),
            "channel": meta.get("channel"),
            "_source": str(args.npz),
        }
        for name in ("a1_ops", "e1_ops", "e2_ops", "poly_odd"):
            if name in z.files:
                data[name] = z[name]
        return data

    paths = sorted(glob.glob(args.bin_glob))
    if not paths:
        raise SystemExit(f"no files match {args.bin_glob!r}")
    paths.sort(key=lambda p: int(p.rsplit("_c", 1)[1].split("_", 1)[0]))
    data = load_su2_meas_bins([Path(p) for p in paths])
    data["channel"] = None
    data["_source"] = f"{len(paths)} chunks: {Path(paths[0]).name} .. {Path(paths[-1]).name}"
    data["_chunk_provenance"] = load_chunk_meta_sidecars(paths)
    return data


OPS_PER_LEVEL = {
    "a1_ops": 5,
    "e1_ops": 3,
    "e2_ops": 3,
    "poly_odd": 3,
}


def channel_ops(data: dict, channel: str,
                max_smear_levels: int | None = None) -> tuple[np.ndarray, str, list[str], list[int]]:
    """Operator time series (N, K, Lt) for one channel, a report label, and the arrays it used."""
    if channel == "auto":
        channel = data.get("channel") or "a1pp"
    if channel not in CHANNEL_ARRAYS:
        raise SystemExit(f"unknown channel {channel!r}; choose from {sorted(CHANNEL_ARRAYS)}")
    names = [n for n in CHANNEL_ARRAYS[channel] if n in data]
    if not names:
        have = sorted(k for k in ("a1_ops", "e1_ops", "e2_ops", "poly_odd") if k in data)
        raise SystemExit(f"channel {channel!r} needs {CHANNEL_ARRAYS[channel]}; the input has {have}")
    parts = []
    counts = []
    for n in names:
        arr = np.asarray(data[n], dtype=np.float64)
        if max_smear_levels is not None:
            keep = max_smear_levels * OPS_PER_LEVEL[n]
            arr = arr[:, :keep, :]
        parts.append(arr)
        counts.append(int(arr.shape[1]))
    ops = np.concatenate(parts, axis=1)
    label = channel if len(names) == 1 else "+".join(names)
    return ops, label, names, counts


# ----------------------------------------------------------------------------- correlator and m_eff

def trace_correlator(ops: np.ndarray, blocks: list[tuple[int, int]], subtract_vac: bool = True):
    """Trace of the blocked folded correlator matrix.

    Returns C_full (T,) and C_jk (B, T,). Each diagonal entry C_ii(t) is a positive sum of
    exponentials, so the trace is one too; that is what the theorem needs.
    """
    C_full, C_jk = folded_correlator_jk(ops, blocks, subtract_vac=subtract_vac)
    return np.trace(C_full, axis1=1, axis2=2), np.trace(C_jk, axis1=2, axis2=3)


def meff_from_correlator(C: np.ndarray, t: int) -> float:
    """m_eff(t) = log(C(t) / C(t+1)); NaN where either slice is non-positive."""
    c0, c1 = float(C[t]), float(C[t + 1])
    if not (math.isfinite(c0) and math.isfinite(c1)) or c0 <= 0.0 or c1 <= 0.0:
        return float("nan")
    return math.log(c0 / c1)


def meff_curve(C_full: np.ndarray, C_jk: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """m_eff(t) and its delete-one-block jackknife error, for t = 0 .. T-2."""
    T = len(C_full)
    m = np.full(T - 1, np.nan)
    err = np.full(T - 1, np.nan)
    for t in range(T - 1):
        m[t] = meff_from_correlator(C_full, t)
        jk = np.array([meff_from_correlator(C_jk[b], t) for b in range(C_jk.shape[0])])
        good = jk[np.isfinite(jk)]
        if len(good) == C_jk.shape[0] and math.isfinite(m[t]):
            err[t] = jk_se(m[t], good)
    return m, err


def jackknife_mean_curve(sample: np.ndarray, blocks: list[tuple[int, int]]):
    """Blocked jackknife of a per-configuration correlator sample (N, T).

    C_full(t) is the ensemble mean and C_jk(b, t) the mean over every configuration outside block b.
    Used by the synthetic validation, where the input is already the correlator as a function of t
    rather than an operator time series.
    """
    N, T = sample.shape
    C_full = sample.mean(axis=0)
    C_jk = np.zeros((len(blocks), T))
    all_idx = np.arange(N)
    for b, (s, e) in enumerate(blocks):
        keep = np.setdiff1d(all_idx, np.arange(s, e), assume_unique=False)
        C_jk[b] = sample[keep].mean(axis=0)
    return C_full, C_jk


# ----------------------------------------------------------------------------- the per-configuration bound B

def per_configuration_trace(ops: np.ndarray, dt: int, subtract_vac: bool = True) -> np.ndarray:
    """Per-configuration value of the trace of the folded correlator at `dt`.

        X_c(dt) = sum_i (1/Lt) sum_t O_i(t) * 0.5 (O_i(t + dt) + O_i(t - dt))  -  sum_i <O_i>^2

    whose mean over configurations is exactly the trace of `folded_correlator_jk`'s C_full(dt): the
    same product, the same time average, the same constant vacuum subtraction when `subtract_vac`.
    The subtraction is one number shared by every configuration, so it shifts the range without
    widening it. The loop over time keeps the working set at (N, K) instead of (N, K, Lt).
    """
    N, K, Lt = ops.shape
    raw = np.zeros(N, dtype=np.float64)
    for s in range(Lt):
        fwd = ops[:, :, (s + dt) % Lt]
        bwd = ops[:, :, (s - dt) % Lt]
        raw += np.einsum("nk,nk->n", ops[:, :, s], 0.5 * (fwd + bwd))
    raw /= float(Lt)
    if not subtract_vac:
        return raw
    mean_i = ops.mean(axis=(0, 2))
    return raw - float(np.sum(mean_i ** 2))


def operator_bounds_for(names: list[str], counts: list[int]) -> list[float]:
    """Per-operator a-priori bound for the concatenated operator axis.

    Each term of the trace is `O_i(t) * 0.5 (O_i(t+dt) + O_i(t-dt)) <= |O_i|^2 <= bound_i^2`, so the
    per-configuration value lies in `[-M - V, M - V]` with `M = sum_i bound_i^2` and
    `V = sum_i <O_i>^2` in `[0, M]`. Its width is therefore at most `2 M` for every gauge
    configuration, whatever the data says.
    """
    out: list[float] = []
    for name, k in zip(names, counts):
        if name not in OPERATOR_ABS_BOUND:
            raise KeyError(name)
        out.extend([OPERATOR_ABS_BOUND[name]] * int(k))
    return out


def certified_width_for(names: list[str], counts: list[int]) -> tuple[float, float, str]:
    """Exact pointwise width `B` of the per-configuration trace for a channel.

    Uses two exact, zero-assumption tightenings over `2 * sum_i bound_i^2`:
      - `a1_ops[level*5 + 4] = (px^2 + py^2 + pz^2) / 3` lies in `[0, 1]`, not `[-1, 1]`, so its
        correlator term lies in `[0, 1]` (width `1` instead of `2`): `9` per level (`27` for 15 ops,
        down from `30`).
      - For each paired `(e1, e2)` shape at the same level, `(a1, e1, e2)` is an orthonormal rotation
        of `(w_xy, w_xz, w_yz) in [-1, 1]^3`, so `e1^2 + e2^2 = x^2 + y^2 + z^2 - 3 a1^2 <= 8/3`
        (attained at corners like `(1, -1, -1)`). By Cauchy-Schwarz its correlator term lies in
        `[-8/3, 8/3]` (width `16/3` per pair instead of `2 * (2 + 16/6) = 28/3`): `48` for 18 ops,
        down from `84`.
      - `poly_odd` lies in `[-1, 1]` (width `2` per op): `18` for 9 ops (already pointwise tight).

    Returns `(width, M, source_description)` with `M = width / 2`.
    """
    per_op = operator_bounds_for(names, counts)
    count_map = dict(zip(names, counts))
    width = 2.0 * float(np.sum(np.square(per_op)))
    notes: list[str] = []

    if count_map.get("a1_ops", 0) > 0 and count_map["a1_ops"] % 5 == 0:
        n_levels = count_map["a1_ops"] // 5
        # Each level's 5th operator (P_x^2 + P_y^2 + P_z^2)/3 is in [0, 1], saving width 1 per level.
        width -= float(n_levels) * 1.0
        notes.append(f"a1_ops Polyakov^2 in [0,1]: -{n_levels:d} (width {width:g} for {count_map['a1_ops']} ops)")

    if (count_map.get("e1_ops", 0) > 0
            and count_map.get("e1_ops", 0) == count_map.get("e2_ops", 0)):
        n_pairs = count_map["e1_ops"]
        # Replace per-pair width 2*(2 + 16/6) = 28/3 with exact Parseval corner width 2*(8/3) = 16/3.
        width -= float(n_pairs) * (28.0 / 3.0 - 16.0 / 3.0)
        notes.append(f"e1/e2 Parseval corner bound e1^2+e2^2 <= 8/3: -{4 * n_pairs:d} (width {width:g} for {2 * n_pairs} ops)")

    base_desc = (
        "exact pointwise width from src/su2/su2_measure.c: each Wilson loop has |(1/2) Re Tr| <= 1"
    )
    if notes:
        desc = f"{base_desc}; {'; '.join(notes)}"
    else:
        desc = f"{base_desc} (2 * sum_i |O_i|^2)"
    return width, 0.5 * width, desc


def trace_bounds(ops: np.ndarray, names: list[str], counts: list[int],
                 b_max_override: float | None, subtract_vac: bool = True) -> dict:
    """Both versions of B, with where each comes from.

    certified: from the operator normalisation, valid for every configuration.
    empirical: the range seen in this sample, a statistic of the same data, so not a certificate.
    """
    out: dict = {"n_operators": int(ops.shape[1]), "n_configs": int(ops.shape[0])}

    per_op = operator_bounds_for(names, counts)
    b_cert, M, b_src = certified_width_for(names, counts)
    out["operator_bounds"] = per_op
    out["M"] = M
    out["b_certified"] = b_cert
    out["b_certified_source"] = b_src

    if b_max_override is not None:
        if not (b_max_override > 0.0):
            raise SystemExit("--b-max must be positive")
        out["b_certified"] = float(b_max_override)
        out["b_certified_source"] = f"the value asserted by --b-max {b_max_override:g} (not derived here)"

    per_config = [per_configuration_trace(ops, dt, subtract_vac=subtract_vac)
                  for dt in range(ops.shape[2] // 2 + 1)]
    lo = min(float(np.min(x)) for x in per_config)
    hi = max(float(np.max(x)) for x in per_config)
    out["b_empirical"] = hi - lo
    out["empirical_lo"] = lo
    out["empirical_hi"] = hi
    out["per_config"] = per_config
    out["V_n"] = [float(np.var(x, ddof=1)) for x in per_config]
    out["sd_n"] = [float(np.std(x, ddof=1)) for x in per_config]
    return out


def eps_empirical_bernstein(V: float, B: float, n_meas: int, delta: float,
                            n_slices: int = 1) -> float:
    """Exact quadratic inversion of the Maurer-Pontil empirical-Bernstein tail.

        L = log(3 m / delta),   t = B L / (3 N)
        eps = t + sqrt(t^2 + 2 V L / N)

    Satisfies `3 exp(-N eps^2 / (2 V + (2/3) B eps)) = delta / m` exactly (no slack term;
    4.5x tighter than `sqrt(2 V L / N) + 3 B L / N` at `V = 0`, 3.9x at `N = 32000, B = 30,
    V = 0.01`). `V` is the empirical variance of the per-configuration values at this slice,
    taken from the same sample as the mean; the factor 3 is the union bound over that estimate
    and the two sides of the deviation.
    """
    if not (V >= 0.0 and B > 0.0 and n_meas > 1 and 0.0 < delta < 3.0 and n_slices >= 1):
        return float("nan")
    L = math.log(3.0 * float(n_slices) / delta)
    if not (L > 0.0):
        return float("nan")
    t = B * L / (3.0 * n_meas)
    return t + math.sqrt(t * t + 2.0 * V * L / n_meas)


def correction(eps: float, C: np.ndarray, t: int) -> float:
    """Layer 1's correction `eps/C(t) + eps/(C(t+1) - eps)`, or NaN where its hypothesis fails."""
    if not (math.isfinite(eps) and eps > 0.0):
        return float("nan")
    c0, c1 = float(C[t]), float(C[t + 1])
    if not (math.isfinite(c0) and math.isfinite(c1)) or c0 <= 0.0 or c1 <= eps:
        return float("nan")
    return eps / c0 + eps / (c1 - eps)


def mirror_estimate(m_eff: float, t: int, Lt: int) -> float:
    """Estimated relative size of the periodic mirror term, exp(-2 m_eff (Lt/2 - t))."""
    d = 0.5 * Lt - float(t)
    if not math.isfinite(m_eff) or m_eff <= 0.0 or d <= 0.0:
        return float("nan")
    exponent = -2.0 * m_eff * d
    return math.exp(exponent) if exponent > -700.0 else 0.0


def window_bounds(m: np.ndarray, err: np.ndarray, windows: list[tuple[int, int]],
                  m_true: float | None = None) -> list[dict]:
    """Minimum m_eff in each [t_min, t_max] window, with the error at the argmin and the t."""
    out = []
    for lo, hi in windows:
        idx = [t for t in range(lo, min(hi, len(m) - 1) + 1) if math.isfinite(m[t])]
        if not idx:
            out.append({"t_min": lo, "t_max": hi, "bound": float("nan"), "error": float("nan"),
                        "t_at_min": None, "n_slices": 0})
            continue
        t_best = min(idx, key=lambda t: m[t])
        entry = {"t_min": lo, "t_max": hi, "bound": float(m[t_best]), "error": float(err[t_best]),
                 "t_at_min": int(t_best), "n_slices": len(idx)}
        if m_true is not None and math.isfinite(err[t_best]) and err[t_best] > 0.0:
            entry["sigma_from_true"] = float((m[t_best] - m_true) / err[t_best])
        out.append(entry)
    return out


def cosh_ratio(m: float, d: float) -> float:
    """r(m) = cosh(m * d) / cosh(m * (d - 1)), strictly increasing in m >= 0 for d >= 1."""
    if m <= 0.0:
        return 1.0
    if m * d > 700.0:
        return math.exp(m)
    return math.cosh(m * d) / math.cosh(m * (d - 1.0))


def invert_cosh_ratio(R: float, d: float) -> float:
    """Exact bisection inverse of r(m) = cosh(m * d) / cosh(m * (d - 1)) = R for d >= 1.

    Since r(m) is strictly increasing on [0, inf) with r(0) = 1 and r(m) -> inf,
    every R >= 1 has a unique non-negative root. No m_lo hypothesis or dr/dm is needed.
    """
    if not (math.isfinite(R) and d >= 1.0):
        return float("nan")
    if R <= 1.0:
        return 0.0
    lo, hi = 0.0, max(2.0, math.log(R) + 2.0)
    while cosh_ratio(hi, d) < R:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if cosh_ratio(mid, d) < R:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def cosh_corrected_window_bounds(C: np.ndarray, Lt: int, windows: list[tuple[int, int]],
                                 V: list[float], B: float, n_meas: int, delta: float) -> list[dict]:
    """Exact multi-state periodic-time upper bound via `symCorr_ratio_ge_cosh_ratio`.

    Restricts strictly to `d = Lt/2 - t >= 1` (`t <= Lt/2 - 1`) and takes the union bound
    over every distinct correlator slice `{t, t+1 for t in window}` using per-slice `V[t]`
    and `V[t+1]`:

        R_hi = (C(t) + eps_t) / (C(t+1) - eps_{t+1}),   m_hi = r^{-1}(R_hi).
    """
    out = []
    for lo, hi in windows:
        idx = [t for t in range(lo, min(hi, len(C) - 2) + 1)
               if 0.5 * Lt - float(t) >= 1.0 and math.isfinite(float(C[t])) and math.isfinite(float(C[t + 1]))]
        entry: dict = {"t_min": lo, "t_max": hi, "n_pairs": len(idx), "n_correlator_slices": 0,
                       "B": float(B), "delta": float(delta), "bound": float("nan"),
                       "m_cosh": float("nan"), "t_at_min": None, "d_at_min": None,
                       "eps_t": float("nan"), "eps_t1": float("nan"), "R_hi": float("nan"),
                       "n_usable": 0, "vacuous_slices": []}
        if not idx:
            out.append(entry)
            continue
        distinct_slices = sorted({t for t in idx} | {t + 1 for t in idx})
        n_u = len(distinct_slices)
        entry["n_correlator_slices"] = n_u
        eps_at = {s: eps_empirical_bernstein(V[s], B, n_meas, delta, n_slices=n_u)
                  for s in distinct_slices}
        usable = []
        for t in idx:
            c0, c1 = float(C[t]), float(C[t + 1])
            e0, e1 = eps_at[t], eps_at[t + 1]
            d = 0.5 * Lt - float(t)
            if not (math.isfinite(e0) and math.isfinite(e1)) or c0 <= 0.0 or c1 <= e1 or c0 + e0 <= 0.0:
                entry["vacuous_slices"].append(int(t))
                continue
            r_hi = (c0 + e0) / (c1 - e1)
            m_hi = invert_cosh_ratio(r_hi, d)
            m_c = invert_cosh_ratio(c0 / c1, d) if c1 > 0.0 else float("nan")
            if math.isfinite(m_hi):
                usable.append((m_hi, m_c, t, d, e0, e1, r_hi))
            else:
                entry["vacuous_slices"].append(int(t))
        entry["n_usable"] = len(usable)
        entry["eps_min"] = min(eps_at.values())
        entry["eps_max"] = max(eps_at.values())
        if usable:
            best = min(usable, key=lambda u: u[0])
            entry.update({
                "bound": float(best[0]), "m_cosh": float(best[1]),
                "t_at_min": int(best[2]), "d_at_min": float(best[3]),
                "eps_t": float(best[4]), "eps_t1": float(best[5]),
                "R_hi": float(best[6]),
            })
        out.append(entry)
    return out


def corrected_window_bounds(m: np.ndarray, C: np.ndarray, windows: list[tuple[int, int]],
                            V: list[float], B: float, n_meas: int, delta: float) -> list[dict]:
    """Layer 1 applied per window: `m_min <= m_eff(t) + eps/C(t) + eps/(C(t+1) - eps)`.

    `eps` is computed at level `delta/m` with `m` the number of slices in the window, so the
    statement covers every slice of the window at once. Slices where `eps >= C(t+1)` are dropped:
    the hypothesis of layer 1 fails there and the bound from that slice is not available. A window
    with no surviving slice is reported as vacuous rather than given a number.
    """
    out = []
    for lo, hi in windows:
        idx = [t for t in range(lo, min(hi, len(m) - 1) + 1) if math.isfinite(m[t])]
        entry: dict = {"t_min": lo, "t_max": hi, "n_slices": len(idx), "B": float(B),
                       "delta": float(delta), "eps": float("nan"), "bound": float("nan"),
                       "correction": float("nan"), "t_at_min": None, "n_usable": 0,
                       "vacuous_slices": []}
        if not idx:
            out.append(entry)
            continue
        usable = []
        eps_at = {}
        for t in idx:
            eps = eps_empirical_bernstein(V[t], B, n_meas, delta, n_slices=len(idx))
            eps_at[t] = eps
            corr = correction(eps, C, t)
            if math.isfinite(corr):
                usable.append((m[t] + corr, corr, t))
            else:
                entry["vacuous_slices"].append(int(t))
        entry["n_usable"] = len(usable)
        entry["eps_min"] = min(eps_at.values())
        entry["eps_max"] = max(eps_at.values())
        if usable:
            best = min(usable, key=lambda u: u[0])
            entry.update({"bound": float(best[0]), "correction": float(best[1]),
                          "t_at_min": int(best[2]), "eps": float(eps_at[best[2]]),
                          "V_n": float(V[best[2]]),
                          "amplification": float(best[1] / eps_at[best[2]])
                          if eps_at[best[2]] > 0 else float("nan")})
        out.append(entry)
    return out


# ----------------------------------------------------------------------------- synthetic validation

def synthetic_ensemble(masses, weights, Lt: int, n_meas: int, noise_rel: float, seed: int,
                       periodic: bool = False):
    """Per-configuration samples of a known spectrum.

    One-sided: C(t) = sum_i w_i exp(-m_i t), the object the theorem is about.
    Periodic: C(t) = sum_i w_i [exp(-m_i t) + exp(-m_i (Lt - t))], what a periodic lattice measures.
    Each configuration is the true correlator times (1 + noise), independent across t and configs.
    """
    t = np.arange(Lt, dtype=np.float64)
    C = np.zeros(Lt)
    for m, w in zip(masses, weights):
        C += w * np.exp(-m * t)
        if periodic:
            C += w * np.exp(-m * (Lt - t))
    rng = np.random.default_rng(seed)
    sample = C[None, :] * (1.0 + noise_rel * rng.standard_normal((n_meas, Lt)))
    return sample


def run_synthetic(noise_rel: float, n_meas: int, n_blocks: int, seed: int, windows, json_out=None,
                  delta: float = DEFAULT_DELTA):
    """Two-state validation: m1 = 0.5, m2 = 1.5, unequal weights w1 = 1.0, w2 = 0.4."""
    masses = (0.5, 1.5)
    weights = (1.0, 0.4)
    Lt = 64
    report = {"spectrum": {"masses": list(masses), "weights": list(weights)}, "cases": []}
    for case, periodic in (("one-sided (theorem hypothesis)", False),
                           ("periodic Lt = 64 (mirror term included)", True)):
        sample = synthetic_ensemble(masses, weights, Lt, n_meas, noise_rel, seed, periodic=periodic)
        blocks = make_jackknife_blocks(n_meas, n_blocks=n_blocks)
        C_full, C_jk = jackknife_mean_curve(sample, blocks)
        m, err = meff_curve(C_full, C_jk)
        bounds = window_bounds(m, err, windows, m_true=masses[0])
        # the synthetic sample is the true correlator times (1 + Gaussian noise), which has no
        # a-priori range, so only the empirical range exists here and eps is illustrative
        b_emp = float(np.max(sample) - np.min(sample))
        Vn = [float(np.var(sample[:, t], ddof=1)) for t in range(len(m))]
        eps_illus = [eps_empirical_bernstein(Vn[t], b_emp, n_meas, delta) for t in range(len(m))]
        bounds_illus = corrected_window_bounds(m, C_full, windows, Vn, b_emp, n_meas, delta)
        m_cosh = [solve_cosh_meff(float(C_full[t] / C_full[t + 1]), t, Lt) for t in range(len(m))]
        rows = []
        for t in range(len(m)):
            rows.append({
                "t": t, "C": float(C_full[t]), "m_eff": float(m[t]), "err": float(err[t]),
                "m_cosh": float(m_cosh[t]),
                "mirror": mirror_estimate(m[t], t, Lt),
                "sd": float(np.std(sample[:, t], ddof=1)),
                "eps_certified": float("nan"), "eps_illustrative": float(eps_illus[t]),
            })
        report["cases"].append({"case": case, "rows": rows, "bounds": bounds,
                                "C": np.append(C_full, float("nan")),
                                "b_certified": None, "b_empirical": b_emp,
                                "bounds_certified": [], "bounds_illustrative": bounds_illus,
                                "delta": delta})
    if json_out:
        Path(json_out).write_text(json.dumps(report, indent=2))
    return report


# ----------------------------------------------------------------------------- output

def fmt_eps(value: float, C: np.ndarray, t: int, certified: bool) -> str:
    """One eps cell. Certified and illustrative never look alike."""
    if not math.isfinite(value):
        return "—"
    text = f"{value:.4f}" if certified else f"~{value:.4f}"
    c1 = float(C[t + 1]) if t + 1 < len(C) else float("nan")
    if math.isfinite(c1) and value >= c1:
        text += "*"
    return text


def print_table(rows, title, C, has_cert: bool):
    print(f"\n{title}")
    head = (f"{'t':>3} {'C(t)':>13} {'m_eff':>9} {'± jk err':>9} {'m_cosh':>9} {'mirror':>9} {'sd':>9}")
    if has_cert:
        head += f" {'eps cert':>10} {'eps illus':>11}"
    else:
        head += f" {'eps illus':>11}"
    print(head)
    for r in rows:
        line = (f"{r['t']:>3} {r['C']:>13.5e} {r['m_eff']:>9.6f} {r['err']:>9.6f} "
                f"{r['m_cosh']:>9.6f} {r['mirror']:>9.2e} {r.get('sd', float('nan')):>9.3e}")
        if has_cert:
            line += f" {fmt_eps(r['eps_certified'], C, r['t'], True):>10}"
        line += f" {fmt_eps(r['eps_illustrative'], C, r['t'], False):>11}"
        print(line)


def print_eps_legend(C, has_cert: bool, delta: float, n_meas: int, tb: dict | None):
    print(f"\neps = B L / (3 N) + sqrt((B L / (3 N))^2 + 2 V L / N), L = log(3m/delta) at delta = {delta:g}, "
          f"N = {n_meas}, m = the number of "
          "slices the statement covers (m = 1 for the table column, m = the window's slice count for "
          "the bound lines).")
    if has_cert:
        source = (tb or {}).get("b_certified_source", "the operator normalisation")
        print(f"  eps cert : B = {(tb or {}).get('b_certified', float('nan')):.6g} from {source}; the "
              "value is fixed by B, N and delta, not chosen. The sampling assumption behind it "
              "(independent configurations, Lean's `EmpBernsteinTail`) is still a hypothesis.")
    else:
        print("  eps cert : not available for this input — no a-priori operator bound is established, "
              "so nothing in this run is certified.")
    print("  V is the empirical variance of the per-configuration trace at that slice, taken from "
          "the same sample as the mean; the factor 3 is the union bound over that estimate.")
    print("  eps illus: B from the range seen in this sample. That range is a statistic of the same "
          "data, not a bound on the distribution: ILLUSTRATIVE, NOT CERTIFIED.")
    print("  * eps >= C(t+1): layer 1's hypothesis fails at that slice and it gives no bound there.")
    if tb is not None and math.isfinite(tb.get("b_certified", float("nan"))):
        print(f"  B cert = {tb['b_certified']:.6g} over {tb['n_operators']} operators; "
              f"B from the sample = {tb['b_empirical']:.6g} "
              f"(a factor {tb['b_certified'] / tb['b_empirical']:.1f} looser).")


def print_bound_lines(entries: list[dict], certified: bool):
    tag = "CERTIFIED" if certified else "ILLUSTRATIVE, NOT CERTIFIED"
    for b in entries:
        if b["n_slices"] == 0:
            print(f"bound [{tag}] t in [{b['t_min']}, {b['t_max']}]: no finite m_eff in the window")
            continue
        if not math.isfinite(b["bound"]):
            print(f"bound [{tag}] t in [{b['t_min']}, {b['t_max']}]: vacuous — eps runs "
                  f"{b['eps_min']:.4g} to {b['eps_max']:.4g} "
                  f"is at least C(t+1) on every one of the {b['n_slices']} slices, so layer 1's "
                  "hypothesis fails and no bound is quoted")
            continue
        print(f"bound [{tag}] t in [{b['t_min']}, {b['t_max']}]: m_min <= {b['bound']:.6f} = "
              f"m_eff {b['bound'] - b['correction']:.6f} + correction {b['correction']:.6f} at "
              f"t = {b['t_at_min']} (eps = {b['eps']:.4g}, V_n = {b['V_n']:.4g}, correction/eps = "
              f"{b['amplification']:.2f}, B = {b['B']:.6g}, delta/m with m = {b['n_slices']}, "
              f"{b['n_usable']} usable slices)")


# ----------------------------------------------------------------------------- main

def parse_windows(spec: str, t_max_default: int) -> list[tuple[int, int]]:
    if not spec:
        return [(1, t_max_default)]
    out = []
    for chunk in spec.split(","):
        chunk = chunk.strip()
        if not chunk:
            continue
        if "-" in chunk:
            lo, hi = chunk.split("-", 1)
            out.append((int(lo), int(hi)))
        else:
            out.append((int(chunk), int(chunk)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1] if __doc__ else None)
    src = ap.add_mutually_exclusive_group(required=False)
    src.add_argument("--npz", default=None, help="per-config sidecar written by save_per_config_sidecar")
    src.add_argument("--bin-glob", default=None, help="glob for the SU2MV00x measurement chunks")
    src.add_argument("--synthetic", action="store_true", help="run the known-spectrum validation only")
    ap.add_argument("--channel", default="auto",
                    help="a1pp_15op | a1pp | e2pp | torelon | auto (sidecar meta channel)")
    ap.add_argument("--max-smear-levels", type=int, default=None,
                    help="keep only the first N smear levels per operator array (e.g. 3 for SU2MV001 parity)")
    ap.add_argument("--n-blocks", type=int, default=40, help="jackknife blocks (default 40)")
    ap.add_argument("--windows", default=None,
                    help="comma-separated t ranges for the bound, e.g. '1-4,2-6'; default '1-<Lt/2-1>'")
    ap.add_argument("--no-vac-subtract", action="store_true", help="do not subtract <O>^2")
    ap.add_argument("--delta", type=float, default=DEFAULT_DELTA,
                    help=f"failure probability of the certificate (default {DEFAULT_DELTA})")
    ap.add_argument("--b-max", type=float, default=None,
                    help="assert the per-configuration range of the trace yourself, overriding the "
                         "value derived from the operator normalisation")
    ap.add_argument("--noise", type=float, default=0.02, help="synthetic per-config relative noise")
    ap.add_argument("--n-meas", type=int, default=400, help="synthetic ensemble size")
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--json", dest="json_out", default=None, help="write the full report as JSON")
    args = ap.parse_args()

    if args.synthetic:
        report = run_synthetic(args.noise, args.n_meas, args.n_blocks, args.seed,
                               parse_windows(args.windows, 6), args.json_out, args.delta)
        print("Synthetic validation: C(t) = 1.0*exp(-0.5 t) + 0.4*exp(-1.5 t)")
        print(f"{args.n_meas} configurations, {args.noise:.0%} relative noise per configuration, "
              f"{args.n_blocks} jackknife blocks, seed {args.seed}")
        for case in report["cases"]:
            periodic = "periodic" in case["case"]
            if periodic:
                print_table(case["rows"][24:33], case["case"] + ", slices near Lt/2", case["C"],
                            False)
            else:
                print_table(case["rows"][:9], case["case"], case["C"], False)
            for b in case["bounds"]:
                sig = b.get("sigma_from_true")
                tail = "" if sig is None else (
                    f"; that is {sig:+.2f} sigma from the true m_1 = 0.5")
                print(f"  window t in [{b['t_min']}, {b['t_max']}]: min m_eff = {b['bound']:.6f} "
                      f"+- {b['error']:.6f} at t = {b['t_at_min']}{tail}")
            print_bound_lines(case["bounds_illustrative"], certified=False)
        print_eps_legend(report["cases"][0]["C"], False, args.delta, args.n_meas, None)
        print("\nThe synthetic sample is the true correlator times (1 + Gaussian noise), which has no "
              "a-priori range, so this run has no certified eps at all: every number above is "
              "illustrative. Read the one-sided curve as decreasing toward 0.5 from above; the "
              "periodic curve collapses below 0.5 near Lt/2, which is the mirror term the theorem "
              "does not cover.")
        return 0

    if not args.npz and not args.bin_glob:
        ap.error("give --npz, --bin-glob or --synthetic")

    data = load_input(args)
    ops, label, names, counts = channel_ops(data, args.channel, max_smear_levels=args.max_smear_levels)
    Lt = int(data["Lt"])
    n_meas = int(data["n_meas"])
    blocks = make_jackknife_blocks(n_meas, n_blocks=args.n_blocks)
    C_full, C_jk = trace_correlator(ops, blocks, subtract_vac=not args.no_vac_subtract)
    m, err = meff_curve(C_full, C_jk)

    tb = trace_bounds(ops, names, counts, args.b_max, subtract_vac=not args.no_vac_subtract)
    # the per-configuration value must average to the trace the bound is taken on
    for dt, x in enumerate(tb["per_config"]):
        if dt < len(C_full) and abs(float(np.mean(x)) - float(C_full[dt])) > 1e-8 * max(
                1.0, abs(float(C_full[dt]))):
            raise SystemExit(f"per-configuration trace at dt={dt} does not average to the trace "
                             f"correlator: {float(np.mean(x))!r} vs {float(C_full[dt])!r}")
    b_cert = tb["b_certified"]
    has_cert = bool(math.isfinite(b_cert) and b_cert > 0.0)

    t_max_default = max(1, Lt // 2 - 1)
    windows = parse_windows(args.windows, t_max_default)
    bounds = window_bounds(m, err, windows)
    bounds_cert = corrected_window_bounds(m, C_full, windows, tb["V_n"], b_cert, n_meas, args.delta) \
        if has_cert else []
    bounds_cosh_cert = cosh_corrected_window_bounds(C_full, Lt, windows, tb["V_n"], b_cert, n_meas, args.delta) \
        if has_cert else []
    bounds_illus = corrected_window_bounds(m, C_full, windows, tb["V_n"], tb["b_empirical"], n_meas, args.delta)
    m_cosh = [solve_cosh_meff(float(C_full[t] / C_full[t + 1]), t, Lt) for t in range(len(m))]
    eps_cert = [eps_empirical_bernstein(tb["V_n"][t], b_cert, n_meas, args.delta)
                if has_cert else float("nan") for t in range(len(m))]
    eps_illus = [eps_empirical_bernstein(tb["V_n"][t], tb["b_empirical"], n_meas, args.delta)
                 for t in range(len(m))]
    rows = [{"t": t, "C": float(C_full[t]), "m_eff": float(m[t]), "err": float(err[t]),
             "m_cosh": float(m_cosh[t]), "mirror": mirror_estimate(m[t], t, Lt),
             "sd": float(tb["sd_n"][t]),
             "eps_certified": float(eps_cert[t]), "eps_illustrative": float(eps_illus[t]),
             "eps_second_moment_neff": float(
                 (tb["V_n"][t] / (8.0 * tb["sd_n"][t]) +
                  eps_empirical_bernstein(tb["V_n"][t], 16.0 * tb["sd_n"][t], n_meas / 3.0, args.delta))
                 if tb["sd_n"][t] > 0.0 else 0.0)}
            for t in range(len(m))]

    print(f"source: {data['_source']}")
    print(f"channel: {label}, beta = {data['beta']:.3f}, Lt = {Lt}, n_meas = {n_meas}, "
          f"blocks = {len(blocks)}, operators = {ops.shape[1]}")
    print_table(rows, "effective mass from the trace of the folded correlator", C_full, has_cert)
    n_bad = sum(1 for r in rows if not math.isfinite(r["m_eff"]))
    if n_bad:
        print(f"warning: {n_bad} of {len(rows)} slices have a non-positive or non-finite C(t), so no "
              "m_eff is defined there. A trace correlator that goes non-positive does not have a "
              "positive spectral representation and the bound does not apply to it; check the "
              "channel, the vacuum subtraction and the block count before quoting any bound.")
    for b in bounds:
        print(f"bound: min m_eff over t in [{b['t_min']}, {b['t_max']}] = {b['bound']:.6f} "
              f"+- {b['error']:.6f} at t = {b['t_at_min']}  ({b['n_slices']} slices)")
    if has_cert:
        print_bound_lines(bounds_cert, certified=True)
        for bc in bounds_cosh_cert:
            if math.isfinite(bc["bound"]):
                print(f"bound [CERTIFIED COSH] t in [{bc['t_min']}, {bc['t_max']}]: "
                      f"m_min <= {bc['bound']:.6f} (m_cosh = {bc['m_cosh']:.6f}, t = {bc['t_at_min']}, "
                      f"d = {bc['d_at_min']:.0f}, eps_t = {bc['eps_t']:.4g}, eps_t1 = {bc['eps_t1']:.4g}, "
                      f"union m = {bc['n_correlator_slices']}, {bc['n_usable']}/{bc['n_pairs']} usable)")
            else:
                print(f"bound [CERTIFIED COSH] t in [{bc['t_min']}, {bc['t_max']}]: vacuous "
                      f"(0/{bc['n_pairs']} usable, union m = {bc['n_correlator_slices']})")
    print_bound_lines(bounds_illus, certified=False)
    print_eps_legend(C_full, has_cert, args.delta, n_meas, tb)
    print("m_eff >= m_min is exact for the one-sided correlator; the mirror column estimates how far "
          "the periodic lattice pushes it below that, exp(-2 m_eff (Lt/2 - t)).")

    if args.json_out:
        Path(args.json_out).write_text(json.dumps({
            "source": data["_source"], "channel": label, "beta": data["beta"], "Lt": Lt,
            "n_meas": n_meas, "n_blocks": len(blocks), "delta": args.delta,
            "b_certified": b_cert if has_cert else None, "b_certified_source": tb["b_certified_source"],
            "envelope_status": "superseded_by_second_moment_neff",
            "b_empirical": tb["b_empirical"], "n_operators": tb["n_operators"],
            "operator_bounds": tb["operator_bounds"], "M": tb["M"],
            "rows": rows, "bounds": bounds, "bounds_certified": bounds_cert,
            "bounds_cosh_certified": bounds_cosh_cert,
            "bounds_illustrative": bounds_illus,
            "chunk_provenance": data.get("_chunk_provenance"),
        }, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
