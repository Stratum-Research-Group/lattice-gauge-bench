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


# ----------------------------------------------------------------------------- input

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
    return data


def channel_ops(data: dict, channel: str) -> tuple[np.ndarray, str]:
    """Operator time series (N, K, Lt) for one channel, and a label for the report."""
    if channel == "auto":
        channel = data.get("channel") or "a1pp"
    if channel not in CHANNEL_ARRAYS:
        raise SystemExit(f"unknown channel {channel!r}; choose from {sorted(CHANNEL_ARRAYS)}")
    names = [n for n in CHANNEL_ARRAYS[channel] if n in data]
    if not names:
        have = sorted(k for k in ("a1_ops", "e1_ops", "e2_ops", "poly_odd") if k in data)
        raise SystemExit(f"channel {channel!r} needs {CHANNEL_ARRAYS[channel]}; the input has {have}")
    ops = np.concatenate([np.asarray(data[n], dtype=np.float64) for n in names], axis=1)
    label = channel if len(names) == 1 else "+".join(names)
    return ops, label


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


def run_synthetic(noise_rel: float, n_meas: int, n_blocks: int, seed: int, windows, json_out=None):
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
        m_cosh = [solve_cosh_meff(float(C_full[t] / C_full[t + 1]), t, Lt) for t in range(len(m))]
        rows = []
        for t in range(len(m)):
            rows.append({
                "t": t, "C": float(C_full[t]), "m_eff": float(m[t]), "err": float(err[t]),
                "m_cosh": float(m_cosh[t]),
                "mirror": mirror_estimate(m[t], t, Lt),
            })
        report["cases"].append({"case": case, "rows": rows, "bounds": bounds})
    if json_out:
        Path(json_out).write_text(json.dumps(report, indent=2))
    return report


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


def print_table(rows, title):
    print(f"\n{title}")
    print(f"{'t':>3} {'C(t)':>14} {'m_eff':>10} {'+- err':>10} {'m_cosh':>10} {'mirror':>10}")
    for r in rows:
        print(f"{r['t']:>3} {r['C']:>14.6e} {r['m_eff']:>10.6f} {r['err']:>10.6f} "
              f"{r['m_cosh']:>10.6f} {r['mirror']:>10.2e}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1] if __doc__ else None)
    src = ap.add_mutually_exclusive_group(required=False)
    src.add_argument("--npz", default=None, help="per-config sidecar written by save_per_config_sidecar")
    src.add_argument("--bin-glob", default=None, help="glob for the SU2MV00x measurement chunks")
    src.add_argument("--synthetic", action="store_true", help="run the known-spectrum validation only")
    ap.add_argument("--channel", default="auto",
                    help="a1pp_15op | a1pp | e2pp | torelon | auto (sidecar meta channel)")
    ap.add_argument("--n-blocks", type=int, default=40, help="jackknife blocks (default 40)")
    ap.add_argument("--windows", default=None,
                    help="comma-separated t ranges for the bound, e.g. '1-4,2-6'; default '1-<Lt/2-1>'")
    ap.add_argument("--no-vac-subtract", action="store_true", help="do not subtract <O>^2")
    ap.add_argument("--noise", type=float, default=0.02, help="synthetic per-config relative noise")
    ap.add_argument("--n-meas", type=int, default=400, help="synthetic ensemble size")
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--json", dest="json_out", default=None, help="write the full report as JSON")
    args = ap.parse_args()

    if args.synthetic:
        report = run_synthetic(args.noise, args.n_meas, args.n_blocks, args.seed,
                               parse_windows(args.windows, 6), args.json_out)
        print("Synthetic validation: C(t) = 1.0*exp(-0.5 t) + 0.4*exp(-1.5 t)")
        print(f"{args.n_meas} configurations, {args.noise:.0%} relative noise per configuration, "
              f"{args.n_blocks} jackknife blocks, seed {args.seed}")
        for case in report["cases"]:
            periodic = "periodic" in case["case"]
            if periodic:
                print_table(case["rows"][24:33], case["case"] + ", slices near Lt/2")
            else:
                print_table(case["rows"][:9], case["case"])
            for b in case["bounds"]:
                sig = b.get("sigma_from_true")
                tail = "" if sig is None else (
                    f"; that is {sig:+.2f} sigma from the true m_1 = 0.5")
                print(f"  window t in [{b['t_min']}, {b['t_max']}]: min m_eff = {b['bound']:.6f} "
                      f"+- {b['error']:.6f} at t = {b['t_at_min']}{tail}")
        print("\nRead: the one-sided curve decreases toward 0.5 from above and stays above it within "
              "errors. The periodic curve collapses below 0.5 near Lt/2, which is the mirror term "
              "the theorem does not cover; that is why the bound is quoted from slices away from Lt/2.")
        return 0

    if not args.npz and not args.bin_glob:
        ap.error("give --npz, --bin-glob or --synthetic")

    data = load_input(args)
    ops, label = channel_ops(data, args.channel)
    Lt = int(data["Lt"])
    blocks = make_jackknife_blocks(int(data["n_meas"]), n_blocks=args.n_blocks)
    C_full, C_jk = trace_correlator(ops, blocks, subtract_vac=not args.no_vac_subtract)
    m, err = meff_curve(C_full, C_jk)
    t_max_default = max(1, Lt // 2 - 1)
    windows = parse_windows(args.windows, t_max_default)
    bounds = window_bounds(m, err, windows)
    m_cosh = [solve_cosh_meff(float(C_full[t] / C_full[t + 1]), t, Lt) for t in range(len(m))]
    rows = [{"t": t, "C": float(C_full[t]), "m_eff": float(m[t]), "err": float(err[t]),
             "m_cosh": float(m_cosh[t]), "mirror": mirror_estimate(m[t], t, Lt)}
            for t in range(len(m))]

    print(f"source: {data['_source']}")
    print(f"channel: {label}, beta = {data['beta']:.3f}, Lt = {Lt}, n_meas = {data['n_meas']}, "
          f"blocks = {len(blocks)}, operators = {ops.shape[1]}")
    print_table(rows, "effective mass from the trace of the folded correlator")
    n_bad = sum(1 for r in rows if not math.isfinite(r["m_eff"]))
    if n_bad:
        print(f"warning: {n_bad} of {len(rows)} slices have a non-positive or non-finite C(t), so no "
              "m_eff is defined there. A trace correlator that goes non-positive does not have a "
              "positive spectral representation and the bound does not apply to it; check the "
              "channel, the vacuum subtraction and the block count before quoting any bound.")
    for b in bounds:
        print(f"bound: min m_eff over t in [{b['t_min']}, {b['t_max']}] = {b['bound']:.6f} "
              f"+- {b['error']:.6f} at t = {b['t_at_min']}  ({b['n_slices']} slices)")
    print("m_eff >= m_min is exact for the one-sided correlator; the mirror column estimates how far "
          "the periodic lattice pushes it below that, exp(-2 m_eff (Lt/2 - t)).")

    if args.json_out:
        Path(args.json_out).write_text(json.dumps({
            "source": data["_source"], "channel": label, "beta": data["beta"], "Lt": Lt,
            "n_meas": int(data["n_meas"]), "n_blocks": len(blocks), "rows": rows, "bounds": bounds,
        }, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
