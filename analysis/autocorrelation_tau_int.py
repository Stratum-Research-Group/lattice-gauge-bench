#!/usr/bin/env python3
"""
Integrated autocorrelation time and effective sample size, per observable.

HoeffdingTail in `LatticeGauge.EffectiveMassBound` is a named input: it is the statement that the
Monte Carlo estimator of a correlator concentrates like an average of independent draws.  HMC and
heatbath chains are not independent draws, so the honest question is not "is HoeffdingTail true" but
"at what effective sample size is it being used".  This script measures that.

For a stationary series x_0..x_{N-1} the integrated autocorrelation time is

    tau_int = 1/2 + sum_{k>=1} rho(k),

estimated with the initial-positive-sequence (IPS) truncation of Wolff/Ulli: accumulate the pairs
Gamma(2i) + Gamma(2i+1) while they stay positive, and stop at the first non-positive pair.  The
effective sample size is then

    N_eff = N / (2 tau_int).

What this is and is not:

  * It is a measurement on the ensemble as sampled, in the order the configurations were produced.
    It says how much independent information the run carries.
  * It is NOT a proof of a spectral gap.  A finite estimate of tau_int is an estimate; it does not
    establish that the chain is geometrically ergodic, and it cannot be used as the spectral-gap
    input to a Markov-chain concentration bound such as Paulin's without assuming what it appears
    to show.  The paper's position is unchanged by this script: no rigorous mixing bound exists at
    these couplings, and HoeffdingTail stays a named input.
  * tau_int from a single run is biased low when it is a large fraction of N, because the tail of
    the autocorrelation function is not sampled.  Every row is flagged when 2*tau_int exceeds a
    tenth of N, and the blocking curve is printed so the reader can see whether the estimate has
    stabilised before that point.
  * The error bar is a delete-one-block jackknife over the estimate itself, not a proof of anything;
    it measures how much the answer moves when a chunk of the run is removed.

Run:
  python3 analysis/autocorrelation_tau_int.py --npz runs/correlators/2.600_30x30x30x30__a1pp_15op_per_config.npz
  python3 analysis/autocorrelation_tau_int.py --bin-glob 'build/su2_gate06_runs/meas_v2_2600_30x30_c*_n500_s3.bin' --channel torelon
  python3 analysis/autocorrelation_tau_int.py --synthetic

numpy only, no scipy.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from effective_mass_bound import channel_ops, load_input, trace_correlator


# ------------------------------------------------------------------------------------ estimators

def autocovariance(x: np.ndarray, max_lag: int | None = None) -> np.ndarray:
    """Biased (1/N) autocovariance of a centred series, lags 0..max_lag."""
    x = np.asarray(x, dtype=np.float64)
    n = x.size
    if n < 2:
        return np.zeros(1)
    if max_lag is None:
        max_lag = n - 1
    max_lag = int(min(max_lag, n - 1))
    d = x - x.mean()
    # FFT autocovariance, exact for the biased estimator
    size = 1 << int(math.ceil(math.log2(2 * n)))
    f = np.fft.rfft(d, size)
    acov = np.fft.irfft(f * np.conjugate(f), size)[: max_lag + 1]
    return acov / n


def tau_int_ips(x: np.ndarray, max_lag: int | None = None) -> tuple[float, int]:
    """tau_int by the initial positive sequence, and the window W used.

    Returns (tau_int, W) with tau_int = 0.5 + sum_{k=1..W} rho(k) and W the last lag of the last
    positive pair.  NaN when the series is constant or too short.
    """
    x = np.asarray(x, dtype=np.float64)
    n = x.size
    if n < 4 or not np.all(np.isfinite(x)):
        return float("nan"), 0
    acov = autocovariance(x, max_lag)
    if acov[0] <= 0.0:
        return float("nan"), 0
    rho = acov / acov[0]
    tau = 0.5
    w = 0
    i = 1
    limit = rho.size - 1
    while i + 1 <= limit:
        pair = rho[i] + rho[i + 1]
        if pair <= 0.0:
            break
        tau += pair
        w = i + 1
        i += 2
    return float(tau), int(w)


def blocked_variance_ratio(x: np.ndarray, block: int) -> float:
    """b * Var(block means) / Var(x), which estimates 2*tau_int once block >> tau_int.

    This is the diagnostic the IPS estimate is checked against: for a correlated series the variance
    of a block mean falls off like 2*tau_int/block, so the ratio rises with block size and flattens
    at 2*tau_int. If it is still climbing at the largest block, the run is too short to resolve the
    tail and the IPS estimate is biased low.
    """
    x = np.asarray(x, dtype=np.float64)
    n = x.size
    if block < 1 or n < 2 * block:
        return float("nan")
    var = float(np.var(x, ddof=1))
    if not math.isfinite(var) or var <= 0.0:
        return float("nan")
    nb = n // block
    means = x[: nb * block].reshape(nb, block).mean(axis=1)
    if nb < 2:
        return float("nan")
    return float(block * np.var(means, ddof=1) / var)


def jackknife_tau_int(x: np.ndarray, n_blocks: int) -> tuple[float, float]:
    """Full-sample tau_int and a delete-one-block jackknife error on it."""
    x = np.asarray(x, dtype=np.float64)
    n = x.size
    if n < 8 or n_blocks < 2:
        return float("nan"), float("nan")
    edges = np.linspace(0, n, n_blocks + 1).astype(int)
    full = tau_int_ips(x)[0]
    if not math.isfinite(full):
        return float("nan"), float("nan")
    keep = []
    for b in range(n_blocks):
        lo, hi = edges[b], edges[b + 1]
        if hi - lo < 2:
            continue
        y = np.concatenate([x[:lo], x[hi:]])
        t = tau_int_ips(y)[0]
        if math.isfinite(t):
            keep.append(t)
    if len(keep) < 2:
        return full, float("nan")
    keep = np.asarray(keep)
    m = keep.size
    err = math.sqrt((m - 1) / m * float(np.sum((keep - keep.mean()) ** 2)))
    return full, err


# ------------------------------------------------------------------------------------ observables

def per_config_trace_correlator(ops: np.ndarray) -> np.ndarray:
    """Per-configuration trace correlator, shape (N, Lt//2 + 1).

    For each configuration n and separation dt this is the same folded, time-averaged, trace-of-matrix
    quantity that folded_correlator_jk averages over configurations:

        s_n(dt) = (1/Lt) sum_t 0.5 * ( <O_n(t), O_n(t+dt)> + <O_n(t), O_n(t-dt)> )

    so tau_int measured on s_n(dt) over n is the autocorrelation time of exactly the observable the
    mass analysis uses.  The ensemble vacuum subtraction in folded_correlator_jk is a
    configuration-independent constant at each dt, and a constant shift leaves an autocovariance
    unchanged, so it is not needed here.
    """
    n, k, lt = ops.shape
    max_dt = lt // 2
    out = np.empty((n, max_dt + 1), dtype=np.float64)
    for dt in range(max_dt + 1):
        fwd = np.einsum("nkt,nkt->nt", ops, np.roll(ops, -dt, axis=2))
        bwd = np.einsum("nkt,nkt->nt", ops, np.roll(ops, dt, axis=2))
        out[:, dt] = (0.5 * (fwd + bwd)).mean(axis=1)
    return out


def observable_series(data: dict, channel: str, which: str) -> list[tuple[str, np.ndarray]]:
    """(label, series over configurations) pairs to measure."""
    ops, label, _ = channel_ops(data, channel)
    n, k, lt = ops.shape
    out: list[tuple[str, np.ndarray]] = []
    if which in ("trace", "both"):
        C = per_config_trace_correlator(ops)
        for dt in range(C.shape[1]):
            out.append((f"trace C(dt={dt})", C[:, dt]))
    if which in ("ops", "both"):
        for j in range(k):
            for t in range(lt):
                out.append((f"op{j} t={t}", ops[:, j, t]))
    return [(lab, s) for lab, s in out if np.all(np.isfinite(s)) and s.size >= 4]


# ------------------------------------------------------------------------------------- synthetic

def synthetic_series(n: int, tau: float, seed: int) -> np.ndarray:
    """AR(1) with tau_int = (1+rho)/(2(1-rho)); invert to hit a target tau."""
    rho = max(-0.999, min(0.999, (2.0 * tau - 1.0) / (2.0 * tau + 1.0)))
    rng = np.random.default_rng(seed)
    e = rng.standard_normal(n) * math.sqrt(1.0 - rho * rho)
    x = np.empty(n)
    x[0] = e[0]
    for i in range(1, n):
        x[i] = rho * x[i - 1] + e[i]
    return x


def run_synthetic(n: int = 20000, seeds: int = 5) -> int:
    print(f"synthetic AR(1) validation, N={n}, {seeds} seeds per row")
    print(f"{'target tau':>10} {'measured':>10} {'err(jk)':>10} {'rel err':>9} {'N_eff':>9}  verdict")
    bad = 0
    for target in (0.5, 1.0, 2.0, 5.0, 10.0, 20.0):
        got, errs = [], []
        for s in range(seeds):
            x = synthetic_series(n, target, 1000 + s)
            t, e = jackknife_tau_int(x, 20)
            if math.isfinite(t):
                got.append(t)
                errs.append(e)
        if not got:
            print(f"{target:>10.1f} {'nan':>10}")
            bad += 1
            continue
        m = float(np.mean(got))
        rel = (m - target) / target
        ok = abs(rel) < 0.25
        if not ok:
            bad += 1
        print(f"{target:>10.1f} {m:>10.3f} {float(np.nanmean(errs)):>10.3f} "
              f"{rel:>+9.1%} {n / (2 * m):>9.0f}  {'ok' if ok else 'OFF'}")
    print()
    print("verdict: every row within 25% of the target" if bad == 0 else f"verdict: {bad} row(s) off")
    return 0 if bad == 0 else 1


# ------------------------------------------------------------------------------------------ main

def parse_blocks(spec: str, n: int) -> list[int]:
    out = [1]
    b = 2
    while b <= n // 8:
        out.append(b)
        b *= 2
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--npz", default=None, help="per-config sidecar written by save_per_config_sidecar")
    src.add_argument("--bin-glob", default=None, help="glob of SU2MV001/SU2MV002 .bin files")
    src.add_argument("--synthetic", action="store_true", help="validate the estimator on AR(1) series")
    ap.add_argument("--channel", default="auto",
                    help="a1pp_15op | a1pp | e2pp | torelon | auto (sidecar meta channel)")
    ap.add_argument("--which", default="trace", choices=["trace", "ops", "both"],
                    help="observables to measure: trace correlator per t (default), every operator "
                         "slice, or both")
    ap.add_argument("--n-blocks", type=int, default=20, help="blocks for the delete-one-block jackknife")
    ap.add_argument("--max-observables", type=int, default=24, help="cap the printed rows")
    ap.add_argument("--json-out", default=None, help="write the full table as JSON here")
    args = ap.parse_args()

    if args.synthetic:
        return run_synthetic()

    if args.bin_glob:
        import glob as _glob
        from bin_guard import check_bin_glob
        check_bin_glob(sorted(_glob.glob(args.bin_glob)))

    data = load_input(args)
    series = observable_series(data, args.channel, args.which)
    if not series:
        raise SystemExit("no finite observable series in this input")

    n = series[0][1].size
    blocks = parse_blocks(str(args.n_blocks), n)
    print(f"source: {data.get('_source')}")
    print(f"beta={data.get('beta')} Lt={data.get('Lt')} L={data.get('L')} n_meas={data.get('n_meas')} "
          f"meas_stride={data.get('meas_stride')}")
    print(f"observables: {len(series)}   N per series: {n}")
    print()

    rows = []
    for label, x in series[: args.max_observables]:
        tau, err = jackknife_tau_int(x, args.n_blocks)
        w = tau_int_ips(x)[1]
        if not math.isfinite(tau):
            continue
        neff = n / (2.0 * tau)
        flag = "LOW-N" if 2.0 * tau > 0.1 * n else ""
        rows.append({"observable": label, "tau_int": tau, "tau_err": err, "window": w,
                     "n": int(n), "n_eff": neff, "flag": flag})
    if not rows:
        raise SystemExit("every observable series was degenerate; nothing to report")

    print(f"{'observable':<22} {'tau_int':>9} {'err':>8} {'W':>5} {'N_eff':>10} {'N_eff/N':>8}  flag")
    for r in rows:
        print(f"{r['observable']:<22} {r['tau_int']:>9.3f} {r['tau_err']:>8.3f} {r['window']:>5d} "
              f"{r['n_eff']:>10.0f} {r['n_eff'] / r['n']:>8.3f}  {r['flag']}")
    print()

    ref = rows[0]
    x = dict(series)[ref["observable"]]
    print(f"blocked-variance curve for {ref['observable']}: the ratio should rise and flatten near "
          f"2*tau_int = {2 * ref['tau_int']:.2f}")
    print(f"{'block':>6} {'2*tau_int(block)':>17} {'N_eff':>10}")
    curve = []
    for b in blocks:
        if x.size // b < 8:
            continue
        ratio = blocked_variance_ratio(x, b)
        if not math.isfinite(ratio) or ratio <= 0.0:
            continue
        curve.append({"block": b, "two_tau_int": ratio, "n_eff": x.size / ratio})
        print(f"{b:>6d} {ratio:>17.3f} {x.size / ratio:>10.1f}")
    if len(curve) >= 2:
        ratios = [c["two_tau_int"] for c in curve]
        peak = max(ratios)
        i = ratios.index(peak)
        if i == len(curve) - 1:
            print(f"still climbing at block {curve[i]['block']}: the run does not resolve the tail, so "
                  f"the IPS estimate above is biased low and N_eff is an upper bound.")
        else:
            print(f"peaks at {peak:.2f} at block {curve[i]['block']} against the IPS estimate "
                  f"{2 * ref['tau_int']:.2f}; a peak well above the IPS value means the IPS window "
                  f"stopped early and N_eff is too high.")
    print()

    taus = np.array([r["tau_int"] for r in rows])
    print(f"median tau_int {np.median(taus):.3f}, max {taus.max():.3f} "
          f"-> N_eff between {n / (2 * taus.max()):.0f} and {n / (2 * np.median(taus)):.0f} of N={n}")
    n_low = sum(1 for r in rows if r["flag"])
    if n_low:
        print(f"{n_low} observable(s) flagged LOW-N: 2*tau_int exceeds a tenth of N, so the estimate "
              f"is biased low and the run is too short to resolve the tail for those.")
    print()
    print("Caveat: these are estimates of tau_int on the sampled ensembles. They do not prove a")
    print("spectral gap and must not be used as the spectral-gap input to a Markov-chain")
    print("concentration bound. HoeffdingTail stays a named input; this only sizes N_eff.")

    if args.json_out:
        Path(args.json_out).write_text(json.dumps({
            "source": data.get("_source"),
            "beta": data.get("beta"), "Lt": data.get("Lt"), "L": data.get("L"),
            "n_meas": data.get("n_meas"), "meas_stride": data.get("meas_stride"),
            "rows": rows, "blocking_curve": curve,
        }, indent=2))
        print(f"\nwrote {args.json_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
