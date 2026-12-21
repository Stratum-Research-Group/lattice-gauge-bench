#!/usr/bin/env python3
"""
Is the extracted mass a single state?

`LatticeGauge.EffectiveMassBound` and the cosh correction in `effective_mass_bound.py` are exact for
one state. On a periodic lattice a single state of mass m gives

    C(t) = A cosh(m (Lt/2 - t)),

and the moment a second exponential is present every single-state formula is biased: the log ratio and
the cosh-corrected mass both drift with t, and the drift is largest where the second state is least
suppressed. This script measures whether that is happening in the data, and how much it moves the
answer.

What the second state is matters for what to look for. In pure SU(2) the two-glueball threshold sits
at 2 m(0++), so its contribution carries an extra factor of the same exponential and is negligible
where there is a plateau. The contamination that actually bites is the first excited single-particle
state, the 0++ star and the 2++, whose forward term is much closer to the ground state. The tests below
are sensitive to that, not only to a threshold.

Three tests, each reported per fit window rather than as one global claim:

  T1 purity      r(t) = C(t)^2 / (C(t-1) C(t+1)), compared with the value a single state at the
                 measured mass predicts. A drift in the residual with t is a second state, and its
                 size bounds the weight.
  T2 two-state   C(t) = A1 cosh(m1 (Lt/2 - t)) + A2 cosh(m2 (Lt/2 - t)), fitted with the jackknife
                 covariance. Reports A2/A1, m2, and how far m1 moves against its single-state error.
  T3 volume      With two ensembles at the same beta and different spatial volume, a single-particle
                 mass is volume-stable while a two-particle contribution moves with L. This separates
                 them with no fitting assumption at all.

Verdict per window is one of: single-state consistent at this precision, contaminated (quote the
two-state m1), or not resolvable (the window cannot tell, so say so instead of quoting a plateau).

Caveat: none of this proves the spectrum is a single state. It measures whether the data can tell the
difference at the quoted precision, which is the only thing a finite ensemble can establish.

Run:
  python3 analysis/single_state_test.py --npz runs/correlators/<sidecar>.npz
  python3 analysis/single_state_test.py --bin-glob 'build/su2_gate06_runs/meas_v2_2509_20x22_c*_n500_s2.bin'
  python3 analysis/single_state_test.py --bin-glob '<coarse>' --bin-glob2 '<fine>' --json-out single_state.json
  python3 analysis/single_state_test.py --synthetic --synthetic-two-state

numpy only, no scipy.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from effective_mass_bound import channel_ops, load_input
from autocorrelation_tau_int import per_config_trace_correlator


# ---------------------------------------------------------------------------------- jackknife core

def block_edges(n: int, n_blocks: int) -> list[tuple[int, int]]:
    e = np.linspace(0, n, n_blocks + 1).astype(int)
    return [(int(e[i]), int(e[i + 1])) for i in range(n_blocks)]


def correlator_jk(s: np.ndarray, edges: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
    """Full-sample C(t) and delete-one-block jackknife samples, both shape (T,) / (B, T)."""
    n = s.shape[0]
    full = s.mean(axis=0)
    jk = np.empty((len(edges), s.shape[1]), dtype=np.float64)
    for b, (lo, hi) in enumerate(edges):
        keep = np.ones(n, dtype=bool)
        keep[lo:hi] = False
        jk[b] = s[keep].mean(axis=0)
    return full, jk


def jk_error(samples: np.ndarray) -> np.ndarray:
    """Delete-one-block jackknife standard error over axis 0."""
    b = samples.shape[0]
    m = samples.mean(axis=0)
    return np.sqrt((b - 1) / b * np.sum((samples - m) ** 2, axis=0))


# ---------------------------------------------------------------------------------------- T1 purity

def purity(C: np.ndarray) -> np.ndarray:
    """r(t) = C(t)^2 / (C(t-1) C(t+1)), NaN where undefined."""
    r = np.full(C.shape, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        r[1:-1] = C[1:-1] ** 2 / (C[:-2] * C[2:])
    return r


def purity_prediction(m: float, lt: int, t: int) -> float:
    """r(t) for one state of mass m on a periodic lattice of extent lt."""
    def c(dt: int) -> float:
        return math.cosh(m * (lt / 2.0 - dt))
    if t - 1 < 0 or t + 1 > lt:
        return float("nan")
    return c(t) ** 2 / (c(t - 1) * c(t + 1))


def cosh_mass(C: np.ndarray, t: int) -> float:
    """m from the cosh form at t; NaN where the argument is out of range."""
    if t - 1 < 0 or t + 1 >= C.size:
        return float("nan")
    num = C[t - 1] + C[t + 1]
    den = 2.0 * C[t]
    if not (np.isfinite(num) and np.isfinite(den)) or den <= 0.0:
        return float("nan")
    x = num / den
    if x <= 1.0:
        return float("nan")
    return math.acosh(x)


# ------------------------------------------------------------------------------------ T2 two-state

def design(m1: float, m2: float, lt: int, ts: np.ndarray) -> np.ndarray:
    return np.stack([np.cosh(m1 * (lt / 2.0 - ts)), np.cosh(m2 * (lt / 2.0 - ts))], axis=1)


def fit_two_state(C: np.ndarray, cov: np.ndarray, ts: np.ndarray, lt: int,
                  grid: int = 45) -> dict:
    """Grid scan over (m1, m2) with a linear solve for the amplitudes at each node.

    Fixed (m1, m2) makes the model linear in (A1, A2), so the scan needs no optimiser and cannot get
    stuck in a local minimum of the amplitudes. The grid is then refined around the best node.
    """
    y = C[ts]
    # whiten by the Cholesky factor of the covariance so the residual is a plain sum of squares
    try:
        L = np.linalg.cholesky(cov[np.ix_(ts, ts)])
    except np.linalg.LinAlgError:
        L = np.diag(np.sqrt(np.clip(np.diag(cov)[ts], 1e-300, None)))
    yw = np.linalg.solve(L, y)

    def chi2_at(m1: float, m2: float) -> tuple[float, np.ndarray]:
        X = design(m1, m2, lt, ts)
        Xw = np.linalg.solve(L, X)
        coef, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        res = yw - Xw @ coef
        return float(res @ res), coef

    lo, hi = 0.05, 6.0
    best = (math.inf, None, None, None)
    for m1 in np.linspace(lo, hi, grid):
        for m2 in np.linspace(m1 + 0.05, hi + 1.0, grid):
            c2, coef = chi2_at(m1, m2)
            if c2 < best[0]:
                best = (c2, m1, m2, coef)
    _, m1b, m2b, _ = best
    span1 = (hi - lo) / (grid - 1)
    span2 = (hi + 1.0 - (m1b + 0.05)) / (grid - 1)
    for m1 in np.linspace(max(lo, m1b - span1), m1b + span1, 21):
        for m2 in np.linspace(max(m1 + 0.02, m2b - span2), m2b + span2, 21):
            c2, coef = chi2_at(m1, m2)
            if c2 < best[0]:
                best = (c2, m1, m2, coef)
    c2, m1, m2, coef = best
    return {"chi2": c2, "m1": m1, "m2": m2, "a1": float(coef[0]), "a2": float(coef[1]),
            "dof": max(1, ts.size - 4)}


def fit_single_state(C: np.ndarray, cov: np.ndarray, ts: np.ndarray, lt: int) -> dict:
    """Same machinery with one exponential, for the comparison."""
    y = C[ts]
    try:
        L = np.linalg.cholesky(cov[np.ix_(ts, ts)])
    except np.linalg.LinAlgError:
        L = np.diag(np.sqrt(np.clip(np.diag(cov)[ts], 1e-300, None)))
    yw = np.linalg.solve(L, y)
    best = (math.inf, None, None)
    for m in np.linspace(0.05, 6.0, 400):
        X = np.cosh(m * (lt / 2.0 - ts))[:, None]
        Xw = np.linalg.solve(L, X)
        coef, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        res = yw - Xw @ coef
        c2 = float(res @ res)
        if c2 < best[0]:
            best = (c2, m, float(coef[0]))
    return {"chi2": best[0], "m": best[1], "a": best[2], "dof": max(1, ts.size - 2)}


# ---------------------------------------------------------------------------------------- synthetic

def synth_correlator(lt: int, m1: float, a1: float, m2: float | None, a2: float,
                     n: int, noise_rel: float, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    t = np.arange(lt // 2 + 1)
    C = a1 * np.cosh(m1 * (lt / 2.0 - t))
    if m2 is not None:
        C = C + a2 * np.cosh(m2 * (lt / 2.0 - t))
    s = np.repeat(C[None, :], n, axis=0)
    s *= 1.0 + noise_rel * rng.standard_normal(s.shape)
    return s


def run_synthetic() -> int:
    lt, n = 20, 4000
    bad = 0
    for label, m2, a2, expect in (
        ("single state", None, 0.0, "single"),
        ("5% second state at 2x mass", 2.0, 0.05, "two"),
        ("20% second state at 1.4x mass", 1.4, 0.20, "two"),
    ):
        s = synth_correlator(lt, 1.0, 1.0, m2, a2, n, 0.05, 11)
        edges = block_edges(n, 20)
        C, Cj = correlator_jk(s, edges)
        cov = np.cov(Cj, rowvar=False, ddof=1)
        ts = np.arange(1, lt // 2)
        single = fit_single_state(C, cov, ts, lt)
        two = fit_two_state(C, cov, ts, lt)
        m1s, a2s = [], []
        for b in range(Cj.shape[0]):
            try:
                tb = fit_two_state(Cj[b], cov, ts, lt)
            except Exception:
                continue
            if math.isfinite(tb["m1"]):
                m1s.append(tb["m1"]); a2s.append(tb["a2"])
        a2_err = float(np.std(a2s, ddof=1)) if len(a2s) > 2 else float("nan")
        sig = abs(two["a2"]) / a2_err if a2_err and a2_err > 0 else float("nan")
        ratio = abs(two["a2"] / two["a1"]) if two["a1"] else float("nan")
        got = "two" if math.isfinite(sig) and sig > 3 else "single"
        ok = got == expect
        bad += 0 if ok else 1
        print(f"{label:<32} m_single={single['m']:.3f} m1={two['m1']:.3f} "
              f"A2/A1={ratio:.3f} A2sig={sig:.1f} -> {got:<6} {'ok' if ok else 'WRONG'}")
    print()
    print("verdict: estimator separates the cases" if bad == 0 else f"verdict: {bad} case(s) wrong")
    return 0 if bad == 0 else 1


# --------------------------------------------------------------------------------------------- main

def measure(args, which: str) -> dict | None:
    npz = args.npz if which == "a" else args.npz2
    bg = args.bin_glob if which == "a" else args.bin_glob2
    if not npz and not bg:
        return None
    ns = argparse.Namespace(npz=npz, bin_glob=bg)
    data = load_input(ns)
    ops, label = channel_ops(data, args.channel)
    s = per_config_trace_correlator(ops)
    n = s.shape[0]
    edges = block_edges(n, args.n_blocks)
    C, Cj = correlator_jk(s, edges)
    cov = np.cov(Cj, rowvar=False, ddof=1)
    return {"data": data, "label": label, "s": s, "n": n, "C": C, "Cj": Cj, "cov": cov,
            "lt": int(data["Lt"]), "L": int(data["L"])}


def analyse(m: dict, args) -> dict:
    lt, C, Cj, cov = m["lt"], m["C"], m["Cj"], m["cov"]
    tmax = lt // 2
    windows = [(tmin, tmax) for tmin in range(1, max(2, tmax - 3))]

    print(f"  {'window':>8} {'m_single':>9} {'m1(2st)':>8} {'m2':>6} {'A2/A1':>7} "
          f"{'A2 sig':>7} {'dm1/sig':>8} {'purity drift':>13}  verdict")
    rows = []
    for (tmin, tstop) in windows:
        ts = np.arange(tmin, tstop + 1)
        if ts.size < 5:
            continue
        single = fit_single_state(C, cov, ts, lt)
        two = fit_two_state(C, cov, ts, lt)
        # jackknife the two-state fit for the errors on m1 and A2/A1
        m1s, ratios, a2s = [], [], []
        for b in range(Cj.shape[0]):
            Cb = Cj[b]
            try:
                tb = fit_two_state(Cb, cov, ts, lt)
            except Exception:
                continue
            if math.isfinite(tb["m1"]):
                m1s.append(tb["m1"])
                ratios.append(abs(tb["a2"] / tb["a1"]) if tb["a1"] else float("nan"))
                a2s.append(tb["a2"])
        m1_err = float(np.std(m1s, ddof=1)) if len(m1s) > 2 else float("nan")
        ratio_err = float(np.std(ratios, ddof=1)) if len(ratios) > 2 else float("nan")
        a2_err = float(np.std(a2s, ddof=1)) if len(a2s) > 2 else float("nan")
        ratio = abs(two["a2"] / two["a1"]) if two["a1"] else float("nan")
        # significance of the second amplitude against its own jackknife error. The ratio alone is
        # not enough: on a single-state ensemble the fit can spend a small A2 on noise, so the test
        # is whether A2 is distinguishable from zero, not whether it is small.
        sig_a2 = abs(two["a2"]) / a2_err if a2_err and math.isfinite(a2_err) and a2_err > 0 else float("nan")
        dm = ((two["m1"] - single["m"]) / m1_err
              if m1_err and math.isfinite(m1_err) and m1_err > 1e-6 else float("nan"))
        # a fit pinned to the edge of the search grid has not measured anything
        at_bound = single["m"] <= 0.0501 or single["m"] >= 5.999

        # T1 purity residual against the single-state prediction at the fitted mass
        rs, preds = [], []
        for t in ts:
            if 0 < t < tmax:
                r = purity(C)[t]
                p = purity_prediction(single["m"], lt, t)
                if math.isfinite(r) and math.isfinite(p):
                    rs.append(r)
                    preds.append(p)
        drift = float(np.nanmax(np.abs(np.array(rs) - np.array(preds)) / np.array(preds))) if rs else float("nan")

        if at_bound:
            verdict = "not resolvable (fit at bound)"
        elif math.isfinite(sig_a2) and sig_a2 > 3 and math.isfinite(dm) and abs(dm) > 2:
            verdict = "contaminated: quote m1(2st)"
        elif not math.isfinite(sig_a2) or sig_a2 <= 3:
            verdict = "single-state consistent"
        else:
            verdict = "not resolvable"
        rows.append({"tmin": tmin, "tmax": tstop, "m_single": single["m"], "m1_two": two["m1"],
                     "m2": two["m2"], "a2_over_a1": ratio, "a2_over_a1_err": ratio_err,
                     "dm1_over_sigma": dm, "a2_sig": sig_a2, "purity_drift": drift,
                     "verdict": verdict})
        print(f"  {tmin:>3}-{tstop:<4} {single['m']:>9.4f} {two['m1']:>8.4f} {two['m2']:>6.2f} "
              f"{ratio:>7.3f} {sig_a2:>7.2f} {dm:>8.2f} {drift:>13.3f}  {verdict}")
    return {"rows": rows}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--npz", default=None)
    src.add_argument("--bin-glob", default=None)
    src.add_argument("--synthetic", action="store_true")
    ap.add_argument("--npz2", default=None, help="second volume, same beta (T3)")
    ap.add_argument("--bin-glob2", default=None, help="second volume, same beta (T3)")
    ap.add_argument("--channel", default="auto")
    ap.add_argument("--n-blocks", type=int, default=40)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()

    if args.synthetic:
        return run_synthetic()

    a = measure(args, "a")
    if a is None:
        raise SystemExit("no input")
    lt = a["lt"]
    print(f"source: {a['data'].get('_source')}")
    print(f"beta={a['data'].get('beta')} Lt={lt} L={a['L']} n_meas={a['n']} "
          f"channel={a['label']}")
    print()
    print("T1 purity and T2 two-state fit, per window")
    out = analyse(a, args)

    b = measure(args, "b")
    if b is not None:
        print()
        print("T3 volume comparison")
        res = {}
        for tag, mm in (("A", a), ("B", b)):
            ts = np.arange(1, mm["lt"] // 2)
            res[tag] = fit_single_state(mm["C"], mm["cov"], ts, mm["lt"])
            print(f"  {tag}: L={mm['L']} Lt={mm['lt']} n={mm['n']} m_single={res[tag]['m']:.4f}")
        if res["A"]["m"] and res["B"]["m"]:
            print(f"  mass difference {res['B']['m'] - res['A']['m']:+.4f} between volumes; a "
                  f"single-particle mass should be flat, a two-particle contribution moves with L")
        out["volume"] = {k: {"m": v["m"], "L": (a if k == 'A' else b)["L"]} for k, v in res.items()}

    counts = {}
    for r in out["rows"]:
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
    print()
    print("summary: " + ", ".join(f"{k} {v} window(s)" for k, v in sorted(counts.items())))
    print("Caveat: this measures whether the data can tell a second state from one at the quoted")
    print("precision. It does not prove the spectrum is a single state.")

    if args.json_out:
        Path(args.json_out).write_text(json.dumps(out, indent=2))
        print(f"\nwrote {args.json_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
