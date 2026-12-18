#!/usr/bin/env python3
"""chi-4 from subvolume-resolved q[s][t]. numpy only.

    python3 chi4_analysis.py chi4_2.509_20x26_5.bin [--scramble]

Prints chi4(t), its peak, the scrambled floor, and the xi_4 fit.
Nothing is assumed about the physics: every number comes with the control
that says whether to believe it.
"""
import argparse
import struct
import sys

import numpy as np

MAGIC = 0x43483431


def read_chi4(path):
    with open(path, "rb") as f:
        head = f.read(40)
        if len(head) < 40:
            sys.exit("header truncated")
        magic, version, Nc, L, T, Lsub, Nsub, nconf, beta = struct.unpack("<8id", head)
        if magic != MAGIC:
            sys.exit("bad magic %#x, expected %#x" % (magic, MAGIC))
        if version != 1:
            sys.exit("unsupported version %d" % version)
        rec = 4 + 4 * Nsub * T
        body = f.read(rec * nconf)
        if len(body) < rec * nconf:
            sys.exit("body truncated: %d of %d records" % (len(body) // rec, nconf))
    traj = np.empty(nconf, dtype=np.int32)
    q = np.empty((nconf, Nsub, T), dtype=np.float32)
    off = 0
    for i in range(nconf):
        traj[i] = struct.unpack_from("<i", body, off)[0]
        off += 4
        q[i] = np.frombuffer(body, dtype="<f4", count=Nsub * T, offset=off).reshape(Nsub, T)
        off += 4 * Nsub * T
    return dict(q=q, traj=traj, Nc=Nc, L=L, T=T, Lsub=Lsub, Nsub=Nsub, nconf=nconf, beta=beta)


def _rho(x):
    """Normalised autocorrelation, via FFT. rho[0] == 1."""
    x = np.asarray(x, dtype=np.float64)
    x = x - x.mean()
    n = len(x)
    var = (x * x).mean()
    if var == 0:
        return np.zeros(n // 2 + 1)
    f = np.fft.rfft(x, n=2 * n)
    ac = np.fft.irfft(f * np.conjugate(f))[:n]
    ac /= ac[0]
    return ac[: n // 2 + 1]


def tau_int(x, c=6.0, taper="none", max_iter=100):
    """Madras-Sokal integrated autocorrelation time.

    Self-consistent Sokal window: W = c * tau, iterated until W stops moving.
    c = 6 minimises bias^2 + variance; the rule is derived, not tuned.
    taper='bartlett' downweights the far tail instead of counting it flat,
    which lowers the variance of the estimate without changing what it estimates.
    taper='none' is the hard cutoff and is kept only for comparison.
    """
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    if n < 8:
        return 0.5
    rho = _rho(x)
    W = min(max(int(c * 0.5), 2), len(rho) - 1)
    tau = 0.5
    for _ in range(max_iter):
        w = min(W, len(rho) - 1)
        if taper == "bartlett":
            weights = 1.0 - np.arange(1, w + 1) / (w + 1.0)
        else:
            weights = np.ones(w)
        tau = 0.5 + float(np.sum(rho[1:w + 1] * weights))
        tau = max(tau, 0.5)
        W_new = int(c * tau)
        W_new = min(max(W_new, 2), n // 2)
        if abs(W_new - W) <= 1:
            W = W_new
            break
        W = W_new
    return tau


def chi4_of(qbar):
    """V * Var(qbar) with a jackknife error inflated by the autocorrelation.

    The jackknife alone is the right variance for INDEPENDENT configurations.
    For a correlated series it underestimates by sqrt(2*tau_int), so that
    factor is applied explicitly. tau_int is measured on qbar itself, which is
    the series whose variance is being taken.
    """
    n = len(qbar)
    tau = tau_int(qbar)
    # chi4 is a VARIANCE, so the relevant autocorrelation is that of the squared
    # deviations, not of qbar itself. Inflating by tau(qbar) is the wrong series.
    dev2 = (qbar - qbar.mean()) ** 2
    tau_sq = tau_int(dev2)
    var = qbar.var(ddof=1)
    jk_var = np.array([np.delete(qbar, i).var(ddof=1) for i in range(n)])
    err_indep = np.sqrt((n - 1) / n * ((jk_var - jk_var.mean()) ** 2).sum())
    err = err_indep * np.sqrt(max(1.0, 2.0 * tau_sq))
    return var, err, tau, err_indep, tau_sq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("--scramble", action="store_true",
                    help="permute subvolume labels within each configuration (the null)")
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--tmax", type=int, default=None,
                    help="largest t to analyse. Default T//2: on a periodic lattice a "
                         "loop of extent t and one of T-t differ only by the temporal "
                         "Polyakov loop, so t > T/2 is not an independent point.")
    args = ap.parse_args()

    d = read_chi4(args.path)
    q, T, Nsub, Lsub = d["q"], d["T"], d["Nsub"], d["Lsub"]
    V = Nsub * Lsub ** 3

    # The null must destroy the correlation BETWEEN subvolumes, not their labels.
    # Permuting labels inside a configuration leaves qbar unchanged, so it tests
    # nothing. Instead, rebuild qbar by drawing Nsub subvolume values independently
    # from the pooled marginal: same distribution, no spatial coherence.
    if args.scramble:
        rng = np.random.default_rng(args.seed)
        pool = q.reshape(-1, T)
        q = np.empty_like(q)
        for i in range(q.shape[0]):
            idx = rng.integers(0, pool.shape[0], size=Nsub)
            q[i] = pool[idx]

    print("beta %.4f  L %d  T %d  Lsub %d  Nsub %d  nconf %d  V %d%s"
          % (d["beta"], d["L"], T, Lsub, Nsub, d["nconf"], V,
             "   [SCRAMBLED]" if args.scramble else ""))

    tmax = args.tmax if args.tmax is not None else T // 2
    tmax = min(tmax, T - 1)
    print("analysing t = 1..%d of T = %d (t=0 is degenerate by construction;"
          " t > T/2 is the mirror region)" % (tmax, T))

    qbar = q.mean(axis=1)                      # (nconf, T)
    rows = []
    for t in range(1, tmax + 1):
        var, err, tau, err_indep, tau_sq = chi4_of(qbar[:, t])
        t9 = tau_int(qbar[:, t], c=9.0)
        t12 = tau_int(qbar[:, t], c=12.0)
        rows.append((t, V * var, V * err, tau, t9, t12, V * err_indep, tau_sq))

    print("\n t    chi4(t)         err        err_indep   tau(qbar)  tau(qbar^2)")
    for t, c, e, tau, t9, t12, ei, tq in rows:
        print(" %3d  %11.4f  %10.4f  %11.4f  %9.2f  %10.2f" % (t, c, e, ei, tau, tq))
    # c=6, 9 and 12 are all defensible windows; c=3 is known to underestimate
    # and is deliberately not part of the stability test.
    spread = max(max(r[3], r[4], r[5]) / max(min(r[3], r[4], r[5]), 1e-9) - 1.0 for r in rows)
    print("window stability: worst spread across c=6,9,12 is %.1f%% of tau%s"
          % (100 * spread, "" if spread < 0.25 else "   <-- NOT CONVERGED, do not trust the errors"))

    ts = np.array([r[0] for r in rows])
    vals = np.array([r[1] for r in rows])
    errs = np.array([r[2] for r in rows])
    i_star = int(np.argmax(vals))
    t_star = int(ts[i_star])
    print("\npeak: chi4 = %.4f +/- %.4f at t = %d"
          % (vals[i_star], errs[i_star], t_star))
    if i_star == 0:
        print("note: the peak is at the first analysed t, so the true maximum may lie "
              "below it or the correlator is not decaying in the fitted range")

    # ---- S4(k,t) and xi_4, radially binned over all k directions ----------
    n_side = round(Nsub ** (1.0 / 3.0))
    if n_side ** 3 != Nsub:
        print("\nxi_4 skipped: Nsub = %d is not a cube" % Nsub)
        return
    qr = q[:, :, t_star].reshape(q.shape[0], n_side, n_side, n_side)
    dq = qr - qr.mean(axis=0)
    s4k = (np.abs(np.fft.fftn(dq, axes=(1, 2, 3))) ** 2).mean(axis=0) / Nsub

    # integer k-vectors and their squared length, in units of 2*pi/(n_side*Lsub)
    idx = np.indices((n_side, n_side, n_side)).reshape(3, -1).T
    idx[idx > n_side // 2] -= n_side
    k2 = (idx ** 2).sum(axis=1)
    vals = s4k.reshape(-1)
    ok = k2 > 0
    k2, vals = k2[ok], vals[ok]

    bins = np.unique(k2)[:4]          # smallest distinct |k|^2 shells
    xs, ys = [], []
    for b in bins:
        sel = k2 == b
        xs.append(b)
        ys.append(vals[sel].mean())
    if len(xs) < 3:
        print("\nxi_4 skipped: only %d k shells" % len(xs))
        return
    xs = np.array(xs, dtype=float)
    ys = 1.0 / np.array(ys)
    scale = (2 * np.pi / (n_side * Lsub)) ** 2
    slope, intercept = np.polyfit(xs, ys, 1)
    if slope <= 0:
        print("\nxi_4: no Lorentzian (slope <= 0). 1/S4 by shell = %s" % np.round(ys, 5))
        return
    xi = np.sqrt(slope / scale)
    pred = slope * xs + intercept
    chi2 = (((ys - pred) ** 2) / np.maximum(np.abs(pred), 1e-12)).sum()
    print("xi_4 = %.3f lattice units  (%d k shells, chi2/dof = %.2f)"
          % (xi, len(xs), chi2 / max(1, len(xs) - 2)))
    if xi > 0.5 * n_side * Lsub:
        print("WARNING: xi_4 exceeds half the box; you are measuring the box")


if __name__ == "__main__":
    main()
