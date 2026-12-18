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


def tau_int(x):
    """Madras-Sokal, on a scalar time series."""
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    if n < 4:
        return 0.5
    x = x - x.mean()
    var = (x * x).mean()
    if var == 0:
        return 0.5
    tau = 0.5
    for w in range(1, n // 2):
        c = (x[:-w] * x[w:]).mean() / var
        if c <= 0:
            break
        tau += c
    return tau


def jackknife_err(vals, tau):
    """Error on the mean of vals, inflated by the integrated autocorrelation."""
    vals = np.asarray(vals, dtype=np.float64)
    n = len(vals)
    if n < 2:
        return float("nan")
    naive = vals.std(ddof=1) / np.sqrt(n)
    return naive * np.sqrt(max(1.0, 2.0 * tau))


def chi4_of(qbar):
    """V * Var(qbar) with a jackknife error, plus the tau_int used."""
    n = len(qbar)
    tau = tau_int(qbar)
    var = qbar.var(ddof=1)
    # jackknife over configurations
    tot = qbar.sum()
    jk = np.array([(tot - qbar[i]) / (n - 1) for i in range(n)])
    jk_var = np.array([(np.delete(qbar, i)).var(ddof=1) for i in range(n)])
    err = np.sqrt((n - 1) / n * ((jk_var - jk_var.mean()) ** 2).sum())
    return var, err, tau


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("--scramble", action="store_true",
                    help="permute subvolume labels within each configuration (the null)")
    ap.add_argument("--seed", type=int, default=12345)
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

    qbar = q.mean(axis=1)                      # (nconf, T)
    rows = []
    for t in range(T):
        var, err, tau = chi4_of(qbar[:, t])
        rows.append((t, V * var, V * err, tau))

    print("\n t    chi4(t)          err        tau_int(qbar)")
    for t, c, e, tau in rows:
        print(" %3d  %12.4f  %10.4f  %8.2f" % (t, c, e, tau))

    arr = np.array([[r[1] for r in rows], [r[2] for r in rows]])
    t_star = int(np.argmax(arr[0]))
    print("\npeak: chi4 = %.4f +/- %.4f at t = %d"
          % (arr[0, t_star], arr[1, t_star], t_star))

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
