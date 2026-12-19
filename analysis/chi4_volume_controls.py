#!/usr/bin/env python3
"""chi-4 volume and subvolume controls for lattice-gauge-bench. numpy only.

Reads two or more CH41 files written by build/su2_chi4_run (the format is fixed in
src/su2/su2_chi4_run.c) and answers from the output, not by argument:

  0. does any file beat its own scrambled floor (centred z, 3 sigma)?
  1. at fixed L_sub, does chi-4 grow with V, and how does that compare with the
     exponent the scrambled null gives on the same files?
  2. at fixed N_sub, does chi-4 move with L_sub?
  3. does the block-to-block spread scale away with block count (1/sqrt(B))?

Why the null exponent matters. chi-4 = V Var(qbar) = sum_r C(r), so for a
correlation volume that fits in the box it SATURATES: flat in V. Growing like V
means every subvolume moves together, which is either a correlation length at
least as large as the box or a global mode, and either way the number is a lower
bound, not a length. The scrambled null has no spatial correlation at all, so its
own exponent is the reference: data and null flat together is the negative result.

Usage:
  python3 chi4_volume_controls.py FILES... [--null-seeds 50] [--blocks 2,4,8] [--csv out.csv]
  python3 chi4_volume_controls.py --self-test
"""
import argparse
import struct
import sys

import numpy as np

MAGIC = 0x43483431
FIELDS = ("path", "beta", "L", "T", "Lsub", "Nsub", "nconf", "V", "chi4_peak",
          "t_peak", "err_peak", "z_centred", "null_peak", "data_over_null",
          "chi4_peak_per_V")


def read_chi4(path):
    with open(path, "rb") as f:
        head = f.read(40)
        if len(head) < 40:
            sys.exit("%s: header truncated" % path)
        magic, version = struct.unpack_from("<2i", head, 0)
        if magic != MAGIC:
            sys.exit("%s: bad magic %#x" % (path, magic))
        if version == 1:                       # no R field: thin loop
            magic, version, Nc, L, T, Lsub, Nsub, nconf, beta = struct.unpack("<8id", head)
            R = 1
        elif version == 2:                     # R appended before beta
            extra = f.read(4)
            if len(extra) < 4:
                sys.exit("%s: header truncated" % path)
            magic, version, Nc, L, T, Lsub, Nsub, nconf, R, beta = struct.unpack("<9id", head + extra)
        else:
            sys.exit("%s: unsupported version %d" % (path, version))
        rec = 4 + 4 * Nsub * T
        body = f.read(rec * nconf)
    if len(body) < rec * nconf:
        sys.exit("%s: body truncated, %d of %d records" % (path, len(body) // rec, nconf))
    q = np.empty((nconf, Nsub, T), dtype=np.float32)
    off = 0
    for i in range(nconf):
        off += 4                                     # int32 traj
        q[i] = np.frombuffer(body, dtype="<f4", count=Nsub * T, offset=off).reshape(Nsub, T)
        off += 4 * Nsub * T
    return dict(path=path, q=q, L=L, T=T, Lsub=Lsub, Nsub=Nsub, nconf=nconf, beta=beta, R=R)


def tau_int(x, c=6.0):
    """Madras-Sokal, self-consistent window, same rule as analysis/chi4_analysis.py."""
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    if n < 8:
        return 0.5
    x = x - x.mean()
    if (x * x).mean() == 0:
        return 0.5
    f = np.fft.rfft(x, n=2 * n)
    ac = np.fft.irfft(f * np.conjugate(f))[:n]
    rho = (ac / ac[0])[: n // 2 + 1]
    W = min(max(int(c * 0.5), 2), len(rho) - 1)
    tau = 0.5
    for _ in range(100):
        w = min(W, len(rho) - 1)
        tau = max(0.5, 0.5 + float(np.sum(rho[1:w + 1])))
        W_new = min(max(int(c * tau), 2), n // 2)
        if abs(W_new - W) <= 1:
            break
        W = W_new
    return tau


def chi4_curve(qbar, V, tmax):
    return np.array([V * qbar[:, t].var(ddof=1) for t in range(1, tmax + 1)])


def jackknife_err(x, V):
    n = len(x)
    jk = np.array([np.delete(x, i).var(ddof=1) for i in range(n)])
    return V * np.sqrt((n - 1) / n * ((jk - jk.mean()) ** 2).sum())


def scramble_qbar(q, T, Nsub, seed):
    """Null: rebuild qbar from Nsub independent draws of the pooled marginal of the
    SAME configurations. Kills the coherence between subvolumes, keeps the marginal,
    so the null carries the same estimator spread and no spatial structure."""
    pool = q.reshape(-1, T)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, pool.shape[0], size=(q.shape[0], Nsub))
    return pool[idx].mean(axis=1)


def null_curves(d, tmax, k):
    q, T, Nsub = d["q"], d["T"], d["Nsub"]
    V = Nsub * d["Lsub"] ** 3
    null = np.empty((k, tmax))
    for i in range(k):
        null[i] = chi4_curve(scramble_qbar(q, T, Nsub, i + 1), V, tmax)
    nm = null.mean(axis=0)
    m = (null - nm[None, :]).max(axis=1)
    return nm, m


def block_spread(qbar, V, t_peak, blocks):
    """chi-4 on each of B contiguous blocks. For independent configurations the SD
    across blocks is ~ chi4*sqrt(2B/n), so SD/sqrt(B) is flat in B."""
    n = len(qbar)
    out = {}
    for B in blocks:
        if B < 2 or n // B < 50:
            continue
        vals = [V * qbar[i * (n // B):(i + 1) * (n // B), t_peak].var(ddof=1)
                for i in range(B)]
        out[B] = (float(np.std(vals, ddof=1)), float(np.mean(vals)))
    return out


def analyse_file(path, null_seeds, blocks):
    d = read_chi4(path)
    T, Nsub, Lsub = d["T"], d["Nsub"], d["Lsub"]
    V = Nsub * Lsub ** 3
    tmax = T // 2
    qbar = d["q"].mean(axis=1)
    curve = chi4_curve(qbar, V, tmax)
    i_star = int(np.argmax(curve))
    t_star = i_star + 1
    x = qbar[:, t_star]
    err = jackknife_err(x, V) * np.sqrt(max(1.0, 2.0 * tau_int((x - x.mean()) ** 2)))
    nm, m = null_curves(d, tmax, null_seeds)
    D = float((curve - nm).max())
    sigma = float(m.std(ddof=1))
    z = (D - float(m.mean())) / sigma if sigma > 0 else float("nan")
    row = dict(path=path, beta=d["beta"], L=d["L"], T=T, Lsub=Lsub, Nsub=Nsub,
               nconf=d["nconf"], V=V, chi4_peak=float(curve[i_star]), t_peak=t_star,
               err_peak=float(err), z_centred=float(z),
               null_peak=float(nm.max()),
               data_over_null=float(curve[i_star] / nm.max()) if nm.max() > 0 else float("inf"),
               chi4_peak_per_V=float(curve[i_star] / V))
    return row, block_spread(qbar, V, t_star, blocks), curve, nm


def loglog(xs, ys, es=None):
    """Exponent p in y ~ x^p.

    Weighted by the per-point relative error when it is supplied, so two files still
    give a slope with a real error bar. Without it, the residual scatter is used and
    two points give no error."""
    xs = np.asarray(xs, float); ys = np.asarray(ys, float)
    ok = (xs > 0) & (ys > 0)
    xs, ys = xs[ok], ys[ok]
    if len(xs) < 2 or len(np.unique(xs)) < 2:
        return None
    A = np.vstack([np.ones_like(xs), np.log(xs)]).T
    if es is not None:
        es = np.asarray(es, float)[ok]
        rel = np.where(es > 0, es / ys, np.nan)
        if np.all(np.isfinite(rel)) and np.all(rel > 0):
            w = 1.0 / rel ** 2
            cov = np.linalg.inv(A.T @ (w[:, None] * A))
            coef = cov @ (A.T @ (w * np.log(ys)))
            return float(coef[1]), float(np.sqrt(cov[1, 1]))
    coef, *_ = np.linalg.lstsq(A, np.log(ys), rcond=None)
    if len(xs) > 2:
        resid = np.log(ys) - A @ coef
        s2 = float(resid @ resid) / (len(xs) - 2)
        cov = s2 * np.linalg.inv(A.T @ A)
        return float(coef[1]), float(np.sqrt(cov[1, 1]))
    return float(coef[1]), float("nan")


def report(rows, spreads, curves):
    print("\n=== per file ===")
    print("%-30s %6s %4s %5s %5s %7s %7s %10s %3s %8s %6s %9s %9s %6s"
          % ("file", "beta", "L", "Lsub", "Nsub", "V", "nconf", "chi4_peak", "t*",
             "err", "z_c", "null_peak", "data/null", "chi4/V"))
    for r in rows:
        print("%-30s %6.4f %4d %5d %5d %7d %7d %10.4f %3d %8.4f %6.2f %9.4f %9.3f %6.4f"
              % (r["path"].split("/")[-1], r["beta"], r["L"], r["Lsub"], r["Nsub"],
                 r["V"], r["nconf"], r["chi4_peak"], r["t_peak"], r["err_peak"],
                 r["z_centred"], r["null_peak"], r["data_over_null"],
                 r["chi4_peak_per_V"]))

    live = [r for r in rows if r["z_centred"] == r["z_centred"] and r["z_centred"] >= 3.0]
    dead = [r for r in rows if r not in live]
    print("\n=== control 0: excess over the scrambled floor (3 sigma, centred) ===")
    for r in rows:
        print("  %-30s z = %6.2f  %s" % (r["path"].split("/")[-1], r["z_centred"],
                                         "PASS" if r in live else "no excess"))
    if dead:
        print("  files with no excess: %s" % [r["path"].split("/")[-1] for r in dead])

    print("\n=== control 1: fixed L_sub, chi-4 against V ===")
    print("  flat (p ~ 0) = the correlation volume fits in the box.")
    print("  p ~ 1      = every subvolume moves together: xi >= L, lower bound only.")
    verdicts = {}
    for Lsub in sorted({r["Lsub"] for r in rows}):
        grp = sorted([r for r in rows if r["Lsub"] == Lsub], key=lambda r: r["V"])
        if len(grp) < 2:
            print("  L_sub = %d: one file (V = %d). No fit; add a second L."
                  % (Lsub, grp[0]["V"]))
            continue
        fd = loglog([r["V"] for r in grp], [r["chi4_peak"] for r in grp],
                    [r["err_peak"] for r in grp])
        fn = loglog([r["V"] for r in grp], [r["null_peak"] for r in grp])
        print("  L_sub = %d  V = %s  chi4_peak = %s"
              % (Lsub, [r["V"] for r in grp], np.round([r["chi4_peak"] for r in grp], 4).tolist()))
        if fd:
            print("    data exponent p = %.2f +/- %.2f   null exponent q = %.2f +/- %.2f"
                  % (fd[0], fd[1], fn[0] if fn else float("nan"), fn[1] if fn else float("nan")))
            verdicts[Lsub] = fd
        else:
            print("    not enough distinct V for an exponent")

    print("\n=== control 2: fixed N_sub, chi-4 against L_sub ===")
    any2 = False
    for Nsub in sorted({r["Nsub"] for r in rows}):
        grp = sorted([r for r in rows if r["Nsub"] == Nsub], key=lambda r: r["Lsub"])
        if len({r["Lsub"] for r in grp}) < 2:
            continue
        any2 = True
        f = loglog([r["Lsub"] for r in grp], [r["chi4_peak"] for r in grp],
                   [r["err_peak"] for r in grp])
        print("  N_sub = %d  L_sub = %s  chi4_peak = %s  p(L_sub) = %s"
              % (Nsub, [r["Lsub"] for r in grp],
                 np.round([r["chi4_peak"] for r in grp], 4).tolist(),
                 "%.2f +/- %.2f" % f if f else "n/a"))
    if not any2:
        print("  no two files share N_sub with different L_sub: not answered by these files")
    print("  flat in L_sub = the subvolume is larger than the correlation volume (resolved).")
    print("  p ~ 3 in L_sub = the whole subvolume moves together (xi > L_sub).")

    print("\n=== control 3: block-to-block spread ===")
    print("  R = SD across B blocks divided by chi4*sqrt(2B/n): 1 for independent")
    print("  configurations, above 1 when the blocks really differ.")
    for r, sp in zip(rows, spreads):
        if not sp:
            print("  %-30s too short to split" % r["path"].split("/")[-1]); continue
        Bs = sorted(sp)
        n = r["nconf"]
        R = [sp[B][0] / max(sp[B][1] * np.sqrt(2.0 * B / n), 1e-12) for B in Bs]
        print("  %-30s B = %s  SD/mean = %s  R = SD/(chi4*sqrt(2B/n)) = %s"
              % (r["path"].split("/")[-1], Bs,
                 np.round([sp[B][0] / max(sp[B][1], 1e-12) for B in Bs], 3).tolist(),
                 np.round(R, 2).tolist()))
        print("      R ~ 1 is pure estimator noise; R >> 1 means the blocks differ by"
              " more than noise (largest B is the one to read)")

    print("\n=== verdict ===")
    if dead:
        r = min(dead, key=lambda r: r["z_centred"])
        print("NEGATIVE, stated as a number: %s has chi-4 peak %.3f against a scrambled"
              % (r["path"].split("/")[-1], r["chi4_peak"]))
        print("floor of %.3f, centred z = %.2f, below the 3 sigma gate. No correlation"
              % (r["null_peak"], r["z_centred"]))
        print("volume in that file; quote the z and do not fit a lifetime.")
        return
    ps = [v for v in verdicts.values() if v]
    if not ps:
        print("No V fit possible: every live file has the same V. Add an L.")
        return
    p, sp = ps[0]
    if p + 2 * sp < 0.35:
        print("chi-4 saturates in V (p = %.2f +/- %.2f): the correlation volume fits in" % (p, sp))
        print("the box. That is the physical case. Quote chi-4 in lattice units; divide")
        print("by Var(q(x)) from an L_sub = 1 run to get V_c.")
    elif p - 2 * sp > 0.6:
        print("chi-4 grows like V^%.2f +/- %.2f: every subvolume moves together, so the" % (p, sp))
        print("correlation length is at least the box and the number is a LOWER BOUND.")
        print("Control 2 then says whether the subvolume size resolves it; if it also")
        print("moves with L_sub, no length can be quoted from this box.")
    else:
        print("exponent p = %.2f +/- %.2f sits between flat and linear: report it and" % (p, sp))
        print("extend the V range before calling it either.")


def self_test():
    """Three synthetic cases with known answers."""
    rng = np.random.default_rng(11)

    def write(path, L, T, Lsub, nconf, kind):
        ns = L // Lsub
        Nsub = ns ** 3
        with open(path, "wb") as f:
            f.write(struct.pack("<8id", MAGIC, 1, 2, L, T, Lsub, Nsub, nconf, 2.509))
            for c in range(nconf):
                if kind == "global":          # every subvolume shares one mode
                    q = np.repeat(rng.normal(0, 0.4, size=(1, T)), Nsub, axis=0)
                    q = q + rng.normal(0, 0.05, size=(Nsub, T))
                elif kind == "contained":     # spatially correlated over one cell
                    b = rng.normal(0, 1.0, size=(ns, ns, ns, T))
                    sm = b.copy()
                    for ax in (0, 1, 2):
                        sm = 0.5 * sm + 0.25 * np.roll(b, 1, axis=ax) + 0.25 * np.roll(b, -1, axis=ax)
                    q = sm.reshape(Nsub, T) * 0.12
                else:                          # independent subvolumes
                    q = rng.normal(0, 0.4, size=(Nsub, T))
                f.write(struct.pack("<i", c))
                f.write(np.asarray(q, dtype="<f4").tobytes())

    cases = [("/tmp/stc_a.bin", 10, 8, 5, "contained", "flat"),
             ("/tmp/stc_b.bin", 20, 8, 5, "contained", "flat"),
             ("/tmp/stc_c.bin", 20, 8, 5, "independent", "none")]
    ok = True
    for path, L, T, Lsub, kind, want in cases:
        write(path, L, T, Lsub, 600, kind)
    rows, spreads, curves = [], [], []
    for path, *_ , want in cases:
        r, sp, cv, nm = analyse_file(path, 12, (2, 4))
        rows.append(r); spreads.append(sp); curves.append((cv, nm))
        if want == "none" and r["z_centred"] >= 3:
            print("FAIL: independent case gave z = %.2f" % r["z_centred"]); ok = False
        if want == "flat" and r["z_centred"] < 3:
            print("FAIL: contained case gave z = %.2f" % r["z_centred"]); ok = False
    f = loglog([r["V"] for r in rows[:2]], [r["chi4_peak"] for r in rows[:2]],
               [r["err_peak"] for r in rows[:2]])
    if not f or f[1] != f[1]:
        print("FAIL: contained pair gave no exponent error"); ok = False
    if not f or f[0] > 0.6:
        print("FAIL: contained pair gave exponent %s" % (f,)); ok = False
    write("/tmp/stc_d.bin", 20, 8, 5, 600, "global")
    write("/tmp/stc_e.bin", 10, 8, 5, 600, "global")
    g1 = analyse_file("/tmp/stc_d.bin", 12, (2,))[0]
    g2 = analyse_file("/tmp/stc_e.bin", 12, (2,))[0]
    fg = loglog([g2["V"], g1["V"]], [g2["chi4_peak"], g1["chi4_peak"]])
    if not fg or fg[0] < 0.6:
        print("FAIL: global-mode pair gave exponent %s" % (fg,)); ok = False
    print("self-test %s" % ("passed" if ok else "FAILED"))
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="*")
    ap.add_argument("--null-seeds", type=int, default=50)
    ap.add_argument("--blocks", default="2,4,8")
    ap.add_argument("--csv", default=None)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        sys.exit(self_test())
    if len(a.files) < 2:
        sys.exit("need at least two CH41 files")
    blocks = tuple(int(x) for x in a.blocks.split(",") if x.strip())
    rows, spreads, curves = [], [], []
    for p in a.files:
        r, sp, cv, nm = analyse_file(p, a.null_seeds, blocks)
        rows.append(r); spreads.append(sp); curves.append((cv, nm))
        print("%s: beta %.4f L %d T %d Lsub %d Nsub %d nconf %d"
              % (p, r["beta"], r["L"], r["T"], r["Lsub"], r["Nsub"], r["nconf"]))
    report(rows, spreads, curves)
    if a.csv:
        with open(a.csv, "w") as f:
            f.write(",".join(FIELDS) + "\n")
            for r in rows:
                f.write(",".join(str(r[k]) for k in FIELDS) + "\n")
        print("\nwrote %s" % a.csv)


if __name__ == "__main__":
    main()
