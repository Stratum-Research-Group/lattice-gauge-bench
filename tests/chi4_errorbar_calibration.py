#!/usr/bin/env python3
"""Known-tau calibration of the chi4 error bar in chi4_analysis.py (v5).

Question: does err = err_indep * sqrt(2*tau(qbar^2)) match the true scatter of
the variance estimator, and how does that depend on n (number of configs) and
on the true tau?

Method: AR(1) chains x_k = phi*x_{k-1} + eps have exactly known
tau_int = 0.5 + phi/(1-phi). For each (phi, n) draw M independent realisations,
take the sample variance of each (the statistic chi4_of estimates), and compare
the mean reported error against the standard deviation of that variance across
realisations. A calibrated estimator gives ratio 1.00.

The jackknife is evaluated in closed form (leave-one-out mean and variance from
running sums), which is algebraically identical to the np.delete loop in
chi4_analysis.py but fast enough to sweep n.

Kept so the numbers are repeatable. Run: python3 chi4_errorbar_calibration.py
"""
import importlib.util
from pathlib import Path
import numpy as np

_CHI4_PATH = Path(__file__).resolve().parent.parent / "analysis" / "chi4_analysis.py"
spec = importlib.util.spec_from_file_location("chi4", str(_CHI4_PATH))
chi4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(chi4)


def jk_var_of_var(x):
    """Leave-one-out sample variances, vectorised. Same as np.delete loop."""
    n = len(x)
    S, S2 = x.sum(), (x * x).sum()
    xi = x
    Si = S - xi
    S2i = S2 - xi * xi
    var_i = (S2i - Si * Si / (n - 1)) / (n - 2)
    return var_i


def ar1_batch(phi, n, m, rng):
    """m independent AR(1) chains of length n, unit stationary variance."""
    s = np.sqrt(1 - phi**2)
    e = rng.standard_normal((m, n))
    x = np.empty((m, n))
    x[:, 0] = e[:, 0]
    for k in range(1, n):
        x[:, k] = phi * x[:, k-1] + s * e[:, k]
    return x


def calibrate(tau_target, n, m=300, seed=4242):
    phi = max(0.0, (tau_target - 0.5) / (tau_target + 0.5))
    rng = np.random.default_rng(seed)
    X = ar1_batch(phi, n, m, rng)
    vars_, e_v5, e_ind, e_tq, taus = [], [], [], [], []
    for x in X:
        nn = len(x)
        var = x.var(ddof=1)
        jk = jk_var_of_var(x)
        e_i = np.sqrt((nn - 1) / nn * ((jk - jk.mean())**2).sum())
        tau_sq = chi4.tau_int((x - x.mean())**2)
        tau_q = chi4.tau_int(x)
        vars_.append(var)
        e_ind.append(e_i)
        e_v5.append(e_i * np.sqrt(max(1.0, 2.0 * tau_sq)))
        e_tq.append(e_i * np.sqrt(max(1.0, 2.0 * tau_q)))
        taus.append(tau_q)
    ts = np.std(vars_, ddof=1)
    return dict(tau=tau_target, n=n, phi=phi, true_scatter=ts,
                ratio_v5=np.mean(e_v5)/ts, ratio_indep=np.mean(e_ind)/ts,
                ratio_tq=np.mean(e_tq)/ts,
                tau_meas=np.mean(taus), tau_meas_med=np.median(taus))


if __name__ == "__main__":
    # sanity: closed-form jackknife == the loop version in chi4_analysis.py
    rng = np.random.default_rng(1)
    x = rng.standard_normal(37)
    loop = np.array([np.delete(x, i).var(ddof=1) for i in range(len(x))])
    assert np.allclose(loop, jk_var_of_var(x)), "jackknife closed form mismatch"
    print("jackknife closed form matches the loop version\n")

    print(" tau_true    n    phi    tau_meas(mean/median)   true_scatter   ratio_v5  ratio_indep  ratio_tau(qbar)")
    print(" (n = 16000 is the production run length; tau = 100 is the top of the range quoted in CHI4_PREREGISTRATION.md)")
    for tau_target in (1.5, 9.5, 32.8, 100.0):
        for n in (300, 1000, 3000, 10000, 16000):
            r = calibrate(tau_target, n)
            print(" %8.2f %5d  %.4f   %7.2f / %7.2f      %10.5f   %8.2f  %11.2f  %14.2f"
                  % (r["tau"], r["n"], r["phi"], r["tau_meas"], r["tau_meas_med"],
                     r["true_scatter"], r["ratio_v5"], r["ratio_indep"], r["ratio_tq"]))
        print()
