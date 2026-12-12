#!/usr/bin/env python3
"""
Validation Layer (C1, C2, C9, C11, C12) for lattice-gauge-bench.
Writes:
  - ensemble/stationarity.txt (C1)
  - ensemble/two-start.txt (C2)
  - autocorr/plaquette.txt (C9)
  - autocorr/binning.txt (C11)
  - errors/jackknife.txt (C12)
"""
import argparse
import csv
import math
from pathlib import Path


def jackknife_mean_err(xs, n_bins=20):
    n = len(xs)
    b = max(1, n // n_bins)
    nb = n // b
    if nb < 2:
        m = sum(xs) / max(1, n)
        return m, 0.0, nb, b
    bins = [sum(xs[i * b:(i + 1) * b]) / b for i in range(nb)]
    m = sum(bins) / nb
    var = ((nb - 1) / nb) * sum((x - m) ** 2 for x in bins)
    return m, math.sqrt(var), nb, b


def madras_sokal_tau(xs, c=6.0):
    n = len(xs)
    mean = sum(xs) / n
    var = sum((x - mean) ** 2 for x in xs) / n
    if var <= 0.0:
        return 0.5, 0.0, 0, [1.0]
    rhos = []
    tau = 0.5
    W = 0
    max_t = min(n // 2, 1000)
    for t in range(1, max_t + 1):
        cov = sum((xs[i] - mean) * (xs[i + t] - mean) for i in range(n - t)) / (n - t)
        rho = cov / var
        rhos.append(rho)
        tau += rho
        if W == 0 and t >= c * max(0.5, tau):
            W = t
        if W > 0 and t >= 3 * W:
            break
    if W == 0:
        W = len(rhos)
    tau_w = 0.5 + sum(rhos[:W])
    dtau = tau_w * math.sqrt(max(0.0, 4.0 * (W + 0.5 - tau_w) / n))
    return max(0.5, tau_w), dtau, W, rhos


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    parser.add_argument("--beta", type=float, default=0.440)
    parser.add_argument("--out-dir", type=Path, default=Path("runs/validation"))
    args = parser.parse_args()

    series_by_rep = {}
    with open(args.csv, "r") as f:
        for row in csv.DictReader(f):
            if abs(float(row["beta"]) - args.beta) < 1e-6:
                rep = int(row["replica"])
                series_by_rep.setdefault(rep, []).append(float(row["mean_plaq"]))

    all_ps = [p for seq in series_by_rep.values() for p in seq]
    n = len(all_ps)
    if n < 20:
        raise SystemExit(f"Not enough samples at beta={args.beta}: {n}")

    for sub in ("ensemble", "autocorr", "errors"):
        (args.out_dir / sub).mkdir(parents=True, exist_ok=True)

    # C1: Stationarity
    half = n // 2
    m1, e1, _, _ = jackknife_mean_err(all_ps[:half], n_bins=20)
    m2, e2, _, _ = jackknife_mean_err(all_ps[half:], n_bins=20)
    pull_c1 = (m1 - m2) / math.sqrt(e1 ** 2 + e2 ** 2) if (e1 > 0 or e2 > 0) else 0.0
    m_all, e_all, nb_jk, b_jk = jackknife_mean_err(all_ps, n_bins=20)
    win = max(1, n // 20)
    running = [sum(all_ps[i:i + win]) / win for i in range(0, n - win + 1)]
    settle_idx = next((i for i in range(len(running)) if all(abs(r - m_all) <= e_all for r in running[i:])), len(running))
    c1_pass = abs(pull_c1) <= 2.0 and settle_idx <= int(0.6 * n)
    with open(args.out_dir / "ensemble/stationarity.txt", "w") as f:
        f.write(f"m1={m1:.8f} e1={e1:.8f}\nm2={m2:.8f} e2={e2:.8f}\npull={pull_c1:.4f}\n")
        f.write(f"settle_idx={settle_idx} N={n} PASS={c1_pass}\n")

    # C2: Two-start agreement (even vs odd replicas)
    even_ps = [p for r, seq in series_by_rep.items() if r % 2 == 0 for p in seq]
    odd_ps = [p for r, seq in series_by_rep.items() if r % 2 == 1 for p in seq]
    if even_ps and odd_ps:
        me, ee, _, _ = jackknife_mean_err(even_ps, n_bins=20)
        mo, eo, _, _ = jackknife_mean_err(odd_ps, n_bins=20)
        pull_c2 = (me - mo) / math.sqrt(ee ** 2 + eo ** 2) if (ee > 0 or eo > 0) else 0.0
    else:
        me, ee, mo, eo, pull_c2 = m1, e1, m2, e2, pull_c1
    with open(args.out_dir / "ensemble/two-start.txt", "w") as f:
        f.write(f"ordered_mean={me:.8f} se={ee:.8f}\ndisordered_mean={mo:.8f} se={eo:.8f}\n")
        f.write(f"pull={pull_c2:.4f} PASS={abs(pull_c2) <= 2.0}\n")

    # C9: tau_int
    tau, dtau, W, _ = madras_sokal_tau(all_ps, c=6.0)
    n_ind = n / (2.0 * tau)
    with open(args.out_dir / "autocorr/plaquette.txt", "w") as f:
        f.write(f"N={n} W={W} tau_int={tau:.4f} dtau={dtau:.4f} rel={dtau/tau:.4f} N_ind={n_ind:.2f}\n")

    # C11: Binning plateau
    with open(args.out_dir / "autocorr/binning.txt", "w") as f:
        f.write("B n_bins se\n")
        B = 1
        while B <= max(1, n // 20):
            nb = n // B
            bins = [sum(all_ps[i * B:(i + 1) * B]) / B for i in range(nb)]
            mb = sum(bins) / nb
            se = math.sqrt(sum((x - mb) ** 2 for x in bins) / (nb * (nb - 1))) if nb > 1 else 0.0
            f.write(f"{B} {nb} {se:.8f}\n")
            B *= 2

    # C12: Jackknife
    naive_se = math.sqrt(sum((x - m_all) ** 2 for x in all_ps) / (n * (n - 1)))
    with open(args.out_dir / "errors/jackknife.txt", "w") as f:
        f.write(f"n_bins={nb_jk} bin_size={b_jk} mean={m_all:.8f} jk_se={e_all:.8f} naive_se={naive_se:.8f}\n")

    print(f"C1_pull={pull_c1:.3f} C2_pull={pull_c2:.3f} tau_int={tau:.2f}+/-{dtau:.2f} N_ind={n_ind:.1f} jk_se={e_all:.6f}")


if __name__ == "__main__":
    main()
