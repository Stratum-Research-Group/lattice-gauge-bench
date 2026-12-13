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
        return 0.5, 0.0, 0, False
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
    converged = (W > 0 and W >= c * (0.5 + sum(rhos[:W])))
    if W == 0:
        W = len(rhos)
    tau_w = 0.5 + sum(rhos[:W])
    dtau = tau_w * math.sqrt(max(0.0, 4.0 * (W + 0.5 - tau_w) / n))
    return max(0.5, tau_w), dtau, W, converged


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("csv", type=Path)
    parser.add_argument("--beta", type=float, required=True)
    parser.add_argument("--replica", type=int, default=None)
    parser.add_argument("--out-dir", type=Path, default=Path("runs/validation"))
    args = parser.parse_args()

    all_rows_by_rep = {}
    with open(args.csv, "r") as f:
        for row in csv.DictReader(f):
            rep = int(row["replica"])
            all_rows_by_rep.setdefault(rep, []).append((float(row["beta"]), float(row["mean_plaq"])))

    # F6: select one contiguous single-chain replica at --beta for the whole recorded range
    contiguous_reps = [
        rep for rep, seq in sorted(all_rows_by_rep.items())
        if len(seq) >= 20 and all(abs(b - args.beta) < 1e-6 for b, _ in seq)
    ]
    if args.replica is not None:
        if args.replica not in contiguous_reps:
            raise SystemExit(f"Replica {args.replica} does not occupy beta={args.beta} contiguously")
        chosen_rep = args.replica
    elif contiguous_reps:
        chosen_rep = contiguous_reps[0]
    else:
        raise SystemExit(f"No single replica occupies beta={args.beta} for the whole recorded range (use single-beta chain)")

    chain_ps = [p for _, p in all_rows_by_rep[chosen_rep]]
    n = len(chain_ps)

    for sub in ("ensemble", "autocorr", "errors"):
        (args.out_dir / sub).mkdir(parents=True, exist_ok=True)

    # C1: Stationarity
    half = n // 2
    m1, e1, _, _ = jackknife_mean_err(chain_ps[:half], n_bins=20)
    m2, e2, _, _ = jackknife_mean_err(chain_ps[half:], n_bins=20)
    if e1 <= 0.0 and e2 <= 0.0:
        pull_c1 = float("inf")
        c1_pass = False
    else:
        pull_c1 = (m1 - m2) / math.sqrt(e1 ** 2 + e2 ** 2)
        m_all, e_all, nb_jk, b_jk = jackknife_mean_err(chain_ps, n_bins=20)
        win = max(1, n // 20)
        running = [sum(chain_ps[i:i + win]) / win for i in range(0, n - win + 1)]
        settle_idx = next((i for i in range(len(running)) if all(abs(r - m_all) <= e_all for r in running[i:])), len(running))
        c1_pass = abs(pull_c1) <= 2.0 and settle_idx <= int(0.6 * n)

    m_all, e_all, nb_jk, b_jk = jackknife_mean_err(chain_ps, n_bins=20)
    with open(args.out_dir / "ensemble/stationarity.txt", "w") as f:
        f.write(f"replica={chosen_rep} m1={m1:.8f} e1={e1:.8f}\nm2={m2:.8f} e2={e2:.8f}\npull={pull_c1:.4f}\n")
        f.write(f"N={n} PASS={c1_pass}\n")

    # C2: Two-start agreement (F5: no fallback, fail on zero SE, explicit group_a/group_b)
    even_ps = [p for r, seq in all_rows_by_rep.items() if r % 2 == 0 for b, p in seq if abs(b - args.beta) < 1e-6]
    odd_ps = [p for r, seq in all_rows_by_rep.items() if r % 2 == 1 for b, p in seq if abs(b - args.beta) < 1e-6]
    if not even_ps or not odd_ps:
        raise SystemExit(f"Empty parity group at beta={args.beta}: n_a={len(even_ps)}, n_b={len(odd_ps)}")
    ma, ea, _, _ = jackknife_mean_err(even_ps, n_bins=20)
    mb, eb, _, _ = jackknife_mean_err(odd_ps, n_bins=20)
    if ea <= 0.0 and eb <= 0.0:
        pull_c2 = float("inf")
        c2_pass = False
    else:
        pull_c2 = (ma - mb) / math.sqrt(ea ** 2 + eb ** 2)
        c2_pass = abs(pull_c2) <= 2.0
    with open(args.out_dir / "ensemble/two-start.txt", "w") as f:
        f.write(f"group_a_mean={ma:.8f} se_a={ea:.8f} n_a={len(even_ps)}\n")
        f.write(f"group_b_mean={mb:.8f} se_b={eb:.8f} n_b={len(odd_ps)}\n")
        f.write(f"pull={pull_c2:.4f} PASS={c2_pass}\n")
        if abs(pull_c2) > 10.0:
            f.write(f"status_note=phases not mixed within {n} sweeps\n")

    # C9: tau_int on single contiguous chain (F6)
    tau, dtau, W, converged = madras_sokal_tau(chain_ps, c=6.0)
    n_ind = n / (2.0 * tau)
    c9_pass = converged and (dtau / tau <= 0.3) and (n_ind >= 100.0)
    with open(args.out_dir / "autocorr/plaquette.txt", "w") as f:
        f.write(f"replica={chosen_rep} N={n} W={W} converged={converged} tau_int={tau:.4f} dtau={dtau:.4f} rel={dtau/tau:.4f} N_ind={n_ind:.2f} PASS={c9_pass}\n")

    # C11: Binning plateau
    with open(args.out_dir / "autocorr/binning.txt", "w") as f:
        f.write("B n_bins se\n")
        B = 1
        while B <= max(1, n // 20):
            nb = n // B
            bins = [sum(chain_ps[i * B:(i + 1) * B]) / B for i in range(nb)]
            mb_val = sum(bins) / nb
            se = math.sqrt(sum((x - mb_val) ** 2 for x in bins) / (nb * (nb - 1))) if nb > 1 else 0.0
            f.write(f"{B} {nb} {se:.8f}\n")
            B *= 2

    # C12: Jackknife
    naive_se = math.sqrt(sum((x - m_all) ** 2 for x in chain_ps) / (n * (n - 1)))
    with open(args.out_dir / "errors/jackknife.txt", "w") as f:
        f.write(f"n_bins={nb_jk} bin_size={b_jk} mean={m_all:.8f} jk_se={e_all:.8f} naive_se={naive_se:.8f}\n")

    print(f"C1_pass={c1_pass} C2_pass={c2_pass} C9_pass={c9_pass} tau_int={tau:.2f}+/-{dtau:.2f} N_ind={n_ind:.1f}")


if __name__ == "__main__":
    main()
