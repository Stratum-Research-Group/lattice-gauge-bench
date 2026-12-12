#!/usr/bin/env python3
"""
Phase 2b Analysis (Steps C & D):
- Log-space equal-weight solve for beta_c (60-step bisection)
- dP and chi/V at beta_c
- Barrier continuity (width 512 in Q) and peak weight (>= 5%)
- Single-chain tau_int (F6) and 200-resample block bootstrap
- Chain-to-chain spread and gate02 v2 VOID/PASS evaluation
"""
import argparse
import csv
import json
import math
import random
from collections import defaultdict
from pathlib import Path


def logsumexp(vals):
    if not vals:
        return float("-inf")
    m = max(vals)
    if m == float("-inf"):
        return float("-inf")
    return m + math.log(sum(math.exp(v - m) for v in vals))


def single_chain_tau_int(xs, c=6.0):
    n = len(xs)
    mean = sum(xs) / n
    var = sum((x - mean) ** 2 for x in xs) / n
    if var <= 0.0:
        return 0.5
    tau = 0.5
    for t in range(1, min(n // 2, 1000) + 1):
        cov = sum((xs[i] - mean) * (xs[i + t] - mean) for i in range(n - t)) / (n - t)
        tau += cov / var
        if t >= c * max(0.5, tau):
            break
    return max(0.5, tau)


def solve_equal_weight(Qs, Vb_map, H_counts, beta_pass, six_V):
    # Find Q_sep: minimum of ln w(Q) = ln H(Q) - Vb(Q) between peaks
    q_mid_guess = 0.70 * six_V
    ln_w_pass = [(q, math.log(H_counts[q]) - Vb_map[q]) for q in Qs if H_counts.get(q, 0) > 0]
    valley = [pair for pair in ln_w_pass if 0.55 * six_V <= pair[0] <= 0.85 * six_V]
    q_sep = min(valley, key=lambda x: x[1])[0] if valley else q_mid_guess

    def delta_ln_w(beta):
        ord_vals = [math.log(H_counts[q]) - Vb_map[q] + (beta - beta_pass) * q
                    for q in Qs if q > q_sep and H_counts.get(q, 0) > 0]
        dis_vals = [math.log(H_counts[q]) - Vb_map[q] + (beta - beta_pass) * q
                    for q in Qs if q < q_sep and H_counts.get(q, 0) > 0]
        return logsumexp(ord_vals) - logsumexp(dis_vals)

    lo, hi = beta_pass - 0.02, beta_pass + 0.02
    f_lo, f_hi = delta_ln_w(lo), delta_ln_w(hi)
    if f_lo * f_hi > 0:
        return None, q_sep, 0.0, 0.0, 0.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        f_mid = delta_ln_w(mid)
        if f_mid == 0.0:
            lo = hi = mid
            break
        if f_lo * f_mid <= 0:
            hi = mid
            f_hi = f_mid
        else:
            lo = mid
            f_lo = f_mid
    beta_c = 0.5 * (lo + hi)

    # Observables at beta_c
    all_lw = [(q, math.log(H_counts[q]) - Vb_map[q] + (beta_c - beta_pass) * q)
              for q in Qs if H_counts.get(q, 0) > 0]
    lw_tot = logsumexp([lw for _, lw in all_lw])
    w_ord = sum(math.exp(lw - lw_tot) for q, lw in all_lw if q > q_sep)
    w_dis = sum(math.exp(lw - lw_tot) for q, lw in all_lw if q < q_sep)
    q_ord = sum(q * math.exp(lw - lw_tot) for q, lw in all_lw if q > q_sep) / max(1e-300, w_ord)
    q_dis = sum(q * math.exp(lw - lw_tot) for q, lw in all_lw if q < q_sep) / max(1e-300, w_dis)
    dp = (q_ord - q_dis) / six_V

    p_mean = sum((q / six_V) * math.exp(lw - lw_tot) for q, lw in all_lw)
    p2_mean = sum(((q / six_V) ** 2) * math.exp(lw - lw_tot) for q, lw in all_lw)
    chi_over_v = 6.0 * max(0.0, p2_mean - p_mean ** 2)
    return beta_c, q_sep, min(w_ord, w_dis), dp, chi_over_v


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--L", type=int, required=True)
    parser.add_argument("--beta-pass", type=float, default=0.4407)
    parser.add_argument("--prefix", type=str, required=True)
    parser.add_argument("--gates", type=Path, default=Path("configs/gates.json"))
    args = parser.parse_args()

    gates = json.loads(args.gates.read_text())["gate02"]
    V = args.L ** 4
    six_V = 6.0 * V

    Vb_map = {}
    H_pooled = {}
    H_walkers = [defaultdict(int) for _ in range(8)]
    with open(f"{args.prefix}_H.csv", "r") as f:
        for row in csv.DictReader(f):
            q = int(row["Q"])
            Vb_map[q] = float(row["Vb"])
            H_pooled[q] = int(row["H_pooled"])
            for w in range(8):
                H_walkers[w][q] = int(row[f"H{w}"])

    Qs = sorted(H_pooled.keys())
    beta_c, q_sep, min_pw, dp, chi_over_v = solve_equal_weight(Qs, Vb_map, H_pooled, args.beta_pass, six_V)

    # Barrier continuity: rebin to width 512 in Q between peak centers
    q_dis_c = 0.50 * six_V
    q_ord_c = 0.91 * six_V
    coarse = defaultdict(int)
    for q, c in H_pooled.items():
        if q_dis_c <= q <= q_ord_c:
            coarse[q // 512] += c
    b_lo, b_hi = int(q_dis_c // 512), int(q_ord_c // 512)
    n_coarse = max(1, b_hi - b_lo + 1)
    max_run_empty = 0
    cur_empty = 0
    for b in range(b_lo, b_hi + 1):
        if coarse[b] == 0:
            cur_empty += 1
            if cur_empty > max_run_empty:
                max_run_empty = cur_empty
        else:
            cur_empty = 0
    gap_frac = max_run_empty / n_coarse

    # Chain-to-chain spread & block bootstrap
    Q_by_walker = defaultdict(list)
    with open(f"{args.prefix}_Q.csv", "r") as f:
        for row in csv.DictReader(f):
            Q_by_walker[int(row["walker"])].append(int(row["Q"]))

    taus = [single_chain_tau_int(Q_by_walker[w]) for w in sorted(Q_by_walker.keys())]
    block_len = max(1, int(round(2.0 * max(taus))))
    walker_betas = []
    for w in range(8):
        bc_w, _, _, _, _ = solve_equal_weight(Qs, Vb_map, H_walkers[w], args.beta_pass, six_V)
        if bc_w is not None:
            walker_betas.append(bc_w)
    chain_spread = (max(walker_betas) - min(walker_betas)) if len(walker_betas) >= 2 else float("inf")

    rng = random.Random(42)
    boot_betas = []
    n_boot = int(gates["bootstrap_resamples"])
    for _ in range(n_boot):
        H_boot = defaultdict(int)
        for w, seq in Q_by_walker.items():
            nb = max(1, len(seq) // block_len)
            for _ in range(nb):
                start = rng.randint(0, max(0, len(seq) - block_len))
                for q in seq[start:start + block_len]:
                    H_boot[q] += 1
        bc_b, _, _, _, _ = solve_equal_weight(sorted(H_boot.keys()), Vb_map, H_boot, args.beta_pass, six_V)
        if bc_b is not None:
            boot_betas.append(bc_b)
    boot_betas.sort()
    boot_se = math.sqrt(sum((x - sum(boot_betas) / len(boot_betas)) ** 2 for x in boot_betas) / max(1, len(boot_betas) - 1)) if len(boot_betas) > 1 else float("inf")

    void_reasons = []
    if beta_c is None:
        void_reasons.append("unbracketed_beta_c")
    if gap_frac > float(gates["max_histogram_gap_fraction"]):
        void_reasons.append(f"gap_frac={gap_frac:.3f}>{gates['max_histogram_gap_fraction']}")
    if min_pw < float(gates["min_peak_weight_at_beta_c"]):
        void_reasons.append(f"min_peak_weight={min_pw:.3f}<{gates['min_peak_weight_at_beta_c']}")
    if chain_spread > boot_se and boot_se < float("inf"):
        void_reasons.append(f"chain_spread={chain_spread:.2e}>boot_se={boot_se:.2e}")

    status = "VOID" if void_reasons else "PASS"
    out = {
        "L": args.L,
        "V": V,
        "status": status,
        "void_reason": "; ".join(void_reasons) if void_reasons else None,
        "beta_c": None if status == "VOID" else beta_c,
        "boot_se": boot_se,
        "chain_spread": chain_spread,
        "tau_int_max": max(taus),
        "block_len": block_len,
        "dP": dp,
        "chi_over_V": chi_over_v,
        "min_peak_weight": min_pw,
        "gap_frac": gap_frac,
    }
    Path(f"{args.prefix}.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
