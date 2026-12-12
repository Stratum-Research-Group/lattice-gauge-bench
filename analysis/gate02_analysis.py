#!/usr/bin/env python3
"""
Phase 2 Analysis: 4D Z2 Transition Location, Jump Monotonicity, and chi_max ~ V Scaling.
"""
import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path


def blocked_mean_se(xs, block_size=10):
    n = len(xs)
    if n < 2:
        return (sum(xs) / max(1, n), 0.0)
    b = max(1, min(block_size, n // 4)) if n >= 8 else 1
    nb = n // b
    blocks = [sum(xs[i * b:(i + 1) * b]) / b for i in range(nb)]
    mean = sum(blocks) / nb
    if nb < 2:
        return (mean, 0.0)
    var = sum((x - mean) ** 2 for x in blocks) / (nb * (nb - 1))
    return (mean, math.sqrt(var))


def count_passages(rep_series, p_low=0.80, p_high=0.88):
    total = 0
    for seq in rep_series.values():
        state = None
        for p in seq:
            if p < p_low:
                if state == "high":
                    total += 1
                state = "low"
            elif p > p_high:
                if state == "low":
                    total += 1
                state = "high"
    return total


def analyze_volume(csv_path: Path):
    by_beta = defaultdict(list)
    by_rep = defaultdict(list)
    L_val = None
    with open(csv_path, "r") as f:
        r = csv.DictReader(f)
        for row in r:
            L_val = int(row["L"])
            beta = float(row["beta"])
            p = float(row["mean_plaq"])
            rep = int(row["replica"])
            by_beta[beta].append(p)
            by_rep[rep].append(p)

    V = L_val ** 4
    n_plaq = 6 * V
    rows = []
    chi_max = -1.0
    beta_chi_max = None
    for beta in sorted(by_beta.keys()):
        ps = by_beta[beta]
        m, se_m = blocked_mean_se(ps, block_size=10)
        p2 = [x * x for x in ps]
        m2, _ = blocked_mean_se(p2, block_size=10)
        chi = n_plaq * max(0.0, m2 - m * m)
        if chi > chi_max:
            chi_max = chi
            beta_chi_max = beta
        rows.append({"L": L_val, "beta": beta, "mean_plaq": m, "se_plaq": se_m, "chi": chi, "n": len(ps), "ladder": f"{min(by_beta.keys()):.5f}..{max(by_beta.keys()):.5f}"})

    # Equal-peak-weight / susceptibility-peak estimate near coexistence
    # Split around midpoint of min/max mean_plaq in fine scan [0.434, 0.447]
    fine = [r for r in rows if 0.434 <= r["beta"] <= 0.447]
    p_mid = 0.5 * (min(r["mean_plaq"] for r in fine) + max(r["mean_plaq"] for r in fine))
    low_ps = [p for r in fine for p in by_beta[r["beta"]] if p < p_mid]
    high_ps = [p for r in fine for p in by_beta[r["beta"]] if p >= p_mid]
    m_low, se_low = blocked_mean_se(low_ps, block_size=10)
    m_high, se_high = blocked_mean_se(high_ps, block_size=10)
    jump = m_high - m_low
    se_jump = math.sqrt(se_low ** 2 + se_high ** 2)
    sep_sigma = jump / se_jump if se_jump > 0 else 0.0

    # Estimate beta_pc(L) by interpolating where fraction(p >= p_mid) == 0.5
    fracs = []
    for r in fine:
        ps = by_beta[r["beta"]]
        frac = sum(1 for p in ps if p >= p_mid) / len(ps)
        fracs.append((r["beta"], frac))
    beta_pc = beta_chi_max
    for i in range(len(fracs) - 1):
        b0, f0 = fracs[i]
        b1, f1 = fracs[i + 1]
        if (f0 <= 0.5 <= f1) or (f1 <= 0.5 <= f0):
            if abs(f1 - f0) > 1e-12:
                beta_pc = b0 + (0.5 - f0) * (b1 - b0) / (f1 - f0)
                break

    passages = count_passages(by_rep, p_low=m_low + 0.2 * jump, p_high=m_high - 0.2 * jump)
    return {
        "L": L_val,
        "V": V,
        "beta_pc": beta_pc,
        "chi_max": chi_max,
        "chi_max_over_V": chi_max / V,
        "jump": jump,
        "se_jump": se_jump,
        "sep_sigma": sep_sigma,
        "passages": passages,
        "rows": rows,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("csvs", nargs="+", type=Path)
    parser.add_argument("--out-csv", type=Path, default=Path("runs/gate02.csv"))
    parser.add_argument("--out-json", type=Path, default=Path("runs/gate02_summary.json"))
    parser.add_argument("--gates", type=Path, default=Path("configs/gates.json"))
    args = parser.parse_args()

    gates = json.loads(args.gates.read_text())["gate02"]
    beta_target = float(gates["beta_c_inf_target"])
    beta_tol = float(gates["beta_c_inf_tol"])
    jump_ratio = float(gates["jump_monotonicity_ratio"])

    vols = [analyze_volume(p) for p in args.csvs]
    vols.sort(key=lambda v: v["L"])

    with open(args.out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["L", "beta", "mean_plaq", "se_plaq", "chi", "n", "ladder"])
        w.writeheader()
        for v in vols:
            for r in v["rows"]:
                w.writerow(r)

    summary = {"volumes": [{k: v[k] for k in v if k != "rows"} for v in vols]}
    if len(vols) >= 2:
        # Linear fit beta_pc(L) = beta_inf + c * L^(-4)
        xs = [1.0 / (v["L"] ** 4) for v in vols]
        ys = [v["beta_pc"] for v in vols]
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        denom = sum((x - mx) ** 2 for x in xs)
        slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / denom if denom > 0 else 0.0
        beta_inf = my - slope * mx
        summary["beta_c_inf_extrap"] = beta_inf
        summary["beta_c_inf_diff"] = abs(beta_inf - beta_target)
        summary["beta_c_inf_within_tol"] = summary["beta_c_inf_diff"] <= beta_tol
        summary["chi_max_monotone"] = all(vols[i]["chi_max"] < vols[i + 1]["chi_max"] for i in range(len(vols) - 1))
        summary["jump_monotone_08"] = all(
            vols[i + 1]["jump"] >= jump_ratio * vols[i]["jump"]
            for i in range(len(vols) - 1)
        )

    with open(args.out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
