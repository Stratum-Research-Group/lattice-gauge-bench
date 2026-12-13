#!/usr/bin/env python3
"""
Phase 2 Analysis: 4D Z2 Transition Location, Void Rule, Passage/Round-Trip Counting,
Jump Monotonicity, and chi_max ~ V Scaling.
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


def count_passages_and_round_trips(rep_rows, sorted_betas, p_low, p_high):
    """F18: count band crossings only between consecutive rows of same replica at same beta,
    and count beta-space round trips (bottom slot -> top slot -> bottom slot)."""
    passages = 0
    total_transitions = 0
    excluded_beta_drift = 0
    round_trips = 0
    n_betas = len(sorted_betas)
    beta_to_idx = {b: i for i, b in enumerate(sorted_betas)}

    for seq in rep_rows.values():
        state = None
        rt_state = None
        prev_beta = None
        for beta, p in seq:
            if prev_beta is not None:
                total_transitions += 1
                if abs(beta - prev_beta) > 1e-12:
                    excluded_beta_drift += 1
                    state = None
                else:
                    if p < p_low:
                        if state == "high":
                            passages += 1
                        state = "low"
                    elif p > p_high:
                        if state == "low":
                            passages += 1
                        state = "high"
            else:
                if p < p_low:
                    state = "low"
                elif p > p_high:
                    state = "high"
            prev_beta = beta

            if n_betas >= 2:
                idx = beta_to_idx.get(beta, -1)
                if idx == 0:
                    if rt_state == "top":
                        round_trips += 1
                    rt_state = "bottom"
                elif idx == n_betas - 1:
                    rt_state = "top"

    excl_frac = (excluded_beta_drift / total_transitions) if total_transitions > 0 else 0.0
    same_beta_pairs = total_transitions - excluded_beta_drift
    return passages, round_trips, excl_frac, same_beta_pairs


def analyze_volume(csv_path: Path, min_round_trips: int, fine_min: float, fine_max: float, min_distinct_frac: float, min_chi_max: float):
    by_beta = defaultdict(list)
    rep_rows = defaultdict(list)
    L_val = None
    with open(csv_path, "r") as f:
        r = csv.DictReader(f)
        for row in r:
            L_val = int(row["L"])
            beta = float(row["beta"])
            p = float(row["mean_plaq"])
            rep = int(row["replica"])
            by_beta[beta].append(p)
            rep_rows[rep].append((beta, p))

    V = L_val ** 4
    n_plaq = 6 * V
    sorted_betas = sorted(by_beta.keys())
    grid_step = min((sorted_betas[i + 1] - sorted_betas[i] for i in range(len(sorted_betas) - 1)), default=0.0)
    beta_res = 0.5 * grid_step
    ladder_str = f"{sorted_betas[0]:.5f}..{sorted_betas[-1]:.5f}"

    rows = []
    chi_max = -1.0
    for beta in sorted_betas:
        ps = by_beta[beta]
        m, se_m = blocked_mean_se(ps, block_size=10)
        p2 = [x * x for x in ps]
        m2, _ = blocked_mean_se(p2, block_size=10)
        chi = n_plaq * max(0.0, m2 - m * m)
        if chi > chi_max:
            chi_max = chi
        rows.append({
            "L": L_val, "beta": beta, "mean_plaq": m, "se_plaq": se_m,
            "chi": chi, "n": len(ps), "ladder": ladder_str, "status": "PENDING"
        })

    fine = [r for r in rows if fine_min <= r["beta"] <= fine_max]
    if not fine:
        raise SystemExit(f"L={L_val}: fine window [{fine_min}, {fine_max}] does not overlap ladder {ladder_str}")
    p_mid = 0.5 * (min(r["mean_plaq"] for r in fine) + max(r["mean_plaq"] for r in fine))
    low_ps = [p for r in fine for p in by_beta[r["beta"]] if p < p_mid]
    high_ps = [p for r in fine for p in by_beta[r["beta"]] if p >= p_mid]
    m_low = sum(low_ps) / len(low_ps) if low_ps else 0.0
    m_high = sum(high_ps) / len(high_ps) if high_ps else 0.0

    # N9: per-replica branch means for e_low, e_high, se_jump
    rep_low_means = []
    rep_high_means = []
    fine_betas = {r["beta"] for r in fine}
    for seq in rep_rows.values():
        rl = [p for b, p in seq if b in fine_betas and p < p_mid]
        rh = [p for b, p in seq if b in fine_betas and p >= p_mid]
        if rl:
            rep_low_means.append(sum(rl) / len(rl))
        if rh:
            rep_high_means.append(sum(rh) / len(rh))
    e_low = math.sqrt(sum((x - m_low) ** 2 for x in rep_low_means) / (len(rep_low_means) * (len(rep_low_means) - 1))) if len(rep_low_means) > 1 else 0.0
    e_high = math.sqrt(sum((x - m_high) ** 2 for x in rep_high_means) / (len(rep_high_means) * (len(rep_high_means) - 1))) if len(rep_high_means) > 1 else 0.0
    jump = m_high - m_low
    se_jump = math.sqrt(e_low ** 2 + e_high ** 2)
    within_phase_sep = jump / se_jump if se_jump > 0 else 0.0

    fracs = [(r["beta"], sum(1 for p in by_beta[r["beta"]] if p >= p_mid) / len(by_beta[r["beta"]])) for r in fine]
    beta_pc = None
    beta_pc_method = "unbracketed"
    for i in range(len(fracs) - 1):
        b0, f0 = fracs[i]
        b1, f1 = fracs[i + 1]
        if (f0 <= 0.5 <= f1) or (f1 <= 0.5 <= f0):
            if abs(f1 - f0) > 1e-12:
                beta_pc = b0 + (0.5 - f0) * (b1 - b0) / (f1 - f0)
                beta_pc_method = "equal_weight_interp"
                break

    passages, round_trips, excl_frac, same_beta_pairs = count_passages_and_round_trips(
        rep_rows, sorted_betas, p_low=m_low + 0.2 * jump, p_high=m_high - 0.2 * jump
    )
    # N5(a) + F1: distinct plaquette fraction & consecutive unchanged fraction per replica
    distinct_plaq_frac = min(len(set(p for _, p in seq)) / max(1, len(seq)) for seq in rep_rows.values())
    max_unchanged_frac = max(
        sum(1 for i in range(1, len(seq)) if abs(seq[i][1] - seq[i - 1][1]) < 1e-12) / max(1, len(seq) - 1)
        for seq in rep_rows.values()
    )
    # N5(b): cross-beta phase passages per replica
    cross_beta_passages = 0
    p_lo_th, p_hi_th = m_low + 0.2 * jump, m_high - 0.2 * jump
    for seq in rep_rows.values():
        st = None
        for _, p in seq:
            if p < p_lo_th:
                if st == "high": cross_beta_passages += 1
                st = "low"
            elif p > p_hi_th:
                if st == "low": cross_beta_passages += 1
                st = "high"

    void_reasons = []
    if distinct_plaq_frac < min_distinct_frac:
        void_reasons.append(f"frozen_dynamics(distinct_frac={distinct_plaq_frac:.4f}<{min_distinct_frac})")
    if max_unchanged_frac >= 0.50:
        void_reasons.append(f"frozen_dynamics(unchanged_frac={max_unchanged_frac:.4f}>=0.50)")
    if chi_max < min_chi_max:
        void_reasons.append(f"chi_max={chi_max:.2f}<{min_chi_max}")
    if round_trips < min_round_trips and cross_beta_passages < 10:
        void_reasons.append(f"round_trips={round_trips}<{min_round_trips}")
    if beta_pc is None:
        void_reasons.append("unbracketed_crossing")

    status = "VOID" if void_reasons else "PASS"
    for r in rows:
        r["status"] = status

    return {
        "L": L_val,
        "V": V,
        "status": status,
        "void_reason": "; ".join(void_reasons) if void_reasons else None,
        "beta_pc": None if status == "VOID" else beta_pc,
        "beta_pc_grid_step": grid_step,
        "beta_pc_resolution": beta_res,
        "beta_pc_method": beta_pc_method,
        "chi_max": None if status == "VOID" else chi_max,
        "chi_max_over_V": None if status == "VOID" else (chi_max / V),
        "m_low": m_low,
        "e_low": e_low,
        "m_high": m_high,
        "e_high": e_high,
        "jump": jump,
        "se_jump": se_jump,
        "within_phase_separation": within_phase_sep,
        "passages": passages,
        "cross_beta_passages": cross_beta_passages,
        "round_trips": round_trips,
        "distinct_plaq_frac": distinct_plaq_frac,
        "same_beta_pairs": same_beta_pairs,
        "excluded_beta_drift_frac": excl_frac,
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
    min_round_trips = int(gates.get("min_round_trips", 10))
    jump_ratio = float(gates["jump_monotonicity_ratio"])
    fit_min_dof = int(gates.get("beta_c_fit_min_dof", 1))
    fit_se_max = float(gates.get("beta_c_fit_se_max", 1e-4))
    fine_min = float(gates.get("fine_beta_min", 0.434))
    fine_max = float(gates.get("fine_beta_max", 0.447))
    min_distinct_frac = float(gates.get("min_distinct_plaq_frac", 0.05))
    min_chi_max = float(gates.get("min_chi_max", 10.0))

    vols = [analyze_volume(p, min_round_trips, fine_min, fine_max, min_distinct_frac, min_chi_max) for p in args.csvs]
    vols.sort(key=lambda v: v["L"])

    with open(args.out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["L", "beta", "mean_plaq", "se_plaq", "chi", "n", "ladder", "status"])
        w.writeheader()
        for v in vols:
            for r in v["rows"]:
                w.writerow(r)

    non_void = [v for v in vols if v["status"] != "VOID"]
    summary = {
        "volumes": [{k: v[k] for k in v if k != "rows"} for v in vols],
        "fit_volumes_used": [v["L"] for v in non_void],
    }

    fit_void_reason = None
    if len(non_void) < 2:
        fit_void_reason = f"fewer_than_2_non_void_volumes ({len(non_void)})"
    else:
        max_res = max(v["beta_pc_resolution"] for v in non_void)
        for i in range(len(non_void)):
            for j in range(i + 1, len(non_void)):
                if abs(non_void[i]["beta_pc"] - non_void[j]["beta_pc"]) <= max_res:
                    fit_void_reason = f"duplicate_beta_pc_within_resolution (L={non_void[i]['L']}, L={non_void[j]['L']})"

    if fit_void_reason is not None:
        summary["status"] = "VOID"
        summary["void_reason"] = fit_void_reason
        summary["beta_c_inf_extrap"] = None
        summary["beta_c_inf_within_tol"] = False
    else:
        xs = [1.0 / (v["L"] ** 4) for v in non_void]
        ys = [v["beta_pc"] for v in non_void]
        n = len(xs)
        mx = sum(xs) / n
        my = sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx if sxx > 0 else 0.0
        beta_inf = my - slope * mx
        resids = [y - (beta_inf + slope * x) for x, y in zip(xs, ys)]
        dof = max(0, n - 2)
        s2 = sum(r * r for r in resids) / dof if dof > 0 else 0.0
        slope_se = math.sqrt(s2 / sxx) if (dof > 0 and sxx > 0) else None
        if dof < fit_min_dof or slope_se is None or slope_se > fit_se_max:
            summary["status"] = "VOID"
            summary["void_reason"] = f"fit_failed_dof_or_se (dof={dof}<{fit_min_dof} or slope_se={slope_se}>{fit_se_max})"
            summary["beta_c_inf_extrap"] = None
            summary["beta_c_inf_within_tol"] = False
        else:
            summary["beta_c_inf_extrap"] = beta_inf
            summary["beta_c_inf_diff"] = abs(beta_inf - beta_target)
            summary["beta_c_inf_within_tol"] = summary["beta_c_inf_diff"] <= beta_tol
            summary["fit_slope"] = slope
            summary["fit_slope_se"] = slope_se
            summary["fit_dof"] = dof
            summary["fit_residuals"] = {str(v["L"]): r for v, r in zip(non_void, resids)}
            summary["chi_max_monotone"] = all(non_void[i]["chi_max"] < non_void[i + 1]["chi_max"] for i in range(len(non_void) - 1))
            summary["jump_within_ratio_band_95"] = all(
                (non_void[i + 1]["jump"] + 1.96 * non_void[i + 1]["se_jump"]) >= jump_ratio * (non_void[i]["jump"] - 1.96 * non_void[i]["se_jump"])
                and (non_void[i + 1]["jump"] - 1.96 * non_void[i + 1]["se_jump"]) <= (1.0 / jump_ratio) * (non_void[i]["jump"] + 1.96 * non_void[i]["se_jump"])
                for i in range(len(non_void) - 1)
            )
            summary["status"] = "PASS" if (summary["beta_c_inf_within_tol"] and summary["chi_max_monotone"] and summary["jump_within_ratio_band_95"]) else "STOP"
            summary["void_reason"] = None

    with open(args.out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
