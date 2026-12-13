#!/usr/bin/env python3
"""
Phase 2 Analysis: 4D Z2 Transition Location (Replica-Exchange Cross-Check),
Void Rule (Frozen Dynamics, Uniform/Gaussian Noise Rejection, Conveyor/Dead Swap Rejection),
Passage/Round-Trip Counting, Jump Monotonicity, and chi_max ~ V Scaling.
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


def pearson_r(xs, ys):
    n = len(xs)
    if n < 2:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    if sxx <= 0.0 or syy <= 0.0:
        return 0.0
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / math.sqrt(sxx * syy)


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


def analyze_volume(csv_path: Path, gates: dict):
    min_round_trips = int(gates["min_round_trips"])
    fine_min = float(gates["fine_beta_min"])
    fine_max = float(gates["fine_beta_max"])
    min_distinct_count = int(gates["min_distinct_plaq_count"])
    min_distinct_frac = float(gates["min_distinct_plaq_frac"])
    max_unchanged = float(gates["max_unchanged_plaq_frac"])
    min_chi_max = float(gates["min_chi_max"])
    min_resp_span = float(gates["min_beta_response_span"])
    min_corr = float(gates["min_beta_plaq_corr"])
    max_valley_ratio = float(gates["max_valley_to_peak_ratio"])
    beta_tol = float(gates["beta_c_inf_tol"])
    min_swap_acc = float(gates["min_swap_accept_rate"])
    max_swap_acc = float(gates["max_swap_accept_rate"])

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

    if L_val is None or not by_beta:
        raise SystemExit(f"Empty CSV: {csv_path}")

    V = L_val ** 4
    n_plaq = 6 * V
    sorted_betas = sorted(by_beta.keys())
    grid_step = min((sorted_betas[i + 1] - sorted_betas[i] for i in range(len(sorted_betas) - 1)), default=0.0)
    beta_res = 0.5 * grid_step
    ladder_span = sorted_betas[-1] - sorted_betas[0]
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
    if len(fine) < 5 or (rows[0]["mean_plaq"] < 0.65 < rows[-1]["mean_plaq"] and fine[0]["mean_plaq"] > 0.70):
        fine = rows

    all_fine_ps = [p for r in fine for p in by_beta[r["beta"]]]
    p_min_obs = min(all_fine_ps)
    p_max_obs = max(all_fine_ps)
    p_mid = 0.5 * (p_min_obs + p_max_obs)
    low_ps = [p for p in all_fine_ps if p < p_mid]
    high_ps = [p for p in all_fine_ps if p >= p_mid]
    m_low = sum(low_ps) / len(low_ps) if low_ps else p_min_obs
    m_high = sum(high_ps) / len(high_ps) if high_ps else p_max_obs
    # Refine midpoint between actual branch centroids
    p_mid = 0.5 * (m_low + m_high)
    low_ps = [p for p in all_fine_ps if p < p_mid]
    high_ps = [p for p in all_fine_ps if p >= p_mid]
    m_low = sum(low_ps) / len(low_ps) if low_ps else m_low
    m_high = sum(high_ps) / len(high_ps) if high_ps else m_high

    # Per-replica branch means for e_low, e_high, se_jump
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

    # Thermodynamic beta-response & correlation (rejects i.i.d. uniform/Gaussian noise)
    fracs = [(r["beta"], sum(1 for p in by_beta[r["beta"]] if p >= p_mid) / len(by_beta[r["beta"]])) for r in fine]
    beta_resp_span = fracs[-1][1] - fracs[0][1] if len(fracs) >= 2 else 0.0
    beta_plaq_corr = pearson_r([r["beta"] for r in fine], [r["mean_plaq"] for r in fine])

    # Bimodality valley-to-peak density check across the fine window (or near crossing)
    if jump > 1e-6:
        low_band = sum(1 for p in all_fine_ps if abs(p - m_low) <= 0.15 * jump)
        high_band = sum(1 for p in all_fine_ps if abs(p - m_high) <= 0.15 * jump)
        valley_band = sum(1 for p in all_fine_ps if abs(p - p_mid) <= 0.15 * jump)
        min_peak_cnt = min(low_band, high_band)
        mean_peak_cnt = 0.5 * (low_band + high_band)
        valley_to_peak = (valley_band / mean_peak_cnt) if min_peak_cnt > 0 else float("inf")
    else:
        valley_to_peak = float("inf")

    # Equal-weight crossing: require upward crossing (f0 <= 0.5 <= f1 with f1 > f0)
    upward_crossings = []
    for i in range(len(fracs) - 1):
        b0, f0 = fracs[i]
        b1, f1 = fracs[i + 1]
        if f0 <= 0.5 <= f1 and (f1 - f0) > 1e-12:
            upward_crossings.append(b0 + (0.5 - f0) * (b1 - b0) / (f1 - f0))
    beta_pc = sum(upward_crossings) / len(upward_crossings) if upward_crossings else None
    beta_pc_method = "equal_weight_interp" if beta_pc is not None else "unbracketed"

    # Bootstrap SE on beta_pc across replicas
    rep_ids = sorted(rep_rows.keys())
    rep_pcs = []
    for drop_r in rep_ids:
        jk_fracs = []
        for r in fine:
            b = r["beta"]
            ps_sub = [p for rep_id in rep_ids if rep_id != drop_r for b_i, p in rep_rows[rep_id] if abs(b_i - b) < 1e-12]
            if ps_sub:
                jk_fracs.append((b, sum(1 for p in ps_sub if p >= p_mid) / len(ps_sub)))
        ups = [
            jk_fracs[i][0] + (0.5 - jk_fracs[i][1]) * (jk_fracs[i + 1][0] - jk_fracs[i][0]) / (jk_fracs[i + 1][1] - jk_fracs[i][1])
            for i in range(len(jk_fracs) - 1)
            if jk_fracs[i][1] <= 0.5 <= jk_fracs[i + 1][1] and (jk_fracs[i + 1][1] - jk_fracs[i][1]) > 1e-12
        ]
        if ups:
            rep_pcs.append(sum(ups) / len(ups))
    if len(rep_pcs) == len(rep_ids) and len(rep_pcs) > 1:
        m_jk = sum(rep_pcs) / len(rep_pcs)
        beta_pc_se = math.sqrt(((len(rep_pcs) - 1) / len(rep_pcs)) * sum((x - m_jk) ** 2 for x in rep_pcs))
    else:
        beta_pc_se = beta_res

    passages, round_trips, excl_frac, same_beta_pairs = count_passages_and_round_trips(
        rep_rows, sorted_betas, p_low=m_low + 0.2 * jump, p_high=m_high - 0.2 * jump
    )
    min_obs_distinct_count = min(len(set(p for _, p in seq)) for seq in rep_rows.values())
    distinct_plaq_frac = min(len(set(p for _, p in seq)) / max(1, len(seq)) for seq in rep_rows.values())
    max_unchanged_frac = max(
        sum(1 for i in range(1, len(seq)) if abs(seq[i][1] - seq[i - 1][1]) < 1e-12) / max(1, len(seq) - 1)
        for seq in rep_rows.values()
    )

    cross_beta_passages = 0
    p_lo_th, p_hi_th = m_low + 0.2 * jump, m_high - 0.2 * jump
    for seq in rep_rows.values():
        st = None
        for _, p in seq:
            if p < p_lo_th:
                if st == "high":
                    cross_beta_passages += 1
                st = "low"
            elif p > p_hi_th:
                if st == "low":
                    cross_beta_passages += 1
                st = "high"

    # Optional sidecar swap acceptance metadata (<csv>.swaps.json)
    swaps_path = Path(str(csv_path) + ".swaps.json")
    swap_rates = None
    if swaps_path.exists():
        swap_meta = json.loads(swaps_path.read_text())
        swap_rates = swap_meta.get("pair_accept_rates", [])

    void_reasons = []
    if ladder_span < 2.0 * beta_tol:
        void_reasons.append(f"narrow_ladder(span={ladder_span:.5f}<2*tol={2.0*beta_tol:.5f})")
    if min_obs_distinct_count < min_distinct_count and distinct_plaq_frac < min_distinct_frac:
        void_reasons.append(f"frozen_dynamics(distinct_count={min_obs_distinct_count}<{min_distinct_count},frac={distinct_plaq_frac:.4f}<{min_distinct_frac})")
    if max_unchanged_frac >= max_unchanged:
        void_reasons.append(f"frozen_dynamics(unchanged_frac={max_unchanged_frac:.4f}>={max_unchanged})")
    if chi_max < min_chi_max:
        void_reasons.append(f"chi_max={chi_max:.2f}<{min_chi_max}")
    if beta_resp_span < min_resp_span:
        void_reasons.append(f"non_thermal_response(frac_span={beta_resp_span:.3f}<{min_resp_span})")
    if beta_plaq_corr < min_corr:
        void_reasons.append(f"non_monotone_plaq(corr={beta_plaq_corr:.3f}<{min_corr})")
    if valley_to_peak > max_valley_ratio:
        void_reasons.append(f"unimodal_or_flat_noise(valley_ratio={valley_to_peak:.3f}>{max_valley_ratio})")
    if round_trips < min_round_trips or cross_beta_passages < min_round_trips:
        void_reasons.append(f"insufficient_mixing(round_trips={round_trips},cross_passages={cross_beta_passages}<{min_round_trips})")
    if swap_rates is not None and swap_rates:
        med_swap = sorted(swap_rates)[len(swap_rates) // 2]
        min_pair_swap = min(swap_rates)
        if min_pair_swap < 0.02 or med_swap < min_swap_acc or med_swap > max_swap_acc:
            void_reasons.append(f"bad_swap_schedule(min={min_pair_swap:.3f},median={med_swap:.3f} not in [{min_swap_acc},{max_swap_acc}])")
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
        "beta_pc_se": None if status == "VOID" else max(beta_pc_se, beta_res / math.sqrt(3.0)),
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
        "beta_response_span": beta_resp_span,
        "beta_plaq_corr": beta_plaq_corr,
        "valley_to_peak_ratio": valley_to_peak,
        "passages": passages,
        "cross_beta_passages": cross_beta_passages,
        "round_trips": round_trips,
        "min_distinct_plaq_count": min_obs_distinct_count,
        "distinct_plaq_frac": distinct_plaq_frac,
        "max_unchanged_plaq_frac": max_unchanged_frac,
        "swap_accept_rates": swap_rates,
        "same_beta_pairs": same_beta_pairs,
        "excluded_beta_drift_frac": excl_frac,
        "rows": rows,
    }


def evaluate_gate02(csv_paths, gates):
    beta_target = float(gates["beta_c_inf_target"])
    beta_tol = float(gates["beta_c_inf_tol"])
    jump_ratio = float(gates["jump_monotonicity_ratio"])
    fit_min_dof = int(gates["beta_c_fit_min_dof"])
    fit_se_max = float(gates["beta_c_fit_se_max"])

    vols = [analyze_volume(Path(p), gates) for p in csv_paths]
    vols.sort(key=lambda v: v["L"])

    non_void = [v for v in vols if v["status"] != "VOID"]
    summary = {
        "volumes": [{k: v[k] for k in v if k != "rows"} for v in vols],
        "fit_volumes_used": [v["L"] for v in non_void],
    }

    if len(non_void) == 1 and len(vols) == 1:
        # Single-volume cross-check mode (e.g., L=8 RE cross-check for Phase 2b)
        v0 = non_void[0]
        summary["status"] = "PASS_SINGLE_VOLUME"
        summary["void_reason"] = None
        summary["beta_c_single"] = v0["beta_pc"]
        summary["beta_c_single_se"] = v0["beta_pc_se"]
        return vols, summary

    fit_void_reason = None
    if len(non_void) < 2 + fit_min_dof - 1:
        fit_void_reason = f"insufficient_non_void_volumes ({len(non_void)} < {fit_min_dof + 2})"
    else:
        max_res = max(v["beta_pc_resolution"] for v in non_void)
        if all(abs(v["beta_pc"] - non_void[0]["beta_pc"]) <= max_res for v in non_void[1:]):
            fit_void_reason = "all_beta_pc_identical_within_grid_resolution"

    if fit_void_reason is not None:
        summary["status"] = "VOID"
        summary["void_reason"] = fit_void_reason
        summary["beta_c_inf_extrap"] = None
        summary["beta_c_inf_within_tol"] = False
    else:
        xs = [1.0 / (v["L"] ** 4) for v in non_void]
        ys = [v["beta_pc"] for v in non_void]
        ws = [1.0 / max(1e-12, v["beta_pc_se"] ** 2) for v in non_void]
        sw = sum(ws)
        mx = sum(w * x for w, x in zip(ws, xs)) / sw
        my = sum(w * y for w, y in zip(ws, ys)) / sw
        sxx = sum(w * (x - mx) ** 2 for w, x in zip(ws, xs))
        slope = sum(w * (x - mx) * (y - my) for w, x, y in zip(ws, xs, ys)) / sxx if sxx > 0 else 0.0
        beta_inf = my - slope * mx
        resids = [y - (beta_inf + slope * x) for x, y in zip(xs, ys)]
        dof = max(0, len(xs) - 2)
        chi2 = sum(w * r * r for w, r in zip(ws, resids))
        scale = max(1.0, chi2 / dof) if dof > 0 else 1.0
        intercept_se = math.sqrt(scale * (1.0 / sw + (mx * mx) / sxx)) if (dof > 0 and sxx > 0) else None
        if dof < fit_min_dof or intercept_se is None or intercept_se > fit_se_max:
            summary["status"] = "VOID"
            summary["void_reason"] = f"fit_failed_dof_or_se (dof={dof}<{fit_min_dof} or intercept_se={intercept_se}>{fit_se_max})"
            summary["beta_c_inf_extrap"] = None
            summary["beta_c_inf_within_tol"] = False
        else:
            summary["beta_c_inf_extrap"] = beta_inf
            summary["beta_c_inf_se"] = intercept_se
            summary["beta_c_inf_diff"] = abs(beta_inf - beta_target)
            summary["beta_c_inf_within_tol"] = summary["beta_c_inf_diff"] <= beta_tol
            summary["fit_slope"] = slope
            summary["fit_chi2_over_dof"] = chi2 / dof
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

    return vols, summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("csvs", nargs="+", type=Path)
    parser.add_argument("--out-csv", type=Path, default=Path("runs/gate02_re.csv"))
    parser.add_argument("--out-json", type=Path, default=Path("runs/gate02_re_summary.json"))
    parser.add_argument("--gates", type=Path, default=Path("configs/gates.json"))
    args = parser.parse_args()

    gates = json.loads(args.gates.read_text())["gate02"]
    vols, summary = evaluate_gate02(args.csvs, gates)

    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["L", "beta", "mean_plaq", "se_plaq", "chi", "n", "ladder", "status"])
        w.writeheader()
        for v in vols:
            for r in v["rows"]:
                w.writerow(r)

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
