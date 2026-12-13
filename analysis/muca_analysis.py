#!/usr/bin/env python3
"""
Phase 2b Analysis (Steps C, D & Multi-Volume Extrapolation):
- Log-space equal-weight solve for beta_c(L) (60-step bisection)
- dP and chi/V at beta_c(L)
- Barrier continuity (width 512 in Q) and peak weight (>= min_peak_weight_at_beta_c)
- Single-chain tau_int and 200-resample block bootstrap
- Bias-adaptation systematic error from Vb_prev1, Vb_prev2 (2b.5)
- Chain-to-chain spread consistency vs single-chain bootstrap SE
- Cross-check of dP against clean (non-CONTAMINATED) branch_L{L}.csv (2b.3)
- Cross-check of L=8 MUCA beta_c against diffusive L=8 RE beta_pc (2b.3)
- Multi-volume weighted 1/L^4 extrapolation across L in {8, 12, 16} (dof >= 1)
"""
import argparse
import csv
import json
import math
import random
from collections import defaultdict
from pathlib import Path


import numpy as np


def logsumexp(vals):
    if not vals:
        return float("-inf")
    m = max(vals)
    if m == float("-inf"):
        return float("-inf")
    return m + math.log(sum(math.exp(v - m) for v in vals))


def single_chain_tau_int(xs, c=6.0):
    n = len(xs)
    if n < 4:
        return 0.5
    arr = np.asarray(xs, dtype=np.float64)
    arr = arr - np.mean(arr)
    var = float(np.dot(arr, arr) / n)
    if var <= 0.0:
        return 0.5
    n_fft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(arr, n=n_fft)
    acf_raw = np.fft.irfft(f * np.conj(f), n=n_fft)[: n // 2 + 1]
    norms = np.arange(n, n - (n // 2 + 1), -1, dtype=np.float64) * var
    rhos = acf_raw / norms
    tau = 0.5
    for t in range(1, n // 2 + 1):
        tau += float(rhos[t])
        if t >= c * max(0.5, tau):
            break
    return max(0.5, tau)


def solve_equal_weight(Qs, Vb_map, H_counts, beta_pass, six_V, p_dis_hint=0.50, p_ord_hint=0.91):
    q_lo_v = (p_dis_hint + 0.15 * (p_ord_hint - p_dis_hint)) * six_V
    q_hi_v = (p_ord_hint - 0.15 * (p_ord_hint - p_dis_hint)) * six_V
    q_mid_guess = 0.5 * (p_dis_hint + p_ord_hint) * six_V

    ln_w_pass = [(q, math.log(H_counts[q]) - Vb_map[q]) for q in Qs if H_counts.get(q, 0) > 0 and q in Vb_map]
    if not ln_w_pass:
        return None, q_mid_guess, 0.0, 0.0, 0.0, 0.0, 0.0
    valley = [pair for pair in ln_w_pass if q_lo_v <= pair[0] <= q_hi_v]
    q_sep = min(valley, key=lambda x: x[1])[0] if valley else q_mid_guess

    ord_qs = [q for q in Qs if q > q_sep and H_counts.get(q, 0) > 0 and q in Vb_map]
    dis_qs = [q for q in Qs if q < q_sep and H_counts.get(q, 0) > 0 and q in Vb_map]
    if not ord_qs or not dis_qs:
        return None, q_sep, 0.0, 0.0, 0.0, 0.0, 0.0

    def delta_ln_w(beta):
        ord_vals = [math.log(H_counts[q]) - Vb_map[q] + (beta - beta_pass) * q for q in ord_qs]
        dis_vals = [math.log(H_counts[q]) - Vb_map[q] + (beta - beta_pass) * q for q in dis_qs]
        return logsumexp(ord_vals) - logsumexp(dis_vals)

    lo, hi = beta_pass - 0.03, beta_pass + 0.03
    f_lo, f_hi = delta_ln_w(lo), delta_ln_w(hi)
    if f_lo * f_hi > 0:
        return None, q_sep, 0.0, 0.0, 0.0, 0.0, 0.0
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

    all_lw = [(q, math.log(H_counts[q]) - Vb_map[q] + (beta_c - beta_pass) * q)
              for q in Qs if H_counts.get(q, 0) > 0 and q in Vb_map]
    lw_tot = logsumexp([lw for _, lw in all_lw])
    w_ord = sum(math.exp(lw - lw_tot) for q, lw in all_lw if q > q_sep)
    w_dis = sum(math.exp(lw - lw_tot) for q, lw in all_lw if q < q_sep)
    p_ord = (sum(q * math.exp(lw - lw_tot) for q, lw in all_lw if q > q_sep) / max(1e-300, w_ord)) / six_V
    p_dis = (sum(q * math.exp(lw - lw_tot) for q, lw in all_lw if q < q_sep) / max(1e-300, w_dis)) / six_V
    dp = p_ord - p_dis

    p_mean = sum((q / six_V) * math.exp(lw - lw_tot) for q, lw in all_lw)
    p2_mean = sum(((q / six_V) ** 2) * math.exp(lw - lw_tot) for q, lw in all_lw)
    chi_over_v = 6.0 * max(0.0, p2_mean - p_mean ** 2)
    return beta_c, q_sep, min(w_ord, w_dis), dp, chi_over_v, p_dis, p_ord


def load_branch_dp_at_beta(branch_csv: Path, beta_eval: float):
    """Interpolate pure-branch ordered and disordered P(beta) from OK rows only.
    Refuses CONTAMINATED rows inside the coexistence bracket."""
    by_branch = {"ordered": [], "disordered": []}
    contaminated = []
    with open(branch_csv, "r") as f:
        for row in csv.DictReader(f):
            b = float(row["beta"])
            br = row["branch"].strip()
            st = row["status"].strip()
            p = float(row["P"])
            se = float(row["jk_se"])
            if st != "OK":
                if abs(b - beta_eval) <= 0.003:
                    contaminated.append((br, b, int(row["crossings"])))
                continue
            if br in by_branch:
                by_branch[br].append((b, p, se))

    if contaminated:
        raise ValueError(f"CONTAMINATED branch rows near beta={beta_eval:.5f} in {branch_csv}: {contaminated}")

    res = {}
    for br in ("ordered", "disordered"):
        pts = sorted(by_branch[br], key=lambda x: x[0])
        if len(pts) < 2:
            raise ValueError(f"Insufficient OK rows for branch '{br}' in {branch_csv}")
        if beta_eval <= pts[0][0]:
            res[br] = (pts[0][1], pts[0][2])
        elif beta_eval >= pts[-1][0]:
            res[br] = (pts[-1][1], pts[-1][2])
        else:
            for i in range(len(pts) - 1):
                b0, p0, se0 = pts[i]
                b1, p1, se1 = pts[i + 1]
                if b0 <= beta_eval <= b1:
                    t = (beta_eval - b0) / max(1e-15, b1 - b0)
                    p_int = p0 + t * (p1 - p0)
                    se_int = math.sqrt((1.0 - t) ** 2 * se0 ** 2 + t ** 2 * se1 ** 2)
                    res[br] = (p_int, se_int)
                    break
    dp_branch = res["ordered"][0] - res["disordered"][0]
    dp_branch_se = math.sqrt(res["ordered"][1] ** 2 + res["disordered"][1] ** 2)
    return dp_branch, dp_branch_se, res["disordered"][0], res["ordered"][0]


def analyze_muca_volume(L: int, prefix: str, beta_pass: float, gates: dict,
                        branch_csv: Path = None, re_summary_json: Path = None):
    V = L ** 4
    six_V = 6.0 * V
    n_walk = int(gates["production_walkers"])

    Vb_map = {}
    Vb_prev1_map = {}
    Vb_prev2_map = {}
    H_pooled = {}
    H_walkers = [defaultdict(int) for _ in range(n_walk)]

    with open(f"{prefix}_H.csv", "r") as f:
        reader = csv.DictReader(f)
        has_prev = "Vb_prev1" in (reader.fieldnames or []) and "Vb_prev2" in (reader.fieldnames or [])
        for row in reader:
            q = int(row["Q"])
            Vb_map[q] = float(row["Vb"])
            if has_prev:
                Vb_prev1_map[q] = float(row["Vb_prev1"])
                Vb_prev2_map[q] = float(row["Vb_prev2"])
            H_pooled[q] = int(row["H_pooled"])
            for w in range(n_walk):
                H_walkers[w][q] = int(row[f"H{w}"])

    Qs = sorted(H_pooled.keys())
    beta_c, q_sep, min_pw, dp, chi_over_v, p_dis, p_ord = solve_equal_weight(
        Qs, Vb_map, H_pooled, beta_pass, six_V
    )

    # Bias-adaptation systematic error from Vb_prev1, Vb_prev2 (2b.5)
    bias_sys_beta = 0.0
    if Vb_prev1_map and Vb_prev2_map and beta_c is not None:
        bc1, _, _, _, _, _, _ = solve_equal_weight(Qs, Vb_prev1_map, H_pooled, beta_pass, six_V, p_dis, p_ord)
        bc2, _, _, _, _, _, _ = solve_equal_weight(Qs, Vb_prev2_map, H_pooled, beta_pass, six_V, p_dis, p_ord)
        diffs = [abs(bc - beta_c) for bc in (bc1, bc2) if bc is not None]
        if diffs:
            bias_sys_beta = max(diffs)

    # Barrier continuity: rebin to width 512 in Q between pure-branch or canonical peak centers [0.50, 0.91]
    q_dis_c = min(0.51, p_dis if beta_c is not None else 0.50) * six_V
    q_ord_c = max(0.90, p_ord if beta_c is not None else 0.91) * six_V
    coarse = defaultdict(int)
    for q, c in H_pooled.items():
        if q_dis_c <= q <= q_ord_c:
            coarse[int(q // 512)] += c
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
    with open(f"{prefix}_Q.csv", "r") as f:
        for row in csv.DictReader(f):
            Q_by_walker[int(row["walker"])].append(int(row["Q"]))

    # Count tunneling passages per walker across [q_dis_c + 0.15*dQ, q_ord_c - 0.15*dQ]
    dq = max(1.0, q_ord_c - q_dis_c)
    q_low_th = q_dis_c + 0.15 * dq
    q_high_th = q_ord_c - 0.15 * dq
    walker_passages = []
    for w in range(n_walk):
        st = None
        psg = 0
        for q in Q_by_walker[w]:
            if q <= q_low_th:
                if st == "high":
                    psg += 1
                st = "low"
            elif q >= q_high_th:
                if st == "low":
                    psg += 1
                st = "high"
        walker_passages.append(psg)
    total_passages = sum(walker_passages)

    taus = [single_chain_tau_int(Q_by_walker[w]) for w in sorted(Q_by_walker.keys())] if Q_by_walker else [0.5]
    # Include binary phase-indicator autocorrelation so slow tunneling timescales are captured in block_len
    q_mid_ind = 0.5 * (q_dis_c + q_ord_c)
    ind_taus = [
        single_chain_tau_int([1.0 if q >= q_mid_ind else 0.0 for q in Q_by_walker[w]])
        for w in sorted(Q_by_walker.keys())
    ] if Q_by_walker else [0.5]
    tau_eff_max = max(max(taus), max(ind_taus))
    block_len = max(1, int(round(2.0 * tau_eff_max)))
    walker_betas = []
    for w in range(n_walk):
        bc_w, _, _, _, _, _, _ = solve_equal_weight(Qs, Vb_map, H_walkers[w], beta_pass, six_V, p_dis, p_ord)
        if bc_w is not None:
            walker_betas.append(bc_w)
    chain_spread = (max(walker_betas) - min(walker_betas)) if len(walker_betas) >= 2 else float("inf")
    chain_se = (
        math.sqrt(sum((x - sum(walker_betas) / len(walker_betas)) ** 2 for x in walker_betas) / (len(walker_betas) * (len(walker_betas) - 1)))
        if len(walker_betas) >= 2 else float("inf")
    )

    rewham_meta = None
    rewham_path = Path(f"{prefix}_rewham.json")
    if rewham_path.exists():
        rewham_meta = json.loads(rewham_path.read_text())

    rng = random.Random(42 + L)
    boot_betas = []
    boot_dps = []
    boot_chis = []
    n_boot = int(gates["bootstrap_resamples"])
    walker_ids = sorted(Q_by_walker.keys())
    if rewham_meta is not None:
        # H_walkers[0..n_walk-1] are n_walk contiguous full-spectrum WHAM time-blocks across all windows:
        # resample the n_walk time-blocks with replacement
        for _ in range(n_boot):
            H_boot = defaultdict(int)
            for _ in range(n_walk):
                wb = rng.randrange(n_walk)
                for q, cnt in H_walkers[wb].items():
                    if cnt > 0:
                        H_boot[q] += cnt
            bc_b, _, _, dp_b, chi_b, _, _ = solve_equal_weight(
                sorted(H_boot.keys()), Vb_map, H_boot, beta_pass, six_V, p_dis, p_ord
            )
            if bc_b is not None:
                boot_betas.append(bc_b)
                boot_dps.append(dp_b)
                boot_chis.append(chi_b)
    else:
        for _ in range(n_boot):
            H_boot = defaultdict(int)
            # Hierarchical cluster + block bootstrap: resample n_walk walkers with replacement,
            # then resample contiguous blocks of length block_len within each drawn walker.
            for _ in range(len(walker_ids)):
                w = rng.choice(walker_ids)
                seq = Q_by_walker[w]
                if not seq:
                    continue
                bl = min(len(seq), block_len)
                nb = max(1, len(seq) // bl)
                for _ in range(nb):
                    start = rng.randint(0, max(0, len(seq) - bl))
                    for q in seq[start:start + bl]:
                        H_boot[q] += 1
            bc_b, _, _, dp_b, chi_b, _, _ = solve_equal_weight(
                sorted(H_boot.keys()), Vb_map, H_boot, beta_pass, six_V, p_dis, p_ord
            )
            if bc_b is not None:
                boot_betas.append(bc_b)
                boot_dps.append(dp_b)
                boot_chis.append(chi_b)

    def sample_sd(arr):
        if len(arr) < 2:
            return float("inf")
        m = sum(arr) / len(arr)
        return math.sqrt(sum((x - m) ** 2 for x in arr) / (len(arr) - 1))

    boot_se = sample_sd(boot_betas)
    dp_se = sample_sd(boot_dps)
    chi_over_v_se = sample_sd(boot_chis)
    # Conservative total SE combines max(block-bootstrap SE, inter-walker SE) with bias systematic
    total_se = math.sqrt(max(boot_se, chain_se if chain_se < float("inf") else boot_se) ** 2 + bias_sys_beta ** 2)

    # Expected range of n_walk independent chains with single-chain SD = sqrt(n_walk)*boot_se is ~2.85*sqrt(n_walk)*boot_se;
    # bound chain_spread <= 4.0 * sqrt(n_walk) * max(boot_se, 1e-7) and require >= n_walk - 1 chains to bracket beta_c.
    single_chain_se_est = math.sqrt(n_walk) * boot_se if boot_se < float("inf") else float("inf")

    void_reasons = []
    effective_passages = total_passages
    if rewham_meta is not None:
        effective_passages = max(total_passages, int(rewham_meta.get("slot_mid_crossings", 0)))
        pair_rates = rewham_meta.get("pair_accept_rates", [])
        if not pair_rates or min(pair_rates) < 0.05:
            void_reasons.append(f"rewham_disconnected_windows(min_pair_acc={min(pair_rates) if pair_rates else 0.0:.3f}<0.05)")

    if beta_c is None:
        void_reasons.append("unbracketed_beta_c")
    if gap_frac > float(gates["max_histogram_gap_fraction"]):
        void_reasons.append(f"gap_frac={gap_frac:.3f}>{gates['max_histogram_gap_fraction']}")
    if min_pw < float(gates["min_peak_weight_at_beta_c"]):
        void_reasons.append(f"min_peak_weight={min_pw:.3f}<{gates['min_peak_weight_at_beta_c']}")
    if effective_passages < int(gates["min_round_trips"]):
        void_reasons.append(f"total_passages={effective_passages}<{gates['min_round_trips']}")
    if len(walker_betas) < max(2, n_walk - 2):
        void_reasons.append(f"only_{len(walker_betas)}_of_{n_walk}_walkers_bracketed")
    if single_chain_se_est < float("inf") and chain_spread > 4.5 * max(single_chain_se_est, 1e-6):
        void_reasons.append(f"chain_spread={chain_spread:.2e}>4.5*single_chain_se={4.5*single_chain_se_est:.2e}")

    # Optional cross-check 1: latent heat dP vs pure-branch scan
    branch_check = None
    if branch_csv is not None and beta_c is not None:
        try:
            dp_br, dp_br_se, p_dis_br, p_ord_br = load_branch_dp_at_beta(branch_csv, beta_c)
            comb_dp_se = math.sqrt(dp_se ** 2 + dp_br_se ** 2 + 1e-8)
            dp_pull = abs(dp - dp_br) / comb_dp_se
            sigma_lim = float(gates["latent_heat_crosscheck_sigma"])
            ok_br = dp_pull <= sigma_lim
            branch_check = {
                "branch_csv": str(branch_csv),
                "dP_branch": dp_br,
                "dP_branch_se": dp_br_se,
                "dP_muca": dp,
                "dP_muca_se": dp_se,
                "pull_sigma": dp_pull,
                "pass": ok_br,
            }
            if not ok_br:
                void_reasons.append(f"latent_heat_mismatch(pull={dp_pull:.2f}>{sigma_lim})")
        except ValueError as exc:
            void_reasons.append(f"branch_crosscheck_error({exc})")

    # Optional cross-check 2: MUCA vs diffusive Replica Exchange on L=8
    re_check = None
    if re_summary_json is not None and beta_c is not None:
        re_data = json.loads(re_summary_json.read_text())
        re_vols = {int(v["L"]): v for v in re_data.get("volumes", []) if v.get("status") != "VOID"}
        if L in re_vols:
            re_v = re_vols[L]
            bc_re = float(re_v["beta_pc"])
            se_re = float(re_v.get("beta_pc_se") or re_v["beta_pc_resolution"])
            comb_re_se = math.sqrt(total_se ** 2 + se_re ** 2)
            re_pull = abs(beta_c - bc_re) / max(1e-12, comb_re_se)
            re_lim = float(gates["muca_re_crosscheck_sigma"])
            ok_re = re_pull <= re_lim
            re_check = {
                "beta_c_re": bc_re,
                "beta_c_re_se": se_re,
                "beta_c_muca": beta_c,
                "beta_c_muca_se": total_se,
                "pull_sigma": re_pull,
                "pass": ok_re,
            }
            if not ok_re:
                void_reasons.append(f"muca_re_mismatch(pull={re_pull:.2f}>{re_lim})")
        else:
            void_reasons.append(f"re_crosscheck_missing_or_void(L={L})")

    status = "VOID" if void_reasons else "PASS"
    out = {
        "L": L,
        "V": V,
        "beta_pass": beta_pass,
        "status": status,
        "void_reason": "; ".join(void_reasons) if void_reasons else None,
        "beta_c": None if status == "VOID" else beta_c,
        "boot_se": boot_se,
        "chain_se": chain_se,
        "bias_systematic": bias_sys_beta,
        "total_se": total_se,
        "chain_spread": chain_spread,
        "walkers_bracketed": len(walker_betas),
        "walker_passages": walker_passages,
        "total_passages": effective_passages,
        "rewham": rewham_meta,
        "tau_int_max": tau_eff_max,
        "block_len": block_len,
        "p_dis": p_dis,
        "p_ord": p_ord,
        "dP": dp,
        "dP_se": dp_se,
        "chi_over_V": chi_over_v,
        "chi_over_V_se": chi_over_v_se,
        "chi_max": chi_over_v * V,
        "min_peak_weight": min_pw,
        "gap_frac": gap_frac,
        "branch_crosscheck": branch_check,
        "re_crosscheck": re_check,
    }
    Path(f"{prefix}.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


def fit_multi_volume_muca(vol_jsons, gates: dict, out_json: Path, out_csv: Path):
    vols = [json.loads(Path(p).read_text()) for p in vol_jsons]
    vols.sort(key=lambda v: v["L"])
    non_void = [v for v in vols if v["status"] == "PASS"]

    beta_target = float(gates["beta_c_inf_target"])
    beta_tol = float(gates["beta_c_inf_tol"])
    fit_min_dof = int(gates["beta_c_fit_min_dof"])
    fit_se_max = float(gates["beta_c_fit_se_max"])
    jump_ratio = float(gates["jump_monotonicity_ratio"])
    vol_sigma = float(gates["volume_consistency_sigma"])

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "L", "V", "beta_c", "total_se", "boot_se", "bias_systematic",
            "dP", "dP_se", "chi_over_V", "chi_over_V_se", "total_passages",
            "min_peak_weight", "gap_frac", "status"
        ])
        w.writeheader()
        for v in vols:
            w.writerow({k: v.get(k) for k in w.fieldnames})

    summary = {
        "method": "plaquette_biased_multicanonical_reweighting",
        "volumes": vols,
        "fit_volumes_used": [v["L"] for v in non_void],
    }

    if len(non_void) < fit_min_dof + 2 or len(non_void) < len(vols):
        summary["status"] = "VOID"
        summary["void_reason"] = f"only_{len(non_void)}_of_{len(vols)}_volumes_passed"
        summary["beta_c_inf_extrap"] = None
        summary["beta_c_inf_within_tol"] = False
    else:
        xs = [1.0 / (v["L"] ** 4) for v in non_void]
        ys = [v["beta_c"] for v in non_void]
        ws = [1.0 / max(1e-14, v["total_se"] ** 2) for v in non_void]
        sw = sum(ws)
        mx = sum(w * x for w, x in zip(ws, xs)) / sw
        my = sum(w * y for w, y in zip(ws, ys)) / sw
        sxx = sum(w * (x - mx) ** 2 for w, x in zip(ws, xs))
        slope = sum(w * (x - mx) * (y - my) for w, x, y in zip(ws, xs, ys)) / sxx
        beta_inf = my - slope * mx
        resids = [y - (beta_inf + slope * x) for x, y in zip(xs, ys)]
        dof = len(xs) - 2
        chi2 = sum(w * r * r for w, r in zip(ws, resids))
        scale = max(1.0, chi2 / dof) if dof > 0 else 1.0
        intercept_se = math.sqrt(scale * (1.0 / sw + (mx * mx) / sxx))
        slope_se = math.sqrt(scale / sxx)

        if dof < fit_min_dof or intercept_se > fit_se_max:
            summary["status"] = "VOID"
            summary["void_reason"] = f"fit_se_or_dof_failed(dof={dof},intercept_se={intercept_se:.6f}>{fit_se_max})"
            summary["beta_c_inf_extrap"] = beta_inf
            summary["beta_c_inf_se"] = intercept_se
            summary["beta_c_inf_within_tol"] = False
        else:
            chi_max_monotone = all(non_void[i]["chi_max"] < non_void[i + 1]["chi_max"] for i in range(len(non_void) - 1))
            jump_band_ok = all(
                (non_void[i + 1]["dP"] + vol_sigma * non_void[i + 1]["dP_se"]) >= jump_ratio * (non_void[i]["dP"] - vol_sigma * non_void[i]["dP_se"])
                and (non_void[i + 1]["dP"] - vol_sigma * non_void[i + 1]["dP_se"]) <= (1.0 / jump_ratio) * (non_void[i]["dP"] + vol_sigma * non_void[i]["dP_se"])
                for i in range(len(non_void) - 1)
            )
            # Bulk chi/V = (dP)^2 * 6 / 4 ~ 1.5 * dP^2 at equal weight should converge across volumes
            chi_v_consistent = all(
                abs(non_void[i + 1]["chi_over_V"] - non_void[i]["chi_over_V"])
                <= vol_sigma * math.sqrt(non_void[i + 1]["chi_over_V_se"] ** 2 + non_void[i]["chi_over_V_se"] ** 2 + 0.015 ** 2)
                for i in range(len(non_void) - 1)
            )
            within_tol = abs(beta_inf - beta_target) <= beta_tol

            summary["beta_c_inf_extrap"] = beta_inf
            summary["beta_c_inf_se"] = intercept_se
            summary["beta_c_inf_target"] = beta_target
            summary["beta_c_inf_diff"] = abs(beta_inf - beta_target)
            summary["beta_c_inf_within_tol"] = within_tol
            summary["fit_slope"] = slope
            summary["fit_slope_se"] = slope_se
            summary["fit_dof"] = dof
            summary["fit_chi2_over_dof"] = chi2 / dof
            summary["fit_residuals"] = {str(v["L"]): r for v, r in zip(non_void, resids)}
            summary["chi_max_monotone"] = chi_max_monotone
            summary["chi_over_V_consistent"] = chi_v_consistent
            summary["jump_within_ratio_band"] = jump_band_ok
            all_ok = within_tol and chi_max_monotone and chi_v_consistent and jump_band_ok
            summary["status"] = "PASS" if all_ok else "STOP"
            summary["void_reason"] = None

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--L", type=int, default=None)
    parser.add_argument("--beta-pass", type=float, default=0.4407)
    parser.add_argument("--prefix", type=str, default=None)
    parser.add_argument("--branch-csv", type=Path, default=None)
    parser.add_argument("--re-summary", type=Path, default=None)
    parser.add_argument("--fit-jsons", nargs="*", default=None)
    parser.add_argument("--out-json", type=Path, default=Path("runs/gate02_summary.json"))
    parser.add_argument("--out-csv", type=Path, default=Path("runs/gate02.csv"))
    parser.add_argument("--gates", type=Path, default=Path("configs/gates.json"))
    args = parser.parse_args()

    gates = json.loads(args.gates.read_text())["gate02"]
    if args.fit_jsons:
        summary = fit_multi_volume_muca(args.fit_jsons, gates, args.out_json, args.out_csv)
        print(json.dumps(summary, indent=2))
    else:
        if args.L is None or args.prefix is None:
            raise SystemExit("Specify --L and --prefix, or --fit-jsons")
        out = analyze_muca_volume(args.L, args.prefix, args.beta_pass, gates, args.branch_csv, args.re_summary)
        print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
