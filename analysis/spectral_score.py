#!/usr/bin/env python3
"""Blind spectral-function scorer against pre-registered resolution criteria."""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np


def find_peaks(omega: np.ndarray, rho: np.ndarray) -> list[tuple[float, float]]:
    """Return local maxima (omega_peak, height) in interior."""
    peaks = []
    for i in range(1, len(rho) - 1):
        if rho[i] > rho[i - 1] and rho[i] > rho[i + 1] and rho[i] > 1e-12:
            peaks.append((float(omega[i]), float(rho[i]), i))
    # Sort by height descending
    peaks.sort(key=lambda x: x[1], reverse=True)
    return peaks


def check_bimodal(omega: np.ndarray, rho: np.ndarray) -> tuple[bool, float | None, float | None]:
    peaks = find_peaks(omega, rho)
    if len(peaks) < 2:
        return False, (peaks[0][0] if peaks else None), None
    # Take two tallest peaks, order by omega
    top2 = sorted(peaks[:2], key=lambda x: x[0])
    (w1, h1, i1), (w2, h2, i2) = top2
    if i2 <= i1 + 1:
        return False, w1, None
    valley = float(np.min(rho[i1 : i2 + 1]))
    if valley < 0.5 * min(h1, h2):
        return True, w1, w2
    return False, w1, None


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    out_dir = root / "out" / "spectral_blind"
    with open(out_dir / "truth.json") as f:
        truth = json.load(f)
    with open(out_dir / "reconstructions.json") as f:
        rec = json.load(f)

    rec_map = {r["id"]: r for r in rec["results"]}
    scorecard = []

    print(f"{'Case ID':<28} {'Method':<15} {'Bimodal%':>8} {'Acc%':>8} {'FP%':>8} {'Verdict':>10}")
    print("-" * 82)

    for case in truth["cases"]:
        cid = case["id"]
        r = rec_map[cid]
        omega = np.array(r["omega_vals"], dtype=np.float64)
        is_1state = case["m2"] is None

        for method in ("tikhonov", "backus_gilbert"):
            trials = r[method]
            n = len(trials)
            bimodal_cnt = 0
            acc_cnt = 0
            for rho_list in trials:
                rho = np.array(rho_list, dtype=np.float64)
                bim, m1_hat, m2_hat = check_bimodal(omega, rho)
                if bim:
                    bimodal_cnt += 1
                    if not is_1state and m1_hat is not None and m2_hat is not None:
                        e1 = abs(m1_hat - case["m1"]) / case["m1"]
                        e2 = abs(m2_hat - case["m2"]) / case["m2"]
                        if e1 <= 0.15 and e2 <= 0.15:
                            acc_cnt += 1

            bim_rate = bimodal_cnt / n
            acc_rate = acc_cnt / n
            if is_1state:
                fp_rate = bim_rate
                verdict = "PASS" if fp_rate <= 0.10 else "FAIL"
                print(f"{cid:<28} {method:<15} {'-':>8} {'-':>8} {fp_rate*100:>7.1f}% {verdict:>10}")
            else:
                verdict = "RESOLVED" if (bim_rate >= 0.80 and acc_rate >= 0.80) else "UNRESOLVED"
                print(f"{cid:<28} {method:<15} {bim_rate*100:>7.1f}% {acc_rate*100:>7.1f}% {'-':>8} {verdict:>10}")

            scorecard.append({
                "id": cid,
                "method": method,
                "is_1state": is_1state,
                "bimodal_rate": bim_rate,
                "accuracy_rate": acc_rate if not is_1state else None,
                "false_positive_rate": bim_rate if is_1state else None,
                "verdict": verdict,
            })

    with open(out_dir / "scorecard.json", "w") as f:
        json.dump({"scorecard": scorecard}, f, indent=2)


if __name__ == "__main__":
    main()
