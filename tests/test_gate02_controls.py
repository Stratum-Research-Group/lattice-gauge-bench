#!/usr/bin/env python3
"""
Negative-control and config-coverage unit tests for Phase 1-2 (`gate01`, `gate02`):
1. Zero unread keys in `configs/gates.json` across `Makefile`, `tests/`, and `analysis/`.
2. Frozen-data negative control -> `VOID` in `gate02_analysis.py`.
3. 12 seeds of i.i.d. uniform `[0.48, 0.93]` random noise (even with wide ladder & round trips) -> all 12 `VOID`.
4. Single-phase non-crossing monotone drift -> `VOID`.
5. Narrow ladder (`span < 2 * beta_c_inf_tol`) -> `VOID`.
6. `muca_analysis.py` refuses `CONTAMINATED` branch CSV rows near `beta_c` -> `VOID`.
7. `muca_analysis.py` marks disconnected bimodal histogram (`gap_frac > 0.20`, 0 tunnelings) -> `VOID`.
"""
import csv
import json
import random
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "analysis"))

import gate02_analysis  # noqa: E402
import muca_analysis  # noqa: E402


def test_zero_unread_gate_keys():
    gates_doc = json.loads((ROOT / "configs/gates.json").read_text())
    assert set(gates_doc.keys()) == {"gate01", "gate02"}, f"Unexpected top-level gates: {set(gates_doc.keys())}"

    haystack = "\n".join([
        (ROOT / "Makefile").read_text(),
        (ROOT / "analysis/gate02_analysis.py").read_text(),
        (ROOT / "analysis/muca_analysis.py").read_text(),
    ])
    missing = []
    for section, kv in gates_doc.items():
        for key in kv.keys():
            if key == "description":
                continue
            if f'"{key}"' not in haystack and f"'{key}'" not in haystack:
                missing.append(f"{section}.{key}")
    assert not missing, f"Unread keys in configs/gates.json: {missing}"


def _write_re_csv(path: Path, L: int, betas, n_sweeps: int, n_rep: int, plaq_fn, route_fn):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["L", "sweep", "replica", "beta", "mean_plaq"])
        for sw in range(n_sweeps):
            for r in range(n_rep):
                bi = route_fn(sw, r, len(betas))
                b = betas[bi]
                p = plaq_fn(sw, r, b)
                w.writerow([L, sw, r, f"{b:.8f}", f"{p:.8f}"])


def test_frozen_dynamics_is_void(gates, tmp_dir: Path):
    betas = [0.43930 + 0.00015 * i for i in range(20)]
    p = tmp_dir / "frozen_L8.csv"
    _write_re_csv(
        p, L=8, betas=betas, n_sweeps=300, n_rep=20,
        plaq_fn=lambda sw, r, b: 0.9144 if (r % 2 == 0) else 0.4997,
        route_fn=lambda sw, r, nb: (r + sw) % nb,
    )
    res = gate02_analysis.analyze_volume(p, gates)
    assert res["status"] == "VOID", f"Frozen data must be VOID, got {res}"
    assert "frozen_dynamics" in res["void_reason"]


def test_12_seeds_uniform_noise_all_void(gates, tmp_dir: Path):
    betas = [0.43930 + 0.00015 * i for i in range(20)]
    for seed in range(1, 13):
        rng = random.Random(10000 + seed)
        p = tmp_dir / f"noise_seed{seed}.csv"
        _write_re_csv(
            p, L=8, betas=betas, n_sweeps=400, n_rep=20,
            plaq_fn=lambda sw, r, b, _rng=rng: _rng.uniform(0.48, 0.93),
            route_fn=lambda sw, r, nb: (r + sw) % nb,
        )
        res = gate02_analysis.analyze_volume(p, gates)
        assert res["status"] == "VOID", f"Uniform noise seed {seed} passed! {res}"


def test_single_phase_drift_is_void(gates, tmp_dir: Path):
    betas = [0.43930 + 0.00015 * i for i in range(20)]
    rng = random.Random(777)
    p = tmp_dir / "single_phase.csv"
    # Smooth unimodal linear drift without first-order bimodality (chi_max tiny, valley dense)
    _write_re_csv(
        p, L=8, betas=betas, n_sweeps=400, n_rep=20,
        plaq_fn=lambda sw, r, b: 0.48 + 4.0 * (b - 0.43930) + rng.gauss(0.0, 0.002),
        route_fn=lambda sw, r, nb: (r + sw) % nb,
    )
    res = gate02_analysis.analyze_volume(p, gates)
    assert res["status"] == "VOID", f"Single-phase unimodal drift must be VOID, got {res}"


def test_narrow_ladder_is_void(gates, tmp_dir: Path):
    # Old 3e-5 ladder spanning only 0.00057 (< 2 * 0.0005 = 0.0010)
    betas = [0.44040 + 0.00003 * i for i in range(20)]
    rng = random.Random(999)
    p = tmp_dir / "narrow.csv"
    _write_re_csv(
        p, L=8, betas=betas, n_sweeps=300, n_rep=20,
        plaq_fn=lambda sw, r, b: (0.91 + rng.gauss(0, 0.005)) if b > 0.44068 else (0.50 + rng.gauss(0, 0.005)),
        route_fn=lambda sw, r, nb: (r + sw) % nb,
    )
    res = gate02_analysis.analyze_volume(p, gates)
    assert res["status"] == "VOID", f"Narrow ladder must be VOID, got {res}"
    assert "narrow_ladder" in res["void_reason"]


def test_muca_contaminated_branch_and_gapped_histogram_void(gates, tmp_dir: Path):
    # 1. Contaminated branch CSV must raise ValueError
    br_csv = tmp_dir / "branch_bad.csv"
    with open(br_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["L", "beta", "branch", "seed", "therm", "sweeps", "P", "jk_se", "crossings", "status", "wall_sec"])
        w.writerow([8, "0.4400", "ordered", 1, 100, 5000, "0.9100", "0.0005", 1, "CONTAMINATED", "0.1"])
        w.writerow([8, "0.4420", "ordered", 1, 100, 5000, "0.9150", "0.0005", 0, "OK", "0.1"])
        w.writerow([8, "0.4400", "disordered", 2, 100, 5000, "0.5000", "0.0005", 0, "OK", "0.1"])
        w.writerow([8, "0.4420", "disordered", 2, 100, 5000, "0.5050", "0.0005", 0, "OK", "0.1"])

    raised = False
    try:
        muca_analysis.load_branch_dp_at_beta(br_csv, 0.4407)
    except ValueError as exc:
        raised = "CONTAMINATED" in str(exc)
    assert raised, "load_branch_dp_at_beta must reject CONTAMINATED rows near beta_c"

    # 2. Gapped non-tunneling MUCA histogram -> VOID
    prefix = str(tmp_dir / "gapped_L8")
    six_V = 6 * (8 ** 4)
    n_walk = int(gates["production_walkers"])
    with open(f"{prefix}_H.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["bin", "Q", "Vb", "Vb_prev1", "Vb_prev2", "H_pooled"] + [f"H{i}" for i in range(n_walk)])
        for q, cnt_even, cnt_odd in [(int(0.50 * six_V), 1000, 0), (int(0.91 * six_V), 0, 1000)]:
            b = (q + six_V) // 2
            hs = [cnt_even if (i % 2 == 0) else cnt_odd for i in range(n_walk)]
            w.writerow([b, q, "0.0", "0.0", "0.0", sum(hs)] + hs)
    with open(f"{prefix}_Q.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["walker", "sweep", "Q"])
        for i in range(n_walk):
            q = int(0.50 * six_V) if (i % 2 == 0) else int(0.91 * six_V)
            for sw in range(100):
                w.writerow([i, sw, q])

    out = muca_analysis.analyze_muca_volume(8, prefix, 0.4407, gates)
    assert out["status"] == "VOID", f"Gapped non-tunneling MUCA must be VOID, got {out}"
    assert "gap_frac" in out["void_reason"] or "total_passages" in out["void_reason"]


def main():
    gates = json.loads((ROOT / "configs/gates.json").read_text())["gate02"]
    test_zero_unread_gate_keys()
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        test_frozen_dynamics_is_void(gates, tmp)
        test_12_seeds_uniform_noise_all_void(gates, tmp)
        test_single_phase_drift_is_void(gates, tmp)
        test_narrow_ladder_is_void(gates, tmp)
        test_muca_contaminated_branch_and_gapped_histogram_void(gates, tmp)
    print("gate02_controls: PASS (0 unread config keys; frozen, 12x uniform noise, single-phase, narrow-ladder, contaminated-branch, gapped-MUCA all VOID)")


if __name__ == "__main__":
    main()
