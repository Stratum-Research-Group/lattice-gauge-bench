"""Basis-subset and rcond sensitivity check on 2.509 20x22^3 a1pp (originally run inline)."""

import glob
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import blocked_covariance_fit as bcf
from su2_spectroscopy import folded_correlator_jk, load_su2_meas_bins, make_jackknife_blocks


def main() -> None:
    paths = sorted(Path(p) for p in glob.glob("build/su2_gate06_runs/meas_2509_20x22_c*_n500_s2.bin"))
    data = load_su2_meas_bins(paths)
    blocks = make_jackknife_blocks(int(data["n_meas"]), n_blocks=max(10, int(data["n_meas"]) // 20))
    Lt, L = int(data["Lt"]), int(data["L"])
    a1 = data["a1_ops"]

    subsets = {
        "full_15op": list(range(15)),
        "contractible_12op": [lv * 5 + j for lv in range(3) for j in range(4)],
        "level0_5op": list(range(0, 5)),
        "level1_5op": list(range(5, 10)),
        "level2_5op": list(range(10, 15)),
    }
    for name, idxs in subsets.items():
        cf, cjk = folded_correlator_jk(a1[:, idxs, :], blocks, subtract_vac=True)
        v0 = bcf.ground_state_vector(cf, 0, 1, rcond=0.02)
        res = bcf.analyse(bcf.project(cf, v0), bcf.project(cjk, v0), Lt, L, [2], Lt // 2 - 1, name, states=1)
        r = res["rows"][0]
        print(f"{name:18s}  chi2/dof={r['chi2_per_dof']:.2f}  a*m={r['a_Ew']:.4f} +- {r['a_Ew_se']:.4f}")

    cf, cjk = folded_correlator_jk(a1, blocks, subtract_vac=True)
    for rc in [0.01, 0.02, 0.05]:
        v0 = bcf.ground_state_vector(cf, 0, 1, rcond=rc)
        res = bcf.analyse(bcf.project(cf, v0), bcf.project(cjk, v0), Lt, L, [2], Lt // 2 - 1, f"rc={rc}", states=1)
        r = res["rows"][0]
        print(f"rcond={rc:<12.2f}  chi2/dof={r['chi2_per_dof']:.2f}  a*m={r['a_Ew']:.4f} +- {r['a_Ew_se']:.4f}")


if __name__ == "__main__":
    main()
