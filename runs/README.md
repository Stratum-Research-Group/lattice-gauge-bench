# Run Manifests & Reproducibility Log

All results below were generated from ISO C17 binaries compiled with `gcc -std=c17 -O3 -Wall -Wextra -Werror -fopenmp` on 12 hardware threads (`avx512vpopcntdq`). Raw multi-megabyte time-series (`*_Q.csv`, `*_H.csv`, `z2_L*_ts.csv`) are git-ignored and reproduced deterministically from the exact commands and seeds below; all gate summary JSONs, pure-branch CSVs, and REWHAM swap manifests are tracked in `runs/`.

## 1. Phase 1 — Kernel Equivalence & Detailed Balance (`gate01`)

```bash
make all && ./build/test_gate01 runs/gate01.json
```
- **Result (`runs/gate01.json`)**: `PASS` (`isa_measurement = avx512vpopcntdq`, `proposed_updates = 1,081,600`, `disagreements = 0`, `threshold_max_rel_err = 0.0`, `empirical_max_z = 1.554 < 3.0` across all 7 $\Delta S$ buckets at $\beta \in \{0.0, 0.44, 0.50\}$).

## 2. Phase 2 / 2b — 4D $\mathbb{Z}_2$ First-Order Transition (`gate02`)

### A. Pure-Branch Hysteresis Anchors (`z2_branch`, zero-crossing `OK` enforcement)
```bash
./build/z2_branch --L 6  --therm 1500 --sweeps 5000 --seed 4006 --out runs/branch_L6.csv
./build/z2_branch --L 8  --therm 1500 --sweeps 5000 --seed 4001 --out runs/branch_L8.csv
./build/z2_branch --L 10 --therm 1500 --sweeps 5000 --seed 4010 --out runs/branch_L10.csv
./build/z2_branch --L 12 --therm 1500 --sweeps 5000 --seed 4012 --out runs/branch_L12.csv
./build/z2_branch --L 16 --therm 1000 --sweeps 5000 --seed 4016 --out runs/branch_L16.csv
```

### B. Diffusive Replica-Exchange vs Multicanonical Cross-Check (`L = 4`)
On $L \ge 6$, periodic 4D $\mathbb{Z}_2$ gauge theory traps topologically non-contractible center-vortex sheets across canonical $\beta$-parallel-tempering (`0` cross-phase tunnelings, flagged `VOID` by `gate02_analysis.py`). On $L = 4$ ($V = 256$), canonical RE diffuses and tunnels cleanly, providing an independent algorithm cross-check against `z2_muca`:
```bash
./build/z2_scan --L 4 --n-rep 12 --beta-min 0.4110 --beta-step 0.0050 --therm 300 --sweeps 30000 --seed 1337 --out runs/z2_L4_ts.csv
python3 analysis/gate02_analysis.py runs/z2_L4_ts.csv --out-csv runs/gate02_re_L4.csv --out-json runs/gate02_re_L4.json
./build/z2_muca --L 4 --beta 0.43300 --p-dis 0.45 --p-ord 0.90 --wl-sweeps 4000 --seed 5004 --prefix runs/muca_L4
python3 analysis/muca_analysis.py --L 4 --beta-pass 0.43300 --prefix runs/muca_L4 --re-summary runs/gate02_re_L4.json
```
- **Cross-check (`runs/muca_L4.json`)**: `PASS` ($\beta_c^{\text{RE}}(4) = 0.43772(144)$ vs $\beta_c^{\text{MUCA}}(4) = 0.43721(31)$, `pull = 0.346 sigma <= 3.0`).

### C. Multicanonical & MUCA-REWHAM Volume Ladder (`L = 6, 8, 10, 12` `PASS`; `L = 16` documented `VOID`)
```bash
# L=6 and L=8 single-window multicanonical
./build/z2_muca --L 6 --beta 0.43950 --wl-sweeps 8000  --seed 5006 --prefix runs/muca_L6
python3 analysis/muca_analysis.py --L 6 --beta-pass 0.43950 --prefix runs/muca_L6 --branch-csv runs/branch_L6.csv

./build/z2_muca --L 8 --beta 0.44055 --branch-csv runs/branch_L8.csv --wl-sweeps 15000 --seed 5001 --prefix runs/muca_L8
python3 analysis/muca_analysis.py --L 8 --beta-pass 0.44055 --prefix runs/muca_L8 --branch-csv runs/branch_L8.csv

# L=10 and L=12 Replica-Exchange Windowed Multicanonical + WHAM (warm-started from smaller L)
./build/z2_muca --L 10 --beta 0.44061 --branch-csv runs/branch_L10.csv --init-vb-csv runs/muca_L8_H.csv --init-vb-L 8 --init-vb-beta 0.44055 --umbrella-windows 14 --max-passes 0 --prod-sweeps 20000 --seed 5010 --prefix runs/muca_L10_w1
./build/z2_muca --L 10 --beta 0.44061 --branch-csv runs/branch_L10.csv --init-vb-csv runs/muca_L10_w1_H.csv --init-vb-L 10 --init-vb-beta 0.44061 --umbrella-windows 14 --max-passes 0 --prod-sweeps 24000 --seed 6010 --prefix runs/muca_L10
python3 analysis/muca_analysis.py --L 10 --beta-pass 0.44061 --prefix runs/muca_L10 --branch-csv runs/branch_L10.csv

./build/z2_muca --L 12 --beta 0.44065 --branch-csv runs/branch_L12.csv --init-vb-csv runs/muca_L8_H.csv --init-vb-L 8 --init-vb-beta 0.44055 --wl-sweeps 25000 --seed 5012 --prefix runs/muca_L12_w1
./build/z2_muca --L 12 --beta 0.44065 --branch-csv runs/branch_L12.csv --init-vb-csv runs/muca_L12_w1_H.csv --init-vb-L 12 --init-vb-beta 0.44065 --pass-sweeps 8000 --max-passes 10 --prod-sweeps 36000 --seed 7012 --prefix runs/muca_L12_w2
./build/z2_muca --L 12 --beta 0.44065 --branch-csv runs/branch_L12.csv --init-vb-csv runs/muca_L12_w2_H.csv --init-vb-L 12 --init-vb-beta 0.44065 --umbrella-windows 16 --max-passes 0 --prod-sweeps 18000 --seed 1012 --prefix runs/muca_L12
python3 analysis/muca_analysis.py --L 12 --beta-pass 0.44065 --prefix runs/muca_L12 --branch-csv runs/branch_L12.csv

# Multi-volume 1/L^4 continuum extrapolations
python3 analysis/muca_analysis.py --fit-jsons runs/muca_L8.json runs/muca_L10.json runs/muca_L12.json --out-json runs/gate02_summary.json --out-csv runs/gate02.csv
python3 analysis/muca_analysis.py --fit-jsons runs/muca_L6.json runs/muca_L8.json runs/muca_L10.json runs/muca_L12.json --out-json runs/gate02_4vol_summary.json --out-csv runs/gate02_4vol.csv
```

| Volume | Status | $\beta_c(L)$ | Total SE | $\Delta P(L)$ | Branch Pull | $\chi_{\max}(L)$ | $\chi_{\max}/V$ | Passages | `gap_frac` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `L=6` | `PASS` | `0.439997` | `9.4e-5` | `0.41454(60)` | `0.044 sigma` | `336.6` | `0.2597` | `121` | `0.000` |
| `L=8` | `PASS` | `0.440467` | `6.6e-5` | `0.41412(38)` | `0.095 sigma` | `1056.2` | `0.2579` | `15` | `0.000` |
| `L=10` | `PASS` | `0.440568` | `3.7e-5` | `0.41492(97)` | `0.230 sigma` | `2584.9` | `0.2585` | `40` | `0.000` |
| `L=12` | `PASS` | `0.440675` | `2.4e-6` | `0.41370(24)` | `0.028 sigma` | `5325.9` | `0.2568` | `7` | `0.000` |
| `L=16` | `VOID` *(retained)* | — | — | `0.41404(17)` | `0.071 sigma` | `16854.3` | `0.2572` | `6` | `0.019` |

*(Note on `L=16`: `runs/muca_L16.json` is retained honestly as `VOID` because 1D $Q$-biasing hits a first-order 4D droplet $\leftrightarrow$ cylinder topological seam at $P \approx 0.565$ where 5 of 35 adjacent REWHAM pairs had `0.0` swap rate; it is excluded from the `PASS` fits rather than waiving `rewham_disconnected_windows`.)*

- **3-volume fit (`L = 8, 10, 12`, `dof = 1`, `runs/gate02_summary.json`)**: `PASS` — $\beta_c(\infty) = 0.440735(19)$ (`|diff| = 4.84e-5 <= 5e-4` vs exact $\frac{1}{2}\ln(1+\sqrt{2}) = 0.4406868$), $\chi^2/\text{dof} = 1.67$.
- **4-volume fit (`L = 6, 8, 10, 12`, `dof = 2`, `runs/gate02_4vol_summary.json`)**: `PASS` — $\beta_c(\infty) = 0.440722(7)$ (`|diff| = 3.55e-5 <= 5e-4`), $\chi^2/\text{dof} = 1.28$.

## 3. Single-Beta Ensemble Validation (`validate_ensemble.py`)
```bash
./build/z2_scan --L 8 --n-rep 8 --single-beta 0.4407 --therm 200 --sweeps 1200 --seed 1337 --out runs/z2_L8_single.csv
python3 analysis/validate_ensemble.py runs/z2_L8_single.csv --beta 0.4407 --out-dir runs/validation_L8
```
