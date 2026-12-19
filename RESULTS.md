# SU(2) Lattice Gauge Benchmark & Formalization Results

**Verified baseline**: `999d0cb` (`tests/test_su2_prereg_lock.py`: `PASS`, `0` waivers, `configs/su2.json` SHA-256 `2e07dba58c3d8a42d54a92ac7b5e88e9d6cae9c690c8149edf72f3b3d13bb2dc`), plus the extra `16,000` measurements in `build/su2_diag_2509_20x26_extra.bin` (combined `32,000` measurements on `2.509_20x26^3`).

## 1. Empirical Gates (`gate03`–`gate06`)
- **`gate03`, `gate04`, `gate05`**: `PASS` (`runs/su2_gate03.json`, `runs/su2_gate04.json`, `runs/su2_gate05.json`).
- **`gate06`** (`runs/su2_gate06.json`, `32,000` sweeps at $\beta=2.509$, `39,000` sweeps at $\beta=2.600$):
  - `published_a_m0_match_2.600_30^4`: `PASS` (with `t_min_start=2`, matching `30x36^3`).
  - `two_volume_contamination_null_test` & `two_volume_a_sqrt_sigma_null_test` ($\beta=2.509, 2.600$): `PASS`.
  - **Stated limitations**:
    1. **`20x26^3` `a_m0_rel_se` (`2.52%` vs `2.0%` target in `su2_gate06.json`)**: limited by effective sample size at `32,000` sweeps (`t=3, 4, 5` carrying SEs of `0.027`, `0.057`, `0.102`). In the `64,000`-sweep (`32,000`-measurement) follow-up, `rel_se` is resolved to `0.85%` (`a_m0 = 0.68022 ± 0.00578`, `2.97σ` vs `0.6563 ± 0.0056`, passing `< 3.0σ` by `0.03σ`), and `a_sqrt_sigma(t=2..4) = 0.17938 ± 0.00109` (`-0.40%`, `-0.66σ` vs `0.1801`).
    2. **$a\sqrt{\sigma}$ at $\beta=2.600$ (`3.51σ` on `30^4`)**: at `t_min=2`, both `30^4` (`t=2..9`) and `30x36^3` (`t=2..4`) sit `+1.1%` to `+2.2%` above `0.13283`. Testing `t_min_start = 3, 4` on the existing chunks shows monotonic drainage on `30x36^3` (`+1.02%` at `t=2` $\to$ `+0.34%` at `t=3` $\to$ `-0.14%` at `t=4`), consistent with excited-state contamination draining out, while on `30^4` the error bars nearly quintuple (`±0.00069` $\to$ `±0.00108` $\to$ `±0.00323`, making `t=4` a `1.3σ` measurement that cannot resolve the trend). Per the pre-registered rule, `t=2` is retained as the primary extraction and both sets are reported.
    - **Cross-coupling diagnostic ($\beta = 2.550$, `24^4`, `3,000` measurements)**: $a\sqrt{\sigma} = 0.15590 \pm 0.00179$ (`-0.72%`, `-0.63σ` vs 2-loop $+ c/\beta$ interpolation `0.15703`; `-0.50%`, `-0.44σ` vs 4-point flexible `2-loop + c1/β + c2/β²` fit `0.15669`), $a m_0 = 0.57818 \pm 0.02492$, $R_0 = 3.7086$. With `2.509_20x26^3` at `-0.40%` (`-0.66σ`) and `2.550_24^4` at `-0.50%` (`-0.44σ`), both $\beta=2.509$ and $\beta=2.550$ sit within `1σ` of the published $a(\beta)$ curve; only $\beta=2.600$ sits `+1.1%`–`+2.2%` high. Finite-volume $L\sqrt{\sigma}$ scaling is excluded as the explanation for the $\beta=2.600$ offset, though absolute values at $L\sqrt{\sigma} \approx 4$ may still carry a small common volume bias.
    3. **`m2_over_m0_diagnostic`**: slice-sensitive to the `extract_plateau` tail-slice guard (`1.25` retained so passing extractions are undisturbed).

## 2. Lean 4 + Mathlib4 Formalization (`lean/LatticeGauge/`)
- **21 modules** (`0 sorry`, `0` custom axioms), built and verified in CI (`.github/workflows/ci.yml`).
- Formalizes the conditional chain from $SU(2)$ gauge invariance, OS reflection positivity, transfer matrix, and Balaban block-RG stability to Wightman reconstruction, with the unsolved $\beta \to \infty$ IR mass gap isolated in `IRMassGapConjecture.lean` (quantified deliberately over the weak-coupling regime `0 < a ≤ a₀`, since uniform continuum-style clustering is not expected to hold at arbitrary strong coupling).

## 3. `gate07` Status
- `gate07` ($\beta=2.700$, `40^4` & `40x48^3`) is **blocked by its pre-registered precondition** (`su2_gate06.json status='STOP'`) rather than by compute (`42.77` h projected vs `48.0` h budget in `configs/SU2_PREREGISTRATION.md`), and is not overridden.

## 4. Subvolume Susceptibility ($\chi_{\mathrm{sub}}$) & Correlation Volume ($V_c$)
- **Controls (`beta = 2.5090`, `T = 26`, `nconf = 16,000`)**:
  - Fixed `L_sub = 4` across `V = [4096, 8000, 13824]` (`16^3`, `20^3`, `24^3`): `chi4_peak = [0.0120, 0.0120, 0.0121]` at `t* = 6` (`data exponent p = 0.00 ± 0.01`, `null exponent q = 0.00 ± 0.00`), `14%`–`15%` above the 50-seed scrambled floor (`z_c = 20.98, 25.12, 23.54`), with block-to-block spread `R ~ 1` at `B = 8`.
  - Fixed `N_sub = 64` across `L_sub = [4, 5, 6]`: `chi4_peak = [0.0120, 0.0124, 0.0122]` (`p(L_sub) = 0.04 ± 0.04`).
- **Correlation volume (`L_sub = 1`, `26x16^3`)**: `Var(q(x)) = 0.007973 ± 0.000002` at `t* = 6`, giving $V_c = \chi_4 / \operatorname{Var}(q) = 1.52 \pm 0.01$ sites ($V_c / V \approx 3.7 \times 10^{-4}$ at the smallest `16^3` box), confirming the saturation is real ($C(x)$ indistinguishable from a delta at the origin, $\xi \lesssim 1.2a$ resolution floor).
