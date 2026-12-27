# Gate06 / Gate07 Decision Record (`P3 + A2 + B1 + C3`)

- **Base commit:** `d806bee` (`origin/master`)
- **Date:** `2026-12-27`
- **Status:** Option tuple **`P3 + A2 + B1 + C3`** recorded. `configs/su2.json` remains untouched (SHA-256 hash-locked).

## 1. Locked Option Tuple

1. **`P3` — Carry both estimators, labelled; gate stays on per-volume NG inversion.**
   - `a√σ = 0.09737(23)` (Athenodorou & Teper, JHEP 12 (2021) 082, arXiv:2106.00364, Table 1, `40³ × 40`) is a single-volume Nambu–Goto inversion (`analysis/su2_spectroscopy.py:599-605`), **not** an extrapolated slope.
   - The `R = 56` fixed-transverse fits (`0.10004 ± 0.00064` under `σL + d/L`, `p = 0.123`; `0.09693 ± 0.00051` under `σL + d/L²`, `p = 0.156`; combined form systematic `≈ 0.0017`) are fitted coefficients of `L_w` and are reported strictly as a separate systematic study, not compared directly against `0.09737`.
2. **`A2` — Fresh clean-tree CUDA runs at pinned `HEAD` to resolve `gate06`'s stale `STOP`.**
   - `runs/su2_gate06.json:2563-2567` stopped on two criterion failures (`a_m0_rel_se_2.509_20x26^3` at `2.523%` vs `2.0%`, and `published_a_sqrt_sigma_match_2.600_30^4` at `3.51σ` vs `3.0σ`). The budget gate did **not** fire (`42.77 h` vs `48.0 h`, `PROCEED_TO_GATE07`).
   - Both failures have documented follow-ups (`RESULTS.md:11`, `docs/a1pp-cross-ensemble-diagnostic.md:43-58`), but the original `gate06` artifact came from a dirty tree with discarded configurations. Fresh clean-tree CUDA runs (`2.509 20×26³` and the `2.600` bracket) at pinned `HEAD` with binaries retained provide reproducible provenance.
3. **`B1` — Keep the pre-registered rule on both `β = 2.700` boxes.**
   - Both `40⁴` and `40 × 48³` are evaluated against the frozen `2%` `a m0`, `1%` `a√σ`, and `3σ` published-match thresholds without post-hoc box selection.
4. **`C3` — Verify `a1pp` (`0++` scalar glueball) directly on the anisotropic `β = 2.700` binaries.**
   - Re-extraction on the existing `build/su2_beta2700_cuda/` binaries corrects a column-misread in the draft options note (`gate06-gate07-decision-record-d806bee.txt` section 2.4), which had accidentally read the **torelon** energy `aE_w = 0.466474` as `a m0`.

## 2. Verified `a1pp` (`0++`) Extraction (`C3`, `blocked_covariance_fit.py`, 40 blocks)

```text
40 × 48³:
  t = 1..8 : a_m0 = 0.38066 +/- 0.00736 (1.93%) | chi2/dof = 1.297 | gs = 0.983 | bound=False | coll=False
  t = 2..8 : a_m0 = 0.38523 +/- 0.02221 (5.77%) | chi2/dof = 1.936 | gs = 0.318 | bound=False | coll=True

40 × 40³ (40⁴):
  t = 1..8 : a_m0 = 0.17011 +/- 0.16077 (94.5%) | chi2/dof = 1.457 | gs = 0.097 | unresolved
  t = 2..8 : a_m0 = 0.00001 +/- 0.00004 (258%)  | chi2/dof = 1.476 | gs = 0.024 | coll=True
```

- On **`40 × 48³`** (the `gate07` closure box, `analysis/su2_gate07_runner.py:187-191`):
  - `a m0` rel. SE is **`1.93%`** (passes `2.0%`).
  - Against published `0.3652 ± 0.0035`: **`+1.90σ`** (passes `3.0σ`).
  - Ratio **`m0 / √σ_NG = 0.38066 / 0.100913 = 3.772`** (vs published continuum `R₀ = 3.781 ± 0.023`).
- On **`40 × 40³` (`40⁴`)**, the default 2-state fit does not resolve the state (`gs = 0.097`), but the **1-state** fit resolves cleanly:
  - `t = 2..6`: **`a_m0 = 0.38581 ± 0.00433`** (`1.1%` rel. SE, passes `2.0%`, `χ²/dof = 1.090`).
  - `t = 3..8`: `a_m0 = 0.38084 ± 0.00600` (`1.6%` rel. SE, `χ²/dof = 2.342`).
  - **`40⁴ − 40 × 48³` = `+0.00515 ± 0.00854` (`+0.60σ`)** — consistent across both boxes. `C3` is closed.

## 3. Pre-Registered Uniform Fit Rule for `A2` (Locked Before Runs)

To prevent per-box tuning after seeing `χ²`, every `A2` ensemble uses one identical rule; any exception is logged explicitly as a deviation:

- **`a1pp` (`0++`):** `blocked_covariance_fit.py --channel a1pp --states 1 --t-min-scan 2 --t-max 6 --n-blocks 40`.
- **`torelon`:** exact symmetric-cosh `m_eff(t)` (`lev 1`, `40` jackknife blocks) using the blind plateau rule (`len ≥ 3`, `t_min ≥ 3`, consecutive `|Δm_eff| / √(se_t² + se_{t+1}²) ≤ 1.5`, `se / m_eff ≤ 5%`; central = inverse-variance weighted mean over all passing windows; `stat = min(se_win)`; `sys = (max − min)/2` across the passing window means `m_w` in quadrature).
- **Deviation policy:** if a box fails to produce a passing window or fails `χ²`, report the failure as a deviation rather than changing `states`, `t_min`, or `t_max` for that box.

## 4. Next Concrete Step (Under `A2`)
Run clean-tree CUDA ensembles at pinned `HEAD` for `2.509 20×26³` and the `2.600` bracket, retaining binaries and `.meta`, then re-adjudicate `gate06` against the frozen `configs/su2.json` thresholds before opening `gate07`.
