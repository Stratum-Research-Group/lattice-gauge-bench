# Quarantine Note: Exploratory `β = 2.700` (`40^4`) CUDA Run

**Date:** 2026-12-24 (committed **before** the running `40^4` CUDA job `task-1450` completes)
**Run quarantined:** `build/su2_beta2700_cuda/meas_v2_2700_40x40_c0_n13000_s3.bin`
(`Lt = 40`, `L = 40`, `β = 2.700`, `n_or = 4`, `burn_in = 2000`, `n_meas = 13,000`, `stride = 3`,
`seed = 0x002700404001`, `backend = cuda`).

## Gate Ordering & Decision Rule
- `configs/su2.json` and `runs/su2_gate06.json` are **unchanged**; `gate06` remains in
  `status = 'STOP'` on its pre-registered criteria alone (`a_m0_rel_se_2.509_20x26^3` and
  `published_a_sqrt_sigma_match_2.600_30^4`).
- **Pre-registered `gate07` decision rule (independent of this run):** lifting the `gate06`
  `STOP` requires deciding strictly on `gate06`'s own criteria (and the documented finite-volume
  resolution of `2.600_30^4` at `92d7c14` / `0743b36`), **never** on the outcome of any `β = 2.700`
  ensemble.
- **Quarantine:** this exploratory `40^4` CUDA run **predates** any formal `gate07` decision,
  is **not** part of `gate07`, and **will not be cited as evidence for lifting the `gate06` `STOP`**.
  Its sole purpose is measuring runtime and exploratory diagnostics on the RTX 5060 Ti without
  touching the locked gate pipeline.

## Pre-Pinned Fit Definition for `40x48^3` (`task-1487`, before completion)
- **Identical fit definition** across both `β = 2.700` volumes (`40^4` and `40x48^3`):
  `t = 1..8`, 2-state cosh ansatz, full `8×8` jackknife covariance from `40` blocks.
- **Two-point caveat:** two volumes (`40^4`, `40x48^3`) determine `B` in `a√σ(L) = A + B / L²`
  with **`0` degrees of freedom** to test the functional form, so comparing `B(2.700)` against
  `B(2.600) = +2.081 ± 1.349` is **suggestive rather than decisive**.

## Recorded Exploratory Results (2026-12-24, still quarantined)

| Volume | Plaquette | `χ² / dof` (`cond`) | `m₀` (`m₁`) | `a√σ_NG` | `z` vs `0.09737 ± 0.00023` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `40^4` | `0.6855728 ± 0.0000009` | `4.746 / 4 = 1.187` (`1.91e+03`) | `0.369329 ± 0.007035` (`1.249`) | `0.099553 ± 0.000881` | **`+2.40σ`** (`+2.24%`) |
| `40x48^3` | `0.6855753 ± 0.0000007` | `1.448 / 4 = 0.362` (`3.28e+02`) | `0.466474 ± 0.006663` (`1.839`) | `0.100913 ± 0.000687` | **`+4.89σ`** (`+3.64%`) |

- **2-point `A + B / L²` (`dof = 0`):** `A(∞) = 0.104003 ± 0.003011` (`+2.20σ` vs `0.09737`),
  `B(2.700) = -7.119 ± 5.851` (`-1.22σ` from `0`; `-1.53σ` from `B(2.600) = +2.081 ± 1.349`).
  `B(2.700)` is consistent with both `0` and `B(2.600)`, so **the sign flip is not a finding**.
- **What actually failed:** a simple `1/L²` finite-volume effect would shrink from `+2.24%` at
  `L = 40` to `~1.5%` at `L = 48` (`(40/48)² = 0.69`). Instead the offset grew to **`+3.64%`**,
  falsifying the shrinking `B / L²` prediction at `β = 2.700`. Checking the extraction itself
  (rather than running more volumes) is the next step.

## Pre-Registered Prediction for `40x64^3` (`task-1511`, `L√σ = 6.23`, before completion)
Same pinned fit definition (`t = 1..8`, 2-state cosh, full `8×8` jackknife covariance, `40` blocks).
Note: `L = 64` is divisible by `8` (`div8 = true`), so it enters the `div8` Polyakov branch.

- **Three outcomes:**
  1. **Shrinks toward `0%`** (`a√σ_NG(64)` drops back toward `0.09737` below `40x48^3`'s `+3.64%`):
     the extraction is sound and `β = 2.700` has a real finite-volume effect.
  2. **Keeps rising** (`> +3.64%`): the extraction itself is wrong (excited-state / `t`-window or
     correlator issue) and the fix is in the analysis, not more volumes.
  3. **Flattens near `+3.5%`**: the Lüscher / Nambu–Goto correction is the wrong form at these `L`
     (or there is a systematic offset between our `β = 2.700` extraction and `0.09737`).
- **Expected outcome:** **Outcome 2 (keeps rising)** or **Outcome 3 (flattens near `+3.5%`)**,
  because `m₀ = L · a√σ ≈ 6.2 × 0.0974 ≈ 0.60` at `L = 64` is heavier than at `40^4` (`0.369`) and
  `40x48^3` (`0.466`), so the fixed `t = 1..8` 2-state trace fit becomes harder to saturate.

### `40x64^3` Result (`task-1511`, `3h34m53s`, `plaq = 0.6855741 ± 0.0000004`, still quarantined)
- **`χ² / dof = 1.898 / 4 = 0.475`** (`cond = 1.71e+02`)
- `m₀ = 0.615366 ± 0.022254` (`m₁ = 1.487655`)
- **`a√σ_NG = 0.099369 ± 0.001749`** (**`+1.13σ`** vs `0.09737 ± 0.00023`, **`+2.05%`**)

Contrary to our pre-registered expectation (Outcome 2 or 3), `40x64^3` dropped below `40x48^3`'s
`+3.64%` (`+4.89σ`) to **`+2.05%` (`+1.13σ`)** — consistent with `0.09737` — while `40x36^3`
(`div8 = false`, `task-1547`) runs to test the `div8` branch at high precision.

### `40x36^3` High-Precision Cross-Branch Test (`task-1547`, `33m32s`, `div8 = false`, still quarantined)
- **`plaq = 0.6855734 ± 0.0000010`**, **`χ² / dof = 9.065 / 4 = 2.266`** (`cond = 7.32e+03`)
- `m₀ = 0.321942 ± 0.005132` (`m₁ = 1.141867`)
- **`a√σ_NG = 0.098931 ± 0.000718`** (**`+2.07σ`** vs `0.09737 ± 0.00023`, **`+1.60%`**)
- **`40x36^3` (`div8 = false`) vs `40^4` (`div8 = true`):** `diff = 0.00062 ± 0.00114` (**`0.55σ`**).
  **`div8` is acquitted at `0.73%` precision**; the `+1.6%` to `+2.2%` offset is present on both
  `div8 = false` (`36^3`) and `div8 = true` (`40^4`, `64^3`).

## The four volumes as one ensemble

Read one at a time, the four quarantined volumes look like a scatter that the largest one partly
resolves. Weighted together they are one number.

- Weighted mean `a√σ_NG = 0.099838 ± 0.000420`, which is `+5.15σ` and `+2.53%` above
  `0.09737 ± 0.00023`.
- `χ² / dof` of the four against their own mean is `4.22 / 3 = 1.41`, so the four are mutually
  consistent with each other.

The offset is therefore systematic rather than a finite-volume effect, and it is not the `div8`
branch, which is acquitted separately above. `40x64^3` carries only 5.8% of the weight in that mean
because its error is two to two and a half times the other three (`0.001749` against `0.0007` to
`0.0009`), so "consistent with `0.09737`" is true of that one point and says almost nothing about
the ensemble, since a wide enough error bar is consistent with anything. The live question is the
extraction itself, not more volumes.

- **Published anchor provenance:** `a√σ = 0.09737(23)` is Athenodorou & Teper, *JHEP* **12**
  (2021) 082 (`arXiv:2106.00364`), **Table 1** (`SU(2)`, `β = 2.700`, `40³×40`, fundamental flux
  tube ground state inverted via their eqn (8), matching our `nambu_goto_a_sqrt_sigma` — verified
  against Table 12 `28³×40`: `aE_f = 0.2228(13) → 0.096975` vs published `0.09698(24)`). Their
  `0.40%` shift from `L = 28` to `L = 40` rules out residual `L`-dependence carrying `+2.53%`.
  (`0.3652` is `a·m_G` of the `0++` glueball, same table.)
- **Citation erratum (hash-locked file left untouched):** `configs/su2.json` line 6 cites
  `Tables 1, 22, 29`; `Table 22` is `SU(8)` and `Table 29` is `SU(10)`. The `SU(2)` continuum
  `m_G/√σ = 3.781(23)` is in **Table 23** (page 73). Additionally, in `gate04`/`gate05`
  (`β = 2.427`), `0.2390(8)` (`L = 16`) is verbatim in `table_V_k1_SUN` (l-scan table), while
  `0.854(8)` (`L = 14`) is verbatim in `table_GvsV_SU2` as an **effective energy at `t = 2a`**
  rather than a plateau-fitted mass (sanity check rather than like-for-like mass comparison).

## Locked 4-Point `dof = 2` Closure and `t_min` Sweep (2026-12-24, `runs/beta2700_fv_closure.json`)

**Pass condition (locked prior to running):** `|z(A)| ≤ 3.0σ`, `χ²/dof ≤ 2.0`, and `|z(B)| < 2.0σ`
on `a√σ(L) = A + B / L²` (`dof = 2`, reference `0.09737 ± 0.00023`). Per-volume fits use the pinned
`t = 1..8`, 2-state cosh, full `8×8` jackknife covariance (`40` blocks).

- **Per-volume diagnostics:** all four fits satisfy `at_bound = False`, `collapsed = False`, with
  identical plaquettes (`0.6855728–0.6855753`). Two extraction flags appear directly in the table:
  `L = 36` has `χ²/dof = 2.266` (`> 2.0`), and `gs_share` falls monotonically with `L`:
  `0.919` (`36`), `0.830` (`40`), `0.810` (`48`), `0.751` (`64`).
- **4-point fits (`dof = 2`):**
  - **[PRIMARY] `A + B / L²`:** `A = 0.102206 ± 0.001533` (**`+3.12σ`**), `B = -4.0716 ± 2.5329`
    (`-1.61σ`), `χ²/dof = 1.636 / 2 = 0.818`.
  - `[robust] A + B / L`: `A = 0.104064 ± 0.002823` (`+2.36σ`), `B = -0.1772 ± 0.1170` (`-1.51σ`),
    `χ²/dof = 1.926 / 2 = 0.963`.
  - `[robust] A + B / L³`: `A = 0.101571 ± 0.001117` (`+3.68σ`), `B = -119.80 ± 71.54` (`-1.67σ`),
    `χ²/dof = 1.416 / 2 = 0.708`.
- **Verdict:** **`FAIL`** (`|z(A)| = 3.12 > 3.0`). More decisively, `B < 0` under all three ansätze
  (`-1.51σ` to `-1.67σ`), so removing the volume dependence pushes the discrepancy *up* from `+3.64%`
  (worst single volume) to **`+4.97%`** (`A = 0.102206`).
- **`t_min` sweep (`t_max = 8`, full jackknife covariance, `40` blocks):**
  - `t = 1..8`: 4-vol weighted mean **`0.099837 ± 0.000420` (`+5.15σ`)**, internal `χ²/dof = 1.41`.
  - `t = 2..8`: `L = 36`: `0.099189`, `L = 40`: `0.099786`, `L = 48`: `0.101106` (dropping the
    failed `L = 64` fit `0.0703 ± 0.0562`, which carried `0.0036%` weight). Weighted mean
    **`0.100042 ± 0.000336` (`+6.57σ`)**, with mutual-consistency `χ²/dof` rising from **`1.41`**
    to **`2.45`** (all 4) and **`3.53`** (3 good volumes).
  - `t = 3..8` and `t = 4..8`: `L = 40` (`0.099657 / 0.099654`) and `L = 48` (`0.101117 / 0.101211`)
    remain pinned above the reference; `L = 36` and `L = 64` hit the lower bound (`m₀ = 0.05`) and
    lack leverage on 5–6 points, so they are **untested rather than cleared**.
- **Cross-beta `gs_share` check (`t = 1..8`, `β = 2.600`):** `0.779` (`24`), `0.771` (`28`),
  `0.816` (`30`), `0.703` (`36`), `0.439` (`40`) — comparable to or **lower** than `β = 2.700`
  (`0.751–0.919`). The `β = 2.700` runs are **not** under-smeared relative to `β = 2.600`.
- **Scope:** the sweep clears `t = 1` contamination at `L = 40` and `L = 48` and leaves `L = 36`
  and `L = 64` open. Mutual consistency worsens at `t_min = 2` (`χ²/dof: 1.41 → 3.53` on the 3 good
  volumes), while the `+2.5%` offset above `0.09737 ± 0.00023` persists.

## Pre-Registered Known-Answer Test: `40x28^3` at `β = 2.700` (`task-1656`, before completion)
- **Reference:** Athenodorou & Teper Table 12 (`28³×40`, `β = 2.700`): `aE_f = 0.2228 ± 0.0013`
  (with `a√σ_NG = 0.096975` determined uniquely from `aE_f`, so `aE_f` is the sole test).
- **Locked pass condition:** `PASS` if `|aE_f − 0.2228| ≤ 3.0σ` on the combined error (using the
  same pinned `t = 1..8`, 2-state cosh, full `8×8` jackknife covariance, `40` blocks).
- **Outcomes:**
  - `aE_f ≈ 0.2228` (`PASS`): extraction is sound at `β = 2.700`; the four `L = 36..64` runs are
    the anomaly.
  - `aE_f ≈ 0.2284` (`+2.5%` high, `FAIL`): systematic is in the extraction across all `L` (and
    since `β = 2.600` closed at `-0.55σ`, it would be a `β`- / `a`-dependent bias).

### `40x28^3` Result (`task-1656`, `16m6s`, `plaq = 0.6855756 ± 0.0000014`)
- **`χ² / dof = 3.914 / 4 = 0.978`**, **`gs_share = 0.943`** (`cond = 3.15e+04`).
- **`aE_f = 0.225235 ± 0.004082`** vs `0.2228 ± 0.0013` (**`diff = +0.002435 ± 0.004284`, `z = +0.57σ`**).
- Confirming only: `a√σ_NG = 0.097416 ± 0.000738` vs `0.09698 ± 0.00024` (`+0.45%`).
- **Verdict (`bcead99`): `PASS` (`|z| = 0.57 ≤ 3.0`).** The extraction is sound at `β = 2.700`,
  and the four larger runs (`L = 36, 40, 48, 64`) are the anomaly.

## Per-level `poly_odd` check and `lev 1` full-covariance slope fits (2026-12-25)

Extracting `m_eff(t)` per smearing level (`lev 0..3`, 40-block jackknife) across all five `β = 2.700` volumes showed that `lev 1`, `lev 2`, and `lev 3` converge by `t = 4→5` on `L = 28, 36, 40`, whereas `lev 3` sits **`+0.03` high** through `t = 5→6` on `L = 48` (`0.485–0.486` vs `lev 1` `0.449–0.455`) and `L = 64` has no clean plateau at any level. Using `lev 3` therefore inflated the linear-slope discrepancy to `+12.8%`.

Full-covariance 1-state cosh fits on **`lev 1`** (`40` jackknife blocks):

| `L` | Fit window | `aE_w` | `SE` | `%` | `χ²/dof` |
|---:|:---:|---:|---:|---:|---:|
| `28` | `t = 3..7` | `0.22506` | `0.00246` | `1.09%` | `5.33 / 3` |
| `36` | `t = 3..6` | `0.31766` | `0.00336` | `1.06%` | `0.06 / 2` |
| `40` | `t = 3..7` | `0.36354` | `0.00323` | `0.89%` | `2.89 / 3` |
| `48` | `t = 3..6` | `0.44671` | `0.00465` | `1.04%` | `0.56 / 2` |
| `64` | `t = 3..6` | `0.62538` | `0.01168` | `1.87%` | `3.88 / 2` (no plateau) |

### Slope fits against reference `0.09737`

- **Pure linear (`aE = σ_a L + c`, `L = 28..48`):** `√σ_a = 0.10603 ± 0.00110` (**`+8.90%`**, **`+7.88σ`**), `c = -0.0887 ± 0.0083`, `χ²/dof = 1.85 / 2` (`0.93`).
- **Lüscher with additive constant (`aE = σ_a L + c − π/(6L)`, `L = 28..48`):** `√σ_a = 0.10404 ± 0.00112` (**`+6.85%`**), `c = -0.0585 ± 0.0083`, `χ²/dof = 1.20 / 2` (`0.60`); on `L = 28..64`, `χ²/dof = 1.20 / 3`.
- **Constant-free Lüscher (`aE = σ_a L − π/(6L)`):** rejected (`χ²/dof = 50.56 / 3` on `L = 28..48`, `63.81 / 4` on `L = 28..64`).

**Corrected Lüscher statement:** the **constant-free** Lüscher form is excluded, not the `−π/(6L)` term itself. With an additive constant `c`, both pure linear (`+8.90%`) and Lüscher (`+6.85%`) fit cleanly, so the working discrepancy sits in **`+6.8%` to `+8.9%`** and is not a fit-form artefact.

**Open question:** both forms require a large negative additive constant (`-0.0887 ± 0.0083` pure linear, `-0.0585 ± 0.0083` with Lüscher; `~11σ` and `~7σ` from zero) that a fundamental torelon mass should not carry. Resolving whether that constant is a subtraction/operator artefact or residual contamination — and breaking the `corr(L, 1/L) = -0.985` degeneracy — requires higher statistics at **`L = 64`**.

## Fixed-transverse scan (`64 × 56 × 56 × L_w`, `z`-only, `--no-flow`, 2026-12-27)

To separate transverse squeezing (`R = L` shrinking with `L`) from the intrinsic `1/L` term, we added [su2_cuda_run_aniso.cu](file:///home/akarta/Projects/0.WiP/lattice-gauge-bench/src/su2/su2_cuda_run_aniso.cu) (with `--torelon-axis z --div8 off --no-flow`, where `--no-flow` skips the non-mutating Wilson-flow copy and omits `.q`) and ran four `n_meas = 13,000` points at fixed `R = 56`, `Lt = 64`, `L_w = 20, 28, 36, 40` ([beta2700_fixed_transverse_R56.json](file:///home/akarta/Projects/0.WiP/lattice-gauge-bench/runs/beta2700_fixed_transverse_R56.json)).

### All-`lev 1` 6-point cubic baseline (`40 × L³`, `L = 20..48`)
- `aE = 0.011278·L − 0.0903`, `√σ = 0.10620 ± 0.00071` (`+9.06 ± 0.67%`), `χ²/dof = 5.10 / 4`.
- Free `1/L`: `d = +0.167 ± 0.560` (`Δχ² = 0.09`), no measurable `1/L` term.

### 5-point fixed-transverse results (`64 × 56 × 56 × L_w`, `lev 1`, `dir = 2`, 40 blocks)

Uniform blind plateau rule applied identically to all five volumes: inverse-variance weighted mean over **all** passing symmetric-cosh windows (`len ≥ 3`, `t_min ≥ 3`, every consecutive pair `|Δm_eff| / √(se_t² + se_{t+1}²) ≤ 1.5`, every point `se / m_eff ≤ 5%`); `stat = min(se_win)` (avoids double-counting overlapping windows); `sys = (max − min)/2` added in quadrature.

| `L_w` | `n_pass` | `aE_w` | `stat` | `sys` | `tot` |
|---:|---:|---:|---:|---:|---:|
| `20` | `11` | `0.12505` | `0.00143` | `0.00193` | `0.00240` |
| `24` | `21` | `0.18221` | `0.00156` | `0.00146` | `0.00214` |
| `28` | `15` | `0.22666` | `0.00181` | `0.00423` | `0.00460` |
| `36` | `6` | `0.31162` | `0.00229` | `0.00443` | `0.00499` |
| `40` | `6` | `0.36716` | `0.00285` | `0.00378` | `0.00473` |

### Fits with total (stat + window sys) errors
- **`σL + c`:** `√σ = 0.10888 ± 0.00103`, `c = -0.1072 ± 0.0059`, `χ²/dof = 12.02 / 3` (`p = 0.007`) — **rejected**.
- **`σL + d/L` (`c = 0`):** `√σ = 0.10004 ± 0.00064`, `d = -1.460 ± 0.079`, `χ²/dof = 5.78 / 3` (`p = 0.123`) — **not rejected**.
- **`σL + d/L²` (`c = 0`):** `√σ = 0.09693 ± 0.00051`, `d = -25.23 ± 1.36`, `χ²/dof = 5.23 / 3` (`p = 0.156`) — **not rejected; indistinguishable from `1/L` (`Δχ² = 0.55`)**.

### Secant slopes vs `1/L` fit (`d = -1.460`)
- `20–24`: predicted `0.01305`, observed `0.01429 ± 0.00080` (`+1.55σ`)
- `24–28`: predicted `0.01218`, observed `0.01111 ± 0.00127` (`-0.84σ`)
- `28–36`: predicted `0.01146`, observed `0.01062 ± 0.00085` (`-0.98σ`)
- `36–40`: predicted `0.01102`, observed `0.01388 ± 0.00172` (`+1.66σ`)

**Verdict:** pure linear is rejected (`p = 0.007`); `1/L` is not rejected (`p = 0.123`, `d = -1.460 ± 0.079`, `√σ = 0.10004 ± 0.00064`); `1/L²` is not rejected (`p = 0.156`, `d = -25.23 ± 1.36`, `√σ = 0.09693 ± 0.00051`) and the data cannot separate the two (`Δχ² = 0.55`). Because both forms are not rejected and their `√σ` values differ by `0.00311` (`3.8σ` on their fit errors), quoting `√σ` requires folding in the form systematic (`half-spread = 0.00156`, giving total uncertainty `≈ 0.0017` rather than `0.0006`). The slope table is consistent with the `1/L` fit within `1.7σ` in every interval. `d` is unidentified and is not the Lüscher coefficient under either convention (`-π/6` or `-π/12`).

### Transverse convergence check at `L_w = 20` (`64 × 48 × 48 × 20`, 2026-12-27)
Ran `64 × 48 × 48 × 20` (`n_meas = 13,000`, `--torelon-axis z --div8 off --no-flow`, `49m48s`) under the identical blind plateau rule (`n_pass = 11`):

- `R = 20` (cubic `40 × 20³`): `0.13874 ± 0.00314`
- `R = 48` (`64 × 48 × 48 × 20`): `0.12628 ± 0.00116 (stat) ± 0.00389 (sys) = 0.00406 (tot)`
- `R = 56` (`64 × 56 × 56 × 20`): `0.12505 ± 0.00240`
- **`R = 48 − R = 56 = +0.00123 ± 0.00471` (`+0.26σ`)** — converged in `R` by `R = 48` at `L_w = 20`.

### Transverse slope check (`64 × 48 × 48 × 40`, 2026-12-27)
Ran `64 × 48 × 48 × 40` (`n_meas = 13,000`, `--torelon-axis z --div8 off --no-flow`, `1h41m0s`) under the identical blind plateau rule (`n_pass = 3`):

- `R = 48, L_w = 40`: `0.36029 ± 0.00384 (stat) ± 0.00029 (sys) = 0.00385 (tot)` (plateau is three points wide, `t = 4, 5, 6`; `t = 7` at `0.35596 ± 0.01658` is not excluded. `sys = 0.00029` uses the same `(max − min)/2` rule over passing windows as `0.00389` at `L_w = 20`; it is smaller simply because only `n_pass = 3` overlapping windows passed.)
- `R = 48 − R = 56` at `L_w = 40`: `-0.00687 ± 0.00610` (`-1.13σ`)
- **`L_w = 20 → 40` secant slope at `R = 48`:** `0.01170 ± 0.00028` (`√secant = 0.10817`, not `√σ`)
- **`L_w = 20 → 40` secant slope at `R = 56`:** `0.01211 ± 0.00027` (`√secant = 0.11002`, not `√σ`; predicted secant is `0.01183`, `√ = 0.1088` under `σL + d/L` and `0.01176`, `√ = 0.1084` under `σL + d/L²` — both measured secants sit near them)
- **Slope difference (`R = 48 − R = 56`):** **`-0.00041 ± 0.00039` (`-1.05σ`)** — no `R`-dependence detected between `48` and `56` in either endpoint values or the `L_w = 20 → 40` slope.
