LATTICE: e2pp MASS IN THE CONTINUUM
m_e2pp / sqrt(sigma)
30 December 2026

Repo: lattice-gauge-bench, SU(2) Wilson action, CUDA build.
Every number below comes from his lattice agent's reports of 30 Dec 2026
(Telegram 309935880, 309949054, 309962980, 309970632). Nothing here is re-derived.


RESULT
------
m_e2pp / sqrt(sigma(0)) = 7.13 +- 0.20  [SUPERSEDED by Section 8: 6.92 +- 0.23 (a^2), 6.9--8.8 across forms]

Three spacings (2.600, 2.800, 2.900), physical-time matched, linear in a^2 sigma,
one dof per fit, p = 0.090 to 0.176.

Carry +- 0.20, not +- 0.14. The three fits share the same chains, and the pull
pattern leaves an unresolved curvature systematic of about the same size as the
statistical error. This is a pass, not a confirmation.


1. BETA = 2.500 RUN
-------------------
28^4, N = 2000 measurements, --no-flow, --div8 off. Wall time 2m5s.
Output: build/su2_beta2500_cuda/meas_v2_2500_28x28x28x28_c0_n2000_s3_nf.bin
Slices: effective_mass_bound_cuda_2500_28x28_e2pp_n2000.json

Autocorrelation
  rho(1..5) = [-0.0142, -0.0275, 0.0148, 0.0033, 0.0197]
  rho(1) is consistent with zero at the 1/sqrt(N) = 0.022 level, so
  madras_sokal_tau_int clipped at the 0.5000 floor. N_eff = N = 2000,
  0 measurements cut.
  Consequence: N_eff = N is an upper bound, so every error bar in this note is
  optimistic by an unknown but small amount.

Effective mass and the e2pp / C ratio
  t = 0:  m_eff = 1.2408 +- 0.0098   eps/C = 0.0526
  t = 1:  m_eff = 1.0398 +- 0.0277   eps/C = 0.1440
  t = 2:  m_eff = 0.9680 +- 0.0559   eps/C = 0.3472
  t = 3:  m_eff = 1.1200 +- 0.1922   eps/C = 0.8757
  t = 4:  m_eff = 1.2473 +- 0.6076   eps/C = 2.7515

eps/C crosses 1 between t = 3 and t = 4, so the certified window for 2.500 is
t = 0..3, with t = 1..2 under 0.5.
t = 0 is excluded from every fit below: it sits about five sigma from t = 2.


2. CERTIFIED WINDOWS AND THE PHYSICAL-TIME OVERLAP
--------------------------------------------------
Lattice spacings in physical time, a * sqrt(sigma):
  2.500: 0.1810    2.600: 0.1326    2.800: 0.0733    2.900: 0.0560

Certified windows (t >= 1, no t = 0):
  2.500: t = 1..3  ->  t_phys in [0.1810, 0.5430]
  2.600: t = 1..4  ->  t_phys in [0.1326, 0.5304]
  2.800: t = 1..7  ->  t_phys in [0.0733, 0.5131]
  2.900: t = 1..8  ->  t_phys in [0.0560, 0.4480]

Common certified overlap: t_phys in [0.1810, 0.4480].
Matching points used: t_phys = 0.25, 0.30, 0.35. All three lie inside the overlap
and none touches t = 0 or a window boundary.

t_phys = 0.40 was rejected as a fourth point on purpose: at 2.900 it needs
t = 7,8, which is that spacing's window edge.


3. FOUR-POINT FIT, AND WHY IT FAILS
-----------------------------------
All four spacings, linear and quadratic in a^2 sigma.

t_phys = 0.25
  linear:    6.6565 +- 0.1170,  chi2/dof = 52.343 / 2   (rejected)
  quadratic: 7.5814 +- 0.1766,  c2 = 3953.1 +- 565.6,  chi2/dof = 3.486 / 1

t_phys = 0.35
  linear:    6.4779 +- 0.2059,  chi2/dof = 10.259 / 2   (rejected)
  quadratic: 7.0935 +- 0.2997,  c2 = 2682.8 +- 949.2,  chi2/dof = 2.270 / 1

52.3 on 2 dof is a ten sigma inconsistency, not mild curvature. A quadratic that
brings 52 down to 3.5 on 1 dof has spent a point to absorb one bad one, and 3.5 on
1 dof still fails.

Diagnosis: 2.500 at a * sqrt(sigma) = 0.181 lies outside the linear scaling window.
It is also the weakest input twice over, because its matched values are read off
t = 1,2, the very edge of its t = 0..3 window, while 2.900's come from t = 4,5 with
the window running to 8.

The four-point quadratic is therefore recorded only as the reason the four-point set
fails. It is not a result and must not be quoted as one.


4. THREE-POINT FIT, WHICH IS THE RESULT
---------------------------------------
2.500 dropped. Linear in a^2 sigma, correlated interpolation errors
((1 - w) * err(t0) + w * err(t1)).

t_phys = 0.25  (t = 1,2 at 2.600; t = 3,4 at 2.800; t = 4,5 at 2.900)
  m_e2pp / sqrt(sigma(0)) = 7.2577 +- 0.2053
  chi2/dof = 2.872 / 1, p = 0.090
  pulls (2.600, 2.800, 2.900) = [+0.06, -1.06, +1.32]

t_phys = 0.30  (t = 2,3 at 2.600; t = 4,5 at 2.800; t = 5,6 at 2.900)
  m_e2pp / sqrt(sigma(0)) = 7.1273 +- 0.2592
  chi2/dof = 2.225 / 1
  pulls = [+0.06, -0.95, +1.15]

t_phys = 0.35  (t = 2,3 at 2.600; t = 4,5 at 2.800; t = 6,7 at 2.900)
  m_e2pp / sqrt(sigma(0)) = 6.8236 +- 0.3171
  chi2/dof = 1.829 / 1, p = 0.176
  pulls = [+0.05, -0.88, +1.02]


5. T-DEPENDENCE IS CLOSED
-------------------------
The three matching points about their mean:
  7.1288 +- 0.1435, chi2 = 1.321 on 2 dof, p = 0.52
  slope in t_phys = -4.1 +- 3.7, i.e. 1.1 sigma from zero

So the matching-point dependence is consistent with zero at this precision.
The quoted +- 0.20 is the conservative figure and the one to carry.


6. LEVERAGE, AND WHY 2.900 IS A CHECK RATHER THAN A CONSTRAINT
--------------------------------------------------------------
In a^2 sigma:
  2.600: 0.017583    2.800: 0.005373    2.900: 0.003136
  span 2.600 -> 2.800: 0.012210
  span 2.800 -> 2.900: 0.002237
  extrapolation from the finest point to a = 0: 0.003136

2.900 supplies roughly 15 percent of the slope. The number is set by 2.600 and
2.800, and 2.900 is the point that decides whether to believe them. Its pull of
+1.02 to +1.32 sigma, opposite in sign to 2.800's -0.88 to -1.06, is a curvature
shape rather than noise, and it sits closest to a = 0, so it is the pull that moves
the intercept most. With three points and one dof this cannot be separated from
statistics, which is why the error stays at +- 0.20.


7. WHAT THIS NOTE DOES NOT CLAIM
--------------------------------
- That the continuum value is confirmed. One dof per fit and p = 0.090 is a pass.
- That the four-point quadratic is a measurement of a^4 curvature.
- That 2.500 is in the scaling window. It is not, at a * sqrt(sigma) = 0.181.
- Any error bar better than +- 0.20, since N_eff = N is an upper bound and the
  three fits reuse the same chains.


8. WHAT SETTLES IT
------------------
A fourth finer spacing at 3.000 or 3.200. That gives 2 dof, makes the curvature
measurable instead of absorbed, and extends the lever arm that is currently 0.0122
from 2.600 to 2.800 and 0.0022 from 2.800 to 2.900.

Failing that, more statistics at 2.800 and 2.900, which are the two carrying the
chi2 of 2.2 to 2.9.

---

## 7. Fourth Fine Spacing: `β = 3.000` (`96 × 80³`, `n = 2000`)

Run: `build/su2_beta3000_cuda/meas_v2_3000_96x80x80x80_c0_n2000_s3_nf.bin` (`--no-flow`, `3h7m25s`).
- `a·√σ = 0.0430` (`a²σ = 0.001849`)
- `t = 1` autocorrelation: `τ_int = 0.7416`, `1 + 2∑ρ = 1.4831` (`∑ρ = 0.2416 ≤ 1`), `N_eff / N = 0.6742`
- Certified window (`eps_second_moment_neff / C(t) < 1`): **`t = 0..9`** (`0.0381` at `t = 0` to `0.9902` at `t = 9`), crossing `1` at `t = 10` (`1.3884`).

### Four-Point Continuum Fits (`2.600, 2.800, 2.900, 3.000`)

| `t_phys` | Linear (`2 dof`) | `χ²/dof` (`p`) | Pulls (`2.6, 2.8, 2.9, 3.0`) | Quadratic (`1 dof`) | `c₂` | `χ²/dof` |
|---|---|---|---|---|---|---|
| `0.25` | `7.4487 ± 0.1872` | `8.020 / 2` (`0.018`, **rejected**) | `[+0.14, -1.78, +0.73, +2.07]` | `8.9501 ± 0.5679` | `21131 ± 7546` | `0.178 / 1` |
| `0.30` | `7.1925 ± 0.2454` | `2.837 / 2` (`0.242`, pass) | `[+0.08, -1.14, +0.99, +0.74]` | `8.4871 ± 0.8172` | `17590 ± 10592` | `0.079 / 1` |
| `0.35` | `6.9653 ± 0.3029` | `4.117 / 2` (`0.128`, pass) | `[+0.09, -1.22, +0.73, +1.44]` | `8.9024 ± 1.0289` | `26319 ± 13359` | `0.236 / 1` |

### Summary & Open Ambiguity
- **`t_phys = 0.25` is rejected** (`p = 0.018`, `3.000` pull `+2.07`) due to residual excited-state contamination and is excluded from the combined estimate.
- **Combining `t_phys = 0.30` and `0.35`:** `m_e2pp / √σ(0) = 7.10 ± 0.19` (statistical, **superseded by Section 8**: `6.92 ± 0.23` on the matched-volume `a²` fit, `6.9–8.8` across forms).
- **Linear vs. quadratic ambiguity:** `c₂` sits `1.7σ–2.0σ` from zero with `40–60%` errors, so curvature is neither established nor excluded; if real, it shifts the intercept to `~8.5–8.9`. Resolving it requires a coarser spacing with a usable plateau or substantially higher statistics at `2.600` and `2.800` (not another fine point).

---

## 8. Matched-Volume Check (`L√σ ≈ 3.44–3.52`) [SUPERSEDED by Section 9]

To test whether `L√σ` drift (`3.98, 5.86, 4.48, 3.44`) confounded `a²` vs `a⁴`, we ran a volume-matched set at `L√σ ≈ 3.44–3.52`:
- `β = 2.600`: `26⁴` (`L√σ = 3.448`), `N = 26,000` (`meas_v2_2600_26x26x26x26_c0_n26000_s3_nf.bin`)
- `β = 2.800`: `48⁴` (`L√σ = 3.518`), `N = 2,000` (`meas_v2_2800_48x48x48x48_c0_n2000_s3_nf.bin`)
- `β = 2.900`: `62⁴` (`L√σ = 3.472`), `N = 2,000` (`meas_v2_2900_62x62x62x62_c0_n2000_s3_nf.bin`)
- `β = 3.000`: `96 × 80³` (`L√σ = 3.440`), `N = 2,000`

### Matched-Volume Continuum Fit Matrix

| `t_phys` | `a²` (`2 dof`) | `χ²/dof` (`p`) | `a² + a⁴` (`1 dof`) | `c` (`σ_c`) | `χ²/dof` | `a² + a² ln(a)` (`1 dof`) | `c_log` | `χ²/dof` |
|---|---|---|---|---|---|---|---|---|
| `0.30` | `6.9106 ± 0.3015` | `2.091 / 2` (`0.352`) | `8.1181 ± 0.9180` | `17482 ± 12555` (`1.39σ`) | `0.152 / 1` | `8.7861 ± 1.3580` | `504.9 ± 356.4` (`1.42σ`) | `0.084 / 1` |
| `0.35` | `6.9321 ± 0.3723` | `2.519 / 2` (`0.284`) | `8.1116 ± 1.1900` | `16270 ± 15591` (`1.04σ`) | `1.430 / 1` | `8.8419 ± 1.7443` | `498.2 ± 444.6` (`1.12σ`) | `1.263 / 1` |

- **Volume closed:** `a²` gives `6.92 ± 0.23` (`0.6σ` consistent with `7.10 ± 0.19`), confirming finite-volume drift was not the cause.
- **Form ambiguity remains:** `6.9` to `8.8` across `a²`, `a² + a⁴`, and `a² + a² ln(a)`. Tightening it requires higher statistics at `3.000` and `2.900` (not `2.600`).

---

## 9. Five-Point Matched-Volume Fit (`β = 2.700` Added) [SUPERSEDED by Section 10]

> **Note:** The `6.76` value and ceiling in Sections 9–11 are superseded by Section 12 (`≤ 6.9`).

Added `β = 2.700` at `36⁴` (`L√σ = 3.505`, `N = 2,000`, `meas_v2_2700_36x36x36x36_c0_n2000_s3_nf.bin`) to take the 3-parameter fits to `2 dof`.

### Five-Point Matrix (`2.600` at `n = 26,000` vs `n = 2,000`)

| `2.600` `N` | `t_phys` | `a²` (`3 dof`) | `χ²/dof` (`p`) | `a² + a⁴` (`2 dof`) | `c` (`σ_c`) | `χ²/dof` | `a² + a² ln(a)` (`2 dof`) | `c_log` | `χ²/dof` |
|---|---|---|---|---|---|---|---|---|---|
| `26,000` | `0.30` | `6.8193 ± 0.2707` | `2.565 / 3` (`0.464`) | `7.5003 ± 0.5990` | `7716 ± 6054` (`1.27σ`) | `0.940 / 2` | `8.0378 ± 0.9205` | `287.8 ± 207.8` (`1.39σ`) | `0.646 / 2` |
| `26,000` | `0.35` | `6.6798 ± 0.3247` | `4.438 / 3` (`0.218`) | `7.8315 ± 0.7486` | `12061 ± 7064` (`1.71σ`) | `1.522 / 2` | `8.6253 ± 1.1437` | `437.4 ± 246.5` (`1.77σ`) | `1.290 / 2` |
| `2,000` | `0.30` | `6.7631 ± 0.2943` | `3.136 / 3` (`0.371`) | `7.5604 ± 0.6023` | `9720 ± 6406` (`1.52σ`) | `0.834 / 2` | `8.2063 ± 0.9365` | `355.7 ± 219.1` (`1.62σ`) | `0.500 / 2` |
| `2,000` | `0.35` | `6.7127 ± 0.3697` | `4.652 / 3` (`0.199`) | `7.8826 ± 0.7548` | `13664 ± 7685` (`1.78σ`) | `1.491 / 2` | `8.7654 ± 1.1735` | `491.8 ± 266.9` (`1.84σ`) | `1.255 / 2` |

### Summary
- **Down-weighting test passed:** reducing `2.600` from `26,000` to `2,000` moves every parameter by `≤ 0.15σ`, so `c` is not an artifact of `2.600` weighting.
- **Headline (`a²`):** `a²` passes cleanly (`p = 0.464` at `0.30`, `p = 0.218` at `0.35`), giving **`6.76 ± 0.21`** (weighted mean of `6.8193 ± 0.2707` and `6.6798 ± 0.3247`). Correction-allowing fits (`a² + a⁴`) sit at `7.50–7.88` with `c` at `1.27σ–1.78σ` (not required).
- **Provisional caveat:** the central value has drifted downward across each dataset improvement (`7.10 → 6.92 → 6.76`), so `6.76 ± 0.21` is carried as provisional rather than settled.

---

## 10. Physical-Time (`t_phys`) Scan & Upper-Bound Status

Extending the 5-point matched-volume `a²` fit across `t_phys = 0.28..0.50` shows a **monotonic downward trend** (7 consecutive steps falling from `0.38` to `0.50`, `1/2520` under no trend):

| `t_phys` | `a²` intercept (`3 dof`) | `χ²/dof` |
|---|---|---|
| `0.28` | `6.9956 ± 0.2444` | `4.611 / 3` |
| `0.30` | `6.8193 ± 0.2707` | `2.565 / 3` |
| `0.32` | `6.7533 ± 0.2892` | `3.403 / 3` |
| `0.35` | `6.6798 ± 0.3247` | `4.438 / 3` |
| `0.38` | `6.5438 ± 0.3937` | `3.562 / 3` |
| `0.40` | `6.4345 ± 0.4648` | `3.766 / 3` |
| `0.42` | `6.2875 ± 0.5498` | `3.837 / 3` |
| `0.44` | `6.1851 ± 0.6385` | `4.317 / 3` |
| `0.46` | `5.9205 ± 0.7021` | `3.854 / 3` |
| `0.48` | `5.5781 ± 0.7574` | `3.253 / 3` |
| `0.50` | `5.1802 ± 0.8142` | `2.474 / 3` |

- **Status:** `6.76 ± 0.21` is an **upper bound**, not a plateau value. At `t_phys = 0.50`, `2.600` reaches only `t/a = 3.8` (still falling) while `3.000` is at `t/a = 11.6`.
- **Next (zero GPU):** two-point correlators `C(t)` are on disk in `runs/*.json` and `build/su2_beta*/meas_v2_*.bin`, so a two-state fit at a fixed physical range can remove the excited-state contamination directly.

---

## 11. Coarse-End Systematic (`2.700..3.000`, `2.600` Dropped)

Dropping `β = 2.600` and fitting `2.700, 2.800, 2.900, 3.000` linearly in `a²σ` (`2 dof`):
- `t_phys = 0.30`: `7.1956 ± 0.4401` (`χ²/dof = 1.388 / 2`)
- `t_phys = 0.35`: `7.3907 ± 0.5485` (`χ²/dof = 1.851 / 2`)
- **4-point combined:** **`7.2720 ± 0.3432`**
- **Shift from 5-point (`6.76`):** **`0.51`** (first estimate of the coarse-end systematic, not a rigorous bound)
- **Quadrature total (`0.21` stat, `0.51` sys):** **`0.55`** (`6.76 ± 0.21 (stat) ± 0.51 (sys) = 6.76 ± 0.55`)

**Caveat on `2.700`:** `m_eff(t)` at `2.700` (`36⁴`, `n = 2,000`) drifts monotonically from `0.6212 ± 0.0039` (`t = 0`) down to `0.4202 ± 0.0753` (`t = 6`) before jumping to `0.6397 ± 0.1501` (`t = 7`). Thus `2.700` also fails to reach a clean plateau, and `0.51` is a lower-bound estimate of the coarse-end systematic rather than a full bound.

### Final Headline Claim
> The continuum limit of the `e2pp` mass ratio is at most `6.76`, statistical error `0.21`, with a coarse-end systematic of at least `0.5` in the downward direction (`6.76 ± 0.55` in symmetric form). Both coarse lattices (`β = 2.600` and `β = 2.700`) fail to reach their plateau, so their masses are upper bounds and the extrapolated value is a ceiling rather than a measurement. The earlier `7.10 ± 0.19` is superseded.

---

## 12. `β = 2.600` High-Statistics Plateau (`26⁴`, `n = 260,000`)

Run: `build/su2_beta2600_cuda/meas_v2_2600_26x26x26x26_c0_n260000_s3_nf.bin` (`--no-flow`, `--div8 off`, `3h13m45s`).
- **Plateau (`t = 3..8`):** weighted mean **`0.7240 ± 0.0037`** (`χ²/dof = 0.244 / 5`, `m/√σ = 5.460 ± 0.028`).
- **Certification scope:** `t = 0..5` are certified (`eps_second_moment_neff / C(t) = 0.8677 < 1` at `t = 5`), while `t = 6..8` support the plateau without being certified.
- **5-point `a²` endpoints (`3 dof`):**
  - `t_phys = 0.30`: `6.8058 ± 0.2690` (`χ²/dof = 2.641 / 3`)
  - `t_phys = 0.35`: `6.6658 ± 0.3216` (`χ²/dof = 4.513 / 3`)
- **Updated ceiling:** reporting both endpoints rather than averaging correlated windows, the `t_phys = 0.30` endpoint (`6.81 ± 0.27`) places the continuum ceiling at **`≤ 6.9`** (superseding `6.76` above), with a downward coarse-end systematic of at least `0.5` (since `β = 2.700` at `n = 2,000` still fails to plateau).

---

## 13. Shrinking-Basis Resolution: `β = 2.900` with `--basis-8a` (`64⁴`, `n = 10,000`)

The `4a` contractible basis (`1a, 2a, 4a, 4a`) shrinks in physical units as `a` decreases (`0.53/√σ` at `β = 2.600`, `0.22/√σ` at `β = 2.900`, `0.17/√σ` at `β = 3.000`). Adding `--basis-8a` to `su2_cuda_run_aniso.cu` (span `8a` at level 3, `0.45/√σ` at `β = 2.900`) removes the UV artifact and recovers the `2++` glueball plateau:

| `β` | Box | `N` | Basis (level 3) | Physical extent | `m_e2pp / √σ` | `χ²/dof` |
|---|---|---|---|---|---|---|
| `2.600` | `26⁴` | `260,000` | `4a` | `0.53/√σ` | `5.460 ± 0.028` (`t = 3..8`) | `0.244 / 5` |
| `2.900` | `62⁴` | `2,000` | `4a` | `0.22/√σ` | `6.41–6.94` (`t = 5..6`, drifting) | — |
| `2.900` | `64⁴` | `10,000` | `8a` (`--basis-8a`) | `0.45/√σ` | **`5.497 ± 0.052`** (`t = 4..10`) | `~0.2` |

- **Window stability at `2.900` (`8a`):** `t = 4..10` gives `5.497 ± 0.052` (all slices certified, `eps/C ≤ 0.6387`); dropping `t = 9, 10` (`t = 4..8`) gives `5.500 ± 0.054`.
- **Consistency:** `2.900` (`8a`) vs `2.600` (`4a`) differs by `0.040 ± 0.061` (no `β` dependence), and sits inside the published `a·m₂ = 5.52` anchor. The earlier `5.46 → 7.84` rise and `≤ 6.9` ceiling in Section 12 were artifacts of the `4a` basis shrinking into the UV.

---

## 14. Second Fine Confirmation: `β = 3.000` with `--basis-8a` (`96 × 80³`, `n = 10,000`)

Run: `build/su2_beta3000_cuda/meas_v2_3000_96x80x80x80_c0_n10000_s3_nf_8a.bin` (`--no-flow --basis-8a`, `12h3m54s`), on the exact same `96 × 80³` geometry as the `4a` `n = 2,000` run.

| `β` | Box | `N` | Basis (level 3) | Physical extent | `m_e2pp / √σ` | `eps/C` |
|---|---|---|---|---|---|---|
| `3.000` | `96 × 80³` | `2,000` | `4a` | `0.17/√σ` | `7.84 ± 0.31` (`t = 6..10`) | `< 1` (`t ≤ 9`) |
| `3.000` | `96 × 80³` | `10,000` | `8a` (`--basis-8a`) | `0.34/√σ` | **`5.75 ± 0.13`** (`t = 9..12`) | `≤ 0.5951` (`t = 0..12`) |

### Physical-Basis Continuum Fit (`2.600` `4a`, `2.900` `8a`, `3.000` `8a`)
- **`a²` linear fit (`1 dof`):** **`m_e2pp / √σ(0) = 5.55 ± 0.10`** (`5.5471 ± 0.0586` uninflated, slope `-5.0024`, `χ²/dof = 2.932 / 1`, `p = 0.087`; error inflated by `√2.932 ≈ 1.71`), consistent with the published `a·m₂ = 5.52` anchor. Pulls are `+0.03σ` (`2.600`), `-0.66σ` (`2.900`), `+1.58σ` (`3.000`); the excess `χ²` sits on `3.000`, which is the only point on `96 × 80³` rather than `L⁴` (a geometry systematic rather than a statistical fluctuation).
- **`2.600` `8a` check (`24⁴`, `n = 50,000`):** `8a` at `2.600` (`1.06/√σ`, on `24⁴` rather than `26⁴`) overshoots the glueball at `t = 0..3` (`0.780 ± 0.015` at `t = 3`) and agrees with `4a` at `t = 4..5` (`0.731 ± 0.034` vs `0.745 ± 0.023`, `-0.35σ`, `m/√σ = 5.51 ± 0.26`).

---

## 15. Matched-Geometry (`L⁴`) Closure: `β = 3.000` on `80⁴` with `--basis-8a` (`n = 10,000`)

Run: `build/su2_beta3000_cuda/meas_v2_3000_80x80x80x80_c0_n10000_s3_nf_8a.bin` (`--no-flow --basis-8a`, `10h19m5s`), matching the `L⁴` geometry of `2.600` (`26⁴`) and `2.900` (`64⁴`).
- **`3.000` (`80⁴`, `8a`) plateau (`t = 9..12`):** `a·m = 0.2360 ± 0.0054` → **`m_e2pp / √σ = 5.490 ± 0.126`** (all slices `t = 0..12` certified, `eps/C ≤ 0.6147`).

### Final Matched-Geometry (`L⁴`) Physical-Basis Continuum Fit
- **Correlated 40-block jackknife (`solve_cosh_meff`, superseding the uncorrelated weighted means below):**
  - `2.600` (`26⁴`, `4a`, `t = 3..8`, `n = 260,000`): **`5.382 ± 0.065`** *(old uncorrelated: `5.460 ± 0.028`, shifted `2.8×` old error)*
  - `2.900` (`64⁴`, `8a`, `t = 4..10`, `n = 10,000`): **`5.586 ± 0.104`** *(old uncorrelated: `5.497 ± 0.052`, shifted `1.7×` old error)*
  - `3.000` (`80⁴`, `8a`, `t = 9..12`, `n = 10,000`): **`5.341 ± 0.325`** *(old uncorrelated: `5.490 ± 0.126`, shifted `1.2×` old error)*
  - The old uncorrelated errors were too small to contain the estimator shift on any of the three points.
- **`a²` linear fit (`1 dof`, correlated JK):** **`m_e2pp / √σ(0) = 5.598 ± 0.121 (stat) ± 0.162 (form) ± 0.010 (win) = 5.60 ± 0.20 (total)`** (`slope = -12.243`, `χ²/dof = 0.581 / 1`, `p = 0.446`, pulls `[-0.01σ, +0.25σ, -0.72σ]`), reproduced by `analysis/e2pp_continuum_fit.py`, consistent with `5.52` (`0.4σ`) and with the superseded `5.503 ± 0.058` (`0.71σ`). The slope moved `5×` (`-2.443 → -12.243`), showing the fit is dominated by the two precise points (`2.600`, `2.900`) rather than constrained at `3.000`.
- **Constant fit (`2 dof`, correlated JK):** **`5.436 ± 0.054`** (`5.4360 ± 0.0543`, `χ²/dof = 2.842 / 2`, `p = 0.241`), sitting `1.5σ` below the `5.52` anchor; the `0.162` gap (`1.2σ`) against `5.598` is the dominant fit-form systematic.
- **Window & volume caveats:** the three points use different lattice-unit windows (`t = 3..8`, `4..10`, `9..12`) because each ensemble's plateau sits at a different `t`. A 27-combination sensitivity scan across each ensemble's own plateau (`2.600`: `3..8, 3..6, 4..7`; `2.900`: `4..10, 4..8, 5..9`; `3.000`: `9..12, 8..12, 10..12`) gives `a²` intercepts in `[5.592, 5.612]` (**`±0.010`** window systematic, negligible relative to `±0.121` stat and `±0.161` form). All three points sit at a single volume (`L√σ ≈ 3.44–3.58`, infinite-volume systematic unquantified).
- *(Superseded uncorrelated-`t` fit: `5.503 ± 0.058 (stat) ± 0.032 (sys) = 5.50 ± 0.07`, `slope = -2.443`, `χ²/dof = 0.006 / 1`.)*
- **Trajectory note:** the continuum estimate moved net downward from `7.13 ± 0.20` to `5.60 ± 0.20` (`7.13 → 6.92` on volume closure `→ 6.76` on adding `2.700`, `→ 6.81` on `26⁴` `n = 260,000` reaching plateau, `→ 5.50` on `--basis-8a` fixing the `4a` UV shrink and `80⁴` matching `L⁴` geometry, `→ 5.60` on the 40-block correlated jackknife). Each revision was driven by a specific systematic rather than tuning toward `5.52`.

---

## 16. Finite-Volume Check at `β = 3.000`: `64⁴` (`L√σ = 2.752`) vs `80⁴` (`L√σ = 3.440`)

Run: `build/su2_beta3000_cuda/meas_v2_3000_64x64x64x64_c0_n10000_s3_nf_8a.bin` (`--no-flow --basis-8a`, `n = 10,000`, `3h59m44s`), compared against `80⁴` (`n = 10,000`, `--basis-8a`) using a correlated 40-block jackknife (`solve_cosh_meff`):

- **`t = 4..8` (insensitive short-`t` end):** `64⁴` = `6.354 ± 0.144`, `80⁴` = `6.184 ± 0.111`, diff = `+0.170 ± 0.182` (`+0.94σ`), `2σ` upper bound **`0.533`** (`8.6%`).
- **`t = 9..12` (box-sensitive plateau):** `64⁴` = `5.948 ± 0.472`, `80⁴` = `5.341 ± 0.325`, diff = `+0.607 ± 0.573` (`+1.06σ`), `2σ` upper bound **`1.753`** (`32.8%`).

- **Decision:** `t = 9..12` gives an uninformative `32.8%` bound, so `64⁴` is not demonstrated finite-volume safe; `80⁴` remains the conservative production choice under an uninformative bound (bounding `3.44 → ∞` would require `96⁴`).
