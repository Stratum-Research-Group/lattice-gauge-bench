# The effective-mass bound: what is proved and what is not

**Date.** 22 December 2026.

**Where.** `analysis/effective_mass_bound.py` (the application to the measured correlators) and
`docs/effective-mass-bound.md` (this note).

**Status of the Lean formalisation.** Everything in `lean/LatticeGauge/EffectiveMassBound.lean` builds:
the finite-spectral-representation result (`mmin_le_mEff`, `mEff_antitone`, `tendsto_mEff`), the
deterministic layer (`mmin_le_log_corrected`, `mmin_le_mEffOf_add`), the empirical-Bernstein layer
(`epsEmpBernstein`, `empBernstein_exp_eq_delta`, `delta_of_emp_bernstein_tail`) and the mixing layer
(`mixFactor_le_of_decorrelation`, `chebyshev_ratio_le`, `mixing_certificate`). The evidence is a
local build at `f04a488` (`cd lean && lake build LatticeGauge.EffectiveMassBound`, `build_exit=0`,
`18456` jobs, zero `sorry`/`axiom`/`admit`, `#print axioms` showing only
`[propext, Classical.choice, Quot.sound]`), on `leanprover/lean4:v4.37.0` with Mathlib `625bded` as
pinned in `lean/lake-manifest.json`. Building the `LatticeGauge` library compiles every module under
`lean/LatticeGauge/`, this one included, and `lean/LatticeGauge.lean` imports it explicitly.

**Why it exists.** Every mass in `RESULTS.md` and in the gate04/05/06 artifacts comes from the smallest
effective mass on a plateau. That number is usually described as an estimate of the gap, with the
plateau choice as a systematic. For a correlator that is a finite sum of decaying exponentials it is
more than that: it is an upper bound on the lightest mass in the representation. That statement is
proved below and formalised in `lean/LatticeGauge/EffectiveMassBound.lean`; this note says exactly how
far it reaches.

## What is proved

For a finite set of states, weights `w i ≥ 0`, masses `m i ≥ 0`, and

    C t = ∑ i, w i * exp (-(m i * t)),        m_eff t = log (C t / C (t+1)),

with `m_min` any number that is at most every mass carrying positive weight (in particular the smallest
such mass):

1. `m_min ≤ m_eff t` for every `t` (`mmin_le_mEff`). This is the load-bearing statement: the smallest
   `m_eff` over a window bounds the lightest mass from above, so a measured plateau mass cannot be
   below the true gap of the spectral representation it was extracted from.
2. `m_eff` is non-increasing in `t` (`mEff_antitone`, via `mEff_succ_le`). The bound is approached from
   above, so extending the window to larger `t` can only tighten it.
3. If a state of mass `m_min` carries strictly positive weight, `m_eff t → m_min` as `t → ∞`
   (`tendsto_mEff`). The bound becomes exact in the large-`t` limit.

The proofs are short and elementary. (1): every state decays by at least the factor `exp (-m_min)` per
unit of Euclidean time, so `C (t+1) ≤ exp (-m_min) * C t`, and taking logarithms gives the bound.
(2): Cauchy–Schwarz on `C (t+1) = ∑ i, sqrt (w i exp (-m i t)) * sqrt (w i exp (-m i (t+2)))` gives
`C (t+1)^2 ≤ C t * C (t+2)`, which is log-convexity of `C` and is exactly the statement that `m_eff`
does not increase. (3): peel off `exp (-(m_min t))`; the remaining sum tends to the total weight at
`m_min`, which is positive by hypothesis, so the ratio `C t / C (t+1)` tends to `exp m_min`.

## The Monte Carlo layers

Three layers connect the exact statement to a measured number. The first is unconditional; the other
two carry the sampling assumption as a named hypothesis, because at these couplings it cannot be
discharged.

**Layer 1, deterministic (`mmin_le_log_corrected`, `mmin_le_mEffOf_add`).** If the measured correlator
`meas` is within `eps` of the true one on the slices `t` and `t+1`, then

    m_min ≤ log ((meas t + eps) / (meas (t+1) - eps)) ≤ m_eff(meas) t + eps/meas t + eps/(meas (t+1) - eps).

No probability, no independence, no sampling assumption. This is the part that is true today and it
composes with whatever error you trust, jackknife or otherwise. Note the hypothesis `eps < meas (t+1)`:
where the error bar is larger than the correlator the layer says nothing, and the script prints
"vacuous" rather than a number.

**Layer 2, empirical Bernstein (`epsEmpBernstein`, `empBernstein_exp_eq_delta`,
`delta_of_emp_bernstein_tail`).** For `N` independent configurations whose per-configuration value
lies in an interval of width `B` and whose empirical variance is `V`, the deviation `eps` has
probability at most `3 exp (-N eps^2 / (2 V + (2/3) B eps))` (Maurer–Pontil). Setting the exponent
equal to `L = log (3/δ)` gives the exact quadratic inversion
`eps = B L / (3 N) + sqrt ((B L / (3 N))^2 + 2 V L / N)`, at which that bound is **equal** to `δ`
(no slack term): that is what `empBernstein_exp_eq_delta` proves, and
`delta_of_emp_bernstein_tail` composes it with the hypothesis. Compared with the loose closed form
`sqrt (2 V L / N) + 3 B L / N`, the exact inversion is **4.5× tighter at `V = 0`** (range term
constant `2/3` vs `3`) and **3.94× tighter at `N = 32 000, B = 30, V = 0.01`**. The factor 3 is the
union bound over the data-derived variance estimate and the two sides of the deviation, which is what
allows `V` to be computed from the same sample as the mean. The inequality itself is the statistical
input and stays a named hypothesis, `EmpBernsteinTail`, exactly as Hoeffding's was: independence is
the only place it is used, and no mixing bound supplies it.

**Layer 3, mixing (`mixFactor_le_of_decorrelation`, `chebyshev_ratio_le`, `mixing_certificate`).**
Replace independence by a spectral gap `γ` at separation `t₀`: if `exp (-γ t₀) ≤ δ'` the variance of
the sample mean carries the geometric inflation `mixFactor γ t₀ = (1 + exp (-γ t₀))/(1 - exp (-γ t₀))`,
and Chebyshev at level `δ` then gives `eps = B sqrt (mixFactor γ t₀ / (N δ))`. The gap is a parameter
in the theorem, not a proved quantity: that is the point of the layer, and it is the shape a real
mixing bound would plug into.

## The per-configuration bound B

Layer 2 needs one number that is not in the correlator: an interval that contains every
per-configuration value of the trace of the blocked correlator. Call its width `B`. Until this round
the script did not report it, so the `eps` figures in the previous version of this note were arithmetic
with a chosen `B` — the size of the mean correlator, 1.5 — and not a certificate. That is fixed: the
script now computes `B` and prints `eps` beside the jackknife error, and the two kinds of number are
kept apart.

**Where a certified `B` comes from.** From the operator normalisation, before any data is looked at.
Every operator in `src/su2/su2_measure.c` is built out of planar and hexagonal Wilson loops, and each
loop is `q32_dot(p_top, p_bot)`, the four-dimensional quaternion dot product, which for unit
quaternions is `(1/2) Re Tr` of a unitary product and so lies in `[-1, 1]`. The arrays combine those
loops as

| array | operator | bound on `|O_i|` |
| --- | --- | --- |
| `a1_ops[level*5 + 0..2]` | one planar shape, averaged over the three planes | 1 |
| `a1_ops[level*5 + 3]` | the hex ("chair") loop, averaged over three orientations | 1 |
| `a1_ops[level*5 + 4]` | `(P_x^2 + P_y^2 + P_z^2)/3`, each Polyakov loop in `[-1, 1]` | 1 |
| `e1_ops[level*3 + k]` | `(w_xy - w_xz)/sqrt(2)` | `sqrt(2)` |
| `e2_ops[level*3 + k]` | `(2 w_yz - w_xy - w_xz)/sqrt(6)` | `4/sqrt(6)` |
| `poly_odd[level*3 + d]` | the single-winding spatial Polyakov loop | 1 |

Each term of the per-configuration trace is `O_i(t) * (O_i(t+dt) + O_i(t-dt))/2 ≤ |O_i|^2 ≤ bound_i^2`,
so the value lies in `[-M - V, M - V]` with `M = ∑_i bound_i^2` and `V = ∑_i <O_i>^2` in `[0, M]`. Its
width is at most `2 M`, whatever the configuration, so `B = 2 M`:

| channel | operators | `M = ∑ bound_i^2` | certified `B` |
| --- | --- | --- | --- |
| `a1pp_15op`, `a1pp` | 15 × bound 1 | 15 | 30 |
| `e2pp` | 9 × `sqrt(2)` + 9 × `4/sqrt(6)` | 42 | 84 |
| `torelon` | 9 × bound 1 | 9 | 18 |

**What a certified `B` does and does not buy.** It fixes `eps` from `B`, `N` and `δ` alone; the number
is no longer chosen. It does not supply the sampling assumption: `HoeffdingTail` is still a hypothesis,
and for HMC it is false as stated (independent configurations). So the correct reading of a certified
`eps` is "the Hoeffding deviation for this `B` and `N`, conditional on the named sampling hypothesis",
and the script's legend says so. One assumption does sit underneath `B`: that the operator arrays are
the ones `su2_measure.c` writes. A sidecar from a modified measurement needs its own bound.

**Where a certified `B` is not available** — a channel whose operator arrays have no entry in the
bound table, a sidecar from modified measurement code, or the synthetic validation, whose ensemble is
the true correlator times `(1 + Gaussian noise)` and so has no a-priori range — the script falls back
to the range actually present in the sample. That number is a statistic of the same data the mean comes
from, so it is not a bound on the distribution, and it is printed only in the column marked
`eps illus` with a `~` on every value. The two columns never carry the same kind of number: certified
values appear only under `eps cert`, and where the certified column does not apply it is a dash, not a
number.

**What the certified `B` costs.** With the exact empirical-Bernstein inversion
`eps = B L / (3 N) + sqrt ((B L / (3 N))^2 + 2 V L / N)` (`L = log (3m/δ)`), `B` enters only in the
`B L / (3 N)` term, which falls like `1/N` rather than `1/sqrt(N)`. That is **4.5× tighter** than
`sqrt (2 V L / N) + 3 B L / N` at `V = 0`, and **3.94× tighter** at `N = 32 000, B = 30, V = 0.01`.
Certified `eps` at `δ = 0.05`, single slice (`m = 1`; a window-level statement at `δ/m` scales the
range term by `log(3m/δ)/log(3/δ)`, 1.44 at `m = 6`), at a per-configuration standard deviation of
0.1 (`V = 0.01`):

| N | `a1pp_15op` (B = 30) | `e2pp` (B = 84) | `torelon` (B = 18) |
| --- | --- | --- | --- |
| 6 400 | 0.0137 | 0.0362 | 0.0091 |
| 13 000 | 0.0072 | 0.0180 | 0.0050 |
| 16 000 | 0.0060 | 0.0147 | 0.0043 |
| 32 000 | 0.0033 | 0.0075 | 0.0025 |
| 110 000 | 0.0013 | 0.0024 | 0.0011 |

## What the certificate costs

Layer 1's correction is `eps / C(t) + eps / (C(t+1) - eps)`, so the amplification from `eps` to the
bound on `m_min` is not linear in `eps` and grows as the correlator decays. On the synthetic correlator
below (`C t = exp (-0.5 t) + 0.4 exp (-1.5 t)`), `δ = 0.05`, `m = 1`, carrying the exact-inversion
certified `eps` above (`B = 30`, standard deviation 0.1) through:

| N | eps | bound at t=2 | t at the minimum | bound |
| --- | --- | --- | --- | --- |
| 6 400 | 0.0137 | 0.533977 + 0.0996 | 2 | 0.633 |
| 13 000 | 0.0072 | 0.533977 + 0.0511 | 2 | 0.584 |
| 32 000 | 0.0033 | 0.533977 + 0.0234 | 3 | 0.552 |
| 110 000 | 0.0013 | 0.533977 + 0.0092 | 3 | 0.528 |

against a jackknife figure of `0.4998 ± 0.0015`. The certified bound sits 0.028 to 0.133 above the
jackknife value at these sizes, and it is the honest one: the jackknife is an estimate of variance,
not a bound. The illustrative column is not retired: it is the same exact inversion with `B` from the
sample range instead of the normalisation, printed with `~`, and it is what the synthetic validation
reports because that ensemble's `(1 + Gaussian noise)` model has no a-priori range (`N = 400`, standard
deviation `7.734e-03` at `t = 2`, single-slice `eps = 0.0103`, window `m = 6` `eps = 0.01511`).

## What is not proved

* **The sampling assumption.** Layer 1 propagates any correlator-error bound to a gap bound; `B` is
  certified from the operator normalisation and the variance term now carries `V_n` from the sample
  under the union bound, so `eps` has a probability at level `δ` conditional on independent
  configurations. That conditioning is the whole of what is missing: a raw HMC chain is not i.i.d. and
  a gap `γ` for layer 3 would have to be proved. No rigorous spectral-gap or mixing bound exists for
  4D SU(2) Wilson theory at `β ≈ 2.5` with `Lt` 20 to 30, the
  strong-coupling results stop near `β_W ≈ 0.083`, the 2D results do not apply, and the `Z_2`
  slow-mixing results need an ordered phase SU(2) does not have there. So the certificate is conditional
  on i.i.d. sampling (`EmpBernsteinTail` composed with `delta_of_emp_bernstein_tail`) or on a gap `γ` that
  nobody has proved
  (`mixing_certificate`). The jackknife figure in the table below estimates the variance under an
  assumed weak dependence rather than certifying anything. In the synthetic validation the minimum over
  `t ∈ [1, 6]` is `0.4998 ± 0.0015` against a true `m_1 = 0.5`, i.e. `0.12σ` below: a 1σ fluctuation can
  put a measured minimum below the true `m_min`, and the exact statement says nothing about where a
  noisy estimate lands.
* **Periodic time.** The measured correlator is not `∑ w exp (-m t)` but
  `∑ w [exp (-m t) + exp (-m (Lt - t))]`, and the mirror term is not covered by the theorem. It grows
  with `t` and pushes the naive log ratio below `m_min` near `Lt/2`. In the synthetic two-state case
  (`m_1 = 0.5`, `m_2 = 1.5`, `Lt = 64`) the naive `m_eff` runs `0.5005, 0.4961, 0.4876, 0.4698, 0.4227,
  0.3119, 0.1213, -0.1203` at `t = 24 … 32`, while the cosh-corrected mass stays at `0.500 ± 0.001`
  throughout. So the bound is quoted from slices away from `Lt/2`, where the mirror term is below the
  quoted precision; the script prints an estimate of that term, `exp (-2 m_eff (Lt/2 - t))`, on every
  slice so the reader can see where the naive number stops being a bound. On a periodic lattice the
  rigorous statement needs either the cosh-corrected mass (proved here only in the single-state case,
  numerically exact in the validation) or a lattice with an open time direction.
* **Which correlator.** The script bounds the trace of the blocked, vacuum-subtracted folded correlator
  matrix. Each diagonal entry is a positive sum of exponentials, so the trace satisfies the hypothesis.
  The GEVP-projected correlator used for the plateau fits is a different object: a general eigenvector
  can give negative weights, and the theorem does not apply to it. The bound and the plateau mass are
  therefore not the same number and should not be quoted as one.
* **Nothing about the continuum.** There is no uniformity in the lattice spacing `a` or the spatial
  volume `L`, no statement about the continuum limit, no statement about the existence of the continuum
  measure, and nothing here bears on the Yang-Mills existence and mass-gap problem. The theorem is a
  statement about a finite set of states at fixed `a` and `L`. What it gives is that the finite-volume
  gap of the measured representation is at most the smallest measured `m_eff`; that is all.
* **Non-negative weights are required.** Any operator combination whose spectral weights can be
  negative (a subtracted or derivative operator, a non-positive linear combination) is outside the
  theorem, and so is any correlator with a negative spectral contribution.
* **`B` for a modified measurement.** The certified `B` follows the operator definitions in
  `src/su2/su2_measure.c`. Change the blocking, the smearing or the normalisation of an operator and
  the bound no longer applies; the script cannot detect that from the data, and a sidecar carrying such
  operators should be run with `--b-max` giving the new bound, or read as illustrative.

## Applying it

    python3 analysis/effective_mass_bound.py --npz runs/correlators/<box>__<channel>_per_config.npz
    python3 analysis/effective_mass_bound.py --bin-glob 'build/su2_gate06_runs/meas_v2_2600_30x30_c*_n500_s3.bin' --channel torelon
    python3 analysis/effective_mass_bound.py --synthetic

The script reads the per-configuration sidecar written by `save_per_config_sidecar` (or the raw
`SU2MV001`/`SU2MV002` chunks), forms the trace correlator per channel, computes `m_eff(t)` with a
delete-one-block jackknife error on every slice, and reports the bound as the minimum `m_eff` over each
requested window with its error and the `t` where it occurs. Two `eps` columns sit beside the jackknife:
`eps cert` from the operator-normalisation `B`, `eps illus` from the range seen in the sample, marked
with `~` and labelled illustrative. `--delta` sets the failure probability (default 0.05), `--b-max`
asserts a per-configuration range for a measurement whose operators are not the ones the bound table
covers. A `*` on an `eps` cell means `eps ≥ C(t+1)`, so layer 1 gives no bound from that slice, and a
window in which every slice is like that is reported as vacuous rather than given a number.

**Real-ensemble runs (`build/su2_gate06_runs/`, `δ = 0.05`, window `t ∈ [1, 6]`, `d = Lt/2 - t ≥ 4`,
`union m = 7` distinct correlator slices `C(1)..C(7)`, `40` jackknife blocks).** Using the exact
multi-state periodic-time cosh inversion (`EffectiveMassBound.symCorr_ratio_ge_cosh_ratio`,
`m_hi = r⁻¹((C(t) + eps_t) / (C(t+1) - eps_{t+1}))`, requiring no `m_lo` hypothesis and no
linearised `dr/dm`), at two couplings and three volumes (`β = 2.509` at `L = 22, 26` and `β = 2.600`
at `L = 30`), the `torelon` channel gives a certified **upper** bound on `m_min` (conditional on
`EmpBernsteinTail`) of **`0.888`**, **`1.279`**, and **`0.886`** against jackknife minima of
`0.606 ± 0.070`, `0.637 ± 0.082`, and `0.508 ± 0.013` — within a factor of **`1.47` to `2.01`**. The
other two channels (`a1pp_15op` and `e2pp`) are **not certifiable** at these ensemble sizes: their
certified windows are vacuous on all six slices.

**Exact pointwise tightening of `B` (does not change vacuity).** Auditing `src/su2/su2_measure.c`
gives two exact, zero-assumption tightenings over `2 * sum_i bound_i^2`:
- `a1pp_15op` (`30 → 27`, `1.11×`): `a1_ops[level*5 + 4] = (px² + py² + pz²)/3 ∈ [0, 1]` rather than
  `[-1, 1]`, saving width `1` per level (`3` across 3 levels).
- `e2pp` (`84 → 48`, `1.75×`): `(a₁, e₁, e₂)` is an orthonormal rotation of `(w_xy, w_xz, w_yz) ∈ [-1, 1]³`,
  so `e₁² + e₂² = x² + y² + z² - 3a₁² ≤ 8/3` (attained at corners like `(1, -1, -1)`), replacing
  per-pair width `28/3` with `16/3`.
- `torelon` (`18 → 18`, `1.00×`): already pointwise tight.

These tightenings **do not remove vacuity** for `a1pp_15op` or `e2pp` at `N = 13,000–16,000`: across
the three ensembles, tightened `B_cert` remains **`44.0×` to `5,614.5×`** looser than the observed
sample range (`48.9×` to `9,825.4×` before tightening; `30.6×` to `68.1×` for `torelon`). The reason
is structural: every `O_i(t)` is a spatial average over `L³` sites, and a deterministic
configuration-by-configuration bound must cover the aligned cold configuration where every loop equals
`±1` regardless of `L`. No norm tweak reaches the thermalized sample range.

**Provenance.** Full per-run JSON outputs with per-chunk SHA-256 hashes are saved under
`runs/effective_mass_bound_<ensemble>_<channel>.json`. The raw `meas_v2_*` chunks in
`build/su2_gate06_runs/` were generated from a **dirty working tree** (`src/su2/su2_measure.c`
modified against `6de58c8`). The saved diff (`runs/effective_mass_bound_su2_measure_6de58c8.diff`)
is `git diff 6de58c8 -- src/su2/su2_measure.c` captured at `a0bce7c` (`+329/-50` with
`--diff-algorithm=histogram`, `+327/-48` with `--diff-algorithm=myers` / `patience` — same trees,
different diff algorithm). **Whether that diff matches the exact Dec 13–14 generator tree is
unestablished**: seven commits touched `src/su2/su2_measure.c` between 2026-12-18 and 2026-12-22
(`530a1f1`, `a227bc1`, `6c1ce81`, `5337bcf`, `4ae9779`, `2ab80b4`, `5addaf4`), so the saved diff
is recorded as the current delta against `6de58c8` rather than claimed as the Dec 13–14 snapshot.

| Ensemble | Chunks | Combined input SHA-256 |
| --- | ---: | --- |
| `meas_v2_2509_20x22` | 32 | `fabdf14cc6030ecee475a8eacfd5c2a81ece6b4a35cd9dea7da2b1ca15b31181` |
| `meas_v2_2509_20x26` | 32 | `c6c427f5c204813e9174fa7ce8ac226a6792fea0c146b94d0ec1b1edd5a9f76c` |
| `meas_v2_2600_30x30` | 26 | `ee10048e1e483697842d6aaedd1bef42689e9156eef7ab047490d3530d06bc57` |

### `meas_v2_2509_20x22_c*_n500_s2.bin` (`β = 2.509`, `20×22³`, `N = 16,000`)

| Channel | Ops | `B` (cert) | `B` (sample) | `min m_eff ± jk` (`t`) | `V_n` / `sd` | `eps` (`m=1` / `m=6`) | Certified bound (`m_eff + corr`, `t`) | Usable |
| --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: |
| `a1pp_15op` | 15 | 27 | 0.6135 (`44.0×`) | `0.530146 ± 0.143413` (`t=6`) | `6.06e-3` / `7.786e-2` (`t=1`) | `—` / `0.007237–0.007238` | **vacuous** (`eps ≥ C(t+1)` on all 6 slices) | 0/6 |
| `e2pp` (`e1+e2`) | 18 | 48 | 0.0291 (`1,648.5×`) | `0.697289 ± 1.270344` (`t=6`, noise-dominated) | `2.80e-6` / `1.672e-3` (`t=1`) | `—` / `0.01177` | **vacuous** (`eps ≥ C(t+1)` on all 6 slices) | 0/6 |
| `torelon` | 9 | 18 | 0.5891 (`30.6×`) | `0.605738 ± 0.070202` (`t=6`) | `1.048e-3` / `3.237e-2` (`t=1`) | `—` / `0.004699, 0.004661` (`m=7`) | **`m_min ≤ 0.888390`** (`m_cosh = 0.698911`, `t=1`, `d=9`) | 4/6 |

On `2509_20x22`, the `e2pp` jackknife error at `t = 6` (`± 1.270344`) is nearly twice the central
value (`0.697289`): that slice is noise-dominated rather than a converged effective-mass estimate
(`C(9)` is non-positive, and `1` of `10` slices is undefined).

### `meas_v2_2509_20x26_c*_n500_s2.bin` (`β = 2.509`, `20×26³`, `N = 16,000`)

| Channel | Ops | `B` (cert) | `B` (sample) | `min m_eff ± jk` (`t`) | `V_n` / `sd` | `eps` (`m=1` / `m=6`) | Certified bound (`m_eff + corr`, `t`) | Usable |
| --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: |
| `a1pp_15op` | 15 | 27 | 0.4527 (`59.6×`) | `0.711527 ± 0.017349` (`t=2`) | `3.52e-3` / `5.936e-2` (`t=2`) | `—` / `0.006992–0.006993` | **vacuous** (`eps ≥ C(t+1)` on all 6 slices) | 0/6 |
| `e2pp` (`e1+e2`) | 18 | 48 | 0.0205 (`2,339.3×`) | `0.904918 ± 0.063485` (`t=3`) | `7.96e-7` / `8.922e-4` (`t=2`) | `—` / `0.01177` | **vacuous** (`eps ≥ C(t+1)` on all 6 slices) | 0/6 |
| `torelon` | 9 | 18 | 0.3115 (`57.8×`) | `0.636897 ± 0.081902` (`t=5`) | `2.762e-4` / `1.662e-2` (`t=1`) | `—` / `0.004576, 0.004566` (`m=7`) | **`m_min ≤ 1.279139`** (`m_cosh = 0.839699`, `t=1`, `d=9`) | 2/6 |

### `meas_v2_2600_30x30_c*_n500_s3.bin` (`β = 2.600`, `30×30³`, `N = 13,000`)

| Channel | Ops | `B` (cert) | `B` (sample) | `min m_eff ± jk` (`t`) | `V_n` / `sd` | `eps` (`m=1` / `m=6`) | Certified bound (`m_eff + corr`, `t`) | Usable |
| --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: |
| `a1pp_15op` | 15 | 27 | 0.3612 (`74.8×`) | `0.485830 ± 0.028088` (`t=5`) | `1.77e-3` / `4.208e-2` (`t=1`) | `—` / `0.008342` | **vacuous** (`eps ≥ C(t+1)` on all 6 slices) | 0/6 |
| `e2pp` (`e1+e2`) | 18 | 48 | 0.00855 (`5,614.5×`) | `0.726887 ± 0.021938` (`t=3`) | `2.58e-7` / `5.080e-4` (`t=1`) | `—` / `0.01449` | **vacuous** (`eps ≥ C(t+1)` on all 6 slices) | 0/6 |
| `torelon` | 9 | 18 | 0.2642 (`68.1×`) | `0.508009 ± 0.012827` (`t=4`) | `2.861e-4` / `1.692e-2` (`t=1`) | `—` / `0.005623, 0.005614` (`m=7`) | **`m_min ≤ 0.886272`** (`m_cosh = 0.565783`, `t=1`, `d=14`) | 4/6 |

### Cross-ensemble summary (`t ∈ [1, 6]`, `δ = 0.05`, `m = 6`)

| Ensemble | `β` | `Lt × L³` | `N` | `torelon` cert upper bound (`t=1`) | `torelon` `min m_eff ± jk` | Ratio | `a1pp_15op` `B` looseness | `e2pp` `B` looseness | `torelon` `B` looseness |
| --- | ---: | --- | ---: | --- | --- | ---: | ---: | ---: | ---: |
| `2509_20x22` | 2.509 | `20×22³` | 16,000 | **`m_min ≤ 0.888`** (`4/6`) | `0.606 ± 0.070` (`t=6`) | `1.47×` | `44.0×` (vacuous) | `1,648.5×` (vacuous) | `30.6×` |
| `2509_20x26` | 2.509 | `20×26³` | 16,000 | **`m_min ≤ 1.279`** (`2/6`) | `0.637 ± 0.082` (`t=5`) | `2.01×` | `59.6×` (vacuous) | `2,339.3×` (vacuous) | `57.8×` |
| `2600_30x30` | 2.600 | `30×30³` | 13,000 | **`m_min ≤ 0.886`** (`4/6`) | `0.508 ± 0.013` (`t=4`) | `1.74×` | `74.8×` (vacuous) | `5,614.5×` (vacuous) | `68.1×` |

For `a1pp_15op` and `e2pp`, reference `V_n` values in the tables above are `sd²` at the slice indicated
in parentheses, since their certified windows have no argmin. On `a1pp_15op`, `2` of `10` slices on
`2509_20x26` (`t = 8, 9`) and `5` of `15` slices on `2600_30x30` (`t = 10..14`) have non-positive or
undefined `m_eff`.

### Clean CUDA `SU2MV002` certificate run (`build/su2_cert_v1_cuda/`, `fce38ba`, `backend=cuda`, `git_dirty=false`)

All three ensembles were regenerated on the RTX 5060 Ti (`binary_sha256=a3f507e1ac61`, `25m38s` total)
with `.meta` sidecars alongside every chunk (`stderr: CLEAN`, `missing=0`, `inc=0`). Because
`SU2_MAX_SMEAR_LEVELS` moved from `3` (December `SU2MV001`) to `4` (current `SU2MV002`), the two
results are reported separately: **4-level** as the headline improved estimator, **3-level** as the
direct replication check, and **December `SU2MV001`** as the historical column.

| Ensemble | **4-level headline** (`n_ops=12, B=24`) | 3-level replication (`n_ops=9, B=18`) | Historical Dec `SU2MV001` (`n_ops=9, B=18`) | 3-level vs Dec | 4-level vs 3-level |
| --- | :---: | :---: | :---: | :---: | :---: |
| `2509_20x22` (`N=16,000`) | **`0.841191`** (`4/6`, jk `0.543±0.042`) | `0.886554` (`m_cosh=0.697561`) | `0.888390` (`m_cosh=0.698911`) | `-0.21%` | **`-5.12%`** |
| `2509_20x26` (`N=16,000`) | **`1.182819`** (`2/6`, jk `0.670±0.050`) | `1.299435` (`m_cosh=0.854272`) | `1.279139` (`m_cosh=0.839699`) | `+1.59%` | **`-8.97%`** |
| `2600_30x30` (`N=13,000`) | **`0.771589`** (`4/6`, jk `0.502±0.011`) | `0.881164` (`m_cosh=0.562551`) | `0.886272` (`m_cosh=0.565783`) | `-0.58%` | **`-12.43%`** |

- **Why `eps` agrees to five decimals across the two independent 3-level datasets:** on
  `2509_20x22` (`0.0046964 / 0.0046622` vs `0.0046986 / 0.0046612`), `2509_20x26`
  (`0.0045754 / 0.0045658` vs `0.0045758 / 0.0045658`), and `2600_30x30`
  (`0.0056236 / 0.0056145` vs `0.0056229 / 0.0056144`), the bound is **range-dominated** because `B`
  is `30×–70×` above the sample range. In practice it behaves like a Hoeffding bound and the empirical
  variance contributes almost nothing.
- **On `2509_20x26` (`+1.59%`):** that shift is inside the jackknife error (`m_cosh` `0.854272` vs
  `0.839699`, `diff = +0.014573`).
- **4-level improvement:** adding the 4th smear level lowers the 95% upper bound by `5.1%–12.4%` on
  the same physical torelon mass despite `B` rising from `18` to `24` (`eps` ~`1.35×` larger); the
  gain comes from the larger variational basis, not from the backend.
- **`a1pp_15op` and `e2pp` remain vacuous** on all three CUDA ensembles (`0/9` on `Lt=20`, `0/14` on
  `Lt=30`): `a1pp_15op` (`20` ops, `B=36`) is `38.0×–71.7×` loose and `e2pp` (`24` ops, `B=64`) is
  `1,496.5×–4,997.1×` loose.

#### Spatial scaling of `sd(t=1)` and `B_sample / sd` (`β = 2.600`, `L = 24, 28, 30, 36, 40`)
This does not change the certificate (which correctly uses the deterministic pointwise `B` required
by empirical Bernstein); it documents the target rates for a future spatial concentration theorem:

- **`e2pp` (`⟨O_i⟩ = 0`):** `sd(t=1)` scales with full slope **`-3.12 ± 0.04`** (`L=24..30`:
  `-3.23` → `L=30..40`: **`-3.04`**, matching the CLT quadratic target **`L^(-3)`**). The steeper
  `-3.31` on `B_sample` is an extreme-value range shift (`B/sd`: `18.63, 19.39, 19.18, 17.12, 17.65`).
  Crucially, for `N = 13,000` Gaussian samples the expected range is `~8.7 · sd`; `e2pp` sits at
  **`17.1–19.4 · sd` (~2× Gaussian)**, showing genuine heavy-tail outliers. A range-based bound pays
  for those tails regardless of smearing or statistics; tightening `e2pp` requires a variance-based
  bound with a separately justified truncation.
- **`a1pp_15op` (`⟨O_i⟩ ≠ 0`):** `sd(t=1)` crosses over from **`-2.46`** (`L=24..30`) to
  **`-1.54`** (`L=30..40`), landing on the CLT linear-cross-term asymptote **`L^(-3/2)`**, with
  **`B/sd = 7.27–8.80`** (consistent with Gaussian).

Full JSON outputs: `runs/effective_mass_bound_cuda_{2509_20x22,2509_20x26,2600_30x30}_{torelon,a1pp_15op,e2pp}.json`.

**Synthetic validation** (`--synthetic`, seed 20261221, 400 configurations, 2% relative noise per
configuration, 40 jackknife blocks, `Lt = 64`, `C(t) = 1.0 exp(-0.5 t) + 0.4 exp(-1.5 t)`):

| t | m_eff | error |
| --- | --- | --- |
| 0 | 0.7007 | 0.0019 |
| 1 | 0.5831 | 0.0014 |
| 2 | 0.5340 | 0.0015 |
| 3 | 0.5135 | 0.0017 |
| 4 | 0.5043 | 0.0018 |
| 5 | 0.4998 | 0.0015 |
| 6 | 0.5020 | 0.0013 |

The curve sits above `m_1 = 0.5` and decreases toward it, which is statements (1) and (2) at work; the
minimum over `t ∈ [1, 6]` is `0.4998 ± 0.0015` at `t = 5`. Statement (3) is visible as the approach to
`0.5` from above; the residual `0.12σ` excursion below is the statistical error the theorem does not
cover.
