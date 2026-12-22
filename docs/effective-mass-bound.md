# The effective-mass bound: what is proved and what is not

**Date.** 22 December 2026.

**Where.** `analysis/effective_mass_bound.py` (the application to the measured correlators) and
`docs/effective-mass-bound.md` (this note).

**Status of the Lean formalisation.** Everything in `lean/LatticeGauge/EffectiveMassBound.lean` builds:
the finite-spectral-representation result (`mmin_le_mEff`, `mEff_antitone`, `tendsto_mEff`), the
deterministic layer (`mmin_le_log_corrected`, `mmin_le_mEffOf_add`), the empirical-Bernstein layer
(`epsEmpBernstein`, `empBernstein_exp_le_delta`, `delta_of_emp_bernstein_tail`) and the mixing layer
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

**Layer 2, empirical Bernstein (`epsEmpBernstein`, `empBernstein_exp_le_delta`,
`delta_of_emp_bernstein_tail`).** For `N` independent configurations whose per-configuration value
lies in an interval of width `B` and whose empirical variance is `V`, the deviation `eps` has
probability at most `3 exp (-N eps^2 / (2 V + (2/3) B eps))` (Maurer–Pontil). At
`eps = sqrt (2 V log (3/δ) / N) + 3 B log (3/δ) / N` that bound is at most `δ`, which is what
`empBernstein_exp_le_delta` proves; `delta_of_emp_bernstein_tail` composes it with the hypothesis. The
factor 3 is the union bound over the data-derived variance estimate and the two sides of the deviation,
which is what allows `V` to be computed from the same sample as the mean. The inequality itself is the
statistical input and stays a named hypothesis, `EmpBernsteinTail`, exactly as Hoeffding's was:
independence is the only place it is used, and no mixing bound supplies it.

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

**What the certified `B` costs.** With the empirical-Bernstein certificate `B` enters only in the range
term `3 B log (3m/δ)/N`, which falls like `1/N` rather than `1/sqrt(N)`, and at the ensemble sizes in
hand that term is the larger of the two. It is still loose — it bounds every operator by 1 (or
`sqrt(2)`, `4/sqrt(6)`) while the measured operators sit far below that. Certified `eps` at
`δ = 0.05`, single slice (`m = 1`; a window-level statement at `δ/m` is a factor
`log(3m/δ)/log(3/δ)` larger in the range term, 1.44 at `m = 6`), at a per-configuration standard
deviation of 0.1:

| N | `a1pp_15op` (B = 30) | `e2pp` (B = 84) | `torelon` (B = 18) |
| --- | --- | --- | --- |
| 6 400 | 0.0612 | 0.1648 | 0.0381 |
| 13 000 | 0.0309 | 0.0819 | 0.0195 |
| 16 000 | 0.0253 | 0.0668 | 0.0161 |
| 32 000 | 0.0131 | 0.0338 | 0.0085 |
| 110 000 | 0.0042 | 0.0102 | 0.0029 |

At `N = 13 000` the split for `a1pp_15op` is 0.0284 range and 0.0025 variance; at 110 000 it is 0.0034
and 0.0009, so the range term dominates below `N ≈ 3 × 10^5` and a sharper `B` still buys most of the
improvement at the sizes in hand.

## What the certificate costs

Layer 1's correction is `eps / C(t) + eps / (C(t+1) - eps)`, so the amplification from `eps` to the
bound on `m_min` is not linear in `eps` and grows as the correlator decays. On the synthetic correlator
below (`C t = exp (-0.5 t) + 0.4 exp (-1.5 t)`), `δ = 0.05`, `m = 1`:

| eps | correction at t=2 | ratio | correction at t=5 | ratio |
| --- | --- | --- | --- | --- |
| 0.0010 | 0.0070 | 7.0 | 0.0326 | 32.6 |
| 0.0042 | 0.0296 | 7.1 | 0.1430 | 34.0 |
| 0.0131 | 0.0948 | 7.2 | 0.5154 | 39.3 |
| 0.0309 | 0.2368 | 7.7 | 2.0033 | 64.8 |
| 0.0612 | 0.5256 | 8.6 | vacuous | — |
| 0.1230 | 1.4935 | 12.1 | vacuous | — |

"Vacuous" means `eps ≥ C(t+1)`, so the hypothesis of layer 1 fails at that slice. The amplification is
about 7 at `t = 2` for the `eps` the certificate produces at the sizes in hand, and about 33 to 65 at
`t = 5`, which is why the bound is taken at the smallest `m_eff + correction`, not at the smallest
`m_eff`. Carrying the certified `eps` above (`B = 30`, standard deviation 0.1) through:

| N | eps | bound at t=2 | t at the minimum | bound |
| --- | --- | --- | --- | --- |
| 6 400 | 0.0612 | 0.533977 + 0.5256 | 2 | 1.059 |
| 13 000 | 0.0309 | 0.533977 + 0.2368 | 2 | 0.770 |
| 32 000 | 0.0131 | 0.533977 + 0.0948 | 2 | 0.629 |
| 110 000 | 0.0042 | 0.533977 + 0.0296 | 2 | 0.564 |

against a jackknife figure of `0.4998 ± 0.0015`. The certified bound sits 0.06 to 0.56 above the
jackknife value at these sizes, and it is the honest one: the jackknife is an estimate of variance,
not a bound. The illustrative column is not retired: it is the same formula with `B` from the sample
range instead of the normalisation, printed with `~`, and it is what the synthetic validation reports
because that ensemble's `(1 + Gaussian noise)` model has no a-priori range (`N = 400`, standard
deviation `7.734e-03` at `t = 2`, `eps = 0.0471`, bound `0.897`).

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
  gap of the measured representation is at least the smallest measured `m_eff`; that is all.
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

It has not been run on the real ensembles in this checkout because `build/` is empty; the only numbers
in this note come from the synthetic validation. That validation (`--synthetic`, seed 20261221, 400
configurations, 2% relative noise per configuration, 40 jackknife blocks, `Lt = 64`,
`C(t) = 1.0 exp(-0.5 t) + 0.4 exp(-1.5 t)`):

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
