# The effective-mass bound: what is proved and what is not

**Date.** 21 December 2026.

**Where.** `analysis/effective_mass_bound.py` (the application to the measured correlators) and
`docs/effective-mass-bound.md` (this note).

**Status of the Lean formalisation.** A Lean module, `lean/LatticeGauge/EffectiveMassBound.lean`,
is written but is not in the tree: it has not been type-checked, because the machine that wrote it
could not materialise Mathlib (`lake exe cache get` failed twice on partial-clone I/O). An unbuilt
module is not being committed. The three statements below are proved on paper here, and the
formalisation lands when it builds.

**Why it exists.** Every mass in `RESULTS.md` and in the gate04/05/06 artifacts comes from the smallest
effective mass on a plateau. That number is usually described as an estimate of the gap, with the
plateau choice as a systematic. For a correlator that is a finite sum of decaying exponentials it is
more than that: it is an upper bound on the lightest mass in the representation. That statement is proved below and is
being formalised; this note says exactly how far it reaches.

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

## What is not proved

* **The Monte Carlo estimate is not certified.** The theorem is about the exact correlator. The number
  the script prints carries a statistical error from the ensemble, estimated with a delete-one-block
  jackknife. That error is a statistical error, not a bound: no interval arithmetic is involved
  anywhere, and a 1σ fluctuation can put the measured minimum slightly below the true `m_min`. In the
  synthetic validation below the minimum over `t ∈ [1, 6]` is `0.4998 ± 0.0015` against a true
  `m_1 = 0.5`, i.e. `0.12σ` below. The theorem says the exact quantity is above `m_min`; it says
  nothing about where a noisy estimate of it lands.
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

## Applying it

    python3 analysis/effective_mass_bound.py --npz runs/correlators/<box>__<channel>_per_config.npz
    python3 analysis/effective_mass_bound.py --bin-glob 'build/su2_gate06_runs/meas_v2_2600_30x30_c*_n500_s3.bin' --channel torelon
    python3 analysis/effective_mass_bound.py --synthetic

The script reads the per-configuration sidecar written by `save_per_config_sidecar` (or the raw
`SU2MV001`/`SU2MV002` chunks), forms the trace correlator per channel, computes `m_eff(t)` with a
delete-one-block jackknife error on every slice, and reports the bound as the minimum `m_eff` over each
requested window with its error and the `t` where it occurs. It has not been run on the real ensembles
in this checkout because `build/` is empty; the only numbers in this note come from the synthetic
validation.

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
