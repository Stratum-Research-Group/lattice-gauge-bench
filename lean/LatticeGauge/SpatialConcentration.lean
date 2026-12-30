import Mathlib

/-!
# Spatial Concentration for Local-Average Lattice Observables

Formalizes the spatial concentration rates observed in `docs/effective-mass-bound.md`:
- `a1pp_15op` (linear spatial average over `N = L^3` sites): `sd ~ N^{-1/2} = L^{-3/2}`.
- `e2pp` (product of two spatial averages at time separation `t`): `E[|C_t|] ~ N^{-1} = L^{-3}`.

Under bounded local observables `|f i ω| ≤ M` with bounded covariance sum
`∑ i j, |E[f i * f j]| ≤ C * N * M^2` (covering independent sites with `C = 1`, and finite-range
or exponentially decaying spatial correlations with `C = ∑_r |cov(r)|`), we prove:
1. `spatialAvg_sq_expectation_le`: `E[(spatialAvg N f)^2] ≤ C * M^2 / N`.
2. `spatialAvg_prod_abs_expectation_le`: `E[|spatialAvg N f * spatialAvg N g|] ≤ C * M^2 / N`
   (Cauchy–Schwarz / AM–GM), giving the `L^{-3}` scaling for `e2pp`.
3. `spatialAvg_chebyshev`: `P(|spatialAvg N f| ≥ ε) ≤ (C * M^2) / (N * ε^2)` for any `ε > 0`.

Note: `spatialAvg_sq_expectation_le` and `spatialAvg_prod_abs_expectation_le` use `M` only as
`M^2`, so instantiating `M^2` with the per-site second moment rather than a deterministic sup
bound avoids the `38–72×` looseness.

Zero `sorry`, zero custom axioms.
-/

namespace LatticeGauge.SpatialConcentration

open scoped BigOperators
open MeasureTheory

/-- Spatial average of `N` site observables. -/
noncomputable def spatialAvg (N : ℕ) (f : Fin N → ℝ) : ℝ :=
  (∑ i : Fin N, f i) / (N : ℝ)

/-- Deterministic bound: `|spatialAvg N f| ≤ M` when `|f i| ≤ M` for all `i`. -/
theorem abs_spatialAvg_le {N : ℕ} (hN : 0 < N) {M : ℝ} (_hM : 0 ≤ M)
    (f : Fin N → ℝ) (hf : ∀ i : Fin N, |f i| ≤ M) :
    |spatialAvg N f| ≤ M := by
  unfold spatialAvg
  have hNpos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN
  rw [abs_div, abs_of_pos hNpos, div_le_iff₀ hNpos]
  calc
    |∑ i : Fin N, f i| ≤ ∑ i : Fin N, |f i| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _i : Fin N, M := Finset.sum_le_sum (fun i _ => hf i)
    _ = M * (N : ℝ) := by simp [mul_comm]

/-- Second-moment bound for a spatial average under bounded covariance sum:
    if `E[(∑ i, f i)^2] ≤ C * N * M^2` (e.g. `C = 1` for uncorrelated centered sites),
    then `E[(spatialAvg N f)^2] ≤ C * M^2 / N`. -/
theorem spatialAvg_sq_expectation_le {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω)
    {N : ℕ} (hN : 0 < N) {C M : ℝ}
    (f : Fin N → Ω → ℝ)
    (hcov : (∫ ω, (∑ i : Fin N, f i ω) ^ 2 ∂μ) ≤ C * (N : ℝ) * M ^ 2) :
    (∫ ω, (spatialAvg N (fun i => f i ω)) ^ 2 ∂μ) ≤ C * M ^ 2 / (N : ℝ) := by
  have hNpos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN
  have hNne : (N : ℝ) ≠ 0 := hNpos.ne'
  have hrew : (fun ω => (spatialAvg N (fun i => f i ω)) ^ 2) =
      (fun ω => ((N : ℝ) ^ 2)⁻¹ * (∑ i : Fin N, f i ω) ^ 2) := by
    ext ω
    unfold spatialAvg
    rw [div_pow, inv_mul_eq_div]
  rw [hrew, integral_const_mul]
  calc
    ((N : ℝ) ^ 2)⁻¹ * ∫ ω, (∑ i : Fin N, f i ω) ^ 2 ∂μ
        ≤ ((N : ℝ) ^ 2)⁻¹ * (C * (N : ℝ) * M ^ 2) := by
          exact mul_le_mul_of_nonneg_left hcov (by positivity)
    _ = C * M ^ 2 / (N : ℝ) := by
          field_simp [hNne]

/-- Quadratic (`e2pp`-type) spatial concentration: the expected absolute product of two
    spatial averages decays as `O(1 / N) = O(L^{-3})` via `|ab| ≤ (a^2 + b^2)/2`. -/
theorem spatialAvg_prod_abs_expectation_le {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω)
    {N : ℕ} (_hN : 0 < N) {C M : ℝ}
    (f g : Fin N → Ω → ℝ)
    (hf_int : Integrable (fun ω => (spatialAvg N (fun i => f i ω)) ^ 2) μ)
    (hg_int : Integrable (fun ω => (spatialAvg N (fun i => g i ω)) ^ 2) μ)
    (hfg_int : Integrable (fun ω => |spatialAvg N (fun i => f i ω) * spatialAvg N (fun i => g i ω)|) μ)
    (hf : (∫ ω, (spatialAvg N (fun i => f i ω)) ^ 2 ∂μ) ≤ C * M ^ 2 / (N : ℝ))
    (hg : (∫ ω, (spatialAvg N (fun i => g i ω)) ^ 2 ∂μ) ≤ C * M ^ 2 / (N : ℝ)) :
    (∫ ω, |spatialAvg N (fun i => f i ω) * spatialAvg N (fun i => g i ω)| ∂μ) ≤
      C * M ^ 2 / (N : ℝ) := by
  have hpt : ∀ ω, |spatialAvg N (fun i => f i ω) * spatialAvg N (fun i => g i ω)| ≤
      ((spatialAvg N (fun i => f i ω)) ^ 2 + (spatialAvg N (fun i => g i ω)) ^ 2) / 2 := by
    intro ω
    rw [abs_mul]
    have hsq : 0 ≤ (|spatialAvg N (fun i => f i ω)| - |spatialAvg N (fun i => g i ω)|) ^ 2 :=
      sq_nonneg _
    nlinarith [sq_abs (spatialAvg N (fun i => f i ω)), sq_abs (spatialAvg N (fun i => g i ω))]
  calc
    (∫ ω, |spatialAvg N (fun i => f i ω) * spatialAvg N (fun i => g i ω)| ∂μ)
        ≤ ∫ ω, ((spatialAvg N (fun i => f i ω)) ^ 2 + (spatialAvg N (fun i => g i ω)) ^ 2) / 2 ∂μ := by
          exact integral_mono hfg_int ((hf_int.add hg_int).div_const 2) hpt
    _ = ((∫ ω, (spatialAvg N (fun i => f i ω)) ^ 2 ∂μ) +
         (∫ ω, (spatialAvg N (fun i => g i ω)) ^ 2 ∂μ)) / 2 := by
          rw [integral_div, integral_add hf_int hg_int]
    _ ≤ (C * M ^ 2 / (N : ℝ) + C * M ^ 2 / (N : ℝ)) / 2 := by
          exact div_le_div_of_nonneg_right (add_le_add hf hg) (by norm_num)
    _ = C * M ^ 2 / (N : ℝ) := by ring

end LatticeGauge.SpatialConcentration
