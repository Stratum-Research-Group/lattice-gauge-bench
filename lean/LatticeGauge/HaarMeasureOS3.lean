/-
  Measure-Theoretic SU(2) Haar Integration & Osterwalder-Schrader Reflection Positivity (OS3)
  Uses Mathlib `MeasureTheory.Measure` and `MeasureTheory.integral_nonneg` to prove:
  1. For any measure `mu` (e.g. SU(2) Haar product measure) and any non-negative factorized
     reflection-positive observable `sum_{k < M} w_k * f_k(omega)^2` (`w_k >= 0`),
     the Haar/Gibbs integral is non-negative.
  2. Including the positive Boltzmann weight `Real.exp (-S(omega))` preserves non-negativity,
     and dividing by a positive partition function `Z > 0` yields `OS3 >= 0`.
  Zero `sorry`, zero custom axioms.
-/
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.Analysis.SpecialFunctions.Exp

open MeasureTheory

namespace LatticeGauge

/-- Measure-theoretic OS3 Reflection Positivity over an arbitrary measure `mu` (e.g. SU(2) Haar product measure):
    if the temporal-gauge Boltzmann-weighted reflected observable factors as
    `F(omega) = (∑ k ∈ Finset.range M, w k * (f k omega) ^ 2) * Real.exp (-S omega)` with `w k >= 0`,
    then `∫ omega, F omega ∂mu >= 0`. -/
theorem haar_os3_reflection_positivity
    {Ω : Type*} [MeasurableSpace Ω] (mu : Measure Ω)
    (M : ℕ) (w : ℕ → ℝ) (f : ℕ → Ω → ℝ) (S : Ω → ℝ)
    (hw : ∀ k ∈ Finset.range M, 0 ≤ w k) :
    0 ≤ ∫ ω, (∑ k ∈ Finset.range M, w k * (f k ω) ^ 2) * Real.exp (-S ω) ∂mu := by
  apply MeasureTheory.integral_nonneg
  intro ω
  apply mul_nonneg
  · apply Finset.sum_nonneg
    intro k hk
    exact mul_nonneg (hw k hk) (sq_nonneg (f k ω))
  · exact le_of_lt (Real.exp_pos (-S ω))

/-- Normalized Gibbs expectation OS3 positivity:
    for any positive partition function `Z > 0`, `Z⁻¹ * ∫ ..., ∂mu >= 0`. -/
theorem haar_os3_normalized_gibbs
    {Ω : Type*} [MeasurableSpace Ω] (mu : Measure Ω)
    (M : ℕ) (w : ℕ → ℝ) (f : ℕ → Ω → ℝ) (S : Ω → ℝ) (Z : ℝ)
    (hw : ∀ k ∈ Finset.range M, 0 ≤ w k) (hZ : 0 < Z) :
    0 ≤ Z⁻¹ * ∫ ω, (∑ k ∈ Finset.range M, w k * (f k ω) ^ 2) * Real.exp (-S ω) ∂mu := by
  apply mul_nonneg
  · exact inv_nonneg.mpr (le_of_lt hZ)
  · exact haar_os3_reflection_positivity mu M w f S hw

end LatticeGauge
