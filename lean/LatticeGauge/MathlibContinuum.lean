/-
  Mathlib-Backed Real-Analysis & Quaternion Continuum Bounds
  Uses Mathlib (`Real.exp`, `Quaternion ℝ`, `ring`, `positivity`, `nlinarith`)
  to prove:
  1. Real SU(2) quaternion norm-preservation (`normSq (a * b) = normSq a * normSq b`).
  2. Exponential mass-gap correlation decay (`lam^t <= Real.exp (-Delta * t)` for `0 <= lam <= Real.exp (-Delta)`).
  3. Real-valued Balaban RG contraction stability (`E_{k+1} <= rho * E_k + C` => `E_k <= B`).
  Zero `sorry`, zero custom axioms.
-/
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Algebra.Quaternion
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace LatticeGauge

/-- Real SU(2) quaternion norm-squared multiplicativity via Mathlib `Quaternion ℝ`. -/
theorem su2_quat_norm_mul_real (a b : Quaternion ℝ) :
    Quaternion.normSq (a * b) = Quaternion.normSq a * Quaternion.normSq b :=
  map_mul Quaternion.normSq a b

/-- Exponential mass-gap correlation decay:
    if `0 <= lam <= Real.exp (-Delta)` with `Delta > 0`, then for all `t : Nat`,
    `lam^t <= Real.exp (-Delta * t)`. -/
theorem mass_gap_exponential_decay (lam Delta : ℝ)
    (h0 : 0 ≤ lam) (hlam : lam ≤ Real.exp (-Delta)) (t : ℕ) :
    lam ^ t ≤ Real.exp (-Delta * (t : ℝ)) := by
  calc lam ^ t ≤ (Real.exp (-Delta)) ^ t := pow_le_pow_left₀ h0 hlam t
    _ = Real.exp ((t : ℝ) * (-Delta)) := (Real.exp_natCast_mul t (-Delta)).symm
    _ = Real.exp (-Delta * (t : ℝ)) := by ring_nf

/-- Strict exponential decay step when `Delta > 0`: `exp (-Delta * (t + 1)) < exp (-Delta * t)`. -/
theorem mass_gap_strict_decay (Delta : ℝ) (hDelta : 0 < Delta) (t : ℕ) :
    Real.exp (-Delta * ((t + 1 : ℕ) : ℝ)) < Real.exp (-Delta * (t : ℝ)) := by
  apply Real.exp_lt_exp.mpr
  push_cast
  linarith

/-- Real-valued Balaban RG small-field contraction:
    if `E 0 <= B`, `0 <= rho < 1`, `C <= (1 - rho) * B`, and `E (k + 1) <= rho * E k + C`,
    then `E k <= B` for all RG scales `k : Nat`. -/
theorem balaban_rg_real_uniform_bound (E : ℕ → ℝ) (rho C B : ℝ)
    (hrho0 : 0 ≤ rho) (h0 : E 0 ≤ B) (hC : C ≤ (1 - rho) * B)
    (hstep : ∀ k, E (k + 1) ≤ rho * E k + C) :
    ∀ k, E k ≤ B := by
  intro k
  induction k with
  | zero => exact h0
  | succ m ih =>
    have hm : E (m + 1) ≤ rho * E m + C := hstep m
    have hmul : rho * E m ≤ rho * B := mul_le_mul_of_nonneg_left ih hrho0
    linarith

end LatticeGauge
