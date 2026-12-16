/-
  Osterwalder-Schrader Physical Hilbert Space & Self-Adjoint Transfer Matrix
  Uses Mathlib `InnerProductSpace ℝ H` and `ContinuousLinearMap` (`H →L[ℝ] H`) to prove:
  1. Two-step transfer-matrix positivity: for any self-adjoint `T : H →L[ℝ] H`,
     `0 <= ⟪T (T v), v⟫_ℝ` (since `⟪T (T v), v⟫_ℝ = ‖T v‖^2 >= 0`).
  2. Iterative spectral-gap contraction on the vacuum-orthogonal subspace `Omega^\perp`:
     if `‖T v‖ <= lam * ‖v‖` (`0 <= lam <= Real.exp (-Delta)`) and `T` preserves `Omega^\perp`,
     then `‖T^[t] v‖ <= Real.exp (-Delta * t) * ‖v‖` and
     `⟪T^[t] v, v⟫_ℝ <= Real.exp (-Delta * t) * ‖v‖^2`.
  Zero `sorry`, zero custom axioms.
-/
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Basic
import LatticeGauge.MathlibContinuum

namespace LatticeGauge

/-- Two-step transfer-matrix positivity on `H_OS`:
    for any self-adjoint `T : H →L[ℝ] H`, `0 <= inner ℝ (T (T v)) v`. -/
theorem os_transfer_two_step_pos
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H]
    (T : H →L[ℝ] H) (hT : IsSelfAdjoint T) (v : H) :
    0 ≤ inner ℝ (T (T v)) v := by
  have hadj : T.adjoint = T := hT.adjoint_eq
  calc 0 ≤ ‖T v‖ ^ 2 := sq_nonneg ‖T v‖
    _ = inner ℝ (T v) (T v) := (real_inner_self_eq_norm_sq (T v)).symm
    _ = inner ℝ (T v) (T.adjoint v) := by rw [hadj]
    _ = inner ℝ (T (T v)) v := ContinuousLinearMap.adjoint_inner_right T (T v) v

/-- Iterative norm contraction on `Omega^\perp`:
    if `T` preserves `P : H → Prop` and contracts `‖T u‖ <= lam * ‖u‖` for `u` in `P`,
    then `‖T^[t] v‖ <= lam^t * ‖v‖` for all `t : Nat`. -/
theorem os_transfer_iter_norm_le
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    (T : H →L[ℝ] H) (P : H → Prop) (lam : ℝ) (hlam : 0 ≤ lam)
    (hpres : ∀ u, P u → P (T u))
    (hcon : ∀ u, P u → ‖T u‖ ≤ lam * ‖u‖)
    (v : H) (hv : P v) (t : ℕ) :
    ‖T^[t] v‖ ≤ lam ^ t * ‖v‖ ∧ P (T^[t] v) := by
  induction t with
  | zero =>
    simp only [Function.iterate_zero, id_eq, pow_zero, one_mul]
    exact ⟨le_rfl, hv⟩
  | succ k ih =>
    rcases ih with ⟨hk_norm, hk_P⟩
    rw [Function.iterate_succ_apply']
    refine ⟨?_, hpres (T^[k] v) hk_P⟩
    calc ‖T (T^[k] v)‖ ≤ lam * ‖T^[k] v‖ := hcon (T^[k] v) hk_P
      _ ≤ lam * (lam ^ k * ‖v‖) := mul_le_mul_of_nonneg_left hk_norm hlam
      _ = lam ^ (k + 1) * ‖v‖ := by rw [pow_succ']; ring

/-- Full Hilbert-space mass-gap correlation bound on `H_OS`:
    `⟪T^[t] v, v⟫_ℝ <= Real.exp (-Delta * t) * ‖v‖^2` for `v ∈ Omega^\perp`. -/
theorem os_transfer_hilbert_correlator_bound
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    (T : H →L[ℝ] H) (P : H → Prop) (lam Delta : ℝ)
    (hlam0 : 0 ≤ lam) (hlam : lam ≤ Real.exp (-Delta))
    (hpres : ∀ u, P u → P (T u))
    (hcon : ∀ u, P u → ‖T u‖ ≤ lam * ‖u‖)
    (v : H) (hv : P v) (t : ℕ) :
    inner ℝ (T^[t] v) v ≤ Real.exp (-Delta * (t : ℝ)) * ‖v‖ ^ 2 := by
  have hiter : ‖T^[t] v‖ ≤ lam ^ t * ‖v‖ := (os_transfer_iter_norm_le T P lam hlam0 hpres hcon v hv t).1
  have hexp : lam ^ t ≤ Real.exp (-Delta * (t : ℝ)) := mass_gap_exponential_decay lam Delta hlam0 hlam t
  calc inner ℝ (T^[t] v) v ≤ ‖T^[t] v‖ * ‖v‖ := real_inner_le_norm (T^[t] v) v
    _ ≤ (lam ^ t * ‖v‖) * ‖v‖ := mul_le_mul_of_nonneg_right hiter (norm_nonneg v)
    _ = lam ^ t * ‖v‖ ^ 2 := by ring
    _ ≤ Real.exp (-Delta * (t : ℝ)) * ‖v‖ ^ 2 := mul_le_mul_of_nonneg_right hexp (sq_nonneg ‖v‖)

end LatticeGauge
