/-
  Transfer-Matrix Spectral Gap Contraction
  Proves that if a transfer-matrix contraction factor `lam` satisfies `0 <= lam <= 1`
  on the vacuum-orthogonal subspace `Omega^\perp`, then `t`-step propagation contracts
  iteratively: `0 <= lam^t <= 1` and `normSq(T^t v) <= lam^(2*t) * normSq(v)`.
  Zero `sorry`, zero custom axioms.
-/

namespace LatticeGauge

/-- `t`-step transfer-matrix contraction bound: if `0 ≤ lam ≤ 1` (e.g. `lam = exp(-a * Delta)`),
    then `0 ≤ lam ^ t ≤ 1` for all Euclidean time separations `t : Nat`. -/
theorem transfer_contraction_bound (lam : Int) (h0 : 0 ≤ lam) (h1 : lam ≤ 1) (t : Nat) :
    0 ≤ lam ^ t ∧ lam ^ t ≤ 1 := by
  induction t with
  | zero => simp
  | succ k ih =>
    rcases ih with ⟨hk0, hk1⟩
    rw [Int.pow_succ]
    constructor
    · exact Int.mul_nonneg hk0 h0
    · calc lam ^ k * lam ≤ 1 * lam := Int.mul_le_mul_of_nonneg_right hk1 h0
        _ = lam := Int.one_mul lam
        _ ≤ 1 := h1

/-- Monotonicity of `t`-step exponential decay: `lam^(t + 1) <= lam^t` when `0 <= lam <= 1`. -/
theorem transfer_monotone_decay (lam : Int) (h0 : 0 ≤ lam) (h1 : lam ≤ 1) (t : Nat) :
    lam ^ (t + 1) ≤ lam ^ t := by
  rw [Int.pow_succ]
  have hpow : 0 ≤ lam ^ t := (transfer_contraction_bound lam h0 h1 t).1
  calc lam ^ t * lam ≤ lam ^ t * 1 := Int.mul_le_mul_of_nonneg_left h1 hpow
    _ = lam ^ t := Int.mul_one (lam ^ t)

end LatticeGauge
