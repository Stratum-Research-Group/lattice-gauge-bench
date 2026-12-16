/-
  Balaban-Style Multi-Scale RG Contraction & Uniform Small-Field Stability
  Proves that an inductive RG step `E_{k+1} <= rho * E_k + C` (in cleared denominator form
  `D * E_{k+1} <= R * E_k + C` with `0 <= R < D` and `C <= (D - R) * B`) preserves
  the uniform bound `E_k <= B` across all RG scales `k : Nat`.
  Zero `sorry`, zero custom axioms.
-/

namespace LatticeGauge

/-- Inductive RG Small-Field Stability Theorem:
    If initial error satisfies `E 0 <= B`, and every RG blocking step satisfies
    `D * E (k + 1) <= R * E k + C` with `0 < D`, `0 <= R`, and `C <= (D - R) * B`,
    then `E k <= B` uniformly for all RG scales `k : Nat`. -/
theorem balaban_rg_uniform_bound
    (E : Nat → Int) (D R C B : Int)
    (hD : 0 < D) (hR : 0 ≤ R) (hB : 0 ≤ B)
    (h0 : E 0 ≤ B)
    (hC : C ≤ (D - R) * B)
    (hstep : ∀ k, D * E (k + 1) ≤ R * E k + C) :
    ∀ k, E k ≤ B := by
  intro k
  induction k with
  | zero => exact h0
  | succ m ih =>
    have hm : D * E (m + 1) ≤ R * E m + C := hstep m
    have hRE : R * E m ≤ R * B := Int.mul_le_mul_of_nonneg_left ih hR
    have hsum : D * E (m + 1) ≤ D * B := by
      calc D * E (m + 1) ≤ R * E m + C := hm
        _ ≤ R * B + (D - R) * B := Int.add_le_add hRE hC
        _ = D * B := by
          rw [Int.sub_mul]
          omega
    exact Int.le_of_not_gt fun hgt => by
      have hmul : D * B < D * E (m + 1) := Int.mul_lt_mul_of_pos_left hgt hD
      omega

end LatticeGauge
