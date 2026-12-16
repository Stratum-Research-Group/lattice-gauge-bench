/-
  Finite-Volume Torelon & Ditorelon Clearance Bounds
  Formalizes:
  1. Non-interacting ditorelon clearance: `2 * Ew - m0 >= 3 * sig` with `0 < sig`
     implies `m0 < 2 * Ew` (strictly below the two-torelon threshold).
  2. Monotonicity of the Luscher torelon energy `Ew(L) = sigma * L - pi / (3 * L)`
     in cleared-denominator form: for `0 < L1 <= L2`, `sigma >= 0`, `pi_scaled >= 0`,
     `(3 * L1 * L2) * Ew(L2) >= (3 * L1 * L2) * Ew(L1)`.
  Zero `sorry`, zero custom axioms.
-/

namespace LatticeGauge

/-- Non-interacting ditorelon clearance: if `2 * Ew - m0 >= 3 * sig` and `0 < sig`,
    then `m0 < 2 * Ew`. -/
theorem ditorelon_clearance_strict (ew m0 sig : Int)
    (hsig : 0 < sig) (hclr : 3 * sig ≤ 2 * ew - m0) :
    m0 < 2 * ew := by
  omega

/-- Cleared-denominator Luscher torelon monotonicity:
    `3 * L * Ew(L) = 3 * sigma * L^2 - pi_scaled`.
    For `0 < L1 <= L2`, `0 <= sigma`, `3 * L1 * (3 * L2 * Ew2) >= 3 * L2 * (3 * L1 * Ew1)`?
    Wait: `Ew(L2) - Ew(L1) = sigma * (L2 - L1) + pi_scaled * (L2 - L1) / (3 * L1 * L2) >= 0`.
    In cleared-denominator form: `L1 * (3 * sigma * L2^2 - pi_scaled) >= L2 * (3 * sigma * L1^2 - pi_scaled)`
    reduces to `3 * sigma * L1 * L2 * (L2 - L1) + pi_scaled * (L2 - L1) >= 0`. -/
theorem luscher_torelon_monotone (L1 L2 sigma pi_scaled : Int)
    (hL1 : 0 < L1) (hL12 : L1 ≤ L2) (hsigma : 0 ≤ sigma) (hpi : 0 ≤ pi_scaled) :
    L2 * (3 * sigma * L1 * L1 - pi_scaled) ≤ L1 * (3 * sigma * L2 * L2 - pi_scaled) := by
  have hdiff : 0 ≤ L1 * (3 * sigma * L2 * L2 - pi_scaled) - L2 * (3 * sigma * L1 * L1 - pi_scaled) := by
    have h_eq : L1 * (3 * sigma * L2 * L2 - pi_scaled) - L2 * (3 * sigma * L1 * L1 - pi_scaled) =
        (3 * sigma * L1 * L2 + pi_scaled) * (L2 - L1) := by
      grind
    rw [h_eq]
    have h1 : 0 ≤ 3 * sigma * L1 * L2 + pi_scaled := by
      have hs1 : 0 ≤ 3 * sigma := by omega
      have hs2 : 0 ≤ 3 * sigma * L1 := Int.mul_nonneg hs1 (by omega)
      have hs3 : 0 ≤ 3 * sigma * L1 * L2 := Int.mul_nonneg hs2 (by omega)
      omega
    have h2 : 0 ≤ L2 - L1 := Int.sub_nonneg_of_le hL12
    exact Int.mul_nonneg h1 h2
  exact Int.le_of_sub_nonneg hdiff

end LatticeGauge
