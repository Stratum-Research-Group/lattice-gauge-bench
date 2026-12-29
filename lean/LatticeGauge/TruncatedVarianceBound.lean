import Mathlib

/-!
# Conditional Truncated-Variance Mean-Bias Bound

Additive Lean 4 module addressing heavy-tailed channels such as `e2pp` (`B / sd = 17.1–19.4`,
~2× Gaussian at `N = 13,000`). A range-based empirical-Bernstein bound pays for rare outliers
that `sd` never sees. Clamping samples at `±τ` (`0 ≤ τ ≤ M`) replaces the effective width `2M`
with `2τ` at the cost of an explicit deterministic bias bounded by `M * (exceedance fraction)`.

Zero `sorry`, zero custom axioms.
-/

namespace LatticeGauge.TruncatedVarianceBound

open scoped BigOperators

/-- Symmetric truncation operator clamping `x` to `[-τ, τ]`. -/
def trunc (τ x : ℝ) : ℝ :=
  max (-τ) (min τ x)

/-- `trunc τ x` lies in `[-τ, τ]` whenever `0 ≤ τ`. -/
theorem abs_trunc_le {τ : ℝ} (hτ : 0 ≤ τ) (x : ℝ) : |trunc τ x| ≤ τ := by
  unfold trunc
  rw [abs_le]
  constructor
  · exact le_max_left _ _
  · exact max_le (by linarith) (min_le_left _ _)

/-- Truncation is the identity on `[-τ, τ]`. -/
theorem trunc_eq_self_of_abs_le {τ x : ℝ} (hx : |x| ≤ τ) : trunc τ x = x := by
  unfold trunc
  have ⟨hlo, hhi⟩ := abs_le.mp hx
  rw [min_eq_right hhi, max_eq_right hlo]

/-- Pointwise truncation error vanishes when `|x| ≤ τ` and is at most `|x|` otherwise. -/
theorem abs_sub_trunc_le {τ x : ℝ} (hτ : 0 ≤ τ) : |x - trunc τ x| ≤ |x| := by
  by_cases h : |x| ≤ τ
  · rw [trunc_eq_self_of_abs_le h]
    simp
  · unfold trunc
    have hgt : τ < |x| := lt_of_not_ge h
    rw [abs_le]
    rcases le_or_gt 0 x with hx | hx
    · have hxτ : τ < x := by rwa [abs_of_nonneg hx] at hgt
      rw [min_eq_left hxτ.le, max_eq_right (by linarith), abs_of_nonneg hx]
      constructor <;> linarith
    · have hxτ : x < -τ := by
        rw [abs_of_neg hx] at hgt
        linarith
      rw [min_eq_right (by linarith), max_eq_left hxτ.le, abs_of_neg hx]
      constructor <;> linarith

/-- **Truncated-mean bias bound:** for any finite sample `X : Fin N → ℝ` with `|X i| ≤ M`
    and truncation threshold `0 ≤ τ`, the difference between the raw sample mean and the
    truncated sample mean is bounded by `M * ((#{i | τ < |X i|} : ℝ) / N)`. -/
theorem abs_mean_sub_trunc_mean_le {N : ℕ} (hN : 0 < N)
    {M τ : ℝ} (hM : 0 ≤ M) (hτ : 0 ≤ τ)
    (X : Fin N → ℝ) (hX : ∀ i : Fin N, |X i| ≤ M) :
    |(∑ i : Fin N, X i) / (N : ℝ) - (∑ i : Fin N, trunc τ (X i)) / (N : ℝ)| ≤
      M * (((Finset.univ.filter (fun i : Fin N => τ < |X i|)).card : ℝ) / (N : ℝ)) := by
  have hNpos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN
  have hrew : (∑ i : Fin N, X i) / (N : ℝ) - (∑ i : Fin N, trunc τ (X i)) / (N : ℝ) =
      (∑ i : Fin N, (X i - trunc τ (X i))) / (N : ℝ) := by
    rw [← sub_div, ← Finset.sum_sub_distrib]
  rw [hrew, abs_div, abs_of_pos hNpos]
  rw [show M * (((Finset.univ.filter (fun i : Fin N => τ < |X i|)).card : ℝ) / (N : ℝ)) =
      (M * ((Finset.univ.filter (fun i : Fin N => τ < |X i|)).card : ℝ)) / (N : ℝ) by ring]
  refine div_le_div_of_nonneg_right ?_ hNpos.le
  calc
    |∑ i : Fin N, (X i - trunc τ (X i))|
        ≤ ∑ i : Fin N, |X i - trunc τ (X i)| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ i : Fin N, (if τ < |X i| then M else 0) := by
          refine Finset.sum_le_sum ?_
          intro i _
          by_cases hi : τ < |X i|
          · simp only [hi, ↓reduceIte]
            exact (abs_sub_trunc_le hτ).trans (hX i)
          · simp only [hi, ↓reduceIte]
            have hle : |X i| ≤ τ := le_of_not_gt hi
            rw [trunc_eq_self_of_abs_le hle]
            simp
    _ = M * ((Finset.univ.filter (fun i : Fin N => τ < |X i|)).card : ℝ) := by
          rw [Finset.sum_ite, Finset.sum_const_zero, add_zero, Finset.sum_const, nsmul_eq_mul]
          ring

/-- Corollary: if at most a `δ_tail` fraction of samples exceed `τ`, the bias is at most
    `M * δ_tail`. -/
theorem abs_mean_sub_trunc_mean_le_of_frac {N : ℕ} (hN : 0 < N)
    {M τ δ_tail : ℝ} (hM : 0 ≤ M) (hτ : 0 ≤ τ)
    (X : Fin N → ℝ) (hX : ∀ i : Fin N, |X i| ≤ M)
    (hfrac : ((Finset.univ.filter (fun i : Fin N => τ < |X i|)).card : ℝ) / (N : ℝ) ≤ δ_tail) :
    |(∑ i : Fin N, X i) / (N : ℝ) - (∑ i : Fin N, trunc τ (X i)) / (N : ℝ)| ≤ M * δ_tail :=
  (abs_mean_sub_trunc_mean_le hN hM hτ X hX).trans (mul_le_mul_of_nonneg_left hfrac hM)

/-- Pointwise: the truncation error is at most the second moment over `τ`.
No per-configuration envelope is needed, only `0 < τ`. -/
theorem abs_sub_trunc_le_sq_div {τ : ℝ} (hτ : 0 < τ) (x : ℝ) :
    |x - trunc τ x| ≤ x ^ 2 / τ := by
  rcases le_or_gt |x| τ with h | h
  · obtain ⟨h1, h2⟩ := abs_le.mp h
    have hx : trunc τ x = x := by
      unfold trunc
      rw [min_eq_right h2, max_eq_right h1]
    rw [hx, sub_self, abs_zero]
    positivity
  · have hτx : τ < |x| := h
    rcases le_or_gt 0 x with hx | hx
    · have hxτ : τ < x := by rwa [abs_of_nonneg hx] at hτx
      have htr : trunc τ x = τ := by
        unfold trunc
        rw [min_eq_left hxτ.le, max_eq_right (by linarith)]
      rw [htr, abs_of_pos (by linarith : (0 : ℝ) < x - τ)]
      rw [le_div_iff₀ hτ]
      nlinarith [sq_nonneg (x - τ / 2)]
    · have hxτ : x < -τ := by
        rw [abs_of_neg hx] at hτx
        linarith
      have htr : trunc τ x = -τ := by
        unfold trunc
        rw [min_eq_right (by linarith), max_eq_left hxτ.le]
      rw [htr, show x - -τ = x + τ by ring, abs_of_neg (by linarith : x + τ < 0)]
      rw [le_div_iff₀ hτ]
      nlinarith [sq_nonneg (x + τ / 2)]

/-- **Second-moment truncation bias.** For any finite sample and any `τ > 0`, the raw and
truncated sample means differ by at most the second moment over `τ`. This replaces the
deterministic envelope `M * (k / N)` by `E[X²] / τ`, which needs no pointwise bound on `|X|`. -/
theorem abs_mean_sub_trunc_mean_le_sq {N : ℕ} (hN : 0 < N) {τ : ℝ} (hτ : 0 < τ)
    (X : Fin N → ℝ) :
    |(∑ i : Fin N, X i) / (N : ℝ) - (∑ i : Fin N, trunc τ (X i)) / (N : ℝ)|
      ≤ (∑ i : Fin N, (X i) ^ 2) / (τ * (N : ℝ)) := by
  have hNpos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN
  have hsub : (∑ i : Fin N, X i) / (N : ℝ) - (∑ i : Fin N, trunc τ (X i)) / (N : ℝ)
      = (∑ i : Fin N, (X i - trunc τ (X i))) / (N : ℝ) := by
    rw [← sub_div, ← Finset.sum_sub_distrib]
  rw [hsub, abs_div, abs_of_pos hNpos]
  have hle : |∑ i : Fin N, (X i - trunc τ (X i))| ≤ (∑ i : Fin N, (X i) ^ 2) / τ := by
    calc |∑ i : Fin N, (X i - trunc τ (X i))| ≤ ∑ i : Fin N, |X i - trunc τ (X i)| :=
          Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ i : Fin N, (X i) ^ 2 / τ :=
          Finset.sum_le_sum (fun i _ => abs_sub_trunc_le_sq_div hτ (X i))
      _ = (∑ i : Fin N, (X i) ^ 2) / τ := (Finset.sum_div _ _ _).symm
  calc |∑ i : Fin N, (X i - trunc τ (X i))| / (N : ℝ)
      ≤ ((∑ i : Fin N, (X i) ^ 2) / τ) / (N : ℝ) := div_le_div_of_nonneg_right hle hNpos.le
    _ = (∑ i : Fin N, (X i) ^ 2) / (τ * (N : ℝ)) := by field_simp

/-- **Combined second-moment truncation bias and effective-sample-size empirical Bernstein bound.**
The empirical Bernstein step is applied at an effective sample size `N_eff` under a mixing
hypothesis (e.g. `∑ ρ ≤ 1`, giving `N_eff ≥ N / 3`); this substitution is an explicit
hypothesis rather than a consequence of the truncation bias bound, keeping the second-moment
hypothesis (`V`) and the mixing hypothesis (`N_eff`) separable. -/
theorem abs_mean_sub_true_mean_le_of_sq_neff
    {N : ℕ} (hN : 0 < N) {τ V δ N_eff μ : ℝ}
    (hτ : 0 < τ) (hV : 0 ≤ V) (hδ : 0 < δ) (hδ1 : δ < 3) (hNeff : 0 < N_eff)
    (X : Fin N → ℝ)
    (hsq : (∑ i : Fin N, (X i) ^ 2) / (N : ℝ) ≤ V)
    (heb : |(∑ i : Fin N, trunc τ (X i)) / (N : ℝ) - μ| ≤
      Real.sqrt (2 * V * Real.log (3 / δ) / N_eff) + 6 * τ * Real.log (3 / δ) / N_eff) :
    |(∑ i : Fin N, X i) / (N : ℝ) - μ| ≤
      V / τ + Real.sqrt (2 * V * Real.log (3 / δ) / N_eff) + 6 * τ * Real.log (3 / δ) / N_eff := by
  have hNpos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN
  have hbias : |(∑ i : Fin N, X i) / (N : ℝ) - (∑ i : Fin N, trunc τ (X i)) / (N : ℝ)| ≤ V / τ := by
    have h1 := abs_mean_sub_trunc_mean_le_sq hN hτ X
    have h2 : (∑ i : Fin N, (X i) ^ 2) / (τ * (N : ℝ)) =
        ((∑ i : Fin N, (X i) ^ 2) / (N : ℝ)) / τ := by field_simp
    rw [h2] at h1
    exact h1.trans (div_le_div_of_nonneg_right hsq hτ.le)
  have htri : |(∑ i : Fin N, X i) / (N : ℝ) - μ| ≤
      |(∑ i : Fin N, X i) / (N : ℝ) - (∑ i : Fin N, trunc τ (X i)) / (N : ℝ)| +
      |(∑ i : Fin N, trunc τ (X i)) / (N : ℝ) - μ| := by
    simpa [sub_eq_add_neg, add_assoc] using
      abs_add_le ((∑ i : Fin N, X i) / (N : ℝ) - (∑ i : Fin N, trunc τ (X i)) / (N : ℝ))
        ((∑ i : Fin N, trunc τ (X i)) / (N : ℝ) - μ)
  linarith

end LatticeGauge.TruncatedVarianceBound
