/-
Copyright (c) 2026 Stratum Research Group. All rights reserved.
Released under Apache 2.0 license as described in the file LICENSE.
-/
import Mathlib

/-!
# Jackknife Variance & Effective-Mass Error Propagation

This module formalizes the delete-1 jackknife variance and relative standard
error bounds used for `a m(0++)` and `a sqrt(sigma)` in `su2_gate06.json`:
1. Delete-1 jackknife variance $\sigma_J^2 = \frac{n - 1}{n} \sum_{i} (\theta_{(i)} - \bar{\theta})^2 \ge 0$.
2. Effective mass positivity: if $0 < C(t+1) \le C(t)$, then
   $m_{\mathrm{eff}}(t) = -\log(C(t+1)/C(t)) \ge 0$.
3. Relative standard error bound: if $\sigma_J \le \delta \cdot |\theta|$ with
   $\theta \ne 0$, then $\mathrm{rel\_se} = \sigma_J / |\theta| \le \delta$.
-/

namespace LatticeGauge.JackknifeError

/-- Delete-1 jackknife variance for `n` leave-one-out estimates `θ_i` around mean `θ_bar`. -/
noncomputable def jackknifeVar {n : ℕ} (θ : Fin n → ℝ) (θ_bar : ℝ) : ℝ :=
  ((n : ℝ) - 1) / (n : ℝ) * ∑ i : Fin n, (θ i - θ_bar) ^ 2

/-- **Nonnegativity of Jackknife Variance**:
    For `n ≥ 1`, `0 ≤ jackknifeVar θ θ_bar`. -/
theorem jackknifeVar_nonneg {n : ℕ} (hn : 1 ≤ n) (θ : Fin n → ℝ) (θ_bar : ℝ) :
    0 ≤ jackknifeVar θ θ_bar := by
  unfold jackknifeVar
  have hn1 : (0 : ℝ) ≤ (n : ℝ) - 1 := by
    have : (1 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn
    linarith
  have hn0 : (0 : ℝ) ≤ (n : ℝ) := by exact_mod_cast Nat.zero_le n
  have h_sum : 0 ≤ ∑ i : Fin n, (θ i - θ_bar) ^ 2 :=
    Finset.sum_nonneg (fun i _ => sq_nonneg _)
  exact mul_nonneg (div_nonneg hn1 hn0) h_sum

/-- **Effective Mass Nonnegativity**:
    If `0 < C_next ≤ C_curr`, then `m_eff = -log (C_next / C_curr) ≥ 0`. -/
theorem effective_mass_nonneg (C_curr C_next : ℝ)
    (h_next : 0 < C_next) (h_le : C_next ≤ C_curr) :
    0 ≤ -Real.log (C_next / C_curr) := by
  have h_curr : 0 < C_curr := lt_of_lt_of_le h_next h_le
  have h_div_pos : 0 < C_next / C_curr := div_pos h_next h_curr
  have h_div_le : C_next / C_curr ≤ 1 := (div_le_one h_curr).mpr h_le
  rw [neg_nonneg]
  exact Real.log_nonpos h_div_pos.le h_div_le

/-- **Relative Standard Error Bound**:
    If `σ_J ≤ δ * |θ|` and `0 < |θ|`, then `σ_J / |θ| ≤ δ`. -/
theorem rel_se_le_of_bound (σ_J θ δ : ℝ)
    (hθ : θ ≠ 0) (h_bound : σ_J ≤ δ * |θ|) :
    σ_J / |θ| ≤ δ := by
  have habs : 0 < |θ| := abs_pos.mpr hθ
  exact (div_le_iff₀ habs).mpr h_bound

end LatticeGauge.JackknifeError
